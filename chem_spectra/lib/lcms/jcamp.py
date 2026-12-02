"""Writing the UV/Vis peak JCAMP: the chromatogram per wavelength, with the
peaks, integrals and edits the editor sent.
"""

import json
import tempfile
from typing import IO

import pandas as pd

from chem_spectra.lib.lcms.parse import (
    normalize_params,
)


def lcms_uvvis_peak_jcamp_from_df(  # noqa: C901
    lc_df: pd.DataFrame,
    title: str,
    params: dict | None = None,
    x_units: str | None = None,
    y_units: str | None = None,
) -> IO[bytes] | None:
    if lc_df is None or lc_df.empty or "wavelength" not in lc_df.columns:
        return None

    normalized_params = normalize_params(params)
    peaks_input = normalized_params.get("peaks_str") if normalized_params else None
    integration_input = normalized_params.get("integration") if normalized_params else None
    selected_page_idx = normalized_params.get("jcamp_idx", 0) if normalized_params else 0
    lcms_mz_page_hdr = ""
    if normalized_params:
        _raw_mz_page = normalized_params.get("lcms_mz_page")
        if _raw_mz_page is not None:
            lcms_mz_page_hdr = " ".join(str(_raw_mz_page).splitlines()).strip()

    def _to_float_or_none(val):
        try:
            return float(val)
        except (TypeError, ValueError):
            return None

    def _normalize_peaks_list(value) -> list[dict[str, float]]:
        if not value:
            return []
        if isinstance(value, dict):
            if "x" in value and "y" in value:
                xs = value.get("x") or []
                ys = value.get("y") or []
                return [{"x": x, "y": y} for x, y in zip(xs, ys, strict=False)]
            return []
        if isinstance(value, list):
            if all(isinstance(v, dict) and "x" in v and "y" in v for v in value):
                return [{"x": v["x"], "y": v["y"]} for v in value]
            peaks = []
            for item in value:
                if isinstance(item, (list, tuple)) and len(item) >= 2:
                    peaks.append({"x": item[0], "y": item[1]})
            return peaks
        if isinstance(value, str):
            items = []
            for p in value.split("#"):
                parts = p.split(",")
                if len(parts) < 2:
                    continue
                x_val = _to_float_or_none(parts[0])
                y_val = _to_float_or_none(parts[1])
                if x_val is None or y_val is None:
                    continue
                items.append({"x": x_val, "y": y_val})
            return items
        return []

    def _parse_peaks_input(value):
        if value is None:
            return None
        if isinstance(value, (dict, list)):
            return value
        if isinstance(value, str):
            raw = value.strip()
            if raw.startswith("{") or raw.startswith("["):
                try:
                    return json.loads(raw)
                except ValueError:
                    return value
        return value

    def _key_matches_page(key, page_idx, wavelength_value) -> bool:
        if key is None:
            return False
        if str(key) == str(page_idx):
            return True
        if str(key) == str(wavelength_value):
            return True
        key_num = _to_float_or_none(key)
        wl_num = _to_float_or_none(wavelength_value)
        return key_num is not None and wl_num is not None and key_num == wl_num

    def _peaks_for_page(peaks_data, page_idx, wavelength_value) -> list[dict[str, float]]:
        if not peaks_data:
            return []
        peaks_data = _parse_peaks_input(peaks_data)
        if isinstance(peaks_data, dict):
            if "x" in peaks_data and "y" in peaks_data:
                return _normalize_peaks_list(peaks_data) if page_idx == selected_page_idx else []
            for key, value in peaks_data.items():
                if _key_matches_page(key, page_idx, wavelength_value):
                    return _normalize_peaks_list(value)
            return []
        if isinstance(peaks_data, list):
            if all(isinstance(v, dict) and "x" in v and "y" in v for v in peaks_data):
                return peaks_data if page_idx == selected_page_idx else []
            for item in peaks_data:
                if not isinstance(item, dict):
                    continue
                curve_idx = item.get("curveIdx") or item.get("curve_idx")
                curve_wl = item.get("wavelength")
                if curve_idx is not None and int(curve_idx) == int(page_idx):
                    return _normalize_peaks_list(item.get("peaks") or item.get("points") or item)
                if curve_wl is not None and _key_matches_page(curve_wl, page_idx, wavelength_value):
                    return _normalize_peaks_list(item.get("peaks") or item.get("points") or item)
            return []
        if isinstance(peaks_data, str):
            return _normalize_peaks_list(peaks_data) if page_idx == selected_page_idx else []
        return []

    def _integration_for_page(integration_data, page_idx, wavelength_value):  # noqa: C901
        if not integration_data:
            return None, []
        if isinstance(integration_data, list):
            for item in integration_data:
                if not isinstance(item, dict):
                    continue
                curve_idx = item.get("curveIdx") or item.get("curve_idx")
                curve_wl = item.get("wavelength")
                if curve_idx is not None and int(curve_idx) == int(page_idx):
                    return item, item.get("stack", []) or []
                if curve_wl is not None and _key_matches_page(curve_wl, page_idx, wavelength_value):
                    return item, item.get("stack", []) or []
            return None, []
        if isinstance(integration_data, dict):
            # Check if it's a dict with wavelength keys like {"230":[[xL, xU, area, absoluteArea]]}
            for key, value in integration_data.items():
                if _key_matches_page(key, page_idx, wavelength_value):
                    # Convert list format [[xL, xU, area, absoluteArea]] to dict format
                    stack = []
                    if isinstance(value, list):
                        for item in value:
                            if isinstance(item, (list, tuple)) and len(item) >= 3:
                                itg_dict = {
                                    'xL': item[0],
                                    'xU': item[1],
                                    'area': item[2],
                                    'absoluteArea': item[3] if len(item) >= 4 else 0
                                }
                                stack.append(itg_dict)
                            elif isinstance(item, dict):
                                stack.append(item)
                    return integration_data, stack
            
            curves = integration_data.get("curves") or integration_data.get("byCurve") or integration_data.get("by_curve")
            if isinstance(curves, list):
                for curve in curves:
                    if not isinstance(curve, dict):
                        continue
                    curve_idx = curve.get("curveIdx") or curve.get("curve_idx")
                    curve_wl = curve.get("wavelength")
                    if curve_idx is not None and int(curve_idx) == int(page_idx):
                        return curve, curve.get("stack", []) or []
                    if curve_wl is not None and _key_matches_page(curve_wl, page_idx, wavelength_value):
                        return curve, curve.get("stack", []) or []
                return None, []
            if page_idx == selected_page_idx:
                return integration_data, integration_data.get("stack", []) or []
        return None, []

    def _integration_lines(integration_meta, stack):
        if not stack:
            return []
        ref_area = 1.0
        ref_shift = 0.0
        if isinstance(integration_meta, dict):
            ref_area_raw = integration_meta.get("refArea") or 1
            ref_factor_raw = integration_meta.get("refFactor") or 1
            ref_shift = integration_meta.get("shift") or 0
            try:
                ref_area = float(ref_factor_raw) / float(ref_area_raw)
            except (TypeError, ValueError, ZeroDivisionError):
                ref_area = 1.0
        lines = []
        for itg in stack:
            if not isinstance(itg, dict):
                continue
            x_left = itg.get("xL")
            x_right = itg.get("xU")
            area = itg.get("area")
            absolute_area = itg.get("absoluteArea", 0)
            if x_left is None or x_right is None or area is None:
                continue
            try:
                x_left = float(x_left)
                x_right = float(x_right)
                if not (resolved_x_units and "MINUTE" in resolved_x_units.upper()):
                    x_left *= 60.0
                    x_right *= 60.0
                x_left -= float(ref_shift)
                x_right -= float(ref_shift)
                area = float(area) * ref_area
                absolute_area = float(absolute_area)
            except (TypeError, ValueError):
                continue
            lines.append(f"({x_left}, {x_right}, {area}, {absolute_area})\n")
        return lines

    wavelength_values = lc_df["wavelength"].dropna().unique().tolist()
    numeric_pairs = [(w, _to_float_or_none(w)) for w in wavelength_values]
    numeric_only = [p for p in numeric_pairs if p[1] is not None]
    if numeric_only:
        ordered = [p[0] for p in sorted(numeric_only, key=lambda p: p[1])]
    else:
        ordered = sorted(wavelength_values)

    resolved_x_units = x_units or "RETENTION TIME"
    resolved_y_units = y_units or "DETECTOR SIGNAL"

    content: list[str] = []
    for page_idx, wl in enumerate(ordered):
        group = lc_df[lc_df["wavelength"] == wl]
        xs = group["RetentionTime"].tolist()
        ys = group["DetectorSignal"].tolist()
        if xs:
            x_min, x_max = min(xs), max(xs)
        else:
            x_min, x_max = 0.0, 0.0
        if ys:
            y_min, y_max = min(ys), max(ys)
        else:
            y_min, y_max = 0.0, 0.0

        edit_peaks = _peaks_for_page(peaks_input, page_idx, wl)
        if not (resolved_x_units and "MINUTE" in resolved_x_units.upper()):
            for peak in edit_peaks:
                if 'x' in peak:
                    peak['x'] = peak['x'] * 60.0

        integration_meta, integration_stack = _integration_for_page(integration_input, page_idx, wl)
        integration_lines = _integration_lines(integration_meta or integration_input, integration_stack)

        page_block = [
            "\n",
            "$$ === CHEMSPECTRA UVVIS PEAK TABLE ===\n",
            f"##TITLE={title}\n",
            "##JCAMP-DX=5.00\n",
            "##DATA TYPE=LC/MS\n",
            "##DATA CLASS=PEAK TABLE\n",
            "##SYMBOL=X, Y\n",
            "##ORIGIN=\n",
            "##OWNER=\n",
            f"##XUNITS={resolved_x_units}\n",
            f"##YUNITS={resolved_y_units}\n",
            "##$CSCATEGORY=UVVIS PEAK TABLE\n",
        ]
        if page_idx == 0 and lcms_mz_page_hdr:
            page_block.append(f"##$CSLCMSMZPAGE={lcms_mz_page_hdr}\n")
        page_block.extend([
            f"##PAGE={wl}\n",
            f"##NPOINTS={len(xs)}\n",
            "##DATA TABLE= (XY..XY), PEAKS\n",
        ])
        for x, y in zip(xs, ys, strict=False):
            page_block.append(f"{x}, {y};\n")
        page_block.append("##END=\n")
        content.extend(page_block)

        content.extend([
            "\n",
            "$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ===\n",
            f"##PAGE={wl}\n",
            "##$OBSERVEDINTEGRALS= (X Y Z)\n",
        ])
        content.extend(integration_lines)
        content.extend([
            "##$OBSERVEDMULTIPLETS=\n",
            "##$OBSERVEDMULTIPLETSPEAKS=\n",
            "##END=\n",
        ])

        content.extend([
            "\n",
            "$$ === CHEMSPECTRA PEAK TABLE EDIT ===\n",
            f"##TITLE={title}\n",
            "##JCAMP-DX=5.00\n",
            "##DATA TYPE=LC/MSPEAKTABLE\n",
            "##DATA CLASS=PEAKTABLE\n",
            "##$CSCATEGORY=EDIT_PEAK\n",
            "##$CSTHRESHOLD=0.05\n",
            f"##MAXX={x_max}\n",
            f"##MAXY={y_max}\n",
            f"##MINX={x_min}\n",
            f"##MINY={y_min}\n",
            f"##PAGE={wl}\n",
            f"##NPOINTS={len(edit_peaks)}\n",
            "##PEAKTABLE= (XY..XY)\n",
        ])
        for peak in edit_peaks:
            content.append(f"{peak['x']}, {peak['y']}\n")
        content.extend(["##END=\n"])

    tf = tempfile.NamedTemporaryFile(suffix="_lcms_uvvis.peak.jdx")
    tf.write(bytes("".join(content), "utf-8"))
    tf.seek(0)
    return tf
