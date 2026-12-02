"""Writing the UV/Vis peak JCAMP: the chromatogram per wavelength, with the
peaks, integrals and edits the editor sent.
"""

import json
import logging
import tempfile
from typing import IO, Any

import pandas as pd

from chem_spectra.lib.lcms.parse import (
    as_float, normalize_params,
)

logger = logging.getLogger(__name__)


def _peaks_from_string(value: str) -> list[dict[str, float]]:
    """Peaks from the editor's `x,y#x,y` string; unreadable pairs dropped."""
    items = []
    for p in value.split("#"):
        parts = p.split(",")
        if len(parts) < 2:
            continue
        x_val = as_float(parts[0])
        y_val = as_float(parts[1])
        if x_val is None or y_val is None:
            continue
        items.append({"x": x_val, "y": y_val})
    return items


def _normalize_peaks_list(value) -> list[dict[str, float]]:
    """Peaks as `{"x", "y"}` dicts, from any shape the editor sends them in."""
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
        return _peaks_from_string(value)
    return []


def _parse_peaks_input(value):
    """The peaks parameter, decoded when it is a JSON string."""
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
    """Whether a key names this page, by index or by wavelength."""
    if key is None:
        return False
    if str(key) == str(page_idx):
        return True
    if str(key) == str(wavelength_value):
        return True
    key_num = as_float(key)
    wl_num = as_float(wavelength_value)
    return key_num is not None and wl_num is not None and key_num == wl_num


def _curve_index(item: dict) -> int | None:
    """The entry's `curveIdx` (or `curve_idx`); None when it has none.

    One that is not a whole number counts as not sent, so the entry can still
    name its page by wavelength.
    """
    raw = item.get("curveIdx")
    if raw is None:
        raw = item.get("curve_idx")
    if raw is None or raw == "":
        return None
    try:
        return int(raw)
    except (TypeError, ValueError):
        logger.warning("unrecognised curveIdx=%r; treating it as not sent", raw)
        return None


def _curve_for_page(items, page_idx, wavelength_value) -> dict | None:
    """The first per-curve entry naming this page by `curveIdx` or wavelength."""
    for item in items:
        if not isinstance(item, dict):
            continue
        curve_idx = _curve_index(item)
        curve_wl = item.get("wavelength")
        if curve_idx is not None and curve_idx == int(page_idx):
            return item
        if curve_wl is not None and _key_matches_page(curve_wl, page_idx, wavelength_value):
            return item
    return None


def _peaks_for_page(peaks_data, page_idx, wavelength_value, selected_page_idx) -> list[dict[str, float]]:
    """The edited peaks the parameter holds for this page."""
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
        item = _curve_for_page(peaks_data, page_idx, wavelength_value)
        if item is None:
            return []
        return _normalize_peaks_list(item.get("peaks") or item.get("points") or item)
    if isinstance(peaks_data, str):
        return _normalize_peaks_list(peaks_data) if page_idx == selected_page_idx else []
    return []


def _integration_stack(value) -> list:
    """A wavelength-keyed stack as dicts: `[xL, xU, area, absoluteArea]` rows
    converted, dict rows kept."""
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
    return stack


def _integration_for_page(integration_data, page_idx, wavelength_value, selected_page_idx):
    """`(meta, stack)`: the integration parameter's entry for this page."""
    if not integration_data:
        return None, []
    if isinstance(integration_data, list):
        item = _curve_for_page(integration_data, page_idx, wavelength_value)
        if item is None:
            return None, []
        return item, item.get("stack", []) or []
    if isinstance(integration_data, dict):
        # Check if it's a dict with wavelength keys like {"230":[[xL, xU, area, absoluteArea]]}
        for key, value in integration_data.items():
            if _key_matches_page(key, page_idx, wavelength_value):
                # Convert list format [[xL, xU, area, absoluteArea]] to dict format
                return integration_data, _integration_stack(value)

        curves = integration_data.get("curves") or integration_data.get("byCurve") or integration_data.get("by_curve")
        if isinstance(curves, list):
            curve = _curve_for_page(curves, page_idx, wavelength_value)
            if curve is None:
                return None, []
            return curve, curve.get("stack", []) or []
        if page_idx == selected_page_idx:
            return integration_data, integration_data.get("stack", []) or []
    return None, []


def _in_minutes(x_units) -> bool:
    """Whether the x axis counts minutes; seconds otherwise."""
    return bool(x_units and "MINUTE" in x_units.upper())


def _integration_reference(integration_meta) -> tuple[float, Any]:
    """`(area factor, shift)` the integration's reference sets."""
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
    return ref_area, ref_shift


def _integration_lines(integration_meta, stack, x_units):
    """The `$OBSERVEDINTEGRALS` rows for a stack; unreadable entries dropped."""
    if not stack:
        return []
    ref_area, ref_shift = _integration_reference(integration_meta)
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
            if not _in_minutes(x_units):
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


def _mz_page_header(normalized_params) -> str:
    """The requested MS page, on one line, for `##$CSLCMSMZPAGE`; '' if none."""
    if normalized_params:
        _raw_mz_page = normalized_params.get("lcms_mz_page")
        if _raw_mz_page is not None:
            return " ".join(str(_raw_mz_page).splitlines()).strip()
    return ""


def _ordered_wavelengths(lc_df: pd.DataFrame) -> list:
    """The frame's wavelengths, numerically ordered when any are numbers."""
    wavelength_values = lc_df["wavelength"].dropna().unique().tolist()
    numeric_pairs = [(w, as_float(w)) for w in wavelength_values]
    numeric_only = [(w, v) for w, v in numeric_pairs if v is not None]
    if numeric_only:
        return [p[0] for p in sorted(numeric_only, key=lambda p: p[1])]
    return sorted(wavelength_values)


def _edit_peaks_for_page(peaks_input, page_idx, wl, selected_page_idx, x_units):
    """This page's edited peaks, their x in the file's unit.

    New dicts: the request's own are left as sent. A peak whose x or y is not
    a number is left out, as an unreadable pair in the string form is.
    """
    factor = 1.0 if _in_minutes(x_units) else 60.0
    edit_peaks = []
    for peak in _peaks_for_page(peaks_input, page_idx, wl, selected_page_idx):
        x_val = as_float(peak.get('x'))
        y_val = as_float(peak.get('y'))
        if x_val is None or y_val is None:
            continue
        edit_peaks.append({'x': x_val * factor, 'y': y_val})
    return edit_peaks


def _peak_table_page(title, wl, xs, ys, x_units, y_units, mz_page_hdr) -> list[str]:
    """The UV/Vis trace block for one wavelength."""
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
        f"##XUNITS={x_units}\n",
        f"##YUNITS={y_units}\n",
        "##$CSCATEGORY=UVVIS PEAK TABLE\n",
    ]
    if mz_page_hdr:
        page_block.append(f"##$CSLCMSMZPAGE={mz_page_hdr}\n")
    page_block.extend([
        f"##PAGE={wl}\n",
        f"##NPOINTS={len(xs)}\n",
        "##DATA TABLE= (XY..XY), PEAKS\n",
    ])
    for x, y in zip(xs, ys, strict=False):
        page_block.append(f"{x}, {y};\n")
    page_block.append("##END=\n")
    return page_block


def _integrals_page(wl, integration_lines) -> list[str]:
    """The integrals block for one wavelength."""
    return [
        "\n",
        "$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ===\n",
        f"##PAGE={wl}\n",
        "##$OBSERVEDINTEGRALS= (X Y Z)\n",
        *integration_lines,
        "##$OBSERVEDMULTIPLETS=\n",
        "##$OBSERVEDMULTIPLETSPEAKS=\n",
        "##END=\n",
    ]


def _edit_peaks_page(title, wl, xs, ys, edit_peaks) -> list[str]:
    """The edited peak table block for one wavelength."""
    x_min, x_max = (min(xs), max(xs)) if xs else (0.0, 0.0)
    y_min, y_max = (min(ys), max(ys)) if ys else (0.0, 0.0)
    block = [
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
    ]
    for peak in edit_peaks:
        block.append(f"{peak['x']}, {peak['y']}\n")
    block.append("##END=\n")
    return block


def lcms_uvvis_peak_jcamp_from_df(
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
    lcms_mz_page_hdr = _mz_page_header(normalized_params)

    ordered = _ordered_wavelengths(lc_df)
    resolved_x_units = x_units or "RETENTION TIME"
    resolved_y_units = y_units or "DETECTOR SIGNAL"

    content: list[str] = []
    for page_idx, wl in enumerate(ordered):
        group = lc_df[lc_df["wavelength"] == wl]
        xs = group["RetentionTime"].tolist()
        ys = group["DetectorSignal"].tolist()

        edit_peaks = _edit_peaks_for_page(
            peaks_input, page_idx, wl, selected_page_idx, resolved_x_units)
        integration_meta, integration_stack = _integration_for_page(
            integration_input, page_idx, wl, selected_page_idx)
        integration_lines = _integration_lines(
            integration_meta or integration_input, integration_stack, resolved_x_units)

        content.extend(_peak_table_page(
            title, wl, xs, ys, resolved_x_units, resolved_y_units,
            lcms_mz_page_hdr if page_idx == 0 else "",
        ))
        content.extend(_integrals_page(wl, integration_lines))
        content.extend(_edit_peaks_page(title, wl, xs, ys, edit_peaks))

    tf = tempfile.NamedTemporaryFile(suffix="_lcms_uvvis.peak.jdx")
    tf.write(bytes("".join(content), "utf-8"))
    tf.seek(0)
    return tf
