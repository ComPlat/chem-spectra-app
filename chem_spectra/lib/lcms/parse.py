"""Reading the converter's LC/MS JCAMP files: numbers and labels, the UV/Vis
and mass-spectrum pages, peak tables and headers, and what kind of LC/MS
file a header describes.
"""

import itertools
import json
import os
import re
from collections.abc import Iterator




def as_float(value) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


_FLOAT_RE = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def float_from_label(value) -> float | None:
    if value is None:
        return None
    text = str(value).strip().replace(",", ".")
    direct = as_float(text)
    if direct is not None:
        return direct
    match = _FLOAT_RE.search(text)
    if not match:
        return None
    return as_float(match.group(0))


def _format_number(value: float | None) -> str | None:
    if value is None:
        return None
    try:
        return f"{float(value):g}"
    except (TypeError, ValueError):
        return None


def format_wavelength_label(value) -> str | None:
    numeric = float_from_label(value)
    if numeric is not None:
        return f"{_format_number(numeric)} nm"
    if value is None:
        return None
    text = str(value).strip()
    return f"{text} nm" if text else None


def format_ms_page_label(value) -> str | None:
    numeric = float_from_label(value)
    if numeric is not None:
        return _format_number(numeric)
    if value is None:
        return None
    text = str(value).strip()
    return text if text else None


def format_rt_label(value) -> str | None:
    numeric = float_from_label(value)
    if numeric is None:
        return None
    return f"{_format_number(numeric)} min"


def extract_ms_peaks_from_param(value) -> list[tuple[float, float]]:
    if not value:
        return []

    data = value
    if isinstance(data, str):
        raw = data.strip()
        if not raw:
            return []
        try:
            data = json.loads(raw)
        except ValueError:
            return []

    if not isinstance(data, list):
        return []

    peaks: list[tuple[float, float]] = []
    for item in data:
        if not isinstance(item, dict):
            continue
        mz = as_float(item.get("x"))
        intensity = as_float(item.get("y"))
        if mz is None or intensity is None:
            continue
        peaks.append((mz, intensity))
    return peaks


def _extract_xy_from_lines(lines: list[str], start_idx: int) -> tuple[list[float], list[float]]:
    xs: list[float] = []
    ys: list[float] = []
    for line in lines[start_idx:]:
        stripped = line.strip()
        if not stripped:
            continue
        upper = stripped.upper()
        if upper.startswith("##") or upper.startswith("$$"):
            break
        numbers = _FLOAT_RE.findall(stripped.replace(";", " "))
        if len(numbers) < 2:
            continue
        for idx in range(0, len(numbers) - 1, 2):
            x_val = as_float(numbers[idx])
            y_val = as_float(numbers[idx + 1])
            if x_val is None or y_val is None:
                continue
            xs.append(x_val)
            ys.append(y_val)
    return xs, ys


def _extract_xy_from_jdx_content(content: str) -> tuple[list[float], list[float]]:
    lines = content.splitlines()
    data_start = None
    for idx, line in enumerate(lines):
        upper = line.upper()
        if "##DATA TABLE" in upper or "##PEAK TABLE" in upper or "##XYDATA" in upper:
            data_start = idx + 1
            break
    if data_start is None:
        return [], []
    return _extract_xy_from_lines(lines, data_start)


def _threshold_from_lines(lines: list[str]) -> float | None:
    """The `##$CSTHRESHOLD` value as a fraction; a percentage is divided by 100."""
    threshold = None
    for line in lines:
        if line.upper().startswith("##$CSTHRESHOLD"):
            _, _, raw = line.partition("=")
            threshold = as_float(raw.strip())
            break
    if threshold is not None and threshold > 1.0:
        threshold = threshold / 100.0
    return threshold


def _target_page_label(pages: list[tuple[str, list[float], list[float]]], target_page) -> str | None:
    """The label of the page nearest a numeric target, or equal to a text one."""
    target_label = None
    target_val = float_from_label(target_page)
    if target_val is not None:
        numeric_pages = [(label, float_from_label(label), xs, ys) for label, xs, ys in pages]
        numeric_only = [(label, v, xs, ys) for label, v, xs, ys in numeric_pages if v is not None]
        if numeric_only:
            target_label = min(numeric_only, key=lambda p: abs(p[1] - target_val))[0]
    if target_label is None:
        target_str = str(target_page).strip()
        for label, _xs, _ys in pages:
            if str(label).strip() == target_str:
                target_label = label
                break
    return target_label


def extract_ms_page(
    content: str,
    target_page=None,
    *,
    first_page_only: bool = False,
) -> tuple[list[float], list[float], float | None, str | None]:
    """Parse MS JCAMP. If ``first_page_only`` and ``target_page`` is None, return after the first spectrum block."""
    lines = content.splitlines()
    threshold = _threshold_from_lines(lines)
    pages: list[tuple[str, list[float], list[float]]] = []
    current_label = None
    for idx, line in enumerate(lines):
        stripped = line.strip()
        upper = stripped.upper()
        if upper.startswith("##PAGE="):
            current_label = stripped.split("=", 1)[1].strip()
            continue
        if current_label and ("##DATA TABLE" in upper or "##PEAK TABLE" in upper or "##XYDATA" in upper):
            xs, ys = _extract_xy_from_lines(lines, idx + 1)
            if xs and ys:
                if first_page_only and target_page is None:
                    return xs, ys, threshold, current_label
                pages.append((current_label, xs, ys))
            continue

    if not pages:
        xs, ys = _extract_xy_from_jdx_content(content)
        return xs, ys, threshold, None

    target_label = None
    if target_page is not None:
        target_label = _target_page_label(pages, target_page)

    for label, xs, ys in pages:
        if target_label is None or label == target_label:
            return xs, ys, threshold, label
    return pages[0][1], pages[0][2], threshold, pages[0][0]


def mz_page_param_explicit(mz_page) -> bool:
    """True when the client asked for a specific MS page / RT (not default first page)."""
    if mz_page is None:
        return False
    return bool(str(mz_page).strip())


def extract_ms_page_first_page_from_path(path: str) -> tuple[list[float], list[float], float | None, str | None]:
    """Read MZ JCAMP line-by-line; stop after the first spectrum block (preview / fresh upload).

    Avoids loading multi-hundred-MB files and parsing every ##PAGE block.
    """
    threshold: float | None = None
    lines: list[str] = []
    current_label: str | None = None
    try:
        with open(path, encoding="utf-8", errors="ignore") as handle:
            for raw in handle:
                line = raw.rstrip("\n\r")
                lines.append(line)
                lu = line.upper()
                if lu.startswith("##$CSTHRESHOLD"):
                    _, _, r = line.partition("=")
                    threshold = as_float(r.strip())
                    continue
                stripped = line.strip()
                upper = stripped.upper()
                if upper.startswith("##PAGE="):
                    current_label = stripped.split("=", 1)[1].strip()
                    continue
                if current_label and (
                    "##DATA TABLE" in upper
                    or "##PEAK TABLE" in upper
                    or "##XYDATA" in upper
                ):
                    # Stream the first spectrum block (avoid reading the whole file).
                    xs: list[float] = []
                    ys: list[float] = []
                    for raw_data in handle:
                        data_line = raw_data.rstrip("\n\r")
                        data_upper = data_line.strip().upper()
                        if data_upper.startswith("##") or data_upper.startswith("$$"):
                            break
                        numbers = _FLOAT_RE.findall(data_line.replace(";", " "))
                        if len(numbers) < 2:
                            continue
                        for j in range(0, len(numbers) - 1, 2):
                            x_val = as_float(numbers[j])
                            y_val = as_float(numbers[j + 1])
                            if x_val is None or y_val is None:
                                continue
                            xs.append(x_val)
                            ys.append(y_val)
                    if xs and ys:
                        thr = threshold
                        if thr is not None and thr > 1.0:
                            thr = thr / 100.0
                        return xs, ys, thr, current_label
    except OSError:
        pass

    try:
        with open(path, encoding="utf-8", errors="ignore") as handle:
            content = handle.read()
    except OSError:
        return [], [], None, None
    return extract_ms_page(content, None, first_page_only=True)


def _section_page(section: str) -> float | str | None:
    """A peak-file section's `##PAGE`: a number if it reads as one, else the text."""
    for line in section.split("\n"):
        if line.startswith("##PAGE="):
            try:
                return float(line.replace("##PAGE=", "").strip())
            except (ValueError, AttributeError):
                return line.replace("##PAGE=", "").strip()
    return None


def _section_data_lines(section: str, marker: str) -> Iterator[str]:
    """A section's data lines: those after `marker`, up to `##END=` or `$$`."""
    in_section = False
    for line in section.split("\n"):
        if marker in line.upper():
            in_section = True
            continue
        if "##END=" in line or "$$" in line:
            break
        if in_section and line.strip() and not line.strip().startswith("##"):
            yield line


def _section_rows(content: str, banner: str, marker: str, parse_row) -> Iterator[tuple[float | str, list]]:
    """`(page, rows)` for each `banner` section that names its page, in file
    order; lines `parse_row` cannot read (it answers None) left out."""
    for section in content.split(banner)[1:]:
        wavelength = _section_page(section)
        if wavelength is None:
            continue
        rows = [row for row in map(parse_row, _section_data_lines(section, marker)) if row is not None]
        yield wavelength, rows


def _trace_point(line: str) -> tuple[float, float] | None:
    """`(x, y)` from a trace line `x, y;`."""
    cleaned = line.replace(";", "").strip()
    if not cleaned:
        return None
    parts = cleaned.split(",")
    if len(parts) < 2:
        return None
    x_val = as_float(parts[0].strip())
    y_val = as_float(parts[1].strip())
    if x_val is None or y_val is None:
        return None
    return x_val, y_val


def _edit_peak(line: str) -> dict | None:
    """`{"x", "y"}` from a peak table line `x, y`."""
    parts = line.strip().split(",")
    if len(parts) < 2:
        return None
    x_val = as_float(parts[0].strip())
    y_val = as_float(parts[1].strip())
    if x_val is None or y_val is None:
        return None
    return {"x": x_val, "y": y_val}


def _observed_integral(line: str) -> dict | None:
    """`{"xL", "xU", "area"}` from an integrals line `(xL, xU, area, ...)`."""
    cleaned = line.strip().replace("(", "").replace(")", "")
    parts = cleaned.split(",")
    if len(parts) < 3:
        return None
    x_left = as_float(parts[0].strip())
    x_right = as_float(parts[1].strip())
    area = as_float(parts[2].strip())
    if x_left is None or x_right is None or area is None:
        return None
    return {"xL": x_left, "xU": x_right, "area": area}


def uvvis_peak_traces(content: str) -> Iterator[tuple[float | str, list[float], list[float]]]:
    """`(page, xs, ys)` for each UV/Vis trace section of a peak file, in file order."""
    for wavelength, points in _section_rows(
            content, "$$ === CHEMSPECTRA UVVIS PEAK TABLE ===", "##DATA TABLE=", _trace_point):
        yield wavelength, [x for x, _ in points], [y for _, y in points]


def _rows_by_page(content: str, banner: str, marker: str, parse_row) -> dict:
    """Each `banner` section's rows by page; sections without rows left out."""
    rows_by_page = {}
    for wavelength, rows in _section_rows(content, banner, marker, parse_row):
        if rows:
            rows_by_page[wavelength] = rows
    return rows_by_page


def _uvvis_page_key(data_by_wavelength: dict, target_wavelength):
    """The page to show: the target, else the page nearest it, else the lowest."""
    numeric_pairs = [(wl, as_float(wl)) for wl in data_by_wavelength.keys()]
    numeric_only = [(w, v) for w, v in numeric_pairs if v is not None]

    wl_key = None
    if target_wavelength is not None:
        if target_wavelength in data_by_wavelength:
            wl_key = target_wavelength
        else:
            target_val = as_float(target_wavelength)
            if target_val is not None and numeric_only:
                wl_key = min(numeric_only, key=lambda p: abs(p[1] - target_val))[0]
    if wl_key is None:
        wl_key = min(numeric_only, key=lambda p: p[1])[0] if numeric_only else list(data_by_wavelength.keys())[0]
    return wl_key


def extract_uvvis_from_peak_content(content: str, target_wavelength=None):
    if "CHEMSPECTRA UVVIS PEAK TABLE" not in content:
        return None
    try:
        import numpy as np  # type: ignore
    except ImportError:
        return None

    data_by_wavelength = {
        wavelength: (trace_xs, trace_ys)
        for wavelength, trace_xs, trace_ys in uvvis_peak_traces(content)
        if trace_xs and trace_ys
    }
    peaks_by_wavelength = _rows_by_page(
        content, "$$ === CHEMSPECTRA PEAK TABLE EDIT ===", "##PEAKTABLE=", _edit_peak)
    integrations_by_wavelength = _rows_by_page(
        content, "$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ===", "##$OBSERVEDINTEGRALS=",
        _observed_integral)

    if not data_by_wavelength:
        return None

    wl_key = _uvvis_page_key(data_by_wavelength, target_wavelength)

    raw_xs, raw_ys = data_by_wavelength[wl_key]
    xs = np.asarray(raw_xs, float)
    ys = np.asarray(raw_ys, float)

    edit_peaks = peaks_by_wavelength.get(wl_key, [])
    integrations = integrations_by_wavelength.get(wl_key, [])
    return xs, ys, edit_peaks, integrations, wl_key


# what the LC/MS classifier reads of a file
HEADER_LINES = 200


def _header_from_content(content: str, limit: int = HEADER_LINES) -> dict[str, str]:
    header: dict[str, str] = {}
    for line in content.splitlines()[:limit]:
        if not line.startswith("##"):
            continue
        if "=" not in line:
            continue
        key, value = line[2:].split("=", 1)
        header[key.strip()] = value.strip()
    return header


UVVIS_PEAK_MARKER = "CHEMSPECTRA UVVIS PEAK TABLE"
_MARKER_SCAN_CHUNK = 65536


def has_uvvis_peak_marker(path: str | None) -> bool:
    """Whether the file holds the UV/Vis peak table, read in chunks: the
    marker can sit anywhere, and the file can be large. Each chunk keeps the
    tail of the one before, so a marker split between two is still found."""
    if not path:
        return False
    keep = len(UVVIS_PEAK_MARKER) - 1
    tail = ""
    try:
        with open(path, encoding="utf-8", errors="ignore") as handle:
            while True:
                chunk = handle.read(_MARKER_SCAN_CHUNK)
                if not chunk:
                    return False
                if UVVIS_PEAK_MARKER in tail + chunk:
                    return True
                tail = chunk[-keep:]
    except OSError:
        return False


def read_header_text(path: str, limit: int = HEADER_LINES) -> str:
    """The first `limit` lines of a file: all `classify_lcms_content` reads,
    without loading a multi-page MZ JCAMP whole."""
    with open(path, encoding="utf-8", errors="ignore") as handle:
        return "".join(itertools.islice(handle, limit))


def lcms_data_type(content: str) -> str | None:
    """The `##DATA TYPE=` the header declares, as written; None without one."""
    return _header_value(_header_from_content(content), "DATA TYPE")


def classify_lcms_content(content: str) -> str | None:
    header = _header_from_content(content)
    kind, _ = _classify_lcms_header(header)
    return kind


def normalize_params(params: dict | None) -> dict:
    if not params:
        return {}
    if isinstance(params, dict):
        integration = params.get("integration")
        if isinstance(integration, dict):
            return params
    try:
        from chem_spectra.lib.converter.share import parse_params  # type: ignore
    except ImportError:
        return params if isinstance(params, dict) else {}
    try:
        return parse_params(params)
    except (AttributeError, TypeError, ValueError):
        return params if isinstance(params, dict) else {}


def extract_uvvis_pages(content: str) -> list[tuple[float | None, list[float], list[float]]]:
    lines = content.splitlines()
    pages: list[tuple[float | None, list[float], list[float]]] = []
    current_page: float | None = None
    for idx, line in enumerate(lines):
        stripped = line.strip()
        upper = stripped.upper()
        if upper.startswith("##PAGE="):
            current_page = float_from_label(stripped.split("=", 1)[1].strip())
            continue
        if "##DATA TABLE" in upper or "##PEAK TABLE" in upper or "##XYDATA" in upper:
            xs, ys = _extract_xy_from_lines(lines, idx + 1)
            if xs and ys:
                pages.append((current_page, xs, ys))
    if pages:
        return pages

    xs, ys = _extract_xy_from_jdx_content(content)
    if not xs or not ys:
        return []
    return [(None, xs, ys)]


def uvvis_units_from_content(content: str) -> tuple[str | None, str | None]:
    header = _header_from_content(content)
    return _header_value(header, "XUNITS"), _header_value(header, "YUNITS")


def lcms_uvvis_units_from_jdx(jdx_path: str) -> tuple[str | None, str | None]:
    if not jdx_path or not os.path.exists(jdx_path):
        return None, None
    try:
        with open(jdx_path, encoding="utf-8", errors="ignore") as handle:
            content = handle.read()
        return uvvis_units_from_content(content)
    except OSError:
        return None, None


def _header_value(header: dict, key: str) -> str | None:
    for k, v in header.items():
        if str(k).strip().lower() == key.lower():
            return str(v)
    return None


def _classify_lcms_header(header: dict) -> tuple[str | None, str | None]:
    category = _header_value(header, "$CSCATEGORY") or _header_value(header, "CSCATEGORY")
    ntuples_id = _header_value(header, "NTUPLES_ID")
    data_type = _header_value(header, "DATA TYPE")
    data_class = _header_value(header, "DATA CLASS")
    x_units = _header_value(header, "XUNITS")
    y_units = _header_value(header, "YUNITS")
    scan_mode = _header_value(header, "SCAN_MODE") or _header_value(header, "$SCAN_MODE")
    ion_mode = _header_value(header, "ION_MODE") or _header_value(header, "$ION_MODE")
    mode = _header_value(header, "MODE") or _header_value(header, "$MODE")
    polarity_header = _header_value(header, "POLARITY") or _header_value(header, "$POLARITY")
    combined = " ".join([v for v in [category, ntuples_id, data_type] if v])
    combined_upper = combined.upper()

    kind: str | None = None
    if "UVVIS" in combined_upper or "UV/VIS" in combined_upper or "UV-VIS" in combined_upper or "UV VIS" in combined_upper:
        kind = "uvvis"
    elif ("TIC" in combined_upper or "TOTAL ION CHROMATOGRAM" in combined_upper
          or "TOTAL ION CHROMATOGRAPHY" in combined_upper):
        kind = "tic"
    elif "MZ" in combined_upper or "M/Z" in combined_upper or "MASS SPECTRUM" in combined_upper:
        kind = "mz"
    if not kind and data_class and "XYPOINTS" in data_class.upper():
        data_type_upper = data_type.upper() if data_type else ""
        x_units_upper = x_units.upper() if x_units else ""
        y_units_upper = y_units.upper() if y_units else ""
        if "LC/MS" in data_type_upper or "MASS TIC" in data_type_upper or "TIC" in data_type_upper:
            kind = "tic"
        elif "MINUTE" in x_units_upper and "INTENS" in y_units_upper:
            kind = "tic"
    if not kind:
        return None, None

    polarity_combined_upper = " ".join(
        [v for v in [combined, scan_mode, ion_mode, mode, polarity_header] if v]
    ).upper()
    polarity: str | None = None
    if "NEG" in polarity_combined_upper or "MINUS" in polarity_combined_upper:
        polarity = "minus"
    elif "POS" in polarity_combined_upper or "PLUS" in polarity_combined_upper:
        polarity = "plus"
    return kind, polarity
