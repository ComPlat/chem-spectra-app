"""The LC/MS preview image: the UV/Vis chromatogram above, the mass spectrum
at the chosen retention time below, and the file it is saved as.
"""

import io
import os
import re
import tempfile
from pathlib import Path

import matplotlib.path as mpath
import numpy as np
from matplotlib.ticker import MultipleLocator

from chem_spectra.lib.shared.calc import cal_slope, get_curve_endpoint
from chem_spectra.lib.lcms.parse import (
    as_float, classify_lcms_content, has_uvvis_peak_marker, lcms_data_type, read_header_text, extract_ms_page, extract_ms_page_first_page_from_path, extract_ms_peaks_from_param, extract_uvvis_from_peak_content, float_from_label, format_ms_page_label, format_rt_label, format_wavelength_label, mz_page_param_explicit, normalize_params, uvvis_units_from_content,
)
from chem_spectra.lib.shared.figure import drawing, new_figure


def _strip_archive_suffix(name: str) -> str:
    lower = name.lower()
    for suffix in (".tar.gz", ".tgz", ".tar.xz", ".tar", ".zip"):
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def _strip_lcms_tmp_prefix(name: str) -> str:
    if not name:
        return name
    lowered = name.lower()
    if lowered.startswith("tmp") and "_" in name:
        candidate = name.split("_", 1)[1]
        cand_lower = candidate.lower()
        if any(token in cand_lower for token in ("uvvis", "tic", "mz", "lcms", "chemstation")):
            return candidate
    return name


def _normalize_lcms_preview_base(name: str) -> str | None:
    if not name:
        return None
    raw = os.path.basename(str(name))
    raw = _strip_lcms_tmp_prefix(raw)
    base = _strip_archive_suffix(raw)
    base = base.rstrip("_-")
    return base or None


def _lcms_preview_basename(paths: list[str], params: dict | None) -> str | None:
    candidates: list[str] = []
    if isinstance(params, dict):
        for key in ("fname", "filename", "name"):
            value = params.get(key)
            if value:
                candidates.append(str(value))
    for entry in paths:
        candidates.append(entry)
    if candidates:
        normalized = [b for b in (_normalize_lcms_preview_base(c) for c in candidates) if b]
        if normalized:
            if len(normalized) > 1:
                prefix = os.path.commonprefix(normalized)
                if prefix:
                    return prefix.rstrip("_-")
            return normalized[0]
    return None


class NamedFile:
    def __init__(self, fp, tmp_dir: tempfile.TemporaryDirectory):
        self._fp = fp
        self._tmp_dir = tmp_dir
        self.name = fp.name

    def __getattr__(self, name):
        return getattr(self._fp, name)

    def close(self):
        try:
            self._fp.close()
        finally:
            try:
                self._tmp_dir.cleanup()
            except OSError:
                pass


def _write_named_file(content: bytes, filename: str) -> NamedFile:
    tmp_dir = tempfile.TemporaryDirectory(prefix="chemotion_lcms_")
    path = os.path.join(tmp_dir.name, filename)
    fp = open(path, "w+b")
    fp.write(content)
    fp.seek(0)
    return NamedFile(fp, tmp_dir)


def _jdx_paths(jdx_files: list) -> list[str]:
    """The paths of the inputs: strings as given, files by their name."""
    paths: list[str] = []
    for entry in jdx_files:
        if isinstance(entry, str):
            paths.append(entry)
        else:
            path = getattr(entry, "name", None)
            if path:
                paths.append(path)
    return paths


def _source_names(jdx_files: list) -> dict[str, str]:
    """Each input's name in the upload, by path, where it was recorded: the
    paths read are temporary copies named after nothing the user chose."""
    names: dict[str, str] = {}
    for entry in jdx_files:
        path = getattr(entry, "name", None)
        source = getattr(entry, "source_name", None)
        if path and source:
            names[path] = source
    return names


def _kind(path: str) -> tuple[str | None, bool]:
    """The LC/MS kind of the file from its header alone, and whether the
    header leaves the kind open: no `##DATA TYPE=`, or a bare `LC/MS`. A
    file that declares another type (a TIC, an IR spectrum) is not open."""
    try:
        header = read_header_text(path)
    except OSError:
        return None, False
    data_type = (lcms_data_type(header) or "").strip().upper()
    return classify_lcms_content(header), data_type in ("", "LC/MS")


_MZ_NAME_RE = re.compile(r"(?:^|[_\-. ])mz(?:$|[_\-. ])", re.IGNORECASE)


def _mz_path(paths: list[str], source_names: dict[str, str], skip: str | None) -> str | None:
    """The mass spectrum: the first file whose header says so; failing that,
    the first file whose header leaves its kind open (no data type, or a
    bare `LC/MS`) and whose upload name has "mz" as a word (`sample_mz.jdx`).
    The copy's own name is never used: its random characters can hold "mz"."""
    kinds = {path: _kind(path) for path in paths if path != skip}
    for path, (kind, _open) in kinds.items():
        if kind == "mz":
            return path
    for path, (kind, open_) in kinds.items():
        name = source_names.get(path)
        if kind is None and open_ and name and _MZ_NAME_RE.search(Path(name).stem):
            return path
    return None


def _read_uvvis(peak_path: str | None, uvvis_wavelength):
    """`(trace, label, x units)` of the peak file's chosen wavelength; Nones without one."""
    uvvis_data = None
    uvvis_label = None
    uvvis_x_units = None
    if peak_path:
        try:
            with open(peak_path, encoding="utf-8", errors="ignore") as handle:
                uvvis_content = handle.read()
            uvvis_data = extract_uvvis_from_peak_content(uvvis_content, uvvis_wavelength)
            if uvvis_data:
                uvvis_label = format_wavelength_label(uvvis_data[4])
                uvvis_x_units, _ = uvvis_units_from_content(uvvis_content)
        except OSError:
            uvvis_data = None
    return uvvis_data, uvvis_label, uvvis_x_units


def _read_ms(mz_path: str | None, mz_page, selected_ms_peaks):
    """`(spectrum, threshold, page label, RT, RT label)` of the mass spectrum to draw."""
    ms_data = None
    ms_threshold = None
    ms_page_label = format_ms_page_label(mz_page)
    ms_rt = float_from_label(mz_page)
    ms_rt_label = format_rt_label(ms_rt)
    if mz_path:
        try:
            if selected_ms_peaks:
                # Pics MS déjà fournis par l'ELN : inutile de lire tout le JCAMP MZ.
                ms_data = None
            elif mz_page_param_explicit(mz_page):
                with open(mz_path, encoding="utf-8", errors="ignore") as handle:
                    mz_content = handle.read()
                ms_data = extract_ms_page(mz_content, mz_page, first_page_only=False)
            else:
                # Nouvel upload : uniquement la première page, lecture flux (arrêt après 1er spectre).
                ms_data = extract_ms_page_first_page_from_path(mz_path)

            if ms_data and ms_data[0]:
                ms_threshold = ms_data[2]
                ms_page_label = format_ms_page_label(ms_data[3]) or format_ms_page_label(mz_page)
                if ms_rt is None:
                    ms_rt = float_from_label(ms_data[3])
                    ms_rt_label = format_rt_label(ms_rt)
        except OSError:
            ms_data = None
    return ms_data, ms_threshold, ms_page_label, ms_rt, ms_rt_label


def _active_ms_threshold(from_param: float | None, from_file: float | None) -> float:
    """The relative cut for the MS sticks: the request's, else the file's, else 5%."""
    active_ms_threshold = from_param
    if active_ms_threshold is None or active_ms_threshold <= 0.0:
        active_ms_threshold = from_file
    if active_ms_threshold is not None and active_ms_threshold > 1.0:
        active_ms_threshold = active_ms_threshold / 100.0
    if active_ms_threshold is None or active_ms_threshold <= 0.0:
        # Default to 5% when threshold is missing/uninitialized.
        active_ms_threshold = 0.05
    return max(0.0, min(1.0, active_ms_threshold))


def _shade_integrations(uvvis_ax, xs_min, ys, integrations, x_scale) -> None:
    """Fill each integral between the trace and its baseline."""
    for itg in integrations:
        x_left = itg["xL"] * x_scale
        x_right = itg["xU"] * x_scale
        i_left, i_right = get_curve_endpoint(xs_min, ys, x_left, x_right)
        cxs = xs_min[i_left:i_right]
        cys = ys[i_left:i_right]
        if len(cxs) > 0 and len(cys) > 0:
            slope = cal_slope(cxs[0], cys[0], cxs[len(cxs) - 1], cys[len(cys) - 1])
            last_y = cys[0]
            last_x = cxs[0]
            aucys = [last_y]
            for i in range(1, len(cys)):
                curr_x = cxs[i]
                curr_y = slope * (curr_x - last_x) + last_y
                aucys.append(curr_y)
                last_x = curr_x
                last_y = curr_y
            uvvis_ax.fill_between(cxs, y1=cys, y2=aucys, alpha=0.2, color="#FF0000")


def _limit_uvvis_axes(uvvis_ax, xs_min, ys) -> None:
    """Fit x to the trace, one-minute ticks, and y with room for the labels."""
    if xs_min.size:
        x_min, x_max = float(np.min(xs_min)), float(np.max(xs_min))
    else:
        x_min, x_max = 0.0, 1.0
    if ys.size:
        y_min, y_max = float(np.min(ys)), float(np.max(ys))
    else:
        y_min, y_max = 0.0, 1.0
    h = max(y_max - y_min, 1.0)
    uvvis_ax.set_xlim(x_min, x_max)
    uvvis_ax.xaxis.set_major_locator(MultipleLocator(1.0))
    uvvis_ax.set_ylim(y_min - h * 0.05, y_max + h * 0.15)


def _draw_uvvis_panel(uvvis_ax, uvvis_data, uvvis_x_units, uvvis_label, ms_rt, ms_rt_label) -> None:
    """The chromatogram with its edited peaks and integrals, and where the MS was taken."""
    xs, ys, edit_peaks, integrations, _wl = uvvis_data
    x_scale = 1.0 if (uvvis_x_units and "MINUTE" in uvvis_x_units.upper()) else (1.0 / 60.0)
    xs_min = xs * x_scale
    uvvis_ax.plot(xs_min, ys)

    if edit_peaks:
        path_data = [
            (mpath.Path.MOVETO, (0, 5)),
            (mpath.Path.LINETO, (0, 20)),
        ]
        codes, verts = zip(*path_data, strict=True)
        marker = mpath.Path(verts, codes)
        x_peaks = [p["x"] * x_scale for p in edit_peaks]
        y_peaks = [p["y"] for p in edit_peaks]
        uvvis_ax.plot(
            x_peaks,
            y_peaks,
            "r",
            ls="",
            marker=marker,
            markersize=50,
        )

    if integrations:
        _shade_integrations(uvvis_ax, xs_min, ys, integrations, x_scale)

    uvvis_ax.set_xlabel("X (Retention Time, min)", fontsize=18)
    uvvis_ax.set_ylabel("Y (Detector Signal)", fontsize=18)
    uvvis_ax.grid(False)
    _limit_uvvis_axes(uvvis_ax, xs_min, ys)
    if uvvis_label:
        uvvis_ax.text(
            0.98,
            0.98,
            uvvis_label,
            ha="right",
            va="top",
            transform=uvvis_ax.transAxes,
        )
    if ms_rt is not None:
        uvvis_ax.axvline(ms_rt, color="#777777", linestyle="--", linewidth=1, alpha=0.7)
        if ms_rt_label:
            uvvis_ax.text(
                0.02,
                0.98,
                f"MS RT {ms_rt_label}",
                ha="left",
                va="top",
                transform=uvvis_ax.transAxes,
                fontsize=12,
                color="#555555",
            )


def _bar_sticks(ms_ax, xs, ys, threshold, uncut_color) -> None:
    """Sticks at or above `threshold` of the highest in blue, the rest grey;
    all in `uncut_color` when there is nothing to cut."""
    if threshold is not None and ys:
        cut = max(ys) * threshold
        xs_blue = []
        ys_blue = []
        xs_grey = []
        ys_grey = []
        for x, y in zip(xs, ys, strict=False):
            if y >= cut:
                xs_blue.append(x)
                ys_blue.append(y)
            else:
                xs_grey.append(x)
                ys_grey.append(y)
        if xs_grey:
            ms_ax.bar(xs_grey, ys_grey, width=0, edgecolor="#dddddd")
        if xs_blue:
            ms_ax.bar(xs_blue, ys_blue, width=0, edgecolor="#1f77b4")
    else:
        ms_ax.bar(xs, ys, width=0, edgecolor=uncut_color)


def _draw_ms_panel(ms_ax, ms_data, selected_ms_peaks, threshold, ms_rt_label, ms_page_label) -> None:
    """The file's mass spectrum and the peaks the ELN sent, and which page it is."""
    ms_panel_xs: list[float] = []
    if ms_data is not None and ms_data[0]:
        ms_xs, ms_ys, _ms_threshold, _page = ms_data
        _bar_sticks(ms_ax, ms_xs, ms_ys, threshold, "#dddddd")
        ms_panel_xs.extend(ms_xs)

    if selected_ms_peaks:
        peak_xs = [mz for mz, _ in selected_ms_peaks]
        peak_ys = [intensity for _, intensity in selected_ms_peaks]
        _bar_sticks(ms_ax, peak_xs, peak_ys, threshold, "#1f77b4")
        ms_panel_xs.extend(peak_xs)
    ms_ax.set_xlabel("X (m/z)", fontsize=18)
    ms_ax.set_ylabel("Y (Relative Abundance)", fontsize=18)
    ms_ax.grid(False)
    if ms_panel_xs:
        ms_ax.set_xlim(min(ms_panel_xs), max(ms_panel_xs))
        ms_ax.margins(x=0)
    if ms_rt_label:
        ms_ax.text(
            0.98,
            0.98,
            f"RT {ms_rt_label}",
            ha="right",
            va="top",
            transform=ms_ax.transAxes,
        )
    elif ms_page_label:
        ms_ax.text(
            0.98,
            0.98,
            f"page {ms_page_label}",
            ha="right",
            va="top",
            transform=ms_ax.transAxes,
        )


def _unavailable(ax, text: str) -> None:
    """A blank panel saying what is missing."""
    ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes)
    ax.set_axis_off()


@drawing()
def lcms_preview_image_from_jdx_files(
    jdx_files: list,
    params: dict | None = None,
) -> NamedFile | None:
    """Build LC/MS preview PNG."""
    if not jdx_files:
        return None
    paths = _jdx_paths(jdx_files)
    if not paths:
        return None

    normalized_params = normalize_params(params)
    uvvis_wavelength = normalized_params.get("lcms_uvvis_wavelength")
    mz_page = normalized_params.get("lcms_mz_page")
    mz_page_data = normalized_params.get("lcms_mz_page_data")
    ms_threshold_from_param = as_float(normalized_params.get("thres"))
    selected_ms_peaks = extract_ms_peaks_from_param(mz_page_data)

    # Chosen by content, not by name. The paths are temporary copies named
    # `tmp` + eight random characters + the upload's name, and a name match
    # on "mz" took a TIC for the mass spectrum whenever those characters, or
    # the upload's own name, held "mz" -- and drew the TIC as one.
    # Only headers are read to tell them apart: a multi-page MZ JCAMP can be
    # large, and the first page of it is read streamed below.
    peak_path = next((path for path in paths if has_uvvis_peak_marker(path)), None)
    mz_path = _mz_path(paths, _source_names(jdx_files), skip=peak_path)

    uvvis_data, uvvis_label, uvvis_x_units = _read_uvvis(peak_path, uvvis_wavelength)
    ms_data, ms_threshold, ms_page_label, ms_rt, ms_rt_label = _read_ms(
        mz_path, mz_page, selected_ms_peaks)

    active_ms_threshold = _active_ms_threshold(ms_threshold_from_param, ms_threshold)
    has_uvvis = uvvis_data is not None
    has_ms = (ms_data is not None and ms_data[0]) or bool(selected_ms_peaks)
    if not (has_uvvis or has_ms):
        return None

    fig, axes = new_figure(2, 1)
    uvvis_ax, ms_ax = axes

    if uvvis_data is not None:
        _draw_uvvis_panel(uvvis_ax, uvvis_data, uvvis_x_units, uvvis_label, ms_rt, ms_rt_label)
    else:
        _unavailable(uvvis_ax, "UVVIS unavailable")

    if has_ms:
        _draw_ms_panel(ms_ax, ms_data, selected_ms_peaks, active_ms_threshold, ms_rt_label, ms_page_label)
    else:
        _unavailable(ms_ax, "MS unavailable")

    fig.tight_layout()
    preview_base = _lcms_preview_basename(paths, params)
    preview_name = f"{preview_base}.png" if preview_base else "lcms_preview.png"
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png")
    buffer.seek(0)
    tf_img = _write_named_file(buffer.read(), preview_name)
    buffer.close()
    return tf_img
