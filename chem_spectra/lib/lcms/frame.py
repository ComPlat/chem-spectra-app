"""LC/MS files as pandas frames: a UV/Vis chromatogram per wavelength, and
the peak table a re-uploaded peak file carries.
"""

import os

import pandas as pd

from chem_spectra.lib.lcms.parse import (
    extract_uvvis_pages, uvvis_peak_traces,
)


def _lc_df_from_uvvis_content(content: str) -> pd.DataFrame | None:
    pages = extract_uvvis_pages(content)
    if not pages:
        return None
    rows = []
    for wavelength, xs, ys in pages:
        page_wavelength = wavelength if wavelength is not None else 0.0
        for x_val, y_val in zip(xs, ys, strict=False):
            rows.append(
                {
                    "RetentionTime": x_val,
                    "DetectorSignal": y_val,
                    "wavelength": page_wavelength,
                }
            )
    if not rows:
        return None
    return pd.DataFrame(rows, columns=["RetentionTime", "DetectorSignal", "wavelength"])


def lcms_df_from_peak_jdx(jdx_path: str) -> pd.DataFrame | None:
    if not jdx_path or not os.path.exists(jdx_path):
        return None
    
    try:
        with open(jdx_path, encoding='utf-8', errors='ignore') as f:
            content = f.read()
        
        if 'CHEMSPECTRA UVVIS PEAK TABLE' not in content:
            return None
        
        rows = []
        for wavelength, xs, ys in uvvis_peak_traces(content):
            for x, y in zip(xs, ys, strict=False):
                rows.append({
                    'RetentionTime': x,
                    'DetectorSignal': y,
                    'wavelength': wavelength,
                })
        
        if rows:
            df = pd.DataFrame(rows, columns=['RetentionTime', 'DetectorSignal', 'wavelength'])
            return df
        return None
    except OSError:
        return None


def lcms_df_from_uvvis_jdx(jdx_path: str) -> pd.DataFrame | None:
    if not jdx_path or not os.path.exists(jdx_path):
        return None
    try:
        with open(jdx_path, encoding="utf-8", errors="ignore") as handle:
            content = handle.read()
        return _lc_df_from_uvvis_content(content)
    except OSError:
        return None
