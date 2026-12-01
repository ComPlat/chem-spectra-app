"""LC/MS files as pandas frames: a UV/Vis chromatogram per wavelength, and
the peak table a re-uploaded peak file carries.
"""

import os

import pandas as pd

from chem_spectra.lib.lcms.parse import (
    as_float, extract_uvvis_pages,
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


def lcms_df_from_peak_jdx(jdx_path: str) -> pd.DataFrame | None:  # noqa: C901
    if not jdx_path or not os.path.exists(jdx_path):
        return None
    
    try:
        with open(jdx_path, encoding='utf-8', errors='ignore') as f:
            content = f.read()
        
        if 'CHEMSPECTRA UVVIS PEAK TABLE' not in content:
            return None
        
        rows = []
        sections = content.split('$$ === CHEMSPECTRA UVVIS PEAK TABLE ===')
        for section in sections[1:]:
            wavelength: float | str | None = None
            for line in section.split('\n'):
                if line.startswith('##PAGE='):
                    try:
                        wavelength = float(line.replace('##PAGE=', '').strip())
                    except (ValueError, AttributeError):
                        wavelength = line.replace('##PAGE=', '').strip()
                    break
            
            if wavelength is None:
                continue
            
            xs = []
            ys = []
            in_data_section = False
            for line in section.split('\n'):
                if '##DATA TABLE=' in line.upper():
                    in_data_section = True
                    continue
                if '##END=' in line or '$$' in line:
                    break
                if in_data_section and line.strip() and not line.strip().startswith('##'):
                    cleaned = line.replace(';', '').strip()
                    if not cleaned:
                        continue
                    parts = cleaned.split(',')
                    if len(parts) >= 2:
                        try:
                            x = as_float(parts[0].strip())
                            y = as_float(parts[1].strip())
                            if x is not None and y is not None:
                                xs.append(x)
                                ys.append(y)
                        except (ValueError, IndexError):
                            continue
            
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
    except Exception:
        return None


def lcms_df_from_uvvis_jdx(jdx_path: str) -> pd.DataFrame | None:
    if not jdx_path or not os.path.exists(jdx_path):
        return None
    try:
        with open(jdx_path, encoding="utf-8", errors="ignore") as handle:
            content = handle.read()
        return _lc_df_from_uvvis_content(content)
    except Exception:
        return None
