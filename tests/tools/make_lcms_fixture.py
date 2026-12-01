"""Write tests/fixtures/source/lcms/lcms_synthetic.zip: an LC/MS BagIt in the
shape the converter writes, with made-up data.

The repository had no LC/MS upload that converts (`lcms.zip` is the raw CSV
export, which the converter reads, not this service), so the LC/MS reading,
JCAMP writing and preview code had no snapshot or render coverage. Every
value here is synthetic: Gaussian peaks at chosen retention times, a few
invented m/z sticks per scan. Only the layout follows the converter's
output: a TIC per polarity, UV/Vis as NTUPLES paged by wavelength, and mass
spectra as NTUPLES paged by retention time, per polarity.

    python -m tests.tools.make_lcms_fixture

The archive is deterministic (fixed member order and timestamps), so
re-running it rewrites the same bytes.
"""

import io
import math
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / 'tests' / 'fixtures' / 'source' / 'lcms' / 'lcms_synthetic.zip'

HEADER = '##TITLE=Spectrum\n##JCAMP-DX=5.00 $$ chemotion-converter-app (1.7.0)\n'
TIMESTAMP = (2026, 1, 1, 0, 0, 0)

# Retention time (min), width (min), height, and the m/z sticks each
# compound gives in positive and negative mode.
COMPOUNDS = [
    (1.5, 0.05, 1.0, {'pos': [(151.1, 100.0), (173.1, 35.0)],
                      'neg': [(149.1, 100.0)]}),
    (3.2, 0.08, 0.6, {'pos': [(285.2, 100.0), (307.2, 20.0), (286.2, 15.0)],
                      'neg': [(283.2, 100.0), (319.2, 40.0)]}),
    (6.8, 0.10, 0.3, {'pos': [(431.3, 100.0), (453.3, 55.0)],
                      'neg': [(429.3, 100.0)]}),
]
WAVELENGTHS = [(210.0, 1.0), (254.0, 0.55), (280.0, 0.25)]
TIMES = [round(0.05 * i, 3) for i in range(201)]        # 0 .. 10 min
SCAN_TIMES = [round(0.5 * i, 2) for i in range(1, 20)]  # 0.5 .. 9.5 min


def _signal(t, scale=1.0):
    return sum(scale * h * math.exp(-((t - rt) / w) ** 2 / 2)
               for rt, w, h, _ in COMPOUNDS)


def _xy(points):
    return ''.join(f'{x}, {y}\n' for x, y in points)


def _tic(polarity):
    category = 'POSITIVE' if polarity == 'pos' else 'NEGATIVE'
    scale = 30000.0 if polarity == 'pos' else 12000.0
    points = [(t, round(150.0 + _signal(t, scale), 3)) for t in TIMES]
    ys = [y for _, y in points]
    return (HEADER + '##DATA TYPE=LC/MS\n##DATA CLASS=XYPOINTS\n'
            '##ORIGIN=\n##OWNER=\n##XUNITS=time\n##YUNITS=Intensity\n'
            f'##$CSCATEGORY=TIC {category} SPECTRUM\n'
            f'##FIRSTX={TIMES[0]}\n##LASTX={TIMES[-1]}\n'
            f'##MINX={TIMES[0]}\n##MAXX={TIMES[-1]}\n'
            f'##MINY={min(ys)}\n##MAXY={max(ys)}\n'
            f'##NPOINTS={len(points)}\n##FIRSTY={ys[0]}\n'
            '##DATA TABLE= (XY..XY), PEAKS\n' + _xy(points)
            + '##END=$$ End of the data block\n')


def _uvvis():
    pages = ''
    for wavelength, scale in WAVELENGTHS:
        points = [(t, round(_signal(t, 1500.0 * scale), 4)) for t in TIMES]
        pages += (f'##PAGE=Wavelength= {wavelength}\n'
                  f'##NPOINTS={len(points)}\n##DATA TABLE=(XY..XY)\n'
                  + _xy(points))
    return (HEADER + '##DATA TYPE=HPLC UV-VIS\n##DATA CLASS=NTUPLES\n'
            '##ORIGIN=\n##OWNER=\n##NTUPLES_ID=LCMS_UVVIS\n'
            '##NTUPLES_PAGE_HEADER=Wavelength\n##SYMBOL=X, Y\n'
            '##XUNITS=MINUTES\n##YUNITS=ARBITRARY UNITS\n'
            '##NTUPLES=(XY..XY)\n##UNITS=MINUTES, ARBITRARY UNITS\n'
            + pages + '##END NTUPLES\n##END=$$ End of the data block\n')


def _mz(polarity):
    ident = 'positiv' if polarity == 'pos' else 'negativ'
    pages = ''
    for t in SCAN_TIMES:
        sticks = {}
        for rt, w, h, ions in COMPOUNDS:
            weight = h * math.exp(-((t - rt) / (4 * w)) ** 2 / 2)
            for mz, rel in ions[polarity]:
                sticks[mz] = sticks.get(mz, 0.0) + 1000.0 * weight * rel
        # a low, flat background so every scan has data
        for mz in (100.0, 200.0, 300.0, 400.0, 500.0):
            sticks.setdefault(mz, 5.0)
        points = sorted((mz, round(y, 3)) for mz, y in sticks.items())
        pages += (f'##PAGE=T= {t}\n##NPOINTS={len(points)}\n'
                  '##DATA TABLE=(XY..XY)\n' + _xy(points))
    return (HEADER + '##DATA TYPE=MASS SPECTRUM\n##DATA CLASS=NTUPLES\n'
            f'##ORIGIN=\n##OWNER=\n##NTUPLES_ID={ident}\n'
            '##NTUPLES_PAGE_HEADER=T\n##XUNITS=m/z\n##YUNITS=Intensity\n'
            f'##$CSCATEGORY={ident}\n##NTUPLES=(XY..XY)\n##SYMBOL=X, Y\n'
            '##UNITS=m/z, Intensity\n' + pages
            + '##END NTUPLES\n##END=$$ End of the data block\n')


def members():
    return {
        'bagit.txt': 'BagIt-Version: 0.97\nTag-File-Character-Encoding: UTF-8\n',
        'data/lcms_tic_plus.jdx': _tic('pos'),
        'data/lcms_tic_minus.jdx': _tic('neg'),
        'data/lcms_uvvis.jdx': _uvvis(),
        'data/lcms_mz_plus.jdx': _mz('pos'),
        'data/lcms_mz_minus.jdx': _mz('neg'),
    }


def build():
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as archive:
        for name, text in members().items():
            info = zipfile.ZipInfo(name, date_time=TIMESTAMP)
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, text)
    return buffer.getvalue()


if __name__ == '__main__':
    TARGET.write_bytes(build())
    print(f'wrote {TARGET.relative_to(ROOT)} ({TARGET.stat().st_size} bytes)')
