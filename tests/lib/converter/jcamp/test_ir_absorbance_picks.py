"""An infrared spectrum picks the same bands whether it is stored in
absorbance or converted to %T.

Infrared's threshold is a %T fraction: "dips below 93% of the maximum". For
a file stored in absorbance it was mirrored linearly, to "above 7% of the
absorbance maximum", which drops weak bands as the strongest one grows: with
a band at 2.0 A, bands at 0.05-0.12 A were lost, though the same data
converted to %T kept them. It is carried through Beer-Lambert now.
"""
import numpy as np
import pytest

from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter

X = np.linspace(4000, 400, 3601)
WEAK_BANDS = (2900, 1200, 800)


def _band(center, height, width=8):
    return height * np.exp(-0.5 * ((X - center) / width) ** 2)


def _ir_absorbance(tmp_path, a_max, yunits='ABSORBANCE', scale=1.0):
    a = (_band(1700, a_max) + _band(2900, 0.05) + _band(1200, 0.08)
         + _band(800, 0.12) + _band(3400, 0.2 * a_max))
    lines = ''.join(f'{x:.1f} {y / scale:.6f}\n' for x, y in zip(X, a, strict=True))
    path = tmp_path / f'ir_{a_max}_{yunits.replace(" ", "")}.jdx'
    path.write_text(
        '##TITLE=synthetic IR\n##JCAMP-DX=4.24\n##DATA TYPE=INFRARED SPECTRUM\n'
        f'##XUNITS=1/CM\n##YUNITS={yunits}\n##XFACTOR=1\n##YFACTOR=1\n'
        f'##FIRSTX=4000\n##LASTX=400\n##NPOINTS={len(X)}\n##XYPOINTS=(XY..XY)\n'
        + lines + '##END=\n')
    return str(path)


def _picked(path, params=None):
    converter = JcampCurveConverter(JcampBaseConverter(path, params or {}))
    return sorted(int(round(x)) for x in converter.auto_peaks['x'])


@pytest.mark.parametrize('a_max', [0.3, 1.0, 2.0])
def test_absorbance_and_transmittance_pick_the_same_bands(tmp_path, a_max):
    path = _ir_absorbance(tmp_path, a_max)

    in_absorbance = _picked(path)
    in_transmittance = _picked(path, {'transmittance': 'true'})

    assert in_absorbance == in_transmittance
    assert all(band in in_absorbance for band in WEAK_BANDS)


def test_milli_absorbance_is_scaled_to_absorbance_first(tmp_path):
    path = _ir_absorbance(tmp_path, 2.0, yunits='mAU', scale=1e-3)

    assert all(band in _picked(path) for band in WEAK_BANDS)
