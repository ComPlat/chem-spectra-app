"""The XRD x-axis label carries the wavelength's own unit.

It was `"WL={} nm".format(value, unit)`: the unit was passed and ignored, so
a wavelength given in Å was labelled in nm.
"""

import json
import shutil

import pytest

from chem_spectra.lib.composer.curve import CurveComposer
from chem_spectra.lib.converter.bagit.base import BagItBaseConverter
from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter

XRD = './tests/fixtures/source/xrd/Test_data_op_001_XRD.jdx'
ANGSTROM = {'name': 'CuKalpha', 'value': 1.5406, 'label': 'Cu K-alpha', 'unit': 'Å'}


@pytest.mark.parametrize('wavelength, expected', [
    (None, 'WL=0.15406 nm'),
    (ANGSTROM, 'WL=1.5406 Å'),
])
def test_the_single_image_label(saved_figures, wavelength, expected):
    params = {'waveLength': json.dumps(wavelength)} if wavelength else {}
    composer = CurveComposer(
        JcampCurveConverter(JcampBaseConverter(XRD, params)))
    composer.tf_img().close()
    assert saved_figures[-1].axes[0].get_xlabel().endswith(expected)


def test_the_archive_overlay_label(tmp_path, saved_figures):
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('a.jdx', 'b.jdx'):
        shutil.copy(XRD, data / name)
    BagItBaseConverter(str(tmp_path), {'waveLength': json.dumps(ANGSTROM)})
    assert saved_figures, 'no image was saved'
    assert saved_figures[-1].axes[0].get_xlabel().endswith('WL=1.5406 Å')
