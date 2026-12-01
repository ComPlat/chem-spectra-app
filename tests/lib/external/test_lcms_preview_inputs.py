"""The LC/MS preview tells its inputs apart by content, not by file name.

It is handed temporary copies named `tmp` + eight random characters + the
upload's name. It took the mass spectrum to be whichever file had "mz" in
its name, so a TIC-only upload -- which has nothing to preview -- was drawn
as a mass spectrum whenever the random characters, or the upload's own name,
held "mz": about one upload in two hundred, and every time for a file named
so.
"""
import shutil

import pytest

from chem_spectra.lib.external.chemotion_converter_lcms import (
    lcms_preview_image_from_jdx_files,
)

TIC_ONLY = './tests/fixtures/source/lcms/lcms_tic_only.jdx'


@pytest.mark.parametrize('name', [
    'tmpab3k9xq1_lcms_tic_only.jdx',   # a copy's name without "mz"
    'tmpab_mzq1x_lcms_tic_only.jdx',   # "mz" in the random characters
    'sample_mz_check_tic.jdx',         # "mz" in the upload's own name
    'chromatogram_peak.jdx',           # "peak.jdx" in the upload's name
])
def test_a_tic_has_no_preview_whatever_it_is_called(tmp_path, name):
    path = tmp_path / name
    shutil.copy(TIC_ONLY, path)

    assert lcms_preview_image_from_jdx_files([str(path)]) is None
