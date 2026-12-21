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

from chem_spectra.lib.lcms.preview import (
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


# -- headers only, and the upload's name as a fallback -----------------------

import zipfile  # noqa: E402
from types import SimpleNamespace  # noqa: E402

from chem_spectra.lib.lcms.parse import (  # noqa: E402
    UVVIS_PEAK_MARKER, _MARKER_SCAN_CHUNK, has_uvvis_peak_marker,
    read_header_text,
)

SYNTHETIC = './tests/fixtures/source/lcms/lcms_synthetic.zip'


def _member(name):
    with zipfile.ZipFile(SYNTHETIC) as archive:
        return archive.read(f'data/{name}').decode()


def _unclassified_mz(tmp_path, copy_name):
    """The synthetic mass spectrum with a header the classifier cannot name:
    `DATA TYPE=LC/MS`, no MZ, M/Z or MASS SPECTRUM in it."""
    body = _member('lcms_mz_plus.jdx').replace(
        '##DATA TYPE=MASS SPECTRUM', '##DATA TYPE=LC/MS')
    path = tmp_path / copy_name
    path.write_text(body)
    return path


def test_an_unclassified_mass_spectrum_is_found_by_its_upload_name(tmp_path):
    path = _unclassified_mz(tmp_path, 'tmpab3k9xq1.jdx')
    upload = SimpleNamespace(name=str(path), source_name='sample_mz.jdx')

    assert lcms_preview_image_from_jdx_files([upload]) is not None


@pytest.mark.parametrize('source_name', [None, 'sample.jdx', 'amzone.jdx'])
def test_the_name_fallback_needs_mz_as_a_word_of_the_upload_name(
        tmp_path, source_name):
    # the copy's own name holds "mz" in its random characters: never read
    path = _unclassified_mz(tmp_path, 'tmpab_mz_q1.jdx')
    upload = SimpleNamespace(name=str(path), source_name=source_name)

    assert lcms_preview_image_from_jdx_files([upload]) is None


def test_a_file_the_header_names_wins_over_the_name_fallback(tmp_path):
    unclassified = _unclassified_mz(tmp_path, 'tmp1.jdx')
    named = tmp_path / 'tmp2.jdx'
    named.write_text(_member('lcms_mz_minus.jdx'))
    uploads = [
        SimpleNamespace(name=str(unclassified), source_name='a_mz.jdx'),
        SimpleNamespace(name=str(named), source_name='b.jdx'),
    ]
    from chem_spectra.lib.lcms.preview import _mz_path, _source_names
    paths = [u.name for u in uploads]

    assert _mz_path(paths, _source_names(uploads), skip=None) == str(named)


def test_the_header_read_stops_at_its_limit(tmp_path):
    path = tmp_path / 'long.jdx'
    path.write_text(''.join(f'##LINE{i}=x\n' for i in range(1000)))

    text = read_header_text(str(path))

    assert text.count('\n') == 200
    assert '##LINE199=' in text and '##LINE200=' not in text


@pytest.mark.parametrize('split', [1, len(UVVIS_PEAK_MARKER) // 2, len(UVVIS_PEAK_MARKER) - 1])
def test_the_peak_marker_is_found_across_two_chunks(tmp_path, split):
    path = tmp_path / 'peaks.jdx'
    path.write_text(
        'x' * (_MARKER_SCAN_CHUNK - split) + UVVIS_PEAK_MARKER + '\n')

    assert has_uvvis_peak_marker(str(path))


# -- the name fallback is only for files whose header leaves the kind open --

from chem_spectra.lib.lcms.parse import classify_lcms_content  # noqa: E402


@pytest.mark.parametrize('data_type', ['TOTAL ION CHROMATOGRAM', 'TOTAL ION CHROMATOGRAPHY'])
def test_a_total_ion_chromatogram_is_a_tic(data_type):
    header = f'##TITLE=t\n##DATA TYPE={data_type}\n##XUNITS=MINUTES\n'
    assert classify_lcms_content(header) == 'tic'


@pytest.mark.parametrize('data_type, name', [
    ('TOTAL ION CHROMATOGRAM', 'run_mz_tic.jdx'),
    ('INFRARED SPECTRUM', 'ir_mz.jdx'),
])
def test_a_file_declaring_another_type_is_not_the_mass_spectrum(tmp_path, data_type, name):
    from chem_spectra.lib.lcms.preview import _mz_path, _source_names
    path = tmp_path / 'tmp1.jdx'
    path.write_text(_member('lcms_mz_plus.jdx').replace(
        '##DATA TYPE=MASS SPECTRUM', f'##DATA TYPE={data_type}'))
    uploads = [SimpleNamespace(name=str(path), source_name=name)]

    assert _mz_path([str(path)], _source_names(uploads), skip=None) is None


def test_a_file_declaring_no_type_still_falls_back_to_its_name(tmp_path):
    from chem_spectra.lib.lcms.preview import _mz_path, _source_names
    path = tmp_path / 'tmp1.jdx'
    path.write_text(_member('lcms_mz_plus.jdx').replace('##DATA TYPE=MASS SPECTRUM\n', ''))
    uploads = [SimpleNamespace(name=str(path), source_name='sample_mz.jdx')]

    assert _mz_path([str(path)], _source_names(uploads), skip=None) == str(path)
