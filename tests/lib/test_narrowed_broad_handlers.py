"""The `except Exception` handlers catch what their inputs raise, and nothing
else.

Each turned any failure into a default. They now catch what a missing or
malformed value raises, found by logging what each caught over the suite, a
corpus of real files and requests with malformed parameters. These pin the
fallbacks that remain, and that anything else surfaces.
"""
import io

import pandas as pd
import pytest

from chem_spectra.controller.helper.lcms import _param_to_text
from chem_spectra.lib.composer.overlay import cv_scale_of, cv_state_of
from chem_spectra.lib.converter.nmrium.base import NMRiumDataConverter
from chem_spectra.lib.lcms.jcamp import lcms_uvvis_peak_jcamp_from_df
from chem_spectra.lib.lcms.parse import (
    extract_ms_peaks_from_param,
    normalize_params,
)
from chem_spectra.lib.lcms.preview import lcms_preview_image_from_jdx_files
from chem_spectra.model.concern.property import decorate_sim_property
from chem_spectra.model.upload_routing import search_brucker_binary


class _Boom:
    """A value whose conversion fails with an error no fallback expects."""

    def __float__(self):
        raise RuntimeError('boom')

    def get(self, *_args):
        raise RuntimeError('boom')


@pytest.mark.parametrize('cv_display', [
    '{oops', {'yScaleFactor': 'big'}, {'yScaleFactor': None},
    {'yScaleFactor': [1]}, 5,
])
def test_cv_scale_falls_back_to_one_on_a_malformed_display(cv_display):
    assert cv_scale_of({'cvDisplay': cv_display}) == 1.0


def test_cv_scale_lets_other_errors_through():
    with pytest.raises(RuntimeError):
        cv_scale_of({'cvDisplay': {'yScaleFactor': _Boom()}})


def test_a_cv_state_that_is_not_json_reads_as_empty():
    assert cv_state_of({'cyclic_volta': '{bad'}) == {}


@pytest.mark.parametrize('correlations', [
    {}, {'values': [{}]}, {'values': [{'link': [{}]}]}, {'values': 5}, 'x',
])
def test_nmrium_spectrum_id_is_empty_for_a_malformed_correlation(correlations):
    converter = NMRiumDataConverter.__new__(NMRiumDataConverter)
    assert converter._find_displaying_spectrum_id(correlations) == ''


@pytest.mark.parametrize('spectrum', [{}, {'info': None}, []])
def test_nmrium_spectrum_without_info_is_not_displayed(spectrum):
    converter = NMRiumDataConverter.__new__(NMRiumDataConverter)
    assert converter._check_displaying_spectrum(spectrum) is False


@pytest.mark.parametrize('spectrum', ['x', {'data': 'q'}])
def test_nmrium_xy_values_of_a_malformed_spectrum_are_none(spectrum):
    converter = NMRiumDataConverter.__new__(NMRiumDataConverter)
    assert converter._read_xy_values(spectrum) == (None, None)


def test_nmrium_xy_values_let_other_errors_through():
    converter = NMRiumDataConverter.__new__(NMRiumDataConverter)
    with pytest.raises(RuntimeError):
        converter._read_xy_values(_Boom())


def test_ms_peaks_and_lcms_params_fall_back_when_malformed():
    assert extract_ms_peaks_from_param('[[100.0, 50.0') == []
    assert normalize_params('not params') == {}
    assert normalize_params({'integration': '{bad'}) == {
        'integration': '{bad'}


def test_an_unreadable_upload_param_reads_as_none():
    closed = io.BytesIO(b'[[1, 2]]')
    closed.close()
    assert _param_to_text(closed) is None
    assert _param_to_text({'tempfile': closed}) is None


def test_an_upload_param_lets_other_errors_through():
    class Broken:
        def read(self):
            raise RuntimeError('boom')

    with pytest.raises(RuntimeError):
        _param_to_text(Broken())


def _integrals(stack, **meta):
    frame = pd.DataFrame({
        'RetentionTime': [1.0, 2.0, 3.0],
        'DetectorSignal': [0.1, 0.5, 0.2],
        'wavelength': [254.0, 254.0, 254.0],
    })
    integration = {'stack': stack, **meta}
    jcamp = lcms_uvvis_peak_jcamp_from_df(
        frame, 't', {'integration': integration}, x_units='MINUTES')
    text = jcamp.read().decode()
    jcamp.close()
    block = text.split('##$OBSERVEDINTEGRALS= (X Y Z)\n')[1]
    return block.split('##$OBSERVEDMULTIPLETS=')[0].splitlines()


@pytest.mark.parametrize('meta', [
    {'refArea': 'zz'}, {'refArea': '0', 'refFactor': 1}, {'refArea': [1]},
])
def test_a_malformed_reference_area_leaves_the_areas_unscaled(meta):
    lines = _integrals([{'xL': 1.0, 'xU': 2.0, 'area': 3.0}], **meta)
    assert lines == ['(1.0, 2.0, 3.0, 0.0)']


def test_a_malformed_integral_is_left_out():
    lines = _integrals([
        {'xL': 'a', 'xU': 2.0, 'area': 1.0},
        {'xL': 1.0, 'xU': 2.0, 'area': {}},
        {'xL': 1.0, 'xU': 2.0, 'area': 3.0},
    ])
    assert lines == ['(1.0, 2.0, 3.0, 0.0)']


def test_an_integral_lets_other_errors_through():
    with pytest.raises(RuntimeError):
        _integrals([{'xL': 1.0, 'xU': 2.0, 'area': _Boom()}])


def test_a_preview_of_files_that_cannot_be_read_is_none(tmp_path):
    assert lcms_preview_image_from_jdx_files(
        [str(tmp_path / 'missing.jdx'), str(tmp_path)]) is None


def test_a_bruker_search_without_a_directory_finds_nothing():
    assert search_brucker_binary(None) == (False, False)


class _Converter:
    ncl = '1H'
    simu_peaks = False


class _Molfile:
    name = 'm.mol'

    def __init__(self, core):
        self._core = core

    @property
    def core(self):
        if isinstance(self._core, Exception):
            raise self._core
        return self._core


@pytest.mark.parametrize('core', ['garbage', ''])
def test_an_unreadable_molfile_is_flagged(core):
    converter = _Converter()
    result = decorate_sim_property(converter, _Molfile(core), True)
    assert result == {'invalid_molfile': True, 'origin_jbcv': converter}


def test_a_molfile_lets_other_errors_through():
    with pytest.raises(RuntimeError):
        decorate_sim_property(
            _Converter(), _Molfile(RuntimeError('boom')), True)

