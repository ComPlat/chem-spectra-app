"""The UV/Vis peak file reads the editor's peaks and integrals as sent.

A per-curve entry names its page by `curveIdx` or by wavelength. A
`curveIdx` that is not a whole number raised, and the converter then dropped
the whole peak file; it now counts as not sent. A `curveIdx` of 0 was read
as missing. A peak's x arriving as a JSON string was multiplied as a string,
and the selected page's peaks were converted to seconds in the request's own
dicts, so a second write from the same request converted them again.
"""
import copy
import logging

import pandas as pd
import pytest

from chem_spectra.lib.lcms.jcamp import lcms_uvvis_peak_jcamp_from_df

SECONDS = 'RETENTION TIME'
MINUTES = 'RETENTION TIME (MINUTES)'


def _frame():
    return pd.DataFrame({
        'RetentionTime': [1.0, 2.0, 3.0, 1.0, 2.0, 3.0],
        'DetectorSignal': [0.1, 0.5, 0.2, 0.3, 0.9, 0.4],
        'wavelength': [230.0, 230.0, 230.0, 254.0, 254.0, 254.0],
    })


def _write(params, x_units=SECONDS):
    jcamp = lcms_uvvis_peak_jcamp_from_df(_frame(), 't', params, x_units=x_units)
    text = jcamp.read().decode()
    jcamp.close()
    return text


def _edit_peaks(text):
    """`{page: [peak line, ...]}` from the edited peak blocks."""
    pages = {}
    for block in text.split('$$ === CHEMSPECTRA PEAK TABLE EDIT ===\n')[1:]:
        page = block.split('##PAGE=')[1].split('\n')[0]
        rows = block.split('##PEAKTABLE= (XY..XY)\n')[1].split('##END=')[0]
        pages[page] = rows.splitlines()
    return pages


def _integrals(text):
    """`{page: [integral line, ...]}` from the integral blocks."""
    pages = {}
    for block in text.split('$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ===\n')[1:]:
        page = block.split('##PAGE=')[1].split('\n')[0]
        rows = block.split('##$OBSERVEDINTEGRALS= (X Y Z)\n')[1]
        pages[page] = rows.split('##$OBSERVEDMULTIPLETS=')[0].splitlines()
    return pages


@pytest.mark.parametrize('curve_idx', ['abc', '1.5', [1], {}])
def test_a_curve_index_that_is_not_a_number_falls_back_to_the_wavelength(
        caplog, curve_idx):
    peaks = [{'curveIdx': curve_idx, 'wavelength': 254,
              'peaks': [{'x': 2.0, 'y': 0.9}]}]
    integration = {'curves': [{'curveIdx': curve_idx, 'wavelength': '254',
                               'stack': [{'xL': 1.0, 'xU': 3.0, 'area': 2.0}]}]}
    with caplog.at_level(logging.WARNING, logger='chem_spectra.lib.lcms.jcamp'):
        text = _write({'peaks_str': peaks, 'integration': integration},
                      x_units=MINUTES)

    assert _edit_peaks(text) == {'230.0': [], '254.0': ['2.0, 0.9']}
    assert _integrals(text) == {'230.0': [], '254.0': ['(1.0, 3.0, 2.0, 0.0)']}
    assert 'unrecognised curveIdx' in caplog.text


@pytest.mark.parametrize('curve_idx, page', [(0, '230.0'), ('1', '254.0')])
def test_a_curve_index_names_its_page(curve_idx, page):
    peaks = [{'curveIdx': curve_idx, 'peaks': [{'x': 2.0, 'y': 0.5}]}]
    text = _write({'peaks_str': peaks, 'integration': {}}, x_units=MINUTES)

    pages = _edit_peaks(text)
    assert pages.pop(page) == ['2.0, 0.5']
    assert list(pages.values()) == [[]]


@pytest.mark.parametrize('x_units, line', [(SECONDS, '60.0, 0.5'),
                                           (MINUTES, '1.0, 0.5')])
def test_a_peak_sent_as_strings_is_read_as_numbers(x_units, line):
    text = _write({'peaks_str': [{'x': '1', 'y': '0.5'}], 'integration': {}},
                  x_units=x_units)
    assert _edit_peaks(text)['230.0'] == [line]


def test_a_peak_whose_position_is_not_a_number_is_left_out():
    peaks = [{'x': 'a', 'y': 1.0}, {'x': 2.0, 'y': None},
             {'x': [1], 'y': 1.0}, {'x': 2.0, 'y': 0.5}]
    text = _write({'peaks_str': peaks, 'integration': {}})
    assert _edit_peaks(text)['230.0'] == ['120.0, 0.5']


def test_the_requests_peaks_are_left_as_sent():
    params = {'peaks_str': [{'x': 1.0, 'y': 0.5}, {'x': '2', 'y': 0.2}],
              'integration': {}}
    sent = copy.deepcopy(params)

    first = _write(params)
    assert params == sent
    # a second write from the same request converts from minutes once
    assert _write(params) == first
    assert _edit_peaks(first)['230.0'] == ['60.0, 0.5', '120.0, 0.2']
