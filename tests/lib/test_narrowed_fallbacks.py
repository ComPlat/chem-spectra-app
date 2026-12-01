"""The last bare `except:` clauses catch what their inputs raise, and nothing
else.

Each of these turned any failure into a default -- a malformed value, but
equally a bug. They now catch what a missing or malformed value raises,
found by logging what each caught over the suite and a corpus of real files,
plus what a malformed value raises where nothing reached them. These pin the
fallbacks that remain, and that anything else surfaces.
"""
import json

import numpy as np
import pytest

from chem_spectra.controller.helper.params import parse_float, parse_int
from chem_spectra.lib.converter.fid.bruker import search_brucker_processed
from chem_spectra.lib.converter.share import parse_params
from chem_spectra.lib.shared.calc import to_float
from chem_spectra.model.upload_routing import (
    search_bag_it_file,
    search_processed_file,
)


class _Boom:
    """A value whose conversion fails with an error no fallback expects."""

    def __float__(self):
        raise RuntimeError('boom')

    def __int__(self):
        raise RuntimeError('boom')


@pytest.mark.parametrize('value', [None, '', 'abc'])
def test_parse_float_and_int_fall_back_on_a_missing_or_malformed_value(value):
    assert parse_float(value, 1.5) == 1.5
    assert parse_int(value, 3) == 3


def test_parse_float_and_int_let_other_errors_through():
    with pytest.raises(RuntimeError):
        parse_float(_Boom(), 1.5)
    with pytest.raises(RuntimeError):
        parse_int(_Boom(), 3)


def test_to_float_reads_a_decimal_comma_and_a_number():
    assert to_float('1,5') == 1.5
    assert to_float(2) == 2.0
    assert to_float(np.float64(2.5)) == 2.5


def test_to_float_still_refuses_what_is_not_a_number():
    with pytest.raises(ValueError):
        to_float('abc')


def test_directory_searches_answer_false_where_there_is_nothing(tmp_path):
    assert search_processed_file(str(tmp_path)) is False
    assert search_brucker_processed(str(tmp_path)) is False
    assert search_bag_it_file(str(tmp_path)) is False


def test_axes_units_for_a_curve_the_request_has_none_for():
    axes = json.dumps({'axes': [{'xUnit': 'ppm', 'yUnit': 'a.u.'}]})

    assert parse_params({'axesUnits': axes, 'jcamp_idx': 5})['axesUnits'] is None
    assert parse_params({'axesUnits': axes, 'jcamp_idx': 0})['axesUnits'] == {
        'xUnit': 'ppm', 'yUnit': 'a.u.'}


def test_a_reference_shift_that_is_not_a_number_leaves_delta_unset():
    params = parse_params(
        {'select_x': '7.26', 'ref_name': 'CDCl3', 'ref_value': 'abc'})

    assert params['delta'] == 0.0
