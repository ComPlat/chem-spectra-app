"""Cyclic voltammetry rendering, pinned before the dispatch refactor.

`is_cyclic_volta` is the heaviest of the sixteen flags (22 references) and
carries the most behaviour: y-scaling from `yScaleFactor`, a scientific
axis exponent derived from the data, raw axis labels rather than the
generic "X (unit)" form, and max/min peak pairs with `isRef` handling.

The existing tests/lib/composer/test_cyclic_volta.py covers the flag, the parsed x/y and
one metadata string. None of the rendering behaviour was covered, which is
exactly what a registry field named `cv_scaling` would have to reproduce.
"""

import json

import numpy as np
import pytest

from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter
from chem_spectra.lib.composer.curve import CurveComposer

SOURCE = './tests/fixtures/source/cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx'


def _composer(params=False):
    return CurveComposer(JcampCurveConverter(JcampBaseConverter(SOURCE, params)))


def _render_capture(composer, saved_figures):
    """Run tf_img, reading the first plotted series and the axis labels."""
    composer.tf_img().close()
    ax = saved_figures[-1].axes[0]
    return {
        'series': np.asarray(ax.lines[0].get_ydata(), dtype=float),
        'xlabel': ax.get_xlabel(),
        'ylabel': ax.get_ylabel(),
    }


def _cv_params(scale):
    # the caller-facing field is `cyclic_volta`; parse_params json-loads it and
    # republishes it as `cyclicvolta`, and it dereferences spectraList
    # unconditionally, so that key has to be present
    return {'cyclic_volta': json.dumps({
        'spectraList': [{'list': [], 'shift': {}, 'hasRefPeak': False}],
        'cvDisplay': {'yScaleFactor': scale},
    })}


def test_cv_labels_are_raw_not_wrapped(saved_figures):
    """CV is the only technique whose axis labels are printed verbatim.

    Every other non-NMR technique gets "X (unit)" / "Y (unit)".
    """
    drawn = _render_capture(_composer(), saved_figures)
    assert not drawn['xlabel'].startswith('X (')
    assert not drawn['ylabel'].startswith('Y (')
    assert drawn['xlabel'] == 'V vs Ref'   # the raw ##XUNITS value


def test_cv_without_scaling_plots_the_raw_series(saved_figures):
    composer = _composer()
    drawn = _render_capture(composer, saved_figures)
    assert composer._cv_density_scale == 1.0
    np.testing.assert_allclose(drawn['series'][:5], composer.core.ys[:5])


@pytest.mark.parametrize('scale', [2.0, 0.5])
def test_cv_yscalefactor_scales_the_plotted_series(scale, saved_figures):
    composer = _composer(_cv_params(scale))
    raw = np.asarray(composer.core.ys, dtype=float).copy()
    drawn = _render_capture(composer, saved_figures)

    assert composer._cv_density_scale == scale
    np.testing.assert_allclose(drawn['series'][:5], raw[:5] * scale)
    # the underlying data is untouched; only the drawn series is scaled
    np.testing.assert_allclose(np.asarray(composer.core.ys[:5], dtype=float), raw[:5])


def test_cv_axis_exponent_follows_the_data_magnitude(saved_figures):
    """The y axis is drawn as a mantissa plus a shared 10^n label."""
    composer = _composer()
    _render_capture(composer, saved_figures)
    expected = int(np.floor(np.log10(np.max(np.abs(composer.core.ys)))))
    assert composer._cv_axis_exp == expected
    assert composer._cv_axis_base == 10.0 ** expected


def test_cv_malformed_yscalefactor_falls_back_to_one(saved_figures):
    composer = _composer({'cyclic_volta': json.dumps({
        'spectraList': [{'list': [], 'shift': {}, 'hasRefPeak': False}],
        'cvDisplay': {'yScaleFactor': 'not-a-number'},
    })})
    _render_capture(composer, saved_figures)
    assert composer._cv_density_scale == 1.0
