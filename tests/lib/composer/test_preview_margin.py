"""A preview without peak labels gets a small margin above the trace.

The room above the trace is for the peak labels only NMR previews write.
Every technique got it as a multiple of the maximum, so an IR trace between
0.96 and 1.0 sat under twice its own height of blank space, and a 0.83
maximum was drawn up to 1.25 (chemotion_ELN#2674).
"""
import pytest

from chem_spectra.lib.composer.curve import CurveComposer
from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter


def _drawn(path, saved_figures):
    converter = JcampCurveConverter(JcampBaseConverter(path, {}))
    CurveComposer(converter).tf_img().close()
    low, high = sorted(saved_figures[-1].axes[0].get_ylim())
    ys = converter.ys
    return float(min(ys)), float(max(ys)), low, high


@pytest.mark.parametrize('path', [
    './tests/fixtures/source/IR.dx',
    './tests/fixtures/source/example/fdm_c175.dx',   # a narrow trace
])
def test_the_top_margin_is_five_percent_of_the_range(path, saved_figures):
    y_min, y_max, _, high = _drawn(path, saved_figures)

    assert high == pytest.approx(y_max + 0.05 * (y_max - y_min))
