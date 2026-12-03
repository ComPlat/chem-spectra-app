"""A mass spectrum renders ascending, so the registry must say so.

`MS`'s `x_reversed` is already `False` -- corrected in #293 (`3bbdc2f`)
after the rendering matrix had measured it from a path MS never takes. It is
still unread, because nothing routes MS through `CurveComposer`, the
field's only consumer.

So this pins a value rather than fixing one, and it pins it against the
measurement instead of against the table: `MSComposer.tf_img` never sets
the x limits, so matplotlib autoscales, and all three fixtures render
ascending -- m/z low to high, as a mass spectrum is conventionally drawn.
Routing MS through the shared composer makes the field live, and a pin
measured from a render is what stops that silently mirroring every mass
spectrum.

The limits are read from the figure `tf_img` saved (the `saved_figures`
fixture); each image is drawn on a figure of its own, which nothing clears
afterwards.
"""

import pytest

from chem_spectra.lib.composer.ms import MSComposer
from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.ms import JcampMSConverter
from chem_spectra.lib.converter.jcamp.techniques import SPECTRUM_TECHNIQUES

MS_FIXTURES = [
    './tests/fixtures/source/ms/svs813f1.jdx',
    './tests/fixtures/source/ms/MS_ESI.jdx',
    './tests/fixtures/source/ms/ms_v6.dx',
]


def _rendered_xlim(composer, saved_figures):
    composer.tf_img().close()
    return saved_figures[-1].axes[0].get_xlim()


def test_ms_registry_entry_is_not_reversed():
    assert SPECTRUM_TECHNIQUES['MS'].x_reversed is False


@pytest.mark.parametrize('fixture', MS_FIXTURES)
def test_an_ms_render_is_ascending(fixture, saved_figures):
    """The measurement the registry value has to agree with."""
    composer = MSComposer(JcampMSConverter(JcampBaseConverter(fixture)))
    low, high = _rendered_xlim(composer, saved_figures)
    assert low < high, f'{fixture} rendered descending'


def test_ms_composer_never_sets_xlim(saved_figures):
    """Why the render is ascending: nothing constrains the axis.

    Setting the x limits turns the axis's x autoscaling off, so autoscaling
    still on after the render means nothing set them.

    If this ever starts failing, MSComposer has begun choosing an
    orientation of its own and the registry value has to be re-derived from
    whatever it chooses.
    """
    composer = MSComposer(JcampMSConverter(JcampBaseConverter(MS_FIXTURES[0])))
    composer.tf_img().close()
    assert saved_figures[-1].axes[0].get_autoscalex_on() is True
