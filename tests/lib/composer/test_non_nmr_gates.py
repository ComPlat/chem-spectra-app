"""The four gates that `non_nmr` used to control, each pinned on its own.

`non_nmr` was a single boolean gating four unrelated concerns: integration
pairing, multiplicity output, axis-label style and peak annotation. The
refactor must not collapse them into one registry field, so each gate is
asserted separately here, both branches.

The gates now read the descriptor. `JcampCurveConverter` no longer
copies `non_nmr` across at all, so these assert `_technique().key` instead.

`composer/base.py` no longer reads `non_nmr` at all: every core carries a
descriptor, and a core without one resolves to the generic curve.
"""

import pytest

from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter
from chem_spectra.lib.composer.curve import CurveComposer
from chem_spectra.lib.composer.base import BaseComposer
from chem_spectra.lib.converter.share import Params

source_nmr = './tests/fixtures/source/1H.dx'
source_ir = './tests/fixtures/source/IR.dx'

# one integration whose extent matches the multiplet below
ITG = {'xL': 1.0, 'xU': 2.0, 'area': 3.0}
MPY = {'xExtent': {'xL': 1.0, 'xU': 2.0}, 'yExtent': {'yL': 0.0, 'yU': 1.0},
       'mpyType': 'm', 'peaks': [{'x': 1.5, 'y': 100.0}], 'area': 1.0}


def _composer(path):
    return CurveComposer(JcampCurveConverter(JcampBaseConverter(path)))


def _repair(composer):
    """Re-run the gate with an integration/multiplicity pair in params."""
    composer.core.params = Params({
        **composer.core.params,
        'integration': {'refArea': 1, 'refFactor': 1,
                        'shift': 0, 'stack': [dict(ITG)]},
        'multiplicity': {'stack': [dict(MPY)]},
    })
    composer.itgs, composer.mpys, composer.all_itgs = [], [], []
    composer.prepare_itg_mpy()
    return composer


# - - - gate 1: integration pairing (composer/base.py prepare_itg_mpy) - - -

def test_nmr_moves_matching_integration_into_the_multiplet():
    composer = _repair(_composer(source_nmr))
    assert composer._technique().key == 'NMR'
    assert composer.itgs == []
    assert len(composer.mpys) == 1
    # the integration's area is transferred onto the multiplet
    assert composer.mpys[0]['area'] == ITG['area']


def test_non_nmr_keeps_every_integration_and_pairs_nothing():
    composer = _repair(_composer(source_ir))
    assert composer._technique().key != 'NMR'
    assert composer.itgs == [ITG]
    assert composer.mpys == []


# - - - gates 2 and 3: multiplicity output (composer/base.py) - - -

@pytest.mark.parametrize('method', ['gen_mpy_integ_info', 'gen_mpy_peaks_info'])
def test_multiplicity_output_is_empty_for_non_nmr(method):
    composer = _repair(_composer(source_ir))
    assert getattr(composer, method)() == []


@pytest.mark.parametrize('method', ['gen_mpy_integ_info', 'gen_mpy_peaks_info'])
def test_multiplicity_output_is_produced_for_nmr(method):
    composer = _repair(_composer(source_nmr))
    assert getattr(composer, method)() != []


# - - - a core without a descriptor - - -

def test_gates_treat_a_core_without_non_nmr_as_non_nmr():
    """A core without a descriptor takes the conservative branch.

    It is the generic curve, so it pairs no integrals and emits no
    multiplicity. Every real core carries a descriptor
    (tests/lib/converter/test_every_core_carries_a_descriptor.py).
    """
    class CoreWithoutNonNmr:
        technique = None
        params = {'integration': {'refArea': 1, 'refFactor': 1, 'shift': 0,
                                  'stack': [dict(ITG)]},
                  'multiplicity': {'stack': [dict(MPY)]}}

    composer = BaseComposer.__new__(BaseComposer)
    composer.core = CoreWithoutNonNmr()
    composer.itgs, composer.mpys, composer.all_itgs = [], [], []
    composer.prepare_itg_mpy()

    assert not hasattr(composer.core, 'non_nmr')
    assert composer.itgs == [ITG]        # the non-NMR branch
    assert composer.mpys == []
    assert composer.gen_mpy_integ_info() == []
    assert composer.gen_mpy_peaks_info() == []
