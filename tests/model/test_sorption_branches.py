"""A sorption isotherm's two branches are labelled and marked by direction.

`tf_combine` (and the bagit writer, identically) renames a sorption trace to
ADSORPTION or DESORPTION and marks it '^' or 'v' depending on which way x
runs. No fixture declares the technique, so the branch was never executed by
the suite and flipping `sorption_branches` off failed nothing -- a gap, not
a pass.

The probe is `IR.dx` relabelled -- it stores x descending, and exchanging
its declared ends makes it ascending. It must not be an `(XY..XY)` /
XYPOINTS file: for those `__read_xs` takes x from the data table and ignores
FIRSTX/LASTX entirely, so the direction cannot be varied that way.
"""

import io
import re

from werkzeug.datastructures import FileStorage

from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.model.transformer import TransformerModel

SOURCE = './tests/fixtures/source/IR.dx'   # XYDATA: honours FIRSTX/LASTX
MOLFILE = './tests/fixtures/source/molfile/svs813f1_B.mol'


def _probe_bytes(datatype, descending=True):
    """IR.dx stores x descending; ascending is the exchanged variant."""
    body = open(SOURCE).read()
    body = body.replace(
        re.search(r'##DATA TYPE=.*', body).group(0), '##DATA TYPE=' + datatype, 1)
    if not descending:
        body = body.replace('##FIRSTX=3997.453', '##FIRSTX=@@') \
                   .replace('##LASTX=373.96442', '##LASTX=3997.453') \
                   .replace('##FIRSTX=@@', '##FIRSTX=373.96442') \
                   .replace('##DELTAX=-1.4165319', '##DELTAX=1.4165319')
    return body.encode()


def _plotted(datatype, descending, saved_figures):
    """Run tf_combine and report the label/marker each trace was drawn with.

    A trace is a labelled line; matplotlib names unlabelled ones `_child<n>`.
    """

    files = [
        FileContainer(FileStorage(io.BytesIO(_probe_bytes(datatype, descending)),
                                  filename='probe.dx'))
        for _ in range(2)
    ]
    with open(MOLFILE) as molfile:
        TransformerModel(None, molfile=molfile, params={'ext': 'jdx'},
                         multiple_files=files).tf_combine()
    assert saved_figures, 'no image was saved'
    return [(line.get_label(), line.get_marker())
            for line in saved_figures[-1].axes[0].lines
            if not line.get_label().startswith('_')]


def test_ascending_sorption_trace_is_labelled_adsorption(saved_figures):
    drawn = _plotted('SORPTION-DESORPTION MEASUREMENT', False, saved_figures)
    assert drawn, 'nothing was plotted'
    assert all(label == 'ADSORPTION' and marker == '^' for label, marker in drawn)


def test_descending_sorption_trace_is_labelled_desorption(saved_figures):
    drawn = _plotted('SORPTION-DESORPTION MEASUREMENT', True, saved_figures)
    assert drawn, 'nothing was plotted'
    assert all(label == 'DESORPTION' and marker == 'v' for label, marker in drawn)


def test_another_technique_keeps_its_filename_and_no_marker(saved_figures):
    """The control: same bytes, same direction, a technique without branches."""
    drawn = _plotted('HPLC UV/VIS SPECTRUM', False, saved_figures)
    assert drawn, 'nothing was plotted'
    assert all(label not in ('ADSORPTION', 'DESORPTION') for label, _ in drawn)
    assert all(marker == '' for _, marker in drawn)
