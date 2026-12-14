"""`integration` sent as the per-curve list the LC/MS writer reads converts,
for an LC/MS JCAMP and for any other JCAMP (whose composer reads only the
object form, and so ignores the list)."""
import io
import json

import pytest
from werkzeug.datastructures import FileStorage

from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.model.transformer import TransformerModel

PER_CURVE = json.dumps([{'curveIdx': 0, 'stack': [{'xL': 1.0, 'xU': 2.0}]}])


def _lcms():
    with open('./tests/fixtures/source/lcms/lcms_tic_only.jdx', 'rb') as handle:
        return handle.read()


def _nmr():
    with open('./tests/fixtures/source/1H.dx', 'rb') as handle:
        return handle.read()


@pytest.mark.parametrize('read, name', [
    (_lcms, 'lcms_tic_only.jdx'),
    (_nmr, '1H.dx'),
], ids=['lcms', 'nmr'])
def test_a_per_curve_integration_list_converts(read, name):
    body = read()
    file = FileContainer(FileStorage(io.BytesIO(body), filename=name))
    model = TransformerModel(
        file, params={'ext': 'jdx', 'fname': name, 'integration': PER_CURVE})

    converter, composer, invalid_molfile = model.jcamp2cvp()

    assert composer is not None
    assert invalid_molfile is False
