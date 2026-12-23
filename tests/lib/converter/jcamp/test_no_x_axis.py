"""A block with no readable x range is refused, not failed.

`JcampCurveConverter.__read_xs` builds the x axis from FIRSTX/LASTX, or
from FIRST/LAST over the observe frequency. When neither gives both ends it
built the axis from `None + delta`: a TypeError and a 500. That happened to an
NTUPLES block read by `##PAGE=` (whichever of UV-VIS or HPLC UV-VIS it was
labelled) and to any file without a range. It is now an
`UnconvertibleSpectrum` whose reason says which of the two it is: a 422 on the
conversion endpoints, and the outline on `/predict/infrared`, which reports its
errors in the body.
"""

import io
import json

import pytest

IR = './tests/fixtures/source/IR.dx'
MOLFILE = './tests/fixtures/source/molfile/svs813f1_B.mol'

PAGED_NTUPLES = """##TITLE=Spectrum
##JCAMP-DX=5.00 $$ chemotion-converter-app (1.8.0)
##DATA TYPE={datatype}
##DATA CLASS=NTUPLES
##XUNITS=MINUTES
##YUNITS=SIGNAL
##NPOINTS=2
##PAGE=Wavelength= 210.0
##XYDATA=(XY..XY)
0.0, 1.0
1.0, 2.0
##END=
"""


def _read(path):
    with open(path) as handle:
        return handle.read()


def _ir_without_range():
    """IR.dx with its ##FIRSTX/##LASTX records removed."""
    return '\n'.join(line for line in _read(IR).splitlines()
                     if not line.startswith(('##FIRSTX', '##LASTX'))) + '\n'


def _post(client, route, text, name='paged.jdx'):
    data = {'file': (io.BytesIO(text.encode()), name)}
    return client.post(route, content_type='multipart/form-data', data=data)


@pytest.mark.parametrize('datatype', ['UV-VIS', 'HPLC UV-VIS'])
@pytest.mark.parametrize('route', [
    '/api/v1/chemspectra/file/convert',
    '/zip_jcamp_n_img',
])
def test_a_paged_block_is_refused_with_a_reason(client, route, datatype):
    response = _post(client, route, PAGED_NTUPLES.format(datatype=datatype))
    assert response.status_code == 422
    assert 'paged NTUPLES' in json.loads(response.data)['error']


@pytest.mark.parametrize('route', [
    '/api/v1/chemspectra/file/convert',
    '/zip_jcamp_n_img',
])
def test_a_file_without_a_range_is_refused_without_naming_ntuples(client, route):
    """An ordinary spectrum missing its range is not told it is a paged block."""
    response = _post(client, route, _ir_without_range(), 'ir.dx')
    assert response.status_code == 422
    error = json.loads(response.data)['error']
    assert 'x range' in error
    assert 'NTUPLES' not in error


def test_a_range_that_is_declared_but_unreadable_is_not_called_missing(
        client):
    """Every reading swallows its own failure -- a value that will not parse,
    a missing or zero observe frequency -- so the refusal cannot know the
    records are absent. It used to say the block "has no complete" pair, which
    is untrue for a file that declares FIRSTX and writes something unparsable
    in it.
    """
    text = _ir_without_range().replace(
        '##XUNITS=', '##FIRSTX=not-a-number\n##LASTX=400\n##XUNITS=', 1)
    assert '##FIRSTX=not-a-number' in text
    response = _post(client, '/zip_jcamp_n_img', text, 'ir.dx')
    assert response.status_code == 422
    error = json.loads(response.data)['error']
    assert 'x range' in error
    assert 'has no' not in error


def test_a_half_reading_does_not_hide_a_valid_firstx_lastx(client):
    """FIRST without LAST used to set one end and skip the FIRSTX/LASTX
    reading, so a file with a valid range was refused. Each reading now gives
    both ends or nothing."""
    text = _read(IR).replace(
        '##XUNITS=', '##.OBSERVE FREQUENCY=100.0\n##FIRST=3997.453, 0\n##XUNITS=', 1)
    assert '##FIRST=' in text and '##LAST=' not in text
    response = _post(client, '/zip_jcamp_n_img', text, 'ir_first_only.dx')
    assert response.status_code == 200


def test_predict_infrared_reports_it_in_the_outline(client):
    """This endpoint reports errors in the body: the refusal must not turn its
    200 into a 422 (the ELN reads only a 200), and the outline carries the
    reason."""
    response = client.post(
        '/predict/infrared',
        data={
            'spectrum': (io.BytesIO(_ir_without_range().encode()), 'x.jdx'),
            'molfile': (io.BytesIO(_read(MOLFILE).encode()), 'm.mol'),
        },
        content_type='multipart/form-data',
    )
    assert response.status_code == 200
    outline = response.get_json()['outline']
    assert outline['code'] == 400
    assert 'x range' in outline['text']


def test_combine_images_refuses_with_the_reason(client):
    response = client.post(
        '/combine_images',
        data={'files[]': [
            (io.BytesIO(_read(IR).encode()), 'a.dx'),
            (io.BytesIO(PAGED_NTUPLES.format(datatype='UV-VIS').encode()), 'b.jdx'),
        ]},
        content_type='multipart/form-data',
    )
    assert response.status_code == 422
    assert 'paged NTUPLES' in response.get_json()['error']


def test_a_block_with_an_x_range_is_untouched(client):
    response = _post(client, '/zip_jcamp_n_img', _read(IR), 'IR.dx')
    assert response.status_code == 200


@pytest.mark.parametrize('route', [
    '/api/v1/chemspectra/file/convert',
    '/zip_jcamp_n_img',
])
def test_an_lcms_file_the_lcms_composer_declines_says_so(client, route, monkeypatch):
    """A file sent as LC/MS that the LC/MS composer declines fell through to
    the curve path, whose reason ("reads only as part of an LC/MS dataset")
    told the user to do what they had just done (chemotion#712, S-b)."""
    import chem_spectra.model.transformer as transformer
    monkeypatch.setattr(transformer, 'build_lcms_composer', lambda *args, **kwargs: None)

    response = _post(client, route, PAGED_NTUPLES.format(datatype='LC/MS'))

    assert response.status_code == 422
    error = response.get_json()['error']
    assert error.startswith('this LC/MS file could not be read as an LC/MS dataset')


def _composed(monkeypatch, module):
    """Record every curve composed through `module`'s CurveComposer."""
    composed = []
    original = module.CurveComposer

    def recording(converter, *args, **kwargs):
        composed.append(converter)
        return original(converter, *args, **kwargs)

    monkeypatch.setattr(module, 'CurveComposer', recording)
    return composed


def test_combine_images_refuses_a_rangeless_file_before_drawing(client, monkeypatch):
    """chemotion#712, S-a: every file is read before the first curve is
    composed, so a file without an x range refuses the overlay up front. `a.dx`
    sorts first; it used to be composed before `b.dx` was refused."""
    import chem_spectra.model.transformer as transformer
    composed = _composed(monkeypatch, transformer)

    response = client.post(
        '/combine_images',
        data={'files[]': [
            (io.BytesIO(_read(IR).encode()), 'a.dx'),
            (io.BytesIO(_ir_without_range().encode()), 'b.dx'),
        ]},
        content_type='multipart/form-data',
    )

    assert response.status_code == 422
    assert 'x range' in response.get_json()['error']
    assert composed == []


def test_an_archive_refuses_a_rangeless_member_before_converting(monkeypatch):
    """chemotion#712, S-a: the same for an archive. `a.dx` used to be
    converted, and its image drawn, before `b.dx` refused the archive."""
    import zipfile

    from werkzeug.datastructures import FileStorage

    import chem_spectra.model.bagit as bagit
    from chem_spectra.controller.helper.file_container import FileContainer
    from chem_spectra.lib.converter.share import UnconvertibleSpectrum
    from chem_spectra.model.transformer import TransformerModel

    composed = _composed(monkeypatch, bagit)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w') as archive:
        archive.writestr('a.dx', _read(IR))
        archive.writestr('b.dx', _ir_without_range())
    buffer.seek(0)
    file = FileContainer(FileStorage(stream=buffer, filename='spectra.zip',
                                     content_type='application/zip'))

    with pytest.raises(UnconvertibleSpectrum, match='x range'):
        TransformerModel(
            file, params={'fname': 'spectra.zip', 'ext': 'zip'}).zip2cvp()
    assert composed == []


def test_an_archive_of_good_members_still_converts_them_all(monkeypatch):
    """The read pass and the compose pass keep every member, in order."""
    import zipfile

    from werkzeug.datastructures import FileStorage

    from chem_spectra.controller.helper.file_container import FileContainer
    from chem_spectra.model.transformer import TransformerModel

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w') as archive:
        archive.writestr('a.dx', _read(IR))
        archive.writestr('b.dx', _read(IR))
    buffer.seek(0)
    file = FileContainer(FileStorage(stream=buffer, filename='spectra.zip',
                                     content_type='application/zip'))

    converter, _, _ = TransformerModel(
        file, params={'fname': 'spectra.zip', 'ext': 'zip'}).zip2cvp()

    assert converter.archive_entry_stems == ['a', 'b']
    assert len(converter.data) == 2 and len(converter.images) == 2
