"""A processed Bruker upload holds several spectra: the transform of the raw
FID and one per `pdata` processing. /zip_jcamp_n_img and /file/convert
answered them all; /zip_jcamp, /zip_image, /jcamp and /image handed the list
to code that expects one spectrum and answered 500.
"""
import io
import zipfile

import pytest

SOURCE = './tests/fixtures/source/'


def _post(client, route):
    with open(SOURCE + 'bruker/1H.zip', 'rb') as f:
        upload = f.read()
    with open(SOURCE + 'molfile/svs813f1_B.mol', 'rb') as f:
        molfile = f.read()
    return client.post(route, content_type='multipart/form-data', data={
        'file': (io.BytesIO(upload), '1H.zip'),
        'molfile': (io.BytesIO(molfile), 'svs813f1_B.mol'),
    })


@pytest.mark.parametrize('route, signature', [
    ('/zip_jcamp', b'##TITLE'),
    ('/zip_image', b'\x89PNG'),
])
def test_the_zip_routes_answer_every_spectrum(client, route, signature):
    response = _post(client, route)

    assert response.status_code == 200
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        members = [archive.read(name) for name in archive.namelist()]
    assert len(members) > 1
    assert all(member.startswith(signature) for member in members)


@pytest.mark.parametrize('route, alternative', [
    ('/jcamp', '/zip_jcamp'),
    ('/image', '/zip_image'),
])
def test_the_single_file_routes_refuse_and_say_where_to_go(
        client, route, alternative):
    response = _post(client, route)

    assert response.status_code == 422
    assert alternative in response.get_json()['error']


def test_the_entries_are_named_for_the_eln(client):
    """The ELN names each processing's attachment after its zip entry. The
    entries were named after temporary files, so the attachments were too:
    `tmpa1b2c3d4.jdx`, different on every regeneration. They are
    `<upload>_processed_<i>`, the name the ELN falls back to itself."""
    response = _post(client, '/zip_jcamp_n_img')

    assert response.status_code == 200
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        names = archive.namelist()
    assert names == ['1H_processed_0.jdx', '1H_processed_0.png',
                     '1H_processed_1.jdx', '1H_processed_1.png']
