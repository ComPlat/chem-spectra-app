import pytest
import io
import json


target_dir = './tests/fixtures/'
source_dir = 'source/'
file_jdx = '13C-DEPT135.dx'
bagit_file = 'bagit/cv/File053_BagIt.zip'
cv_file_jdx = 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx'

def test_api_chemspectra_file_convert_without_file(client):
    """Was a Flask HTML 400 from `request.files['file']` raising
    BadRequestKeyError. Refusals now answer 422 with a JSON body, so the ELN
    can surface the reason."""
    data = {}
    response = client.post(
        '/api/v1/chemspectra/file/convert',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 422
    assert response.get_json()['error']


def test_api_chemspectra_file_convert(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
    )
    response = client.post(
        '/api/v1/chemspectra/file/convert',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/json'

def test_api_chemspectra_file_convert_bagit_format(client):
    with open(target_dir + source_dir + bagit_file, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), 'File053_BagIt.zip'),
    )
    response = client.post(
        '/api/v1/chemspectra/file/convert',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/json'

    response_data_as_dict = json.loads(response.data)
    assert len(response_data_as_dict["list_jcamps"]) == 3
    

def test_api_chemspectra_file_save_single_file(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        src=(io.BytesIO(file_content), '13C-DEPT135.dx'),
        dst=(io.BytesIO(file_content), '13C-DEPT135.dx'),
        molfile=None
    )
    response = client.post(
        '/api/v1/chemspectra/file/save',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'

def test_api_chemspectra_file_save_multiple_files(client):
    with open(target_dir + source_dir + cv_file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        src=(io.BytesIO(file_content), 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx'),
        dst_list=[(io.BytesIO(file_content), 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx'), (io.BytesIO(file_content), 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx')],
        molfile=None
    )
    response = client.post(
        '/api/v1/chemspectra/file/save',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'

def test_api_chemspectra_file_refresh_single_file(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        dst=(io.BytesIO(file_content), '13C-DEPT135.dx'),
        molfile=None
    )
    response = client.post(
        '/api/v1/chemspectra/file/refresh',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/json'

def test_api_chemspectra_file_refresh_multiple_files(client):
    with open(target_dir + source_dir + cv_file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        dst_list=[(io.BytesIO(file_content), 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx'), (io.BytesIO(file_content), 'cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx')],
        molfile=None
    )
    response = client.post(
        '/api/v1/chemspectra/file/refresh',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'

def test_api_chemspectra_molfile_convert(client):
    with open(target_dir + source_dir + '/molfile/svs813f1_B.mol', 'rb') as f:
        file_content = f.read()
    data = dict(
        molfile=(io.BytesIO(file_content), 'svs813f1_B.mol'),
    )
    response = client.post(
        '/api/v1/chemspectra/molfile/convert',
        content_type='multipart/form-data',
        data=data
    )
    assert response.status_code == 200
    assert response.mimetype == 'application/json'


# -- refusals are JSON, and a refresh without a preview still answers --------

from chem_spectra.controller.helper.refusal import REFUSED  # noqa: E402

TIC_ONLY = './tests/fixtures/source/lcms/lcms_tic_only.jdx'


def test_refresh_of_a_tic_only_lcms_upload_answers_without_an_image(client):
    """A TIC-only LC/MS upload has no preview; /file/refresh read the missing
    image and answered 500. /file/convert already answers img=None."""
    with open(TIC_ONLY, 'rb') as f:
        content = f.read()
    response = client.post(
        '/api/v1/chemspectra/file/refresh',
        content_type='multipart/form-data',
        data=dict(dst=(io.BytesIO(content), 'lcms_tic_only.jdx')),
    )

    assert response.status_code == 200
    assert response.json['status'] is True
    assert response.json['img'] is None
    assert response.json['jcamp']


def _save(client, **files):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        content = f.read()
    data = {}
    for field, count in files.items():
        upload = [(io.BytesIO(content), '13C-DEPT135.dx') for _ in range(count)]
        data[field] = upload if field == 'dst_list' else upload[0]
    return client.post(
        '/api/v1/chemspectra/file/save',
        content_type='multipart/form-data',
        data=data,
    )


@pytest.mark.parametrize('files', [
    {'dst': 1},               # no src
    {'src': 1},               # no dst
    {'dst_list': 2},          # a list, but no src
    {},                       # nothing at all
])
def test_save_without_its_files_is_refused_as_json(client, files):
    """`request.files['src'|'dst']` raised BadRequestKeyError, an HTML 400 the
    editor cannot show; a missing dst fell through to no response at all."""
    response = _save(client, **files)

    assert response.status_code == REFUSED
    assert response.mimetype == 'application/json'
    assert response.json['error'] == 'no file was uploaded'
