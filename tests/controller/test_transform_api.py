import io
import json
import zipfile


target_dir = './tests/fixtures/'
source_dir = 'source/'
file_jdx = '13C-DEPT135.dx'
file_inte_mpy_jdx = 'CHI-224_10.jdx'
result_dir = 'result/'
source_dir_invalid_molfile = './tests/fixtures/source/molfile/invalid_molfile.mol'

peaks_str = '745.0957757310398,0.2787140606224312#1018.4864309069585,0.31625977127489585#1154.473492548866,0.32047998816450246'  # noqa: E501


def test_zip_jcamp_n_img(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
    )
    response = client.post(
        '/zip_jcamp_n_img',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'

    header_json = json.loads(response.headers['X-Extra-Info-JSON'])
    assert header_json['invalid_molfile'] is False

def test_zip_jcamp_n_img_invalid_molfile(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()

    with open(source_dir_invalid_molfile, 'rb') as f:
        molfile = f.read()

    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
        molfile=(io.BytesIO(molfile), 'invalid_molfile.mol'),
        simulatenmr='true'
    )
    
    response = client.post(
        '/zip_jcamp_n_img',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'

    header_json = json.loads(response.headers['X-Extra-Info-JSON'])
    assert header_json['invalid_molfile'] is True


def test_zip_jcamp_n_img_with_peaks_str(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
        peaks_str=peaks_str
    )
    response = client.post(
        '/zip_jcamp_n_img',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'


def test_zip_jcamp(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
    )
    response = client.post(
        '/zip_jcamp',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'


def test_zip_image(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
    )
    response = client.post(
        '/zip_image',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'
    
def test_combine_images_no_file(client):
    """Was an HTML 400 from `abort(400)`; now 422 with a JSON body."""
    response = client.post(
        '/combine_images',
        content_type='multipart/form-data',
        data=None
    )

    assert response.status_code == 422
    assert response.get_json()['error']

def test_combine_images(client):
    """Two spectra in, one PNG out, inside a zip."""
    names = ['13C-DEPT135.dx', '13C-CPD.dx']
    files = []
    for name in names:
        with open(target_dir + source_dir + name, 'rb') as f:
            files.append((io.BytesIO(f.read()), name))
    response = client.post(
        '/combine_images',
        content_type='multipart/form-data',
        data={'files[]': files, 'list_file_names[]': names},
    )

    assert response.status_code == 200
    assert response.mimetype == 'application/zip'
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        members = archive.namelist()
        assert len(members) == 1
        assert archive.read(members[0]).startswith(b'\x89PNG')


def test_image(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        file_content = f.read()
    data = dict(
        file=(io.BytesIO(file_content), '13C-DEPT135.dx'),
    )
    response = client.post(
        '/image',
        content_type='multipart/form-data',
        data=data
    )

    assert response.status_code == 200
    assert response.mimetype == 'image/png'


def test_combine_images_of_mass_spectra(client):
    """MS spectra overlay as sticks on a relative scale. The overlay read
    `xs` and `ys` from the MS converter, which has neither, and answered 500
    for any MS file in the set."""
    names = ['ms_v6.dx', 'svs813f1.jdx', 'MS_ESI.jdx']
    files = []
    for name in names:
        with open(target_dir + source_dir + 'ms/' + name, 'rb') as f:
            files.append((io.BytesIO(f.read()), name))
    response = client.post(
        '/combine_images',
        content_type='multipart/form-data',
        data={'files[]': files, 'list_file_names[]': names},
    )

    assert response.status_code == 200
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        members = archive.namelist()
        assert len(members) == 1
        assert archive.read(members[0]).startswith(b'\x89PNG')


def test_a_malformed_json_field_is_a_422_naming_it(client):
    with open(target_dir + source_dir + file_jdx, 'rb') as f:
        data = dict(
            file=(io.BytesIO(f.read()), '13C-DEPT135.dx'),
            integration='{not json',
        )
    response = client.post(
        '/zip_jcamp_n_img', content_type='multipart/form-data', data=data,
    )

    assert response.status_code == 422
    assert 'integration' in response.get_json()['error']
