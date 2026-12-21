"""A direct LC/MS upload's zip names an entry the classifier does not name
after the upload, not after the temporary copy (`tmpab12cd34`)."""
import io
import zipfile

from werkzeug.datastructures import FileStorage

from chem_spectra import create_app
from chem_spectra.controller.helper.lcms_response import (
    build_lcms_zip_response_from_uploads,
)

SYNTHETIC = './tests/fixtures/source/lcms/lcms_synthetic.zip'


def _upload(body, name):
    return FileStorage(io.BytesIO(body), filename=name)


def test_an_unclassified_entry_is_named_after_its_upload():
    with zipfile.ZipFile(SYNTHETIC) as archive:
        uvvis = archive.read('data/lcms_uvvis.jdx')
        mz = archive.read('data/lcms_mz_plus.jdx')
    # a header the classifier cannot name
    unclassified = mz.replace(b'##DATA TYPE=MASS SPECTRUM', b'##DATA TYPE=LC/MS')
    uploads = [
        _upload(uvvis, 'lcms_uvvis.jdx'),
        _upload(unclassified, 'run7_extra.jdx'),
    ]

    app = create_app()
    with app.test_request_context():
        response = build_lcms_zip_response_from_uploads(uploads, {})
        response.direct_passthrough = False
        body = response.get_data()

    names = zipfile.ZipFile(io.BytesIO(body)).namelist()
    assert any('run7_extra' in name for name in names), names
    assert not any('/tmp' in name or name.startswith('tmp') for name in names), names


def test_an_upload_named_like_a_role_does_not_take_its_place():
    """An unclassified file named `lcms_uvvis.jdx` took the preview image from
    the real UV/Vis trace, which was pushed to `lcms_uvvis_1`."""
    with zipfile.ZipFile(SYNTHETIC) as archive:
        uvvis = archive.read('data/lcms_uvvis.jdx')
        mz = archive.read('data/lcms_mz_plus.jdx')
    unclassified = mz.replace(b'##DATA TYPE=MASS SPECTRUM', b'##DATA TYPE=LC/MS')
    uploads = [
        _upload(unclassified, 'lcms_uvvis.jdx'),
        _upload(uvvis, 'b.jdx'),
    ]

    app = create_app()
    with app.test_request_context():
        response = build_lcms_zip_response_from_uploads(uploads, {})
        response.direct_passthrough = False
        body = response.get_data()

    # entries are `<archive>_<stem>.<ext>`
    names = zipfile.ZipFile(io.BytesIO(body)).namelist()
    assert not any('_1.' in name for name in names), names
    assert any(name.endswith('_lcms_uvvis_upload.jdx') for name in names), names
    assert any(name.endswith('_lcms_uvvis.jdx') for name in names), names
    pngs = [name for name in names if name.endswith('.png')]
    assert pngs == [p for p in pngs if p.endswith('_lcms_uvvis.png')] != [], names
