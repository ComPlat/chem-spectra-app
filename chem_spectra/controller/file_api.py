import base64
from flask import (
    Blueprint, request, jsonify, send_file,
)

from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.controller.helper.responses import (
    to_zip_response, to_zip_bag_it_response,
)
from chem_spectra.controller.helper.params import extract_params
from chem_spectra.controller.helper.refusal import refuse, uploaded_file
from chem_spectra.controller.helper.lcms import normalize_lcms_filename
from chem_spectra.model.transformer import TransformerModel as TraModel
from chem_spectra.model.molecule import MoleculeModel


file_api = Blueprint('file_api', __name__)


@file_api.route('/api/v1/chemspectra/file/convert', methods=['POST'])
def chemspectra_file_convert():
    uploaded = uploaded_file(request)
    if not uploaded:
        return refuse('no file was uploaded')
    file = FileContainer(uploaded)
    molfile = FileContainer(request.files.get('molfile'))
    params = extract_params(request)
    conversion = TraModel(file, molfile=molfile, params=params).convert()
    if conversion.archive is not None:
        return jsonify(
            status=True,
            list_jcamps=conversion.archive.get_base64_data(),
        )
    if conversion.sequence:
        # A processed Bruker upload yields one spectrum per processing: the
        # transform of the raw FID and Bruker's own processed spectrum.
        # /zip_jcamp_n_img returns them all; so does this, in the same shape
        # as a BagIt upload, which the clients load as several curves.
        return jsonify(
            status=True,
            list_jcamps=[
                base64.b64encode(c.tf_jcamp().read()).decode('utf-8')
                for c in conversion.composers
            ],
        )
    tf_jcamp, tf_img, _ = (
        TraModel.jcamp_img_of(conversion.composers[0])
        if conversion.composers else (False, False, False))
    if not tf_jcamp:
        return refuse(
            'this file could not be read as a spectrum. It may be a format '
            'this service does not support, or it may carry no data table.')
    jcamp = base64.b64encode(tf_jcamp.read()).decode("utf-8")
    # An LC/MS upload carrying only a TIC converts but has no preview (the
    # LC/MS preview draws the UV/Vis and MS traces); /zip_jcamp_n_img already
    # answers it without an image, and so does this.
    img = base64.b64encode(tf_img.read()).decode("utf-8") if tf_img else None
    return jsonify(
        status=True,
        jcamp=jcamp,
        img=img
    )


def _outputs(model, src=None):
    """What one spectrum is saved as: the source file first when there is
    one, then its JCAMP, image and prediction, and its CSV if it has one."""
    tf_jcamp, tf_img, tf_csv = model.convert2jcamp_img()
    head = [src.temp_file()] if src is not None else []
    outputs = head + [tf_jcamp, tf_img, model.tf_predict()]
    if tf_csv is not None and tf_csv is not False:
        outputs.append(tf_csv)
    return outputs


def _each_and_combined(request_dst, molfile, params, src=None):
    """`_outputs` for every file of a `dst_list`, then their combined image."""
    dst_list = []
    list_file_items = []
    # The loop below sets jcamp_idx to each file's own index, so each
    # conversion picks that curve's CV state and axis units. The combined
    # image must annotate the spectrum the request names, not the last.
    requested_idx = params['jcamp_idx']
    for index, item in enumerate(request_dst):
        dst = FileContainer(item)
        list_file_items.append(dst)
        params['jcamp_idx'] = index
        if dst:
            model = TraModel(dst, molfile=molfile, params=params)
            dst_list.append(_outputs(model, src))

    transform_model = TraModel(
        None, params={**params, 'jcamp_idx': requested_idx},
        multiple_files=list_file_items,
    )
    tf_combined = transform_model.tf_combine()
    if tf_combined is not None:
        dst_list.append(tf_combined)
    return dst_list


@file_api.route('/api/v1/chemspectra/file/save', methods=['POST'])
def chemspectra_file_save():
    # `request.files['src']` raised a BadRequestKeyError, which Flask renders
    # as an HTML 400; the editor shows only JSON refusals
    uploaded_src = uploaded_file(request, 'src')
    if not uploaded_src:
        return refuse('no file was uploaded')
    src = FileContainer(uploaded_src)
    request_files = request.files
    molfile = FileContainer(request.files.get('molfile'))
    filename = request.form.get('filename', default=None)
    filename = normalize_lcms_filename(filename, src.name if src else None)
    params = extract_params(request)
    if 'dst_list' in request_files:
        dst_list = _each_and_combined(
            request_files.getlist('dst_list'), molfile, params, src=src)
        memory = to_zip_bag_it_response(dst_list, filename, src_idx=0)
        return send_file(
            memory,
            download_name='spectrum.zip',
            as_attachment=True
        )
    uploaded_dst = uploaded_file(request, 'dst')
    if not uploaded_dst:
        return refuse('no file was uploaded')
    dst = FileContainer(uploaded_dst)
    model = TraModel(dst, molfile=molfile, params=params)
    memory = to_zip_response(_outputs(model, src), filename, src_idx=0)
    return send_file(
        memory,
        download_name='spectrum.zip',
        as_attachment=True
    )


@file_api.route('/api/v1/chemspectra/file/refresh', methods=['POST'])
def chemspectra_file_refresh():
    request_files = request.files
    molfile = FileContainer(request.files.get('molfile'))
    params = extract_params(request)
    if 'dst_list' in request_files:
        dst_list = _each_and_combined(
            request_files.getlist('dst_list'), molfile, params)
        memory = to_zip_bag_it_response(dst_list, 'spectrum.zip')
        return send_file(
            memory,
            download_name='spectrum.zip',
            as_attachment=True
        )
    uploaded_dst = uploaded_file(request, 'dst')
    if not uploaded_dst:
        return refuse('no file was uploaded')
    dst = FileContainer(uploaded_dst)
    tm = TraModel(dst, molfile=molfile, params=params)
    tf_jcamp, tf_img, tf_csv = tm.convert2jcamp_img()
    if not tf_jcamp:
        return refuse(
            'this file could not be converted to JCAMP-DX')
    jcamp = base64.b64encode(tf_jcamp.read()).decode("utf-8")
    # a TIC-only LC/MS upload has no preview, as at /file/convert
    img = base64.b64encode(tf_img.read()).decode("utf-8") if tf_img else None
    return jsonify(
        status=True,
        jcamp=jcamp,
        img=img
    )


@file_api.route('/api/v1/chemspectra/molfile/convert', methods=['POST'])
def chemspectra_molfile_convert():
    molfile = FileContainer(request.files.get('molfile'))
    mm = MoleculeModel(molfile)
    return jsonify(
        status=True,
        smi=mm.smi,
        mass=mm.mass,
        svg=mm.svg,
    )
