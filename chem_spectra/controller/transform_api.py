import json

from flask import (
    Blueprint, request, send_file, make_response
)
from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.controller.helper.params import extract_params
from chem_spectra.controller.helper.responses import (
    processed_entry_names, to_zip_flat_bagit_response, to_zip_response,
)
from chem_spectra.controller.helper.refusal import refuse, uploaded_file
from chem_spectra.controller.helper.lcms_response import (
    build_lcms_zip_response_from_uploads,
)

from chem_spectra.model.transformer import TransformerModel as TraModel
from chem_spectra.lib.composer.lcms_converter_app import LCMSConverterAppComposer


trans_api = Blueprint('transform_api', __name__)


@trans_api.route('/zip_jcamp_n_img', methods=['POST'])
def zip_jcamp_n_img():
    uploaded_lcms_files = (
        request.files.getlist('files[]')
        or request.files.getlist('files')
    )
    if uploaded_lcms_files:
        return build_lcms_zip_response_from_uploads(
            uploaded_lcms_files,
            extract_params(request),
        )

    uploaded = uploaded_file(request)
    if not uploaded:
        return refuse('no file was uploaded')
    file = FileContainer(uploaded)
    molfile = FileContainer(request.files.get('molfile'))
    params = extract_params(request)
    transform_model = TraModel(file, molfile=molfile, params=params)
    conversion = transform_model.convert()
    invalid_molfile = conversion.invalid_molfile
    if not conversion:
        return refuse(
            'this file could not be read as a spectrum. It may be a '
            'format this service does not support, or it may carry no '
            'data table.')

    if conversion.archive is not None:
        cmpsr = conversion.archive
        # Flat zip at root (no curve_N/ folders) so ELN keeps one attachment group.
        list_jcamps, list_images, list_csv, combined_image = cmpsr.data, cmpsr.images, cmpsr.list_csv, cmpsr.combined_image
        dst_list = []
        for idx in range(len(list_jcamps)):
            tf_jcamp = list_jcamps[idx]
            tf_img = list_images[idx]
            tf_csv = list_csv[idx]
            tf_arr = [tf_jcamp, tf_img, tf_csv]
            dst_list.append(tf_arr)

        if combined_image is not None:
            dst_list.append(combined_image)

        archive_fname = getattr(file, 'name', None) or (
            (params.get('fname') if isinstance(params, dict) else None) or 'spectrum'
        )
        memory = to_zip_flat_bagit_response(
            dst_list, archive_fname, cmpsr.archive_entry_stems,
        )
        rsp = make_response(
            send_file(
                memory,
                download_name='spectrum.zip',
                as_attachment=True
            )
        )
        rsp.headers['X-Extra-Info-JSON'] = json.dumps({'spc_type': cmpsr.spc_type, 'invalid_molfile': invalid_molfile})
    elif conversion.sequence:
        dst_list = []
        spc_type = ''
        names = []
        stems = processed_entry_names(file.name, len(conversion.composers))
        for composer, stem in zip(conversion.composers, stems, strict=True):
            spc_type = composer.core.ncl if composer.core.typ == 'NMR' else composer.core.typ
            tf_jcamp, tf_img = composer.tf_jcamp(), composer.tf_img()
            tf_arr = [tf_jcamp, tf_img]
            dst_list.extend(tf_arr)
            names.extend([stem, stem])

        # Named for the ELN, which names each processing's attachment after
        # its entry: a temporary file's name reached the user.
        memory = to_zip_response(dst_list, names=names)
        rsp = make_response(
            send_file(
                memory,
                download_name='spectrum.zip',
                as_attachment=True
            )
        )
        rsp.headers['X-Extra-Info-JSON'] = json.dumps({'spc_type': spc_type, 'invalid_molfile': invalid_molfile})
    elif isinstance(conversion.composers[0], LCMSConverterAppComposer):
        cmpsr = conversion.composers[0]
        tf_jcamp = cmpsr.tf_jcamp()
        tf_img = cmpsr.tf_img()
        tf_csv = cmpsr.tf_csv()
        spc_type = 'lcms'
        if (tf_csv is not None and tf_csv != False):
            memory = to_zip_response([tf_jcamp, tf_img, tf_csv])
        else:
            memory = to_zip_response([tf_jcamp, tf_img])
        for handle in (cmpsr.data or []):
            try:
                handle.close()
            except Exception:
                pass
        rsp = make_response(
            send_file(
                memory,
                download_name='spectrum.zip',
                as_attachment=True
            )
        )
        rsp.headers['X-Extra-Info-JSON'] = json.dumps(
            {'spc_type': spc_type, 'invalid_molfile': invalid_molfile}
        )
    else:
        cmpsr = conversion.composers[0]
        tf_jcamp, tf_img, tf_csv = cmpsr.tf_jcamp(), cmpsr.tf_img(), cmpsr.tf_csv()

        spc_type = cmpsr.core.ncl if cmpsr.core.typ == 'NMR' else cmpsr.core.typ
        if (tf_csv is not None and tf_csv != False):
            memory = to_zip_response([tf_jcamp, tf_img, tf_csv])
        else:
            memory = to_zip_response([tf_jcamp, tf_img])
        rsp = make_response(
            send_file(
                memory,
                download_name='spectrum.zip',
                as_attachment=True
            )
        )
        rsp.headers['X-Extra-Info-JSON'] = json.dumps({'spc_type': spc_type, 'invalid_molfile': invalid_molfile})

    return rsp


def _model_of_upload():
    """The uploaded file and the model converting it, with the request's
    molfile and params; (None, None) when no file was uploaded."""
    uploaded = uploaded_file(request)
    if not uploaded:
        return None, None
    file = FileContainer(uploaded)
    molfile = FileContainer(request.files.get('molfile'))
    params = extract_params(request)
    return file, TraModel(file, molfile=molfile, params=params)


def _zip_answer(file, conversion, output, members):
    """The conversion's outputs in a zip: `output(composer)` for each
    spectrum, or, for an archive, `members(archive)` named by its entries."""
    if conversion.archive is not None:
        memory = to_zip_flat_bagit_response(
            [[member] for member in members(conversion.archive)],
            getattr(file, 'name', None) or 'spectrum',
            conversion.archive.archive_entry_stems,
        )
    elif conversion.sequence:
        memory = to_zip_response(
            [output(c) for c in conversion.composers],
            names=processed_entry_names(
                getattr(file, 'name', None), len(conversion.composers)),
        )
    else:
        memory = to_zip_response([output(c) for c in conversion.composers])
    return send_file(memory, download_name='spectrum.zip', as_attachment=True)


def _single(conversion, what, route):
    """The one composer a single-file answer is made from, or the refusal:
    nothing converted, or several spectra (a processed Bruker upload), which
    one file cannot hold."""
    if not conversion.composers and conversion.archive is None:
        return None, refuse(f'this file could not be {what}')
    if conversion.archive is not None or len(conversion.composers) > 1:
        return None, refuse(
            'this upload holds several spectra, which one file cannot '
            f'answer; {route} returns them all in a zip')
    return conversion.composers[0], None


@trans_api.route('/zip_jcamp', methods=['POST'])
def zip_jcamp():
    file, model = _model_of_upload()
    if model is None:
        return refuse('no file was uploaded')
    conversion = model.convert()
    if not conversion:
        return refuse('this file could not be converted to JCAMP-DX')
    return _zip_answer(file, conversion, lambda c: c.tf_jcamp(),
                       lambda archive: archive.data)


@trans_api.route('/zip_image', methods=['POST'])
def zip_image():
    file, model = _model_of_upload()
    if model is None:
        return refuse('no file was uploaded')
    conversion = model.convert()
    if not conversion:
        return refuse('this file could not be rendered as an image')
    return _zip_answer(file, conversion, lambda c: c.tf_img(),
                       lambda archive: archive.images)


@trans_api.route('/jcamp', methods=['POST'])
def jcamp():
    _, model = _model_of_upload()
    if model is None:
        return refuse('no file was uploaded')
    composer, refusal = _single(model.convert(), 'converted to JCAMP-DX', '/zip_jcamp')
    if refusal is not None:
        return refusal
    tf_jcamp = composer.tf_jcamp()
    if not tf_jcamp:
        return refuse('this file could not be converted to JCAMP-DX')
    return send_file(tf_jcamp, download_name='spectrum.jdx', as_attachment=True)


@trans_api.route('/image', methods=['POST'])
def image():
    _, model = _model_of_upload()
    if model is None:
        return refuse('no file was uploaded')
    composer, refusal = _single(model.convert(), 'rendered as an image', '/zip_image')
    if refusal is not None:
        return refusal
    tf_img = composer.tf_img()
    if not tf_img:
        return refuse('this file could not be rendered as an image')
    return send_file(
        tf_img,
        download_name='spectrum.png',
        as_attachment=True,
        mimetype='image/png'
    )

@trans_api.route('/nmrium', methods=['POST'])
def nmrium():
    uploaded = uploaded_file(request)
    if not uploaded:
        return refuse('no file was uploaded')
    nmriumFile = FileContainer(uploaded)
    transformModel = TraModel(file=nmriumFile)
    transformedData = transformModel.tf_nmrium()
    if transformedData is None:
        return refuse('this file could not be read as NMRium data')
    return send_file(
        transformedData,
        download_name='spectrum.jdx',
        as_attachment=True
    )

@trans_api.route('/combine_images', methods=['POST'])
def combine_images():
    request_files = request.files
    if (not request_files):
        return refuse('no files were uploaded to combine')
        
    list_files = []
    for file in request_files.getlist('files[]'):
        file_container = FileContainer(file)
        list_files.append(file_container)
    
    params = extract_params(request)
    extras = request.form.get('extras', default=None)

    transform_model = TraModel(None, params=params, multiple_files=list_files)
    tf_combine = transform_model.tf_combine(list_file_names=params['list_file_names'], extraParams=extras)
    if (not tf_combine):
        return refuse('these files could not be combined into one image')
    
    memory = to_zip_response([tf_combine])
    return send_file(
        memory,
        download_name='spectrum.zip',
        as_attachment=True
    )
