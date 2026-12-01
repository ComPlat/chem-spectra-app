"""What a request asks for: its form fields read into the params dict the
converters take."""

import math

from chem_spectra.controller.helper.lcms import extract_lcms_params, LCMS_PARAM_KEYS


def parse_float(val, default):
    try:
        return float(val)
    except (TypeError, ValueError):
        return float(default)

def parse_int(val, default):
    try:
        return int(val)
    except (TypeError, ValueError):
        return int(default)


def parse_fname(request):
    fil_name = request.files.get('file') and request.files.get('file').filename
    src_name = request.files.get('src') and request.files.get('src').filename
    def_name = request.form.get('fname', default=False)
    return def_name or fil_name or src_name or ''


def extract_params(request):
    scan = parse_float(request.form.get('scan', default=0), 0)
    scan = 0 if math.isnan(scan) else int(scan)
    thres = parse_float(request.form.get('thres', default=0.0), 0.0)
    mass = parse_float(request.form.get('mass', default=1.0), 1.0)
    clear = bool(request.form.get('clear', default=False))
    ext = request.form.get('ext', default='')
    predict = request.form.get('predict', default='{}')
    integration = request.form.get('integration', default='{}')
    multiplicity = request.form.get('multiplicity', default='{}')
    fname = parse_fname(request)
    # simulatenmr = bool(request.form.get('simulatenmr', default=False))
    simulatenmr = request.form.get('simulatenmr', default=False) == 'true'
    waveLength = request.form.get('wave_length', default=None)
    axesUnits = request.form.get('axes_units', default=None)
    cyclicvolta = request.form.get('cyclic_volta', default=None)
    jcamp_idx = parse_int(request.form.get('jcamp_idx', default=0), 0)
    list_file_names = request.form.getlist('list_file_names[]')
    data_type_mapping = request.form.get('data_type_mapping', default='')
    detector = request.form.get('detector', default=None)
    dsc_meta_data = request.form.get('dsc_meta_data', default=None)
    # Client instructions for the y signal. Absent means absent: nothing is
    # converted, inverted or relabelled unless explicitly asked for.
    transmittance = request.form.get('transmittance', default=None)
    invert_y = request.form.get('invert_y', default=None)
    lcms_params = extract_lcms_params(request)

    params = {
        'peaks_str': request.form.get('peaks_str', default=None),
        'select_x': request.form.get('shift_select_x', default=None),
        'ref_name': request.form.get('shift_ref_name', default=None),
        'ref_value': request.form.get('shift_ref_value', default=None),
        'scan': scan,
        'thres': thres,
        'mass': mass,
        'molfile': request.form.get('molfile', default=None),
        'clear': clear,
        'predict': predict,
        'ext': ext,
        'integration': integration,
        'multiplicity': multiplicity,
        'fname': fname,
        'simulatenmr': simulatenmr,
        'waveLength': waveLength,
        'cyclic_volta': cyclicvolta,
        'jcamp_idx': jcamp_idx,
        'list_file_names': list_file_names,
        'axesUnits': axesUnits,
        'data_type_mapping': data_type_mapping,
        'detector': detector,
        'dsc_meta_data': dsc_meta_data,
        'transmittance': transmittance,
        'invert_y': invert_y,
        **lcms_params,
    }
    has_params = (
        params.get('peaks_str') or
        params.get('select_x') or
        params.get('ref_name') or
        params.get('ref_value') or
        params.get('scan') or
        params.get('thres') or
        params.get('mass') or
        params.get('molfile') or
        params.get('clear') or
        params.get('predict') or
        params.get('ext') or
        params.get('integration') or
        params.get('multiplicity') or
        params.get('fname') or
        params.get('simulatenmr') or
        params.get('transmittance') or
        params.get('invert_y') or
        any(params.get(key) for key in LCMS_PARAM_KEYS)
    )
    if not has_params:
        params = False
    return params


def parse_array_to_dict_xys(peaks):
    xs, ys = peaks['x'], peaks['y']
    xys = []
    for idx, x in enumerate(xs):
        y = ys[idx]
        xys.append({'x': x, 'y': y})
    return xys
