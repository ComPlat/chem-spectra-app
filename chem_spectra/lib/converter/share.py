import json
import logging
from typing import Any

logger = logging.getLogger(__name__)


class UnconvertibleSpectrum(ValueError):
    """The client asked for a conversion this data, or this request, cannot
    support. Mapped to 422 with a JSON body naming the reason."""


# The spellings of a JCAMP-DX file name. One list, because the archive readers
# each had their own `.jdx` check: a `.dx` or `.jcamp` file converted on its
# own and was skipped, without a word, inside a zip or a BagIt.
JCAMP_EXTENSIONS = ('.jdx', '.dx', '.jcamp')


def is_jcamp_filename(name):
    return str(name).lower().endswith(JCAMP_EXTENSIONS)


TRUE_STRINGS = ('true', '1', 'yes')
FALSE_STRINGS = ('false', '0', 'no')


def _as_bool(value):
    """Multipart form values arrive as strings, JSON payloads as booleans.

    Shares TRUE_STRINGS with _as_tristate: two lists of the same words drift,
    and then `transmittance` and `invert_y` disagree about what true means.
    """
    if isinstance(value, str):
        return value.strip().lower() in TRUE_STRINGS
    return bool(value)


def _json_param(params, key, default=None, require_object=False):
    """A request field that carries JSON, or `default` when it is not sent.

    `undefined` counts as not sent, as for `_as_tristate`: it is what JS
    FormData makes of a missing value. Anything else that is not JSON -- or
    not an object, where the reader calls `.get` on it -- is refused with the
    field's name, instead of the 500 a bare `json.loads` gave.
    """
    raw = params.get(key)
    if not raw or (isinstance(raw, str) and raw.strip() == 'undefined'):
        return default
    try:
        value = json.loads(raw)
    except (TypeError, ValueError) as err:
        raise UnconvertibleSpectrum(f'{key} is not valid JSON: {err}') from err
    if require_object and value is not None and not isinstance(value, dict):
        raise UnconvertibleSpectrum(
            f'{key} must be a JSON object, not {type(value).__name__}'
        )
    return value


def _as_tristate(value, name):
    """True, False, or None for "not given".

    For instructions where an explicit false does something -- `invert_y`
    clears the file's record -- so only a recognised false may produce one.
    Anything unrecognised is None, the same as not sending it: `undefined`
    and `null` are what JS FormData makes of a missing value, and must not
    clear a record the user never touched.
    """
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    text = str(value).strip().lower()
    if text in TRUE_STRINGS:
        return True
    if text in FALSE_STRINGS:
        return False
    if text:
        logger.warning('unrecognised %s=%r; treating it as not sent',
                       name, value)
    return None


def _is_placeholder_solvent_name(solvent_name):
    if solvent_name is None:
        return True
    return solvent_name.strip().upper() in ['', '- - -', 'AUTO-OFFSET']


def _solvent_config(ncl, solvent_name):  # noqa: C901
    """(name, reference value, search windows) for a known solvent, or None.

    One window per solvent signal the editor offers as a reference in
    `react-spectra-editor`'s `list_shift.js`, whose names and values these
    follow: acetone-d6 and acetonitrile-d3 each show two carbons in 13C.
    """
    if _is_placeholder_solvent_name(solvent_name):
        return None

    solvent_name = solvent_name.lower()

    if ncl == '13C':
        if 'acetone' in solvent_name:
            return ('Acetone-d6 (sep)', '29.84', [(27.0, 33.0), (203.7, 209.7)])
        if 'dmso' in solvent_name:
            peak = 39.52
            delta = 3
            return ('DMSO-d6', str(peak), [(peak - delta, peak + delta)])
        if 'methanol-d4' in solvent_name or 'meod' in solvent_name:
            peak = 49.00
            delta = 5
            return ('Methanol-d4 (sep)', str(peak), [(peak - delta, peak + delta)])
        if 'dichloromethane-d2' in solvent_name:
            peak = 53.84
            delta = 3
            return ('Dichloromethane-d2 (quin)', str(peak), [(peak - delta, peak + delta)])
        if 'acetonitrile-d3' in solvent_name:
            peak = 1.32
            nitrile = 118.26
            delta = 3
            return ('Acetonitrile-d3 (sep)', str(peak), [
                (peak - delta, peak + delta), (nitrile - delta, nitrile + delta)])
        if 'benzene' in solvent_name:
            peak = 128.06
            delta = 3
            return ('Benzene (t)', str(peak), [(peak - delta, peak + delta)])
        if 'chloroform-d' in solvent_name or 'cdcl3' in solvent_name:
            peak = 77.16
            delta = 3
            return ('Chloroform-d (t)', str(peak), [(peak - delta, peak + delta)])

    if ncl == '1H':
        if 'acetonitrile' in solvent_name:
            peak = 1.94
            delta = 0.05
            return ('Acetonitrile-d3 (quin)', str(peak), [(peak - delta, peak + delta)])
        if 'acetone' in solvent_name:
            peak = 2.05
            delta = 0.05
            return ('Acetone-d6 (quin)', str(peak), [(peak - delta, peak + delta)])
        if 'benzene' in solvent_name:
            peak = 7.16
            delta = 0.01
            return ('Benzene (s)', str(peak), [(peak - delta, peak + delta)])
        if 'deuterium' in solvent_name or 'd2o' in solvent_name:
            peak = 4.79
            delta = 0.01
            return ('D2O (s)', str(peak), [(peak - delta, peak + delta)])
        if 'dichloromethane' in solvent_name:
            peak = 5.32
            delta = 0.01
            return ('Dichloromethane-d2 (t)', str(peak), [(peak - delta, peak + delta)])
        if 'dmso' in solvent_name:
            peak = 2.50
            delta = 0.02
            return ('DMSO-d6 (quin)', str(peak), [(peak - delta, peak + delta)])
        if 'methanol-d4' in solvent_name or 'meod' in solvent_name:
            peak = 3.31
            hydroxyl = 4.87
            return ('Methanol-d4 (quin)', str(peak), [
                (peak - 0.02, peak + 0.02), (hydroxyl - 0.05, hydroxyl + 0.05)])
        if 'chloroform-d' in solvent_name or 'cdcl3' in solvent_name:
            peak = 7.26
            delta = 0.01
            return ('Chloroform-d (s)', str(peak), [(peak - delta, peak + delta)])

    return None


def _apply_solvent_config(base, config, overwrite_meta=False):
    if config is None:
        return False

    name, peak_value, solv_peaks = config
    base.solv_peaks = solv_peaks

    existing_name = base.dic.get('$CSSOLVENTNAME', [''])[0]
    existing_value = base.dic.get('$CSSOLVENTVALUE', [''])[0]
    existing_x = base.dic.get('$CSSOLVENTX', [''])[0]

    if overwrite_meta or not existing_name:
        base.dic['$CSSOLVENTNAME'] = [name]
    if overwrite_meta or not existing_value:
        base.dic['$CSSOLVENTVALUE'] = [peak_value]
    if overwrite_meta or not existing_x:
        base.dic['$CSSOLVENTX'] = ['0']

    return True


class Params(dict):
    """What `parse_params` reads from a request: one key per setting.

    A dict, so every existing reader -- `params['ext']`, `params.get(...)`,
    `'ext' in params`, `isinstance(params, dict)` -- behaves as it did, with
    a typed read-only property per key for readers that move to
    `params.ext`. A property reads the key, so a key the empty-request
    defaults leave out (`ext`, `user_data_type_mapping`) raises KeyError,
    exactly as indexing it does.

    Read-only: a change is a new Params (`Params({**params, key: value})`),
    so a setting one reader adjusts cannot leak into another's.
    """

    def _read_only(self, *args, **kwargs):
        raise TypeError('Params is read-only; build a new one instead')

    __setitem__ = __delitem__ = __ior__ = _read_only
    # `clear` is a setting here: its property already stands in for dict.clear
    update = pop = popitem = setdefault = _read_only

    @property
    def select_x(self) -> Any:
        return self['select_x']

    @property
    def ref_name(self) -> str | None:
        return self['ref_name']

    @property
    def ref_value(self) -> Any:
        return self['ref_value']

    @property
    def peaks_str(self) -> str | None:
        return self['peaks_str']

    @property
    def delta(self) -> float:
        return self['delta']

    @property
    def mass(self) -> Any:
        return self['mass']

    @property
    def scan(self) -> Any:
        return self['scan']

    @property
    def thres(self) -> Any:
        return self['thres']

    @property
    def clear(self) -> Any:
        return self['clear']

    @property
    def integration(self) -> dict:
        return self['integration']

    @property
    def multiplicity(self) -> dict:
        return self['multiplicity']

    @property
    def ext(self) -> str:
        return self['ext']

    @property
    def fname(self) -> str:
        return self['fname']

    @property
    def wave_length(self) -> dict:
        return self['waveLength']

    @property
    def list_max_min_peaks(self) -> Any:
        return self['list_max_min_peaks']

    @property
    def cyclicvolta(self) -> dict | None:
        return self['cyclicvolta']

    @property
    def jcamp_idx(self) -> int:
        return self['jcamp_idx']

    @property
    def axes_units(self) -> dict | None:
        return self['axesUnits']

    @property
    def user_data_type_mapping(self) -> Any:
        return self['user_data_type_mapping']

    @property
    def detector(self) -> dict | None:
        return self['detector']

    @property
    def dsc_meta_data(self) -> dict | None:
        return self['dsc_meta_data']

    @property
    def lcms_uvvis_wavelength(self) -> Any:
        return self['lcms_uvvis_wavelength']

    @property
    def lcms_mz_page(self) -> Any:
        return self['lcms_mz_page']

    @property
    def lcms_mz_page_data(self) -> Any:
        return self['lcms_mz_page_data']

    @property
    def transmittance(self) -> bool:
        return self['transmittance']

    @property
    def invert_y(self) -> bool | None:
        return self['invert_y']



def parse_params(params):
    default_itg = {'stack': [], 'refArea': 1, 'refFactor': 1, 'shift': 0}
    default_mpy = {'stack': [], 'smExtext': False, 'shift': 0}
    default_wavelength = {'name': 'CuKalpha', 'value': 0.15406, 'label': 'Cu K-alpha', 'unit': 'nm'}
    if not params:
        return Params({
            'select_x': None,
            'ref_name': None,
            'ref_value': None,
            'peaks_str': None,
            'delta': 0.0,
            'mass': 0,
            'scan': None,
            'thres': None,
            'clear': False,
            'integration': default_itg,
            'multiplicity': default_mpy,
            'fname': '',
            'waveLength': default_wavelength,
            'list_max_min_peaks': None,
            'cyclicvolta': None,
            'jcamp_idx': 0,
            'axesUnits': None,
            'detector': None,
            'dsc_meta_data': None,
            'lcms_uvvis_wavelength': None,
            'lcms_mz_page': None,
            'lcms_mz_page_data': None,
            'transmittance': False,
            'invert_y': None,
        })

    select_x = params.get('select_x', None)
    ref_name = params.get('ref_name', None)
    ref_value = params.get('ref_value', None)
    peaks_str = params.get('peaks_str', None)
    delta = 0.0
    mass = params.get('mass', 0)
    mass = mass if mass else 0
    scan = params.get('scan', None)
    thres = params.get('thres', None)
    clear = params.get('clear', False)
    clear = clear if clear else False
    integration = _json_param(params, 'integration', default_itg, require_object=True)
    multiplicity = _json_param(params, 'multiplicity', default_mpy, require_object=True)
    ext = params.get('ext', '')
    ext = ext if ext else ''
    fname = params.get('fname', '').split('.')
    fname = fname[:-2] if (len(fname) > 2 and (fname[-2] in ['edit', 'peak'])) else fname[:-1]
    fname = '.'.join(fname)
    waveLength = _json_param(params, 'waveLength', default_wavelength)

    jcamp_idx = params.get('jcamp_idx', 0)
    try:
        jcamp_idx = int(jcamp_idx) if jcamp_idx else 0
    except (TypeError, ValueError):
        jcamp_idx = 0
    axesUnitsDic = _json_param(params, 'axesUnits')
    axesUnits = None
    if axesUnitsDic != None and 'axes' in axesUnitsDic:
        axes = axesUnitsDic.get('axes', [{'xUnit': '', 'yUnit': ''}])
        try:
            axesUnits = axes[jcamp_idx]
        except (IndexError, TypeError):
            pass

    cyclicvolta = _json_param(params, 'cyclic_volta', require_object=True)
    listMaxMinPeaks = None
    user_data_type_mapping = params.get('data_type_mapping')
    detector = _json_param(params, 'detector')
    dsc_meta_data = _json_param(params, 'dsc_meta_data')
    lcms_uvvis_wavelength = params.get('lcms_uvvis_wavelength')
    lcms_mz_page = params.get('lcms_mz_page')
    lcms_mz_page_data = params.get('lcms_mz_page_data')
    # Client instructions, not descriptions of the file. Absent means absent:
    # nothing is converted, inverted or relabelled unless explicitly asked for.
    transmittance = _as_bool(params.get('transmittance'))
    # `invert_y` asks for the axis to be drawn the other way up. It does not
    # touch the data, so it does not conflict with `transmittance`, which
    # does: converting to %T already puts absorbance bands downward, and a
    # caller wanting them up is asking about the picture, not the numbers.
    #
    # Unlike `transmittance` it is tri-state. A file can already carry the
    # preference (##$CSINVERTY), so "not sent" means "keep what the file
    # says" and only an explicit false may clear it. Collapsing absent into
    # False made an inverted file impossible to un-invert.
    invert_y = _as_tristate(params.get('invert_y'), 'invert_y')
    if (cyclicvolta is not None):
        # The ELN does not guarantee these keys: ViewSpectra.js reads
        # `spectraList?.[curveIdx]` and bails when it is missing. Subscripting
        # them unconditionally made the backend stricter than the contract the
        # frontend honours, so a partial payload was a 500.
        spectraList = cyclicvolta.get('spectraList') or []
        if 0 <= jcamp_idx < len(spectraList):
            spectra = spectraList[jcamp_idx] or {}
            listMaxMinPeaks = spectra.get('list')

    try:
        if select_x and float(select_x) != 0.0 and ref_name != '- - -':
            delta = float(ref_value) - float(select_x)
    except (TypeError, ValueError):
        pass

    return Params({
        'select_x': select_x,
        'ref_name': ref_name,
        'ref_value': ref_value,
        'peaks_str': peaks_str,
        'delta': delta,
        'mass': mass,
        'scan': scan,
        'thres': thres,
        'clear': clear,
        'integration': integration,
        'multiplicity': multiplicity,
        'ext': ext,
        'fname': fname,
        'waveLength': waveLength,
        'list_max_min_peaks': listMaxMinPeaks,
        'cyclicvolta': cyclicvolta,
        'jcamp_idx': jcamp_idx,
        'axesUnits': axesUnits,
        'user_data_type_mapping': user_data_type_mapping,
        'detector': detector,
        'dsc_meta_data': dsc_meta_data,
        'lcms_uvvis_wavelength': lcms_uvvis_wavelength,
        'lcms_mz_page': lcms_mz_page,
        'lcms_mz_page_data': lcms_mz_page_data,
        'transmittance': transmittance,
        'invert_y': invert_y,
    })


def parse_solvent(base):
    if base.ncl in ['1H', '13C']:
        param_ref_name = base.params['ref_name']
        existing_ref_name = base.dic.get('$CSSOLVENTNAME', [''])[0]

        if _apply_solvent_config(base, _solvent_config(base.ncl, param_ref_name)):
            return
        if not _is_placeholder_solvent_name(param_ref_name):
            # an explicit reference outranks the file's, even one with no
            # known solvent ranges (TMS, say): no filtering then
            return
        if _apply_solvent_config(base, _solvent_config(base.ncl, existing_ref_name)):
            return
        if not _is_placeholder_solvent_name(existing_ref_name):
            return

        sn = base.dic.get('.SOLVENTNAME', [''])
        sr = base.dic.get('.SHIFTREFERENCE', [''])
        # a Bruker acqus without SOLVENT leaves these None
        sn = sn if isinstance(sn, str) else (sn or [''])[0] or ''
        sr = sr if isinstance(sr, str) else (sr or [''])[0] or ''
        orig_solv = (sn + sr).lower()
        _apply_solvent_config(
            base,
            _solvent_config(base.ncl, orig_solv),
            overwrite_meta=True,
        )


def reduce_pts(xys):
    num_pts_limit = 4000
    filter_ratio = 0.001
    if xys.shape[0] == 0:
        return xys
    filter_y = filter_ratio * xys[:, 1].max()
    while True:
        if xys.shape[0] < num_pts_limit:
            break
        xys = xys[xys[:, 1] > filter_y]
        filter_y = filter_y * 2
    return xys
