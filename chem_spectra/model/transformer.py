import json
import logging
import zipfile
import tempfile
import glob     # noqa: F401
import os

from chem_spectra.lib.shared.buffer import store_str_in_tmp, store_byte_in_tmp
from chem_spectra.lib.converter.jcamp.base import (
    HEADER_BYTES, JcampBaseConverter, header_from_text,
    refuse_if_multi_dimensional,
)
from chem_spectra.lib.shared.misc import shorten_label
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter
from chem_spectra.lib.converter.jcamp.ms import JcampMSConverter
from chem_spectra.lib.converter.cdf.base import CdfBaseConverter
from chem_spectra.lib.converter.cdf.ms import CdfMSConverter
from chem_spectra.lib.converter.fid.base import FidBaseConverter
from chem_spectra.lib.converter.fid.bruker import FidHasBruckerProcessed
from chem_spectra.lib.converter.bagit.base import BagItBaseConverter
from chem_spectra.lib.converter.jcamp.curve import UnconvertibleSpectrum
from chem_spectra.lib.converter.share import is_jcamp_filename
from chem_spectra.lib.converter.bagit.lcms_builder import build_lcms_composer
from chem_spectra.lib.converter.ms import MSConverter
from chem_spectra.lib.composer.curve import (
    CurveComposer, flip_overlay_if_inverted,
)
from chem_spectra.lib.composer.ms import MSComposer
from chem_spectra.lib.composer.base import BaseComposer     # noqa: F401
from chem_spectra.lib.converter.nmrium.base import NMRiumDataConverter
from chem_spectra.lib.converter.jcamp.data_parse import UnparsableJcampData
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import ticker  # noqa: E402

from chem_spectra.model.concern.property import decorate_sim_property

logger = logging.getLogger(__name__)


def find_dir(path, name):
    for root, _, files in os.walk(path):
        if name in files:
            return os.path.join(root)
    return False


def refuse_if_bruker_multi_dimensional(td):
    """Refuse an upload whose Bruker experiment is two- or more-dimensional.

    Bruker writes a multi-dimensional experiment's data to `ser` and a 1D
    one's to `fid`. A 2D experiment can carry a 1D one inside it, e.g. a DOSY
    with its reference proton spectrum in a subdirectory (#250), and the
    `fid` search found that one and converted it, as though the upload were
    1D. So refuse when the `fid` that would be converted lies inside an
    experiment with a `ser`, or when there is a `ser` and no `fid` at all.
    A 1D experiment that merely sits beside a 2D one is still converted.
    """
    top = os.path.realpath(td)
    ser_dirs = sorted(
        os.path.realpath(root) for root, _, files in os.walk(td)
        if 'ser' in files
    )
    if not ser_dirs:
        return
    fid_dir = find_dir(td, 'fid')
    if fid_dir:
        enclosing = None
        d = os.path.realpath(fid_dir)
        while d.startswith(top):
            if d in ser_dirs:
                enclosing = d
                break
            if d == top:
                break
            d = os.path.dirname(d)
        if enclosing is None:
            return
    else:
        enclosing = ser_dirs[0]
    files = os.listdir(enclosing)
    dimensions = 1 + sum(
        f'acqu{n}s' in files for n in range(2, 9))
    where = os.path.relpath(enclosing, top)
    prefix = '' if where == '.' else f'{where}: '
    raise UnconvertibleSpectrum(
        prefix + f'this is a {max(dimensions, 2)}D NMR experiment. ChemSpectra reads '
        'one-dimensional spectra only; open it in NMRium '
        'instead')


def search_brucker_binary(td):
    try:
        has_processed_files = search_processed_file(td)
        target_dir = find_dir(td, 'fid')
        if target_dir:
            return target_dir, has_processed_files
        return False, has_processed_files
    except Exception:  # noqa: E722
        return False, False

def search_processed_file(td):
    try:
        pdata_dir = find_and_get_dir(td, 'pdata')
        for _root, dirs, _ in os.walk(pdata_dir):
            return (len(dirs) > 0)
    except (OSError, TypeError):
        return False

def find_and_get_dir(path, name):
    for root, dirs, _ in os.walk(path):
        if name in dirs:
            return os.path.join(root, name)
    return False

def find_dirs(path, name):
    """Every directory under `path` holding a file called `name`, sorted.

    `find_dir` returns the first and stops, which is right when looking for
    the one `fid` in a Bruker upload. For BagIt it silently decided which of
    several archives to process -- see `search_bag_it_file`.
    """
    found = []
    for root, _, files in os.walk(path):
        if name in files:
            found.append(root)
    return sorted(found)


def search_bag_it_file(td):
    """The single BagIt root in this upload, or False.

    Raises when there is more than one. A BagIt archive is a dataset, so two
    of them in one upload are two datasets; merging them into one attachment
    group would be wrong, and picking one -- which is what happened, whichever
    `os.walk` reached first -- silently discarded the rest. Issue #244, where
    the reporter asked for exactly this: "ELN needs to send feedback / warning
    to user, to ask them to create additional Datasets".
    """
    try:
        roots = find_dirs(td, 'bagit.txt')
    except (OSError, TypeError):
        return False
    if len(roots) > 1:
        raise UnconvertibleSpectrum(
            f'this upload contains {len(roots)} BagIt archives. Each one is a separate '
            'dataset, so they cannot be combined into a single attachment — '
            'please upload them one at a time.')
    return roots[0] if roots else False


def search_jdx_dir(td):
    try:
        def _has_jdx(path):
            try:
                return any(
                    is_jcamp_filename(name)
                    for name in os.listdir(path)
                    if os.path.isfile(os.path.join(path, name))
                )
            except OSError:
                return False

        if _has_jdx(td):
            return td
        subdirs = []
        for entry in os.listdir(td):
            sub = os.path.join(td, entry)
            if os.path.isdir(sub) and _has_jdx(sub):
                subdirs.append(sub)
        return subdirs[0] if len(subdirs) == 1 else False
    except OSError:
        return False
    return False


class TransformerModel:
    def __init__(self, file, molfile=None, params=False, multiple_files=False):
        self.file = file
        self.molfile = molfile
        self.params = params
        self.multiple_files = multiple_files

    def convert2jcamp(self):
        cmpsr, _ = self.to_composer()
        if not cmpsr:
            return False
        if isinstance(cmpsr, BagItBaseConverter):
            return cmpsr
        return cmpsr.tf_jcamp()

    def convert2img(self):
        cmpsr, _ = self.to_composer()
        if not cmpsr:
            return False
        if isinstance(cmpsr, BagItBaseConverter):
            return cmpsr
        return cmpsr.tf_img()

    def convert2jcamp_img(self):
        cmpsr, _ = self.to_composer()
        return self.jcamp_img_of(cmpsr)

    @staticmethod
    def jcamp_img_of(cmpsr):
        """(jcamp, image, csv) for one composer; a BagIt converter comes back
        as the image slot, as callers expect. Not for a list of composers."""
        if not cmpsr:
            return False, False, False
        if isinstance(cmpsr, BagItBaseConverter):
            return False, cmpsr, False
        return cmpsr.tf_jcamp(), cmpsr.tf_img(), cmpsr.tf_csv()

    def to_composer(self):
        is_raw_mzml = self.file.name.split('.')[-1].lower() in ['raw', 'mzml', 'mzxml']     # noqa: E501
        is_cdf = self.file.name.split('.')[-1].lower() in ['cdf']
        is_zip = self.file.name.split('.')[-1].lower() in ['zip']
        is_raw_mzml_by_params = self.params['ext'] in ['raw', 'mzml', 'mzxml']
        is_cdf_by_params = self.params['ext'] in ['cdf']
        is_zip_by_params = self.params['ext'] in ['zip']
        if is_raw_mzml or is_raw_mzml_by_params:
            return self.ms2composer(), False
        if is_cdf or is_cdf_by_params:
            _, cp = self.cdf2cvp()
            return cp, False
        if is_zip or is_zip_by_params:
            _, cp, invalid_molfile = self.zip2cvp()
            return cp, invalid_molfile
        else:
            _, cp, invalid_molfile = self.jcamp2cvp()
            return cp, invalid_molfile

    def to_converter(self):
        is_raw_mzml = self.file.name.split('.')[-1].lower() in ['raw', 'mzml', 'mzxml']     # noqa: E501
        is_cdf = self.file.name.split('.')[-1].lower() in ['cdf']
        is_zip = self.file.name.split('.')[-1].lower() in ['zip']
        is_raw_mzml_by_params = self.params['ext'] in ['raw', 'mzml', 'mzxml']
        is_cdf_by_params = self.params['ext'] in ['cdf']
        is_zip_by_params = self.params['ext'] in ['zip']
        if is_raw_mzml or is_raw_mzml_by_params:
            return self.ms2composer()
        if is_cdf or is_cdf_by_params:
            cv, _ = self.cdf2cvp()
            return cv
        if is_zip or is_zip_by_params:
            cv, _, _ = self.zip2cvp()
            return cv
        else:
            # jcamp2cvp returns (converter, composer, invalid_molfile);
            # unpacking two of them raised ValueError on every JCAMP file
            cv, _, _ = self.jcamp2cvp()
            return cv

    def ms2composer(self):
        mscv = MSConverter(self.file, self.params)
        mscp = MSComposer(mscv)
        return mscp

    def cdf2cvp(self):
        tf = store_byte_in_tmp(self.file.bcore, suffix='.cdf')
        cbcv = CdfBaseConverter(tf.name, self.params)
        tf.close()
        # conversion
        mscv = CdfMSConverter(cbcv)
        mscp = MSComposer(mscv)
        return mscv, mscp

    def zip2cvp(self):
        with tempfile.TemporaryDirectory() as td:
            with store_byte_in_tmp(self.file.bcore, suffix='.zip') as tz:
                with zipfile.ZipFile(tz.name, 'r') as z:
                    # Guard against Zip Slip (directory traversal) attacks.
                    td_real = os.path.realpath(td) + os.sep
                    for member in z.infolist():
                        member_path = os.path.realpath(
                            os.path.join(td, member.filename)
                        )
                        if not member_path.startswith(td_real):
                            return False, False, False
                    z.extractall(td)
            refuse_if_bruker_multi_dimensional(td)
            target_dir, has_processed_files = search_brucker_binary(td)
            if target_dir:
                # NMR data
                if (has_processed_files):
                    return self.zip2cv_with_processed_file(target_dir, self.params, self.file.name)
                fbcv = FidBaseConverter.from_directory(target_dir, self.params, self.file.name)
                if not fbcv:
                    return False, False, False

                isSimulateNMR = False
                if self.params and 'simulatenmr' in self.params:
                    isSimulateNMR = self.params['simulatenmr']
                decorated_jbcv = decorate_sim_property(fbcv, self.molfile, isSimulateNMR)   # noqa: E501
                invalid_molfile = False
                if self.molfile is None:
                    invalid_molfile = True
                if ((type(decorated_jbcv) is dict) and "invalid_molfile" in decorated_jbcv):
                    invalid_molfile = True
                    final_decorated_jbcv = decorated_jbcv['origin_jbcv']
                else:
                    final_decorated_jbcv = decorated_jbcv
                ccv = JcampCurveConverter(final_decorated_jbcv)
                ccp = CurveComposer(ccv)
                return ccv, ccp, invalid_molfile

            is_bagit = search_bag_it_file(td)
            if is_bagit:
                bagcv = BagItBaseConverter(is_bagit, self.params, self.file.name)
                return bagcv, bagcv, False

            jdx_dir = search_jdx_dir(td)
            if jdx_dir:
                bagcv = BagItBaseConverter(jdx_dir, self.params, self.file.name)
                return bagcv, bagcv, False

        return False, False, False

    def zip2cv_with_processed_file(self, target_dir, params, file_name):
        fid_brucker = FidHasBruckerProcessed(target_dir, params, file_name)
        if not fid_brucker:
            return False, False, False

        isSimulateNMR = False
        if params and 'simulatenmr' in params:
            isSimulateNMR = params['simulatenmr']

            
        list_decorated_converters = []
        list_decorated_composers = []

        invalid_molfile = False
        for conv in fid_brucker.data:
            decorated_jbcv = decorate_sim_property(conv, self.molfile, isSimulateNMR)   # noqa: E501
            
            if ((type(decorated_jbcv) is dict) and "invalid_molfile" in decorated_jbcv):
                invalid_molfile = True
                final_decorated_jbcv = decorated_jbcv['origin_jbcv']
            else:
                final_decorated_jbcv = decorated_jbcv
            

        # invalid_molfile = False
        # for conv in fid_brucker.data:
        #     if ((type(decorated_jbcv) is dict) and "invalid_molfile" in decorated_jbcv):
        #         invalid_molfile = True
        #         final_decorated_jbcv = decorated_jbcv['origin_jbcv']
        #     else:
        #         final_decorated_jbcv = decorated_jbcv
        #         final_decorated_jbcv.simu_peaks = decorated_jbcv.simu_peaks

            list_decorated_converters.append(final_decorated_jbcv)
            ccv = JcampCurveConverter(final_decorated_jbcv)
            ccp = CurveComposer(ccv)
            list_decorated_composers.append(ccp)
        return list_decorated_converters, list_decorated_composers, invalid_molfile

    def jcamp2cvp(self):
        tf = store_str_in_tmp(self.file.core)
        jbcv = JcampBaseConverter(tf.name, self.params)
        invalid_molfile = False
        # conversion
        if jbcv.typ == 'MS':
            tf.close()
            mscv = JcampMSConverter(jbcv)
            mscp = MSComposer(mscv)
            return mscv, mscp, invalid_molfile
        if jbcv.typ == 'LC/MS':
            lcms_cp = build_lcms_composer([tf.name], self.params)
            tf.close()
            if lcms_cp is not None:
                return lcms_cp, lcms_cp, invalid_molfile
            tf = store_str_in_tmp(self.file.core)
            jbcv = JcampBaseConverter(tf.name, self.params)
            tf.close()
        else:
            tf.close()
        # NI path (NMR & autres, ou repli si build LCMS seul fichier a échoué)
        isSimulateNMR = False
        if self.params and 'simulatenmr' in self.params:
            isSimulateNMR = self.params['simulatenmr']
        decorated_jbcv = decorate_sim_property(jbcv, self.molfile, isSimulateNMR)   # noqa: E501

        if ((type(decorated_jbcv) is dict) and "invalid_molfile" in decorated_jbcv):
            invalid_molfile = True
            final_decorated_jbcv = decorated_jbcv['origin_jbcv']
        else:
            final_decorated_jbcv = decorated_jbcv

        try:
            ccv = JcampCurveConverter(final_decorated_jbcv)
        except UnparsableJcampData:
            # Same shape as zip2cvp's failure return, so the controllers'
            # existing `if not cmpsr: abort(...)` handles it rather than the
            # exception escaping as a 500.
            logger.warning(
                'no parsable data in %r; treating it as unconvertible',
                getattr(self.file, 'name', None),
            )
            return False, False, invalid_molfile
        ccp = CurveComposer(ccv)
        return ccv, ccp, invalid_molfile

    def tf_predict(self):
        target = json.loads(self.params['predict'])
        r = target.get('output', {}).get('result')
        if not r or not r[0]:
            return False

        tf = store_str_in_tmp(
            json.dumps(target),
            suffix='.json',
        )
        return tf

    def tf_nmrium(self):
        converter = NMRiumDataConverter(self.file)
        if converter.is_2d == True or converter.data is None:
            return None
        ccp = CurveComposer(converter)
        tf_jcamp = ccp.tf_jcamp()
        return tf_jcamp

    def tf_combine(self, list_file_names=None, extraParams=None):  # noqa: C901
        if not self.multiple_files:
            return False

        # rcParams outlive the request, so a value left unset here is
        # whatever the worker's previous image used: tf_img sets 200
        plt.rcParams['figure.figsize'] = [16, 9]
        plt.rcParams['figure.dpi'] = 200
        plt.rcParams['font.size'] = 14
        plt.rcParams['legend.loc'] = 'upper left'
        try:
            curve_idx = int(self.params.get('jcamp_idx', 0) or 0)
        except (TypeError, ValueError):
            curve_idx = 0

        xlabel, ylabel = '', ''
        xlabel_set, ylabel_set = [], []
        dic_x_label, dic_y_label = {}, {}

        cv_mode = False
        cv_abs_max = 0.0
        for idx, file in enumerate(self.multiple_files):
            if (list_file_names is not None) and idx < len(list_file_names):
                file.name = list_file_names[idx]
                self.multiple_files[idx] = file

        # `jcamp_idx` counts files in the order they were sent, which the sort
        # below discards. Held by identity: two uploads may share a name.
        active_file = None
        if 0 <= curve_idx < len(self.multiple_files):
            active_file = self.multiple_files[curve_idx]

        self.multiple_files.sort(key=lambda file: file.name)

        # Before anything is drawn. The converter refuses a 2D file too, but
        # it does so from inside the loop below, after earlier files have
        # already been plotted onto the module-global pyplot figure -- and
        # nothing on the raising path clears it. The curves then stayed on
        # `plt.gca()` and appeared in the *next* image this worker rendered,
        # for a different request, which the ELN stores as that spectrum's
        # attachment image. Asking every file first also saves converting and
        # rendering the members before the one that will be refused.
        for file in self.multiple_files:
            refuse_if_multi_dimensional(
                header_from_text(file.core[:HEADER_BYTES]),
                shorten_label(file.name),
            )

        plotted_any = False
        # one entry per plotted curve: whether its file asks to be drawn the
        # other way up (##$CSINVERTY or the request's `invert_y`)
        inverted = []
        # the x range every curve spans, and whether each reads high -> low
        x_ranges, x_reversed = [], []
        active_tcp, active_y_values = None, None
        for idx, file in enumerate(self.multiple_files):
            tf = store_str_in_tmp(file.core)
            jbcv = JcampBaseConverter(tf.name, self.params)
            filename = shorten_label(file.name)
            if jbcv.typ == 'MS':
                mscv = JcampMSConverter(jbcv)
                mscp = MSComposer(mscv)
                # The scan the spectrum's own image shows, drawn as sticks
                # as that image draws it: a line through centroided peaks
                # would draw signal between them. Each scan is scaled to its
                # strongest peak (relative abundance, %), the quantity the
                # MS image's axis names; raw counts differ between
                # instruments by orders of magnitude.
                scan = mscv.spectra[(mscv.edit_scan or mscv.auto_scan) - 1]
                ms_xs, ms_ys = scan[:, 0], scan[:, 1]
                if len(ms_ys) and np.max(ms_ys) > 0:
                    ms_ys = 100.0 * ms_ys / np.max(ms_ys)
                # the next colour of the cycle the curves take theirs from
                color = plt.gca()._get_lines.get_next_color()
                plt.vlines(ms_xs, 0, ms_ys, colors=color, label=filename)
                if not xlabel:
                    # the MS image's own labels, unless a curve gives some
                    xlabel, ylabel = 'X (m/z)', 'Y (Relative Abundance)'
                plotted_any = True
                inverted.append(False)
                if len(ms_xs):
                    x_ranges.append((np.min(ms_xs), np.max(ms_xs)))
                    x_reversed.append(mscp._technique().x_reversed)
            else:
                try:
                    ccv = JcampCurveConverter(jbcv)
                except UnparsableJcampData:
                    # one unusable file should not lose the whole overlay;
                    # if every file is unusable nothing is plotted and the
                    # controller's `if not tf_combine: abort(400)` fires
                    logger.warning(
                        'no parsable data in %r; leaving it out of the '
                        'combined image', filename,
                    )
                    tf.close()
                    continue
                ccp = CurveComposer(ccv)
                xs, ys = ccp.core.xs, ccp.core.ys
                y_values = ys
                if ccp._technique().cyclic_voltammetry:
                    cv_state = {}
                    if extraParams:
                        try:
                            extras_dict = json.loads(extraParams)
                        except Exception:
                            extras_dict = {}
                        cv_state = (
                            extras_dict.get('cyclicvoltaSt')
                            or extras_dict.get('cyclicvolta')
                            or extras_dict.get('cyclic_volta')
                        ) or {}
                    if not cv_state:
                        cv_state = (
                            ccp.core.params.get('cyclicvoltaSt')
                            or ccp.core.params.get('cyclicvolta')
                            or ccp.core.params.get('cyclic_volta')
                        ) or {}
                    if isinstance(cv_state, str):
                        try:
                            cv_state = json.loads(cv_state)
                        except Exception:
                            cv_state = {}
                    cv_display = cv_state.get('cvDisplay') or {}
                    if isinstance(cv_display, str):
                        try:
                            cv_display = json.loads(cv_display)
                        except Exception:
                            cv_display = {}
                    try:
                        scale = float(cv_display.get('yScaleFactor', 1.0))
                    except Exception:
                        scale = 1.0
                    if scale != 1.0:
                        y_values = ys * scale
                    cv_mode = True
                    try:
                        cv_abs_max = max(cv_abs_max, float(np.max(np.abs(y_values))))
                    except Exception:
                        pass
                marker = ''
                if ccp._technique().sorption_branches:
                    first_x, last_x = xs[0], xs[len(xs)-1]
                    if first_x <= last_x:
                        filename = 'ADSORPTION'
                        marker = '^'
                    else:
                        filename = 'DESORPTION'
                        marker = 'v'
                plt.plot(xs, y_values, label=filename, marker=marker)
                plotted_any = True
                inverted.append(bool(getattr(ccp.core, 'draw_y_inverted', False)))
                if len(xs):
                    x_ranges.append((np.min(xs), np.max(xs)))
                    x_reversed.append(ccp._technique().x_reversed)

                if file is active_file:
                    active_tcp, active_y_values = ccp, y_values
                    if ccp._technique().cyclic_voltammetry:
                        ccp._cv_density_scale = scale
                        # the combine endpoint may send the CV state in
                        # `extras` alone, and then parse_params left
                        # list_max_min_peaks empty
                        if not ccp.core.params.get('list_max_min_peaks'):
                            spectra_list = cv_state.get('spectraList') or []
                            if 0 <= curve_idx < len(spectra_list):
                                ccp.core.params['list_max_min_peaks'] = \
                                    (spectra_list[curve_idx] or {}).get('list')

                # PLOT label
                core_label_x = ccp.core.label['x']
                core_label_y = ccp.core.label['y']
                if ccp._technique().cyclic_voltammetry:
                    if core_label_x not in dic_x_label:
                        xlabel_set.append(core_label_x)
                        dic_x_label[core_label_x] = 1
                    if core_label_y not in dic_y_label:
                        ylabel_set.append(core_label_y)
                        dic_y_label[core_label_y] = 1
                    if (idx == len(self.multiple_files) - 1):
                        xlabel = ', '.join(xlabel_set)
                        ylabel = ', '.join(ylabel_set)
                elif ccp._technique().x_axis == 'chemical_shift':
                    xlabel = f"Chemical shift ({core_label_x.lower()})"
                    ylabel = f"Intensity ({core_label_y.lower()})"
                else:
                    xlabel = f"X ({core_label_x})"
                    ylabel = f"Y ({core_label_y})"

            tf.close()

        # One x range for every curve, read high -> low only when every
        # curve does. Set explicitly so the overlays drawn next cannot
        # widen it.
        if x_ranges:
            x_min = min(lo for lo, _ in x_ranges)
            x_max = max(hi for _, hi in x_ranges)
            if all(x_reversed):
                plt.xlim(x_max, x_min)
            else:
                plt.xlim(x_min, x_max)

        if active_tcp is not None:
            # A figure has one y axis and flip_overlay_if_inverted turns it
            # only when every curve asks. When it stays upright, the active
            # spectrum is drawn upright too: its markers and labels follow
            # draw_y_inverted, and would otherwise point into its peaks.
            core = active_tcp.core
            was_inverted = getattr(core, 'draw_y_inverted', False)
            if not all(inverted):
                core.draw_y_inverted = False
            try:
                y_boundary_min, y_boundary_max = active_tcp.plot_overlays(
                    plt, active_y_values, adjust_xlim=False,
                )
                ymin, ymax = plt.gca().get_ylim()
                plt.ylim(min(ymin, y_boundary_min), max(ymax, y_boundary_max))
            except Exception:
                logger.exception(
                    'tf_combine: failed to draw overlays for the active spectrum'
                )
            finally:
                core.draw_y_inverted = was_inverted

        plt.xlabel(xlabel, fontsize=18)
        plt.ylabel(ylabel, fontsize=18)
        ax = plt.gca()
        if flip_overlay_if_inverted(ax, inverted):
            logger.info(
                'overlay mixes inverted and upright spectra; drawing it '
                'upright',
            )
        if cv_mode:
            ymin, ymax = ax.get_ylim()
            cv_abs_max = max(abs(ymin), abs(ymax))
            
        if cv_mode and cv_abs_max > 0:
            exp = int(np.floor(np.log10(cv_abs_max))) if cv_abs_max > 0 else 0
            base = (10.0 ** exp) if exp != 0 else 1.0
            ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, _:
                f"{(y / base):.3g}"
            ))
            ax.yaxis.get_offset_text().set_visible(False)
            if exp != 0:
                ax.text(
                    0.0, 1,
                    rf"$\times 10^{{{int(exp)}}}$",
                    transform=ax.transAxes,
                    ha='left', va='bottom',
                    fontsize=14,
                    clip_on=False
                )
        if not plotted_any:
            # every file was unusable; an empty image would look like a
            # successful overlay of nothing. Returning False lets the
            # controller's `if not tf_combine: abort(400)` reject it.
            logger.warning('no usable spectra to combine; rejecting the request')
            plt.clf()
            plt.cla()
            return False
        plt.grid(False)
        plt.legend()
        tf_img = tempfile.NamedTemporaryFile(suffix='.png')
        plt.savefig(tf_img, format='png')
        tf_img.seek(0)
        plt.clf()
        plt.cla()
        return tf_img
