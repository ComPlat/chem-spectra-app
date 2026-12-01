import json
from dataclasses import dataclass, field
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
from chem_spectra.model.bagit import BagItModel
from chem_spectra.lib.converter.jcamp.curve import UnconvertibleSpectrum
from chem_spectra.lib.converter.share import is_jcamp_filename
from chem_spectra.model.lcms_builder import build_lcms_composer
from chem_spectra.lib.converter.msconvert import MSConverter
from chem_spectra.lib.composer.curve import (
    CurveComposer,
)
from chem_spectra.lib.composer.ms import MSComposer
from chem_spectra.lib.composer.base import BaseComposer     # noqa: F401
from chem_spectra.lib.converter.nmrium.base import NMRiumDataConverter
from chem_spectra.lib.converter.jcamp.data_parse import UnparsableJcampData
import numpy as np

from chem_spectra.lib.composer.overlay import (
    Curve, cv_scale_of, cv_state_of, render_overlay, sorption_branch,
)
from chem_spectra.lib.shared.figure import drawing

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


@dataclass
class Conversion:
    """What an upload converts to, in one shape whatever its path.

    `composers` holds one per spectrum and `converters` their cores, in the
    same order; both are empty when nothing converted. An archive upload is
    `archive` instead: its members' outputs and combined image are built
    there. `sequence` marks the path that answers several spectra (a
    processed Bruker upload), even when it found only one, since the answer
    is shaped differently from a single spectrum's.
    """
    composers: list = field(default_factory=list)
    converters: list = field(default_factory=list)
    invalid_molfile: bool = False
    archive: BagItModel | None = None
    sequence: bool = False

    def __bool__(self):
        return bool(self.composers) or self.archive is not None


class TransformerModel:
    def __init__(self, file, molfile=None, params=False, multiple_files=False):
        self.file = file
        self.molfile = molfile
        self.params = params
        self.multiple_files = multiple_files

    def convert(self):
        """The upload converted, in one shape whatever its path: see
        `Conversion`. Each call converts anew."""
        path = self._path()
        if path == 'ms':
            composer = self.ms2composer()
            return Conversion([composer], [composer.core])
        if path == 'cdf':
            converter, composer = self.cdf2cvp()
            return Conversion([composer], [converter])
        converters, composers, invalid_molfile = (
            self.zip2cvp() if path == 'zip' else self.jcamp2cvp())
        if isinstance(composers, BagItModel):
            return Conversion([], [], invalid_molfile, archive=composers)
        if isinstance(composers, list):
            return Conversion(composers, converters, invalid_molfile,
                              sequence=True)
        if not composers:
            return Conversion([], [], invalid_molfile)
        return Conversion([composers], [converters], invalid_molfile)

    def _path(self):
        """Which reader the upload takes, by its extension or the request's
        `ext`: 'ms' (RAW, mzML, mzXML via msconvert), 'cdf', 'zip' or 'jcamp'."""
        ext = self.file.name.split('.')[-1].lower()
        requested = self.params['ext']
        if ext in ('raw', 'mzml', 'mzxml') or requested in ('raw', 'mzml', 'mzxml'):
            return 'ms'
        if ext == 'cdf' or requested == 'cdf':
            return 'cdf'
        if ext == 'zip' or requested == 'zip':
            return 'zip'
        return 'jcamp'

    # The shapes below predate `convert()` and are kept for the tests that
    # read them; the controllers use `convert()`.

    def to_composer(self):
        """(composer, invalid_molfile): one composer, a list of them, the
        archive model, or False."""
        conversion = self.convert()
        if conversion.archive is not None:
            return conversion.archive, conversion.invalid_molfile
        if conversion.sequence:
            return conversion.composers, conversion.invalid_molfile
        return (conversion.composers[0] if conversion.composers else False,
                conversion.invalid_molfile)

    def to_converter(self):
        """The converter, a list of them, the archive model, or False. For
        RAW and mzML, the composer, as it always was."""
        if self._path() == 'ms':
            return self.ms2composer()
        conversion = self.convert()
        if conversion.archive is not None:
            return conversion.archive
        if conversion.sequence:
            return conversion.converters
        return conversion.converters[0] if conversion.converters else False

    def convert2jcamp(self):
        cmpsr, _ = self.to_composer()
        if not cmpsr:
            return False
        if isinstance(cmpsr, BagItModel):
            return cmpsr
        return cmpsr.tf_jcamp()

    def convert2img(self):
        cmpsr, _ = self.to_composer()
        if not cmpsr:
            return False
        if isinstance(cmpsr, BagItModel):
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
        if isinstance(cmpsr, BagItModel):
            return False, cmpsr, False
        return cmpsr.tf_jcamp(), cmpsr.tf_img(), cmpsr.tf_csv()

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
                bagcv = BagItModel(is_bagit, self.params, self.file.name)
                return bagcv, bagcv, False

            jdx_dir = search_jdx_dir(td)
            if jdx_dir:
                bagcv = BagItModel(jdx_dir, self.params, self.file.name)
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

    @drawing(**{'legend.loc': 'upper left'})
    def tf_combine(self, list_file_names=None, extraParams=None):  # noqa: C901
        if not self.multiple_files:
            return False

        try:
            curve_idx = int(self.params.get('jcamp_idx', 0) or 0)
        except (TypeError, ValueError):
            curve_idx = 0

        xlabel, ylabel = '', ''
        xlabel_set, ylabel_set = [], []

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
        # only from inside the loop below, after the members before it have
        # been converted. Asking every file first saves that work. (When
        # images were drawn with pyplot, curves drawn before a refusal also
        # outlived it and appeared in the worker's next image.)
        for file in self.multiple_files:
            refuse_if_multi_dimensional(
                header_from_text(file.core[:HEADER_BYTES]),
                shorten_label(file.name),
            )

        extras = {}
        if extraParams:
            try:
                extras = json.loads(extraParams)
            except Exception:
                extras = {}

        curves = []
        cv_mode = False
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
                curves.append(Curve(
                    ms_xs, ms_ys, filename, sticks=True,
                    x_reversed=mscp._technique().x_reversed,
                ))
                if not xlabel:
                    # the MS image's own labels, unless a curve gives some
                    xlabel, ylabel = 'X (m/z)', 'Y (Relative Abundance)'
                tf.close()
                continue
            try:
                ccv = JcampCurveConverter(jbcv)
            except UnparsableJcampData:
                # one unusable file should not lose the whole overlay; if
                # every file is unusable nothing is drawn and the request
                # is refused
                logger.warning(
                    'no parsable data in %r; leaving it out of the '
                    'combined image', filename,
                )
                tf.close()
                continue
            ccp = CurveComposer(ccv)
            technique = ccp._technique()
            xs, ys = ccp.core.xs, ccp.core.ys
            y_values = ys
            if technique.cyclic_voltammetry:
                cv_state = cv_state_of(extras, ccp.core.params)
                scale = cv_scale_of(cv_state)
                if scale != 1.0:
                    y_values = ys * scale
                cv_mode = True
            marker = ''
            if technique.sorption_branches:
                filename, marker = sorption_branch(xs, filename)
            curves.append(Curve(
                xs, y_values, filename, marker=marker,
                inverted=bool(getattr(ccp.core, 'draw_y_inverted', False)),
                x_reversed=technique.x_reversed,
            ))

            if file is active_file:
                active_tcp, active_y_values = ccp, y_values
                if technique.cyclic_voltammetry:
                    ccp._cv_density_scale = scale
                    # the combine endpoint may send the CV state in
                    # `extras` alone, and then parse_params left
                    # list_max_min_peaks empty
                    if not ccp.core.params.get('list_max_min_peaks'):
                        spectra_list = cv_state.get('spectraList') or []
                        if 0 <= curve_idx < len(spectra_list):
                            ccp.core.params['list_max_min_peaks'] = \
                                (spectra_list[curve_idx] or {}).get('list')

            core_label_x = ccp.core.label['x']
            core_label_y = ccp.core.label['y']
            if technique.cyclic_voltammetry:
                # every distinct CV label, set once the last file is read
                if core_label_x not in xlabel_set:
                    xlabel_set.append(core_label_x)
                if core_label_y not in ylabel_set:
                    ylabel_set.append(core_label_y)
                if (idx == len(self.multiple_files) - 1):
                    xlabel = ', '.join(xlabel_set)
                    ylabel = ', '.join(ylabel_set)
            elif technique.x_axis == 'chemical_shift':
                xlabel = f"Chemical shift ({core_label_x.lower()})"
                ylabel = f"Intensity ({core_label_y.lower()})"
            else:
                xlabel = f"X ({core_label_x})"
                ylabel = f"Y ({core_label_y})"
            tf.close()

        if not curves:
            # every file was unusable; an empty image would look like a
            # successful overlay of nothing. False refuses the request.
            logger.warning('no usable spectra to combine; rejecting the request')
            return False
        # The CV exponent comes from the drawn y limits, overlays included.
        return render_overlay(
            curves, xlabel, ylabel,
            active=active_tcp, active_y_values=active_y_values,
            fit_x=True, cv=cv_mode, cv_abs_max=None, grid=False,
        )
