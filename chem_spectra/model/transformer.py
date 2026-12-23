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
from chem_spectra.model.lcms_builder import build_lcms_composer
from chem_spectra.lib.converter.msconvert import MSConverter
from chem_spectra.lib.composer.curve import (
    CurveComposer,
)
from chem_spectra.lib.composer.ms import MSComposer
from chem_spectra.lib.composer.base import BaseComposer     # noqa: F401
from chem_spectra.lib.converter.nmrium.base import NMRiumDataConverter
from chem_spectra.lib.converter.jcamp.data_parse import UnparsableJcampData
from chem_spectra.lib.converter.share import Params, UnconvertibleSpectrum
import numpy as np

from chem_spectra.lib.composer.overlay import (
    Curve, cv_scale_of, cv_state_of, render_overlay, sorption_branch,
)
from chem_spectra.lib.shared.figure import drawing

from chem_spectra.model.concern.property import decorate_sim_property

from chem_spectra.model.upload_routing import (
    refuse_if_bruker_multi_dimensional, search_bag_it_file, search_brucker_binary,
    search_jdx_dir,
)

logger = logging.getLogger(__name__)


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
        lcms_declined = False
        if jbcv.typ == 'LC/MS':
            lcms_cp = build_lcms_composer([tf.name], self.params)
            tf.close()
            if lcms_cp is not None:
                return lcms_cp, lcms_cp, invalid_molfile
            lcms_declined = True
            tf = store_str_in_tmp(self.file.core)
            jbcv = JcampBaseConverter(tf.name, self.params)
            tf.close()
        else:
            tf.close()
        # the curve path: NMR and the rest, and the fallback when a lone LC/MS file did not build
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
        except UnconvertibleSpectrum as err:
            if not lcms_declined:
                raise
            # The file was sent as LC/MS and the LC/MS composer declined it;
            # the curve path's own reason ("reads only as part of an LC/MS
            # dataset") would tell the user to do what they just did.
            raise UnconvertibleSpectrum(
                'this LC/MS file could not be read as an LC/MS dataset, nor '
                f'as a single spectrum: {err}'
            ) from err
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

    def _prepare_combine_files(self, list_file_names, curve_idx):
        """Name the files as listed, check them, and sort them by name.

        Returns the file `jcamp_idx` picks as the active one, or None.
        """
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
        return active_file

    def _convert_combine_files(self):
        """Read every file before anything is drawn (chemotion#712, S-a).

        A file the converter refuses -- no readable x range, a paged block --
        refuses the overlay, and it does so here, before the first curve is
        composed, rather than halfway through the drawing. A file with no
        parsable data is still left out, as before.

        Returns `(file, label, base converter, curve converter)` per usable
        file; the curve converter is None for a mass spectrum, which is
        drawn from the base converter.
        """
        converted = []
        for file in self.multiple_files:
            filename = shorten_label(file.name)
            tf = store_str_in_tmp(file.core)
            try:
                jbcv = JcampBaseConverter(tf.name, self.params)
                if jbcv.typ == 'MS':
                    converted.append((file, filename, jbcv, None))
                    continue
                try:
                    ccv = JcampCurveConverter(jbcv)
                except UnparsableJcampData:
                    # one unusable file should not lose the whole overlay;
                    # if every file is unusable nothing is drawn and the
                    # request is refused
                    logger.warning(
                        'no parsable data in %r; leaving it out of the '
                        'combined image', filename,
                    )
                    continue
                converted.append((file, filename, jbcv, ccv))
            finally:
                # the converters hold what they read; the file is not
                # needed again, and a refusal must not leave it behind
                tf.close()
        return converted

    @drawing(**{'legend.loc': 'upper left'})
    def tf_combine(self, list_file_names=None, extraParams=None):
        if not self.multiple_files:
            return False

        try:
            curve_idx = int(self.params.get('jcamp_idx', 0) or 0)
        except (TypeError, ValueError):
            curve_idx = 0

        xlabel, ylabel = '', ''
        xlabel_set, ylabel_set = [], []

        active_file = self._prepare_combine_files(list_file_names, curve_idx)
        extras = _combine_extras(extraParams)

        converted = self._convert_combine_files()

        curves = []
        cv_mode = False
        active_tcp, active_y_values = None, None
        for file, filename, jbcv, ccv in converted:
            if ccv is None:
                ms_curve = _ms_overlay_curve(jbcv, filename)
                if ms_curve is not None:
                    curves.append(ms_curve)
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
                inverted=bool(ccp.core.draw_y_inverted),
                x_reversed=technique.x_reversed,
            ))

            if file is active_file:
                active_tcp, active_y_values = ccp, y_values
                if technique.cyclic_voltammetry:
                    _activate_cv(ccp, scale, cv_state, curve_idx)

            xlabel, ylabel = _overlay_labels(
                technique, ccp.core.label, xlabel_set, ylabel_set,
            )

        if not xlabel and any(curve.sticks for curve in curves):
            # the MS image's own labels, unless a curve gives some; set after
            # every file is read, so where an MS file sorts does not matter
            xlabel, ylabel = 'X (m/z)', 'Y (Relative Abundance)'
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


def _combine_extras(extraParams):
    """The combine request's `extras` JSON; {} if none or unreadable."""
    extras = {}
    if extraParams:
        try:
            extras = json.loads(extraParams)
        except ValueError:
            extras = {}
    return extras


def _ms_overlay_curve(jbcv, filename):
    """A mass spectrum's curve in an overlay; None without the scan asked for."""
    mscv = JcampMSConverter(jbcv)
    mscp = MSComposer(mscv)
    # The scan the spectrum's own image shows, drawn as sticks
    # as that image draws it: a line through centroided peaks
    # would draw signal between them. Each scan is scaled to its
    # strongest peak (relative abundance, %), the quantity the
    # MS image's axis names; raw counts differ between
    # instruments by orders of magnitude.
    # `scan` is the request's, one for every file in the set; a file with
    # fewer scans, or none decoded, is left out as an unparsable one is
    idx = (mscv.edit_scan or mscv.auto_scan) - 1
    if not mscv.spectra or not 0 <= idx < len(mscv.spectra):
        logger.warning(
            'no scan %d in %r; leaving it out of the combined image',
            idx + 1, filename,
        )
        return None
    scan = mscv.spectra[idx]
    ms_xs, ms_ys = scan[:, 0], scan[:, 1]
    if len(ms_ys) and np.max(ms_ys) > 0:
        ms_ys = 100.0 * ms_ys / np.max(ms_ys)
    return Curve(
        ms_xs, ms_ys, filename, sticks=True,
        x_reversed=mscp._technique().x_reversed,
    )


def _activate_cv(ccp, scale, cv_state, curve_idx):
    """Give the active CV composer its display scale and its max/min pairs."""
    ccp._cv_density_scale = scale
    # the combine endpoint may send the CV state in
    # `extras` alone, and then parse_params left
    # list_max_min_peaks empty
    if not ccp.core.params.get('list_max_min_peaks'):
        spectra_list = cv_state.get('spectraList') or []
        if 0 <= curve_idx < len(spectra_list):
            ccp.core.params = Params({
                **ccp.core.params,
                'list_max_min_peaks':
                    (spectra_list[curve_idx] or {}).get('list'),
            })


def _overlay_labels(technique, core_label, xlabel_set, ylabel_set):
    """The overlay's axis labels after one more curve: its own, or, for CV,
    every distinct CV label read so far."""
    core_label_x = core_label['x']
    core_label_y = core_label['y']
    if technique.cyclic_voltammetry:
        # every distinct CV label; joined at each CV file rather than at the
        # last file, which may be a mass spectrum or unreadable
        if core_label_x not in xlabel_set:
            xlabel_set.append(core_label_x)
        if core_label_y not in ylabel_set:
            ylabel_set.append(core_label_y)
        xlabel = ', '.join(xlabel_set)
        ylabel = ', '.join(ylabel_set)
    elif technique.x_axis == 'chemical_shift':
        xlabel = f"Chemical shift ({core_label_x.lower()})"
        ylabel = f"Intensity ({core_label_y.lower()})"
    else:
        xlabel = f"X ({core_label_x})"
        ylabel = f"Y ({core_label_y})"
    return xlabel, ylabel
