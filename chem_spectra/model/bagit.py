"""An archive upload: every spectrum in a BagIt archive (or a flat zip of
JCAMP files) converted, rendered, and drawn together in one combined image.

The members are read by lib/converter/bagit/members.py; this builds their
composers -- one per spectrum, one LC/MS composer for an LC/MS run -- and
their outputs, as TransformerModel does for a single file.
"""

import base64
import logging

import numpy as np

from chem_spectra.lib.composer.curve import CurveComposer
from chem_spectra.lib.composer.lcms_converter_app import LCMSConverterAppComposer
from chem_spectra.lib.composer.ms import MSComposer
from chem_spectra.lib.composer.overlay import (
    Curve, cv_scale_of, cv_state_of, render_overlay, sorption_branch,
)
from chem_spectra.lib.converter.bagit.members import read_members
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter
from chem_spectra.lib.converter.jcamp.data_parse import UnparsableJcampData
from chem_spectra.lib.converter.jcamp.ms import JcampMSConverter
from chem_spectra.lib.converter.share import parse_params
from chem_spectra.lib.shared.figure import drawing
from chem_spectra.lib.shared.misc import shorten_label
from chem_spectra.model.lcms_builder import append_lcms_group

logger = logging.getLogger(__name__)


class BagItModel:
    def __init__(self, target_dir, params=False, fname=''):
        self.raw_params = params
        self.params = parse_params(params)
        self.archive_entry_stems = []
        if target_dir is None:
            self.data, self.images, self.list_csv, self.combined_image = None, None, None, None
        else:
            ret = self._read(target_dir, fname)
            if ret is None:
                self.data, self.images, self.list_csv, self.combined_image = None, None, None, None
            else:
                self.data, self.images, self.list_csv, self.combined_image = ret

    def _read(self, target_dir, fname):
        members = read_members(target_dir, self.raw_params, self.params)
        if members is None:
            return None

        list_files = []
        list_images = []
        list_csv = []
        list_composer = []
        lcms_paths = []
        archive_stems = []
        # Every member is read before any is composed (chemotion#712, S-a):
        # a member the converter refuses -- no readable x range, a paged
        # block -- refuses the archive here, before any output exists, rather
        # than after the members before it were converted. A member with no
        # parsable data is still skipped.
        converted = []
        for member in members:
            if member.lcms:
                # all chromatogram and MS traces of the run go to one
                # LCMSConverterAppComposer, below
                lcms_paths.append(member.path)
                continue
            base_cv = member.base
            try:
                if base_cv.typ == 'MS':
                    converted.append((member, JcampMSConverter(base_cv)))
                    continue
                try:
                    ccv = JcampCurveConverter(base_cv)
                except UnparsableJcampData:
                    # one unusable member should not fail the whole
                    # archive; the rest still convert
                    logger.warning(
                        'no parsable data in %r inside the archive; '
                        'skipping it', member.path,
                    )
                    continue
                converted.append((member, ccv))
            except KeyError as err:
                print(f"Skip empty JCAMP {member.file_name}: {err}")

        for member, converter in converted:
            base_cv = member.base
            try:
                if base_cv.typ == 'MS':
                    ccp = MSComposer(converter)
                else:
                    ccp = CurveComposer(converter)
            except KeyError as err:
                print(f"Skip empty JCAMP {member.file_name}: {err}")
                continue
            # Carried on the composer rather than in a parallel list:
            # _combine_images filters LC/MS and MS composers out again, so
            # any index-aligned list would silently mislabel the survivors.
            ccp.source_filename = member.file_name
            list_composer.append(ccp)
            list_files.append(ccp.tf_jcamp())
            list_images.append(ccp.tf_img())
            list_csv.append(None if base_cv.typ == 'MS' else ccp.tf_csv())
            archive_stems.append(member.stem)

        append_lcms_group(
            lcms_paths, self.raw_params,
            list_files, list_images, list_csv, list_composer,
            archive_stems=archive_stems,
        )

        self.archive_entry_stems = archive_stems
        self._composers = list_composer

        combined_image = self._combine_images(list_composer)

        return list_files, list_images, list_csv, combined_image

    def get_base64_data(self):
        if self.data is None:
            return None
        list_jcamps = []
        for tf_jcamp in self.data:
            jcamp = base64.b64encode(tf_jcamp.read()).decode("utf-8")
            list_jcamps.append(jcamp)
        return list_jcamps

    @property
    def spc_type(self):
        """Derive the spectrum type label from the contained composers.

        Returns the actual type (e.g. ``'NMR SPECTRUM'``, ``'INFRARED
        SPECTRUM'``, ``'lcms'``) rather than a blanket ``'bagit'``, so
        callers can distinguish NMR / CV / UVVIS / LC-MS BagIt payloads.
        """
        composers = getattr(self, '_composers', None) or []
        if not composers:
            return 'bagit'

        types = set()
        for c in composers:
            if isinstance(c, LCMSConverterAppComposer):
                types.add('lcms')
            elif hasattr(c, 'core'):
                core = c.core
                if getattr(core, 'typ', None) == 'NMR':
                    types.add(getattr(core, 'ncl', 'NMR'))
                else:
                    types.add(getattr(core, 'typ', ''))

        if len(types) == 1:
            return types.pop()
        return 'bagit'

    @drawing()
    def _combine_images(self, list_composer):
        non_lcms_techniques = [
            c for c in list_composer
            if not isinstance(c, LCMSConverterAppComposer)
            and not isinstance(c.core, JcampMSConverter)
        ]
        if len(non_lcms_techniques) <= 1:
            return None
        list_composer = non_lcms_techniques

        # `jcamp_idx` counts the spectra drawn here, LC/MS and MS members
        # already left out
        try:
            active_idx = int(self.params.get('jcamp_idx', 0) or 0)
        except (TypeError, ValueError):
            active_idx = 0

        curves = []
        cv_mode = False
        cv_abs_max = 0.0
        xlabel, ylabel = '', ''
        active_composer, active_y_values = None, None
        for idx, composer in enumerate(list_composer):
            technique = composer._technique()
            # `list_file_names` used to be a parameter here and was never
            # passed, so every BagIt legend read 0, 1, 2 ...
            filename = shorten_label(getattr(composer, 'source_filename', None)) \
                or str(idx)
            xs, ys = composer.core.xs, composer.core.ys
            y_values = ys
            if technique.cyclic_voltammetry:
                scale = cv_scale_of(cv_state_of(composer.core.params))
                if scale != 1.0:
                    y_values = ys * scale
                cv_mode = True
                try:
                    cv_abs_max = max(cv_abs_max, float(np.max(np.abs(y_values))))
                except (TypeError, ValueError):
                    pass
            marker = ''
            if technique.sorption_branches:
                filename, marker = sorption_branch(xs, filename)
            curves.append(Curve(
                xs, y_values, filename, marker=marker,
                inverted=bool(composer.core.draw_y_inverted),
            ))
            if idx == active_idx:
                active_composer, active_y_values = composer, y_values
                if technique.cyclic_voltammetry:
                    composer._cv_density_scale = scale

            # the last member's labels are the image's
            label_x, label_y = composer.core.label['x'], composer.core.label['y']
            if technique.x_axis == 'xrd':
                wave_length = composer.core.params.wave_length
                xlabel = f"X ({label_x}), WL={wave_length['value']} {wave_length['unit']}"
            elif technique.cyclic_voltammetry:
                xlabel = f"{label_x}"
            else:
                xlabel = f"X ({label_x})"
            if technique.cyclic_voltammetry:
                ylabel = f"{label_y}"
            else:
                ylabel = f"Y ({label_y})"

        # The x axis is fitted by matplotlib here, and the CV exponent comes
        # from the data, not from the drawn limits as in /combine_images.
        return render_overlay(
            curves, xlabel, ylabel,
            active=active_composer, active_y_values=active_y_values,
            fit_x=False, cv=cv_mode, cv_abs_max=cv_abs_max,
        )
