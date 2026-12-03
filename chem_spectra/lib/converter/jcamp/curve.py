import json
import logging
import os

import numpy as np

from chem_spectra.lib.converter.jcamp.file_tables import FileTablesMixin
from chem_spectra.lib.converter.jcamp.peaks import PeaksMixin
from chem_spectra.lib.converter.jcamp.units import UnitsMixin
from chem_spectra.lib.converter.datatable import DatatableModel
from chem_spectra.lib.shared.calc import (to_float)
from chem_spectra.lib.converter.jcamp.data_parse import (
    UnparsableJcampData, refuse_if_point_count_disagrees,
)
from chem_spectra.lib.converter.jcamp.techniques import technique_for
# defined in share, re-exported here: the app's error handler
# (chem_spectra/__init__.py), transformer.py and the tests all import it
# from this module, which is where most of the raises are
from chem_spectra.lib.converter.share import UnconvertibleSpectrum  # noqa: F401


logger = logging.getLogger(__name__)

data_type_json = os.path.join(os.path.dirname(__file__), 'data_type.json')


class JcampCurveConverter(UnitsMixin, PeaksMixin, FileTablesMixin):
    """Reads a JCAMP file for any technique dispatched by its descriptor.

    Formerly JcampNIConverter, where NI meant "NMR & IR" -- the two
    techniques it handled when it was written. It now covers every technique
    in SPECTRUM_TECHNIQUES except mass spectrometry, which has its own
    converter and composer; "Curve" says so (docs/architecture.md §7).
    MS is a technique too and is deliberately NOT handled here. #297
    measured the overlap between the two composers and declined to unify
    them -- 2 of 27 shared base methods, tf_img 21 lines against 296 --
    so this is a permanent exception rather than a pending one. The
    descriptor registry in techniques.py does cover MS.
    """

    def __init__(self, base):
        self.base = base
        self.params = base.params
        self.datatypes = base.datatypes
        self.datatype = base.datatype
        self.dataclass = base.dataclass
        self.data_format = base.data_format
        self.typ = base.typ
        # The block holding the measurement, chosen in JcampBaseConverter by
        # file order. Everything that used to index a merged list by
        # `target_idx` now asks this block directly.
        self.target = base.target
        self.dic = base.dic
        self.data = self._block_ys(base.data)
        if self.data is None:
            # nmrglue read the file but found no data array. Raising something
            # named lets jcamp2cvp turn it into the same "could not convert"
            # result any other unusable file produces, rather than an
            # AttributeError out of the request.
            raise UnparsableJcampData(
                'no data array could be parsed from this JCAMP file'
            )
        refuse_if_point_count_disagrees(self.target, base.data)
        self.title = base.title
        # the descriptor travels with the flags it backs; without it the
        # composer falls back to UNKNOWN_TECHNIQUE and draws every technique
        # with the generic-curve defaults
        self.technique = getattr(base, 'technique', None) or technique_for(self.typ)
        self.ncl = base.ncl
        self.solv_peaks = base.solv_peaks
        # - - - - - - - - - - -
        self.fname = base.fname
        # set by _to_transmittance *this run*, read by _set_label: only a
        # conversion we performed may rename the unit.
        self.converted_to_transmittance = False
        # ...whereas the record says the data *is* transmittance, whoever
        # converted it and whenever. A file we composed earlier already
        # carries it, and recomposing must not throw that away.
        self.transmittance_recorded = self._declared_flag('$CSTRANSMITTANCE')
        # A drawing instruction, carried to the composer and written into the
        # composed file as ##$CSINVERTY. It never reaches self.ys: inversion
        # is a viewport concern, and `max(y) - y` on the stored array destroys
        # the baseline, skews the area-under-curve integration and travels
        # into every downstream consumer of the exported JCAMP.
        #
        # Display only, so nothing computed from the data follows it: peak
        # picking, integration and the peak tables all run on self.ys, and
        # whether peaks are maxima or dips is decided by what the y axis
        # measures (see _peaks_point_down), never by this flag.
        #
        # Set by the request *or* by the file's own record. Without the second
        # half the flag is write-only: every pass through this app recomposes,
        # and a recompose carries no `invert_y`, so the record written on one
        # request is dropped on the next. Overriding works both ways:
        # `invert_y` is None when not sent, and an explicit False clears it.
        requested = base.params.get('invert_y')
        self.draw_y_inverted = (self._declared_flag('$CSINVERTY')
                                if requested is None else bool(requested))
        self.block_count = self._count_block()
        self.threshold = self.technique.threshold
        self.obs_freq = self._set_obs_freq()
        self.x_unit = self._set_x_unit()
        self.ys = self._read_ys()
        # after _read_ys, which is where a conversion happens
        self.peaks_point_down = self._peaks_point_down()
        # The fraction the picker actually used. NOT written to
        # ##$CSTHRESHOLD: that record carries the technique's own value, and
        # its meaning would otherwise depend on a polarity the file does not
        # record -- 0.07 would mean "maxima above 7%" for one infrared file
        # and "dips below 93%" for another. react-spectra-editor reads the
        # record only in extrFeaturesMs, for the MS and LC/MS layouts; every
        # other layout computes its own thresRef from the peak table.
        self.peak_threshold = self._peak_threshold()
        self.xs = self._read_xs(base)
        self._check_cylic_volta_shifted_info()

        self.factor = self._set_factor(base)
        self._set_first_last_xs()
        self.clear = self._refresh_solvent()
        self.boundary = self._find_boundary()
        self.label = self._set_label()
        self.simu_peaks = base.simu_peaks
        self.auto_peaks = None
        self.edit_peaks = None
        self.itg_table = []
        self.mpy_itg_table = []
        self.mpy_pks_table = []
        self.max_min_peaks_table = []
        self.datatable = self._set_datatable()
        self._read_peak_from_file()
        self._read_integration_from_file()
        self._read_multiplicity_from_file()
        self._read_voltammetry_data_from_file()

    def _read_user_data_type_mapping(self):
        user_dt_mapping = self.params.get('user_data_type_mapping')
        if user_dt_mapping == '' or user_dt_mapping is None:
            return ''
        else:
            return json.loads(user_dt_mapping)['datatypes']

    @staticmethod
    def _block_pairs(data):
        """(x, y) columns if the block holds coordinate pairs, else None.

        `(XY..XY)`, XYPOINTS and PEAKTABLE all come back as `(1, N, 2)`. The
        app used to discard nmrglue's parse of these and re-read the raw text
        itself via `XYDATA_OLD`; nmrglue's own parse is byte-identical on the
        XRD fixtures and handles indented and signed lines the app's did not.

        A coordinate table may be wider than two columns: since nmrglue
        `0aa0aa7` an `(XYW..XYW)` table keeps its third column, the peak
        width, so `CHI-224_10.jdx`'s peak table reads `(1, 55, 3)` where it
        read `(1, 55, 2)`, X and Y unchanged. The first two columns are read.
        No fixture's target block is such a table; this is so that the first
        one does not arrive as a three-dimensional y series.

        Only the three-dimensional `(1, N, k)` shape that coordinate tables
        come back as. A plain two-dimensional array is taken only when it is
        exactly two columns wide: the FID path hands its processed data
        through here too, and a multi-dimensional Bruker dataset, processed
        to `(increments, points)`, is no list of pairs -- reading its first
        two columns as x and y would draw a curve that means nothing.
        """
        if isinstance(data, dict) or data is None:
            return None
        if data.ndim == 3 and data.shape[0] == 1 and data.shape[2] >= 2:
            return data[0][:, :2].T
        if data.ndim == 2 and data.shape[1] == 2:
            return data.T
        return None

    @classmethod
    def _block_ys(cls, data):
        """The target block's own y series.

        `getdataarray` gives NTUPLES as {'real': [page, ...]}. Read per block
        those are this block's pages, so the first is the one wanted -- where
        the flat read returned every block's pages in one list and `target_idx`
        had to pick among them.
        """
        if isinstance(data, dict):
            pages = data.get('real') or []
            return pages[0] if len(pages) else None
        pairs = cls._block_pairs(data)
        if pairs is not None:
            return pairs[1]
        return data

    # Which block the surviving `self.dic[...][0]` reads come from, since the
    # merged dict no longer says:
    #
    #   BLOCKS            the LINK wrapper -- it is the only block that has one
    #   XFACTOR/YFACTOR   the FIRST block declaring them. For an NMR LINK file
    #   FACTOR            that is the FID, which is deliberate: factor.x for
    #                     1H.dx is 0.0001248, the FID's, and the output
    #                     encoding has always used it. Reading the target
    #                     block's own factor here would change every NMR
    #                     output, which is a separate decision from this
    #                     migration.
    #   $SFO1             a fallback for .OBSERVEFREQUENCY, file-wide
    #   $CSSOLVENT*       written by this app, never read from a second block
    #
    # Everything that describes the measurement -- FIRST, LAST, FIRSTX, LASTX,
    # XUNITS, YUNITS, UNITS, .OBSERVEFREQUENCY, $OFFSET -- now comes from
    # self.target instead.

    def _declared_flag(self, record):
        """Whether the target block declares `record` true.

        Asked of the block, not of flat_ldrs(): this app writes these records
        itself, into the block it composes, and a decision names a block.
        """
        values = self.target.ldrs(record) if self.target else []
        return any(str(v).strip().lower() == 'true' for v in values)

    def _count_block(self):
        count = 1
        try:
            count = int(self.dic['BLOCKS'][0])
        except (KeyError, IndexError, TypeError, ValueError):
            pass

        return count

    PAGED_NTUPLES_REASON = (
        'this is a paged NTUPLES block (##PAGE=), which ChemSpectra reads '
        'only as part of an LC/MS dataset, not on its own'
    )

    def _is_paged_ntuples(self):
        """Whether the target block is an NTUPLES table read page by page."""
        target = self.target
        return (target is not None and 'NTUPLES' in target.dataclass
                and target.has('PAGE'))

    def _read_xs(self, base):  # TBD
        pairs = self._block_pairs(base.data)
        if pairs is not None:
            if self._is_paged_ntuples():
                # A paged table whose pages are coordinate lists: an LC-UV
                # chromatogram, one (XY..XY) trace per wavelength. Read per
                # block, nmrglue gives the first page as pairs, so an x axis
                # is there -- but drawing that page as the spectrum would drop
                # every other wavelength without a word. On the flat read this
                # was refused only because no x range could be built; here it
                # has to be refused for what it is. An NMR NTUPLES block has
                # pages too, but they come back as a page dict, not as pairs,
                # so it never reaches this branch.
                raise UnconvertibleSpectrum(self.PAGED_NTUPLES_REASON)
            return pairs[0]

        # Trap A. FIRST/LAST are in Hz and are divided by the observe frequency
        # here; FIRSTX/LASTX are already in the axis unit and are not. Whether
        # the Hz->ppm conversion has happened is therefore a property of which
        # reading succeeded, and the final division below must not repeat it.
        #
        # This used to be arranged by accident: `_set_x_unit` read UNITS[0],
        # the FID block's SECONDS, so `x_unit == 'HZ'` was false and the second
        # division was skipped. Reading the target block gives the honest HZ,
        # so the rule is explicit: each reading says whether it converted.
        #
        # Each reading yields both ends or nothing, so a record that gives one
        # end and fails on the other cannot leave a half range behind.
        def first_last_shifted():
            obs_freq = self.obs_freq
            shift = float(self.target.ldr('$OFFSET'))
            beg = float(
                self.target.ldr('FIRST').replace(' ', '').split(',')[0]
            ) / obs_freq
            end = float(
                self.target.ldr('LAST').replace(' ', '').split(',')[0]
            ) / obs_freq
            shift = beg - shift
            return beg - shift, end - shift, True

        def first_last():  # MNova
            obs_freq = self.obs_freq
            beg = float(
                self.target.ldr('FIRST').replace(' ', '').split(',')[0]
            ) / obs_freq
            end = float(
                self.target.ldr('LAST').replace(' ', '').split(',')[0]
            ) / obs_freq
            return beg, end, True

        def firstx_lastx():
            return (to_float(self.target.ldr('FIRSTX')),
                    to_float(self.target.ldr('LASTX')), False)

        beg_pt = end_pt = None
        already_in_axis_units = False
        for reading in (first_last_shifted, first_last, firstx_lastx):
            try:
                beg_pt, end_pt, already_in_axis_units = reading()
                break
            except (AttributeError, TypeError, ValueError, ZeroDivisionError):
                continue

        # None of the readings found both ends of the axis. Building it anyway
        # failed on `None + delta` with a 500; say why instead. Whether the
        # block is a paged NTUPLES table is asked of the target block itself,
        # not of every block in the file: a LINK file whose FID is paged says
        # nothing about the spectrum beside it.
        if beg_pt is None or end_pt is None:
            if self._is_paged_ntuples():
                raise UnconvertibleSpectrum(self.PAGED_NTUPLES_REASON)
            raise UnconvertibleSpectrum(
                'the x range of this block could not be read from its '
                'FIRSTX/LASTX or FIRST/LAST records'
            )

        # Store the points the way the technique is conventionally drawn.
        # Which way that is comes from `x_reversed`; whether it may be
        # normalised at all comes from `store_in_drawn_order`, because for
        # some techniques the traversal order is data (see the registry).
        #
        # This used to ask `em_wave` for both, which is a header-shape
        # grouping and says nothing about an axis. Written for INFRARED
        # alone in 2019 (40da642), it grew to the grouping when Raman joined
        # it (af68fdd), and swept UV-Vis in when UV/VIS was first recognised
        # (387083a -- a commit about identifiers, thresholds and bin counts).
        # UV-Vis ascends by convention, so the grouping stored it backwards.
        if (self.technique.store_in_drawn_order
                and beg_pt is not None and end_pt is not None
                and beg_pt != end_pt
                and (beg_pt > end_pt) != self.technique.x_reversed):
            beg_pt, end_pt = end_pt, beg_pt
            self.ys = self.ys[::-1]

        num_pt = self.ys.shape[0]
        
        x = np.linspace(
            beg_pt + self.params['delta'],
            end_pt + self.params['delta'],
            num=num_pt,
            endpoint=True
        )

        if self.x_unit == 'HZ' and not already_in_axis_units:
            x = x / self.obs_freq

        return x

    def _read_ys(self):
        """Apply the client's processing instructions, and nothing else.

        Nothing here is inferred. Until #296's predecessor this method guessed
        from the data's shape whether an infrared spectrum was absorbance and
        mirrored it silently, while the label was decided separately from the
        declared units -- so the two could, and did, disagree. Both decisions
        now belong to whoever supplies the file.
        """
        ys = self.data
        if ys is None:
            return ys

        if self.params.get('transmittance'):
            ys = self._to_transmittance(ys)

        return ys

    def _find_boundary(self):
        return {
            'x': {
                'max': self.xs.max(),
                'min': self.xs.min(),
            },
            'y': {
                'max': self.ys.max(),
                'min': self.ys.min(),
            },
        }

    def _set_label(self):
        declared = self._declared_units()
        x, y = declared['x'] or 'PPM', declared['y'] or 'ARBITRARY'
        target = {
            'x': 'PPM' if x.upper() == 'HZ' else x,
            # Bruker LINK files already arrive space-stripped, so this
            # compared the squeezed spelling. Now that the triple keeps its
            # spaces, the comparison has to do the squeezing itself or
            # Mnova's `ARBITRARY UNITS` stops matching and the two sources
            # label the same quantity differently again.
            'y': ('ARBITRARY' if y.upper().replace(' ', '') == 'ARBITRARYUNITS'
                  else y),
        }

        if self.technique.x_axis == 'xrd':
            target['x'] = '2Theta'
            
        if 'axesUnits' in self.params and self.params['axesUnits'] is not None:
          axesUnits = self.params['axesUnits']
          xUnit, yUnit = axesUnits['xUnit'], axesUnits['yUnit']
          if xUnit != '':
            target['x'] = xUnit
          if yUnit != '':
            target['y'] = yUnit

        # A conversion is a fact, so it outranks axesUnits, which is a
        # preference -- whether it happened on this request or on an earlier
        # one that left ##$CSTRANSMITTANCE behind. Checking only this run let
        # a recompose label %T data with the caller's absorbance unit while
        # still writing the record.
        if self.converted_to_transmittance or self.transmittance_recorded:
            target['y'] = '% TRANSMITTANCE'

        return target

    def _set_obs_freq(self):
        obs_freq = None
        try:
            obs_freq = float(self.target.ldr('.OBSERVEFREQUENCY'))
        except (AttributeError, TypeError, ValueError):
            try:
                obs_freq = float(self.dic['.OBSERVEFREQUENCY'][0])
            except (KeyError, IndexError, TypeError, ValueError):
                pass
        try:
            if obs_freq is None:
                obs_freq = float(self.dic['$SFO1'][0])
        except (KeyError, IndexError, TypeError, ValueError):
            pass

        return obs_freq

    def _set_factor(self, base):
        factor = {
            'x': 1.0,
            'y': 1.0,
        }

        if (self.data_format and self.data_format == '(XY..XY)'):
            return factor

        def read(record, position):
            # Each axis on its own: its XFACTOR / YFACTOR record, else its
            # place in a combined FACTOR record, else 1. Read as a pair, a
            # missing YFACTOR also threw away a readable XFACTOR.
            try:
                return to_float(self.dic[record][0])
            except (KeyError, IndexError, TypeError, ValueError):
                pass
            try:
                return to_float(self.dic['FACTOR'][0].split(',')[position])
            except (AttributeError, KeyError, IndexError, TypeError, ValueError):
                return 1.0

        factor = {'x': read('XFACTOR', 0), 'y': read('YFACTOR', 1)}

        if factor['y'] == 1.0 and not isinstance(self.base.data, dict):
            factor['y'] = self.data.max() / 1000000.0

        return factor


    # Half-width of the widest deuterated-solvent multiplet, in Hz: the 13C
    # septets of DMSO-d6, methanol-d4 and acetonitrile-d3 reach +-64 Hz
    # (3 x J(C,D) ~ 21 Hz). In Hz, not ppm, because the spread in ppm
    # depends on the spectrometer.
    SOLVENT_MULTIPLET_HALF_WIDTH_HZ = 75.0

    def _set_datatable(self):
        y_factor = self.factor and self.factor['y']
        y_factor = y_factor or 1.0
        if (self.data_format and self.data_format == '(XY..XY)'):
            return DatatableModel().encode(
                self.ys,
                y_factor,
                self.xs,
                True
            )
        return DatatableModel().encode(
            self.ys,
            y_factor
        )


    #     if self.ncl == '13C' and len(self.mpy_itg_table) == 0 and len(self.mpy_pks_table) == 0:
    #         self.__add_13C_mpy_programmatically()

    # def __add_13C_mpy_programmatically(self):
    #     num_edit_peaks = len(self.edit_peaks['x'])
    #     if num_edit_peaks > 50:
    #         return

    #     str_mpy_itg = ''
    #     for idx in range(num_edit_peaks):
    #         str_mpy_itg += '({}, {}, {}, {}, 1.0, {}, s, {})\n'.format(
    #             idx + 1,
    #             self.edit_peaks['x'][idx] - 1.0,
    #             self.edit_peaks['x'][idx] + 1.0,
    #             self.edit_peaks['x'][idx],
    #             idx + 1,
    #             'ABCDEFGHIJKLMNOPQRSTUVWXYZ'[idx%26]
    #         )
    #     if str_mpy_itg:
    #         self.mpy_itg_table = [str_mpy_itg]

    #     str_mpy_pks = ''
    #     for idx in range(num_edit_peaks):
    #         str_mpy_pks += '({}, {}, {})\n'.format(
    #             idx + 1,
    #             self.edit_peaks['x'][idx],
    #             self.edit_peaks['y'][idx]
    #         )
    #     if str_mpy_pks:
    #         self.mpy_pks_table = [str_mpy_pks]

    def _set_first_last_xs(self):
        self.first_x = self.xs[0]
        self.last_x = self.xs[-1]

