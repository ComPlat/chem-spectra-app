import json
import logging
import os

import numpy as np
from scipy import signal

from chem_spectra.lib.converter.datatable import DatatableModel
from chem_spectra.lib.shared.calc import (to_float, cal_cyclic_volta_shift_prev_offset_at_index)
from chem_spectra.lib.converter.jcamp.data_parse import (
    UnparsableJcampData, refuse_if_point_count_disagrees,
)
from chem_spectra.lib.converter.jcamp.techniques import technique_for
# defined in share, re-exported here: the app's error handler
# (chem_spectra/__init__.py), transformer.py and the tests all import it
# from this module, which is where most of the raises are
from chem_spectra.lib.converter.share import UnconvertibleSpectrum  # noqa: F401


# Real absorbance runs roughly 0-3; beyond this T = 10**(-A) underflows and
# the spectrum becomes a flat line.
ABSORBANCE_CEILING = 10.0

# y units that already mean transmittance, after _normalise_unit. Instrument
# exports spell it many ways -- '%T', 'T', 'TRANSMISSION', 'Transmission (%)',
# '% TRANSMITTANCE' -- and a substring test for 'TRANSMITTANCE' missed most of
# them, leaving the median heuristic, which is unreliable on heavily absorbing
# samples, as the only guard. An exact set rather than a looser substring
# match, so an unrelated unit cannot block a conversion by accident.
TRANSMITTANCE_UNITS = frozenset({
    'T', 'TRANSMITTANCE', 'TRANSMISSION',
    'PERCENTT', 'PERCENTTRANSMITTANCE', 'PERCENTTRANSMISSION',
    'TRANSMITTANCEPERCENT', 'TRANSMISSIONPERCENT',
})


def absorbance_to_percent_transmittance(values):
    """%T = 100 * 10**(-A)."""
    return 100.0 * np.power(10.0, -np.asarray(values, dtype=float))


def _normalise_unit(unit):
    """Upper case, letters and digits only: '%T' -> 'T',
    'Transmission (%)' -> 'TRANSMISSION'."""
    return ''.join(ch for ch in str(unit).upper() if ch.isalnum())


def is_transmittance_unit(unit):
    return bool(unit) and _normalise_unit(unit) in TRANSMITTANCE_UNITS


# Deliberately short. 'AU' is arbitrary units, not absorbance units, and a
# bare 'A' is as likely to be amperes; guessing either way is worse than
# falling back to the technique.
# Spelled out, because normalisation only removes punctuation: a vendor
# writing `Absorbance (AU)` leaves `ABSORBANCEAU`, which matched nothing and
# fell back to the technique -- right by luck where the technique absorbs,
# and a 422 saying "the file declares no absorbance unit" where it does not.
ABSORBANCE_UNITS = frozenset({
    'ABSORBANCE', 'ABS',
    'ABSORBANCEUNIT', 'ABSORBANCEUNITS', 'ABSORBANCEAU',
    'ABSORBANCEUNITSAU', 'AUABSORBANCE',
    # Optical density is absorbance under its older name: OD = A.
    'OPTICALDENSITY', 'OD',
})

# Units that name no quantity at all. The technique decides for these, and
# only for these: `AU` is as likely to be arbitrary units as absorbance
# units, and a bare `A` is as likely to be amperes. Guessing is worse than
# falling back -- but falling back for *every* unrecognised unit meant a file
# declaring `TEMPERATURE` was converted with 100*10**(-t) and stamped
# irreversible, because its technique happens to absorb.
AMBIGUOUS_UNITS = frozenset({
    'ARBITRARY', 'ARBITRARYUNIT', 'ARBITRARYUNITS', 'AU', 'A',
})

# Absorbance under another scale. The unit states the factor, so applying it
# is reading the declaration rather than inferring from the data -- which is
# the distinction this module is built on. Chromatograms are recorded in mAU,
# and converting 5 mAU as though it were 5 AU gives 0.001 %T.
# These are the dangerous ones: an unrecognised milli spelling is not
# refused, it is converted a thousand times too dark and the irreversible
# ##$CSTRANSMITTANCE=true is written over it.
ABSORBANCE_SCALES = {
    'MAU': 1e-3, 'MILLIABSORBANCE': 1e-3, 'MILLIABSORBANCEUNITS': 1e-3,
    'MILLIABSORBANCEUNIT': 1e-3, 'MILLIAU': 1e-3,
    'ABSORBANCEMAU': 1e-3, 'ABSORBANCEUNITSMAU': 1e-3,
    'ABSORBANCEMILLIAU': 1e-3,
    'MABS': 1e-3, 'MILLIABS': 1e-3, 'MAUABSORBANCE': 1e-3,
}

# Quantities that are neither absorbance nor transmittance. JCAMP-DX 4.24
# lists both beside ABSORBANCE, and 10**(-y) means nothing for either:
# reflectance is already a ratio, and Kubelka-Munk is (1-R)^2/2R.
# The short spellings matter more than the long ones: an instrument writes
# `%R`, `F(R)` or `K-M`, and only a catalogue writes `KUBELKA-MUNK`. Missing
# them is not a refusal, it is a conversion -- a dark reflectance trace was
# relabelled `% TRANSMITTANCE` and stamped irreversible. `R` is listed for
# the same reason `T` is listed as transmittance: once punctuation is gone,
# `%R` is `R`.
REFLECTANCE_UNITS = frozenset({
    'REFLECTANCE', 'PERCENTREFLECTANCE', 'REFLECTANCEPERCENT',
    'REFLECTANCEUNITS', 'R', 'PERCENTR', 'RPERCENT',
    'KUBELKAMUNK', 'KUBELKAMUNKUNIT', 'KUBELKAMUNKUNITS', 'KM',
    'FR', 'LOG1R', 'REMISSION',
})


def is_absorbance_unit(unit):
    return bool(unit) and _normalise_unit(unit) in ABSORBANCE_UNITS


def is_reflectance_unit(unit):
    return bool(unit) and _normalise_unit(unit) in REFLECTANCE_UNITS


def absorbance_scale(unit):
    """The factor taking a declared absorbance unit to plain absorbance, or
    None when the unit does not name absorbance at all."""
    if not unit:
        return None
    key = _normalise_unit(unit)
    if key in ABSORBANCE_UNITS:
        return 1.0
    return ABSORBANCE_SCALES.get(key)


logger = logging.getLogger(__name__)

data_type_json = os.path.join(os.path.dirname(__file__), 'data_type.json')

def peak_table_rows(value):
    """The data rows of an integral or multiplet record, by shape.

    A data row is parenthesised and its first field is a number. That leaves
    out the column-header lines other writers open these records with --
    MestReNova's `(I, X, Y)` and `(I, X, Y, Hs, Vs, An, H, C, N, (J))`, and
    ChemSpectra's own `(X Y Z)` on integrals -- and blank lines. Rows are
    joined as the record held them, so a table that had no header comes out
    unchanged.
    """
    rows = []
    for line in str(value).split('\n'):
        line = line.strip()
        if not line.startswith('('):
            continue
        first = line[1:].replace(')', ',').split(',')[0].strip()
        try:
            float(first)
        except ValueError:
            continue
        rows.append(line)
    return '\n'.join(rows)


class JcampCurveConverter:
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
        self.data = self.__block_ys(base.data)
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
        # set by __to_transmittance *this run*, read by __set_label: only a
        # conversion we performed may rename the unit.
        self.converted_to_transmittance = False
        # ...whereas the record says the data *is* transmittance, whoever
        # converted it and whenever. A file we composed earlier already
        # carries it, and recomposing must not throw that away.
        self.transmittance_recorded = self.__declared_flag('$CSTRANSMITTANCE')
        # A drawing instruction, carried to the composer and written into the
        # composed file as ##$CSINVERTY. It never reaches self.ys: inversion
        # is a viewport concern, and `max(y) - y` on the stored array destroys
        # the baseline, skews the area-under-curve integration and travels
        # into every downstream consumer of the exported JCAMP.
        #
        # Display only, so nothing computed from the data follows it: peak
        # picking, integration and the peak tables all run on self.ys, and
        # whether peaks are maxima or dips is decided by what the y axis
        # measures (see __peaks_point_down), never by this flag.
        #
        # Set by the request *or* by the file's own record. Without the second
        # half the flag is write-only: every pass through this app recomposes,
        # and a recompose carries no `invert_y`, so the record written on one
        # request is dropped on the next. Overriding works both ways:
        # `invert_y` is None when not sent, and an explicit False clears it.
        requested = base.params.get('invert_y')
        self.draw_y_inverted = (self.__declared_flag('$CSINVERTY')
                                if requested is None else bool(requested))
        self.block_count = self.__count_block()
        self.threshold = self.technique.threshold
        self.obs_freq = self.__set_obs_freq()
        self.x_unit = self.__set_x_unit()
        self.ys = self.__read_ys()
        # after __read_ys, which is where a conversion happens
        self.peaks_point_down = self.__peaks_point_down()
        # The fraction the picker actually used. NOT written to
        # ##$CSTHRESHOLD: that record carries the technique's own value, and
        # its meaning would otherwise depend on a polarity the file does not
        # record -- 0.07 would mean "maxima above 7%" for one infrared file
        # and "dips below 93%" for another. react-spectra-editor reads the
        # record only in extrFeaturesMs, for the MS and LC/MS layouts; every
        # other layout computes its own thresRef from the peak table.
        self.peak_threshold = self.__peak_threshold()
        self.xs = self.__read_xs(base)
        self.__check_cylic_volta_shifted_info()

        self.factor = self.__set_factor(base)
        self.__set_first_last_xs()
        self.clear = self.__refresh_solvent()
        self.boundary = self.__find_boundary()
        self.label = self.__set_label()
        self.simu_peaks = base.simu_peaks
        self.auto_peaks = None
        self.edit_peaks = None
        self.itg_table = []
        self.mpy_itg_table = []
        self.mpy_pks_table = []
        self.max_min_peaks_table = []
        self.datatable = self.__set_datatable()
        self.__read_peak_from_file()
        self.__read_integration_from_file()
        self.__read_multiplicity_from_file()
        self.__read_voltammetry_data_from_file()

    def __read_user_data_type_mapping(self):
        user_dt_mapping = self.params.get('user_data_type_mapping')
        if user_dt_mapping == '' or user_dt_mapping is None:
            return ''
        else:
            return json.loads(user_dt_mapping)['datatypes']

    @staticmethod
    def __block_pairs(data):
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
    def __block_ys(cls, data):
        """The target block's own y series.

        `getdataarray` gives NTUPLES as {'real': [page, ...]}. Read per block
        those are this block's pages, so the first is the one wanted -- where
        the flat read returned every block's pages in one list and `target_idx`
        had to pick among them.
        """
        if isinstance(data, dict):
            pages = data.get('real') or []
            return pages[0] if len(pages) else None
        pairs = cls.__block_pairs(data)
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

    def __declared_flag(self, record):
        """Whether the target block declares `record` true.

        Asked of the block, not of flat_ldrs(): this app writes these records
        itself, into the block it composes, and a decision names a block.
        """
        values = self.target.ldrs(record) if self.target else []
        return any(str(v).strip().lower() == 'true' for v in values)

    def __count_block(self):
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

    def __is_paged_ntuples(self):
        """Whether the target block is an NTUPLES table read page by page."""
        target = self.target
        return (target is not None and 'NTUPLES' in target.dataclass
                and target.has('PAGE'))

    def __read_xs(self, base):  # TBD
        pairs = self.__block_pairs(base.data)
        if pairs is not None:
            if self.__is_paged_ntuples():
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
        # This used to be arranged by accident: `__set_x_unit` read UNITS[0],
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
            if self.__is_paged_ntuples():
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

    def __read_ys(self):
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
            ys = self.__to_transmittance(ys)

        return ys

    def __declared_units(self):
        """The x and y units the *file* declares for the target block, each
        None when it declares none.

        One reader for both: the transmittance guard and __set_label used to
        read them separately, so in a multi-block file the unit the guard
        refused on and the unit the composed file was labelled with could
        disagree.

        ##XUNITS=/##YUNITS= first, then the JCAMP 6 ##UNITS= triple, which
        overrides them -- but only the target block's own. Deliberately
        ignores the caller's `axesUnits`: that is a display preference, and
        the guard is about what the data already is.

        Runs before __set_label, which is why the guard cannot read
        self.label.
        """
        x = self.target.ldr('XUNITS') if self.target else None
        y = self.target.ldr('YUNITS') if self.target else None
        try:
            # Split first, strip after: stripping the whole record turned
            # `% TRANSMITTANCE` into `%TRANSMITTANCE`, and that is what went
            # into ##YUNITS. Only the space around the separators is noise.
            # Mnova ends the record with a comma, which rstrip handles.
            triple = self.target.ldr('UNITS').strip()
            fields = [f.strip() for f in triple.rstrip(',').split(',')]
            x, y, _ = fields
        except (AttributeError, ValueError):
            pass
        return {'x': x, 'y': y}

    def __peaks_point_down(self):
        """Whether the bands of interest are dips in the stored trace.

        The quantity decides it, not the technique. `peaks_inverted` is set
        per technique because an infrared spectrum is nearly always %T, but
        that is a habit of the format, not a property of infrared: an IR
        file in absorbance has maxima, and a UV/VIS spectrum converted to %T
        has dips. Reading the technique alone meant a converted UV/VIS
        spectrum came back with its auto peaks on the baseline *between* the
        bands, and an IR absorbance file had no request that would find its
        bands at all.

        The technique stays as the fallback, for the files -- most NMR among
        them -- whose y unit says nothing about direction.

        A bare `TRANSMITTANCE` label is NOT one of the things that decides.
        Every release before #298 wrote that label over absorbance data, so
        the corpus holds files whose y axis says transmittance and whose
        numbers are milli-absorbance -- react-spectra-editor's own
        `hplc_uvvis_jcamp_2` fixture says `##YUNITS=TRANSMITTANCE` with
        `##MAXY=409.8`, which no transmittance can be. Believing the label
        put their auto peaks on the baseline *between* the bands, and the
        ELN re-picks on every recompose. `##$CSTRANSMITTANCE` is the record
        that distinguishes a conversion this app actually made, and it is
        checked above; without it the technique decides, as it did before
        this branch. The `###YUNITS` dump cannot help -- in that fixture it
        has been overwritten with `TRANSMITTANCE` too.
        """
        if self.converted_to_transmittance or self.transmittance_recorded:
            return True
        declared = self.__declared_units()['y']
        if absorbance_scale(declared) is not None:
            # every unit with a known absorbance scale, not only the
            # unscaled spellings: an infrared trace in mAU is absorbance
            # and its bands are maxima, whatever the technique defaults to
            return False
        return self.technique.peaks_inverted

    def __peak_threshold(self):
        """`technique.threshold` is a fraction of the maximum, read against
        the technique's own polarity: 0.93 for infrared means "dips below
        93% of the maximum", 0.05 for UV/VIS means "maxima above 5% of it".
        Where the polarity we need is the other one, so is the fraction --
        otherwise a converted UV/VIS trace is searched for dips below 5% of
        the maximum, which is the floor, and nothing is found.
        """
        if self.peaks_point_down == self.technique.peaks_inverted:
            return self.threshold
        if self.converted_to_transmittance or self.transmittance_recorded:
            # The trace is a %T conversion of absorbance, so the fraction has
            # to travel through that conversion. The complement is a linear
            # mirror and %T is not linear in A: 0.05 of the absorbance maximum
            # means "above 5 mAU" on a 100 mAU chromatogram, while 0.95 of the
            # %T maximum means "deeper than about 24 mAU", and every small
            # peak was lost.
            #
            # The picker compares against `fraction * max(y)`, so the
            # fraction wanted is the cut over the maximum, both in %T:
            #   cut    = 100 * 10**(-threshold * A_max)
            #   max(T) = 100 * 10**(-A_min)
            # whose ratio is the line below. Above 1.0 when the cut sits
            # under the baseline, which is faithful: in absorbance every
            # point would clear that cut too.
            #
            # A_min and A_max are read back off the %T trace, A = -log10(T/100),
            # rather than kept from the conversion. They used to be, which
            # held only on the request that converted: the same file coming
            # back -- and re-picked on `clear`, on a shift `delta`, or with no
            # stored auto table -- fell to the linear mirror below and picked
            # different peaks on identical data.
            absorbance = self.__absorbance_extremes()
            if absorbance is not None:
                a_min, a_max = absorbance
                return round(float(10.0 ** (a_min - self.threshold * a_max)), 6)
        # rounded so the value stays legible wherever it is logged or
        # compared: 1.0 - 0.93 is 0.06999999999999995 in binary floating
        # point.
        return round(1.0 - self.threshold, 6)

    def __absorbance_extremes(self):
        """(A_min, A_max) recovered from the %T trace, or None.

        Exact on a trace this app converted, since T = 100 * 10**(-A) was
        computed from A in the first place. None when the trace holds a
        value at or below zero, which no absorbance maps to: a recorded file
        with baseline noise, for instance, keeps the linear fallback.
        """
        ys = np.asarray(self.ys, dtype=float)
        if ys.size == 0 or not np.isfinite(ys).all():
            return None
        t_min, t_max = float(np.min(ys)), float(np.max(ys))
        if t_min <= 0:
            return None
        return -np.log10(t_max / 100.0), -np.log10(t_min / 100.0)

    def __to_transmittance(self, ys):
        """T = 10**(-A). Refuses rather than returning a ruined spectrum.

        The conversion is only meaningful for real absorbance, which runs
        roughly 0-3. Asked to convert anything else it would silently produce
        a flat line, or infinities, labelled TRANSMITTANCE -- worse than any
        of the defects this change fixes.

        Every refusal is checked on the *input*, so the reason names what is
        wrong with the data rather than what went wrong arithmetically. The
        finiteness check on the result is a backstop for anything the input
        checks do not anticipate.
        """
        # Our own record is checked first: a file we converted earlier is
        # transmittance whatever unit a later recompose wrote over it.
        if self.transmittance_recorded:
            raise UnconvertibleSpectrum(
                'the file records that it was already converted to '
                'transmittance; there is nothing to convert'
            )
        # The quantity decides, and the technique is only the fallback --
        # the same rule the peak polarity follows. Checked before the
        # integrals: there is no point telling someone to remove integrals
        # from a file that will be refused whatever they do.
        declared = self.__declared_units()['y']
        if is_transmittance_unit(declared):
            # What the file says outranks what its shape suggests: this is a
            # fact, where the median test below is an inference.
            raise UnconvertibleSpectrum(
                f'the file already declares its y axis as {declared!r}; there is '
                'nothing to convert'
            )
        if is_reflectance_unit(declared):
            raise UnconvertibleSpectrum(
                f'the file declares its y axis as {declared!r}, which is neither '
                'absorbance nor transmittance; 10**(-y) means nothing for '
                'it'
            )
        scale = absorbance_scale(declared)
        if (scale is None and declared
                and _normalise_unit(declared) not in AMBIGUOUS_UNITS):
            # Declared, and not absorbance under any spelling this knows.
            # The technique is the fallback for silence, not an override for
            # a statement: a UV/VIS file is an absorbing measurement, but a
            # UV/VIS file whose y axis says TEMPERATURE is not absorbance,
            # and 100*10**(-t) means nothing for it.
            raise UnconvertibleSpectrum(
                f'the file declares its y axis as {declared!r}, which is not '
                'absorbance; there is nothing to convert'
            )
        if scale is None and not self.technique.beer_lambert:
            # Nothing names absorbance, so fall back to the technique.
            # Absorbance and transmittance are two views of one measurement;
            # where the measurement is not absorption through a sample there
            # is nothing to convert, and the record this would leave behind
            # (##$CSTRANSMITTANCE=true) refuses every later conversion and
            # forces the % label, so the spectrum could not be recovered
            # through the API.
            raise UnconvertibleSpectrum(
                'a transmittance conversion is not meaningful here: '
                f"{self.technique.key or 'this technique'} does not measure "
                'absorption through a sample, and the file declares no '
                'absorbance unit'
            )
        if self.__carries_integrals():
            # An area under absorbance is proportional to concentration; the
            # same region of the %T trace has no such meaning, and %T is not
            # linear in A, so the areas cannot be carried across either.
            raise UnconvertibleSpectrum(
                'the spectrum carries integrals or multiplets, which have no '
                'meaning in transmittance; remove them before converting'
            )

        if scale is not None and scale != 1.0:
            # mAU -> AU. Done before the range checks, so a 100 mAU
            # chromatogram is judged as the 0.1 absorbance it declares
            # rather than refused for "y values up to 100".
            ys = np.asarray(ys, dtype=float) * scale
        ys = self.__refuse_unless_absorbance(ys)
        y_max = float(np.max(ys))

        if scale is None and float(np.median(ys)) >= 0.5 * y_max:
            # Only where the file declares no absorbance unit. A trace
            # that says it is absorbance and happens to sit high -- a
            # strongly absorbing sample -- is absorbance, and an
            # inference must not overrule a declaration.
            raise UnconvertibleSpectrum(
                'already appears to be transmittance (baseline near the '
                'maximum); there is nothing to convert'
            )
        # Percent, not the 0-1 ratio: %T is how instruments commonly present
        # transmittance, and absorbance itself runs 0-2.5, so a 0-1 array is
        # routinely misread as absorbance. '% TRANSMITTANCE' is NOT a JCAMP-DX
        # unit, though: 4.24 (6.2.2) lists TRANSMITTANCE only as the ratio
        # I_T/I_0, beside REFLECTANCE, ABSORBANCE, KUBELKA-MUNK and ARBITRARY
        # UNITS. A strict reader will not recognise it as transmittance, and
        # one that maps it to TRANSMITTANCE sees values 100x too large.
        transmittance = self.__to_percent(ys)

        self.converted_to_transmittance = True
        self.transmittance_recorded = True
        # kept for the peak tables: they are in the file's declared unit
        # too, so they need the same scaling the trace just had
        self.absorbance_scale = scale or 1.0
        return transmittance

    @staticmethod
    def __refuse_unless_absorbance(values, what=None):
        """The range checks both the trace and the peak table need.

        Every refusal names what is wrong with the *input*, so the reason
        says what the data is rather than what the arithmetic did. `what`
        names the table when it is not the trace; the trace's own wording is
        unchanged, because it is what the API has been answering with.
        """
        where = f'{what}: ' if what else ''
        values = np.asarray(values, dtype=float)
        if values.size == 0:
            return values
        if not np.isfinite(values).all():
            raise UnconvertibleSpectrum(
                where + 'the series contains non-finite values, so it cannot '
                'be absorbance'
            )
        y_max = float(np.max(values))
        if y_max > ABSORBANCE_CEILING:
            raise UnconvertibleSpectrum(
                where + f'y values up to {y_max:g} are not absorbance; '
                'transmittance would underflow to zero'
            )
        # Absorbance dips slightly below zero from baseline drift, but not
        # far: A = -10 already means T = 10**10, which is not a
        # transmittance.
        y_min = float(np.min(values))
        if y_min < -ABSORBANCE_CEILING:
            raise UnconvertibleSpectrum(
                where + f'y values down to {y_min:g} are not absorbance; '
                'transmittance would overflow'
            )
        return values

    @classmethod
    def __to_percent(cls, values, what=None):
        """Guarded conversion. The finiteness check on the result is a
        backstop for anything the input checks do not anticipate."""
        where = f'{what}: ' if what else ''
        values = cls.__refuse_unless_absorbance(values, what)
        converted = absorbance_to_percent_transmittance(values)
        if converted.size and not np.isfinite(converted).all():
            raise UnconvertibleSpectrum(
                where + 'the conversion produced non-finite values; the '
                'series is not absorbance'
            )
        return converted

    def __carries_integrals(self):
        """Integrals the composed file would carry.

        Not "present anywhere": a request that clears the table clears it.
        The composer writes nothing when an edited table arrives empty
        (`gen_integration_info`), so refusing on the file's stale record
        would refuse a conversion over a table on its way out.

        `edited` absent is not `edited` false: parse_params supplies a
        default with no such key, so a request that simply does not mention
        integrals leaves the file's record standing, as it should.

        Multiplets are consulted again. They were dropped as unreachable
        while the conversion was gated on the technique alone: only NMR
        writes multiplets, and no NMR technique measures absorption.
        Letting a *declared* absorbance unit convert whatever the datatype
        reopened that door -- an NMR file saying `##YUNITS=ABSORBANCE`
        reaches this guard, and its multiplet table would have survived a
        conversion the refusal promises to prevent.

        Both tables are cleared through the *integration* dictionary,
        because that is where the composer reads `edited` and
        `originStack` from -- `gen_mpy_integ_info` included.
        """
        cleared = self.__table_is_cleared(
            self.params.get('integration') or {})
        for param, record in (('integration', '$OBSERVEDINTEGRALS'),
                              ('multiplicity', '$OBSERVEDMULTIPLETS')):
            if param == 'multiplicity' and not self.technique.multiplicity:
                # the composer writes no multiplet table for this
                # technique, so a stale record is not something the
                # output would carry
                continue
            if (self.params.get(param) or {}).get('stack'):
                return True
            if cleared:
                continue
            if self.__record_has_rows(record):
                return True
        return False

    @staticmethod
    def __table_is_cleared(sent):
        """Whether the request is removing the table, by either spelling.

        The composer treats two shapes as "write nothing"
        (`gen_integration_info`): an `edited` table that arrives empty, and
        an empty `stack` accompanied by an `originStack`. The second is what
        react-spectra-editor sends after `rmFromStack`, whose reducer never
        sets `edited` -- so asking only about `edited` refused a conversion
        the user had already prepared for it.
        """
        if sent.get('stack'):
            return False
        if sent.get('edited'):
            return True
        return 'stack' in sent and 'originStack' in sent

    def __record_has_rows(self, record):
        """Whether a peak-table record holds any data rows.

        By shape, not by position. `$OBSERVEDINTEGRALS` opens with an
        `(X Y Z)` header and `$OBSERVEDMULTIPLETS` has none at all, so
        skipping the first line read a one-row multiplet table as empty.
        A data row is parenthesised and carries at least one digit, which
        no column header does.
        """
        values = self.target.ldrs(record) if self.target else []
        for value in values:
            for line in str(value).split('\n'):
                line = line.strip()
                if (line.startswith('(') and
                        any(char.isdigit() for char in line)):
                    return True
        return False

    def __find_boundary(self):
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

    def __set_label(self):
        declared = self.__declared_units()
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

    def __set_obs_freq(self):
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

    def __set_factor(self, base):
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

    def __set_x_unit(self):
        x_unit = None
        
        if 'axesUnits' in self.params and self.params['axesUnits'] is not None:
          axesUnits = self.params['axesUnits']
          xUnit = axesUnits['xUnit']
          if xUnit != '':
            return xUnit

        try: # jcamp version 6
            # Trap A: this used to read UNITS[0], which for an NMR LINK file is
            # the *FID* block's SECONDS. That wrong answer happened to be load
            # bearing -- it stopped the Hz->ppm division below from running a
            # second time after FIRST/LAST were already divided by the observe
            # frequency. Reading the target block gives the honest HZ, so the
            # single-conversion rule is now enforced by __read_xs tracking
            # whether it has already converted, rather than by this being wrong.
            array_unit = self.target.ldr('UNITS').split(',')
            x_unit = (array_unit[0].upper()).strip()
        except AttributeError:
            pass

        if (x_unit is None):
            try:
                x_unit = self.target.ldr('XUNITS').upper()
            except AttributeError:
                pass

        return x_unit

    def __peak_table(self, key, position):
        """The `position`-th block carrying `key`, in file order.

        The composer writes the edit table before the auto one, so the two are
        told apart by block order. That was previously an index into the merged
        LDR list, which gave the same answer only because the flat read
        happened to preserve file order -- the coincidence this migration
        removes. `test_peak_table_convention.py` pins the result against the
        `##$CSCATEGORY=` each block declares.
        """
        jcamp = getattr(self.base, 'jcamp', None)
        if jcamp is None:
            return None
        blocks = jcamp.blocks_carrying(key)
        if position >= len(blocks):
            return None
        return blocks[position].ldr(key)

    def __read_auto_peaks(self):
        if self.params['clear'] or self.clear:
            return

        try:  # legacy
            auto_x = []
            auto_y = []
            pas = self.__peak_table('PEAKASSIGNMENTS', 0).split('\n')[1:]
            for pa in pas:
                info = pa.replace('(', '').replace(')', '') \
                            .replace(' ', '').split(',')
                auto_x.append(float(info[0]))
                auto_y.append(float(info[1]))
            if len(auto_x) == 0:
                return
            self.auto_peaks = {'x': auto_x, 'y': auto_y}
        except (AttributeError, IndexError, ValueError):
            pass

        try:  # mnova
            if self.auto_peaks is None:
                auto_x = []
                auto_y = []
                pas = self.__peak_table('PEAKTABLE', 1).split('\n')[1:]
                for pa in pas:
                    info = pa.replace(' ', '').split(',')
                    auto_x.append(float(info[0]))
                    auto_y.append(float(info[1]))
                if len(auto_x) == 0:
                    return
                self.auto_peaks = {'x': auto_x, 'y': auto_y}
        except (AttributeError, IndexError, ValueError):
            pass

    def __read_edit_peaks(self):
        if self.params['clear'] or self.clear:
            return

        try:  # legacy
            edit_x = []
            edit_y = []
            pas = self.__peak_table('PEAKASSIGNMENTS', 1).split('\n')[1:]
            for pa in pas:
                info = pa.replace('(', '').replace(')', '') \
                            .replace(' ', '').split(',')
                edit_x.append(float(info[0]))
                edit_y.append(float(info[1]))
            if len(edit_x) == 0:
                return
            self.edit_peaks = {'x': edit_x, 'y': edit_y}
        except (AttributeError, IndexError, ValueError):
            pass

        try:  # mnova
            if self.edit_peaks is None:
                edit_x = []
                edit_y = []
                pas = self.__peak_table('PEAKTABLE', 0).split('\n')[1:]
                for pa in pas:
                    info = pa.replace(' ', '').split(',')
                    edit_x.append(float(info[0]))
                    edit_y.append(float(info[1]))
                if len(edit_x) == 0:
                    return
                self.edit_peaks = {'x': edit_x, 'y': edit_y}
        except (AttributeError, IndexError, ValueError):
            pass

    def __parse_edit(self):
        peaks_str = self.params['peaks_str']
        if not peaks_str:
            self.edit_peaks = {'x': [], 'y': []}
            return
        edit_x = []
        edit_y = []
        for p in peaks_str.split('#'):
            info = p.split(',')
            edit_x.append(float(info[0]))
            edit_y.append(float(info[1]))
        self.edit_peaks = {'x': edit_x, 'y': edit_y}

    def __exec_peak_picking_logic(self, refresh_solvent=False):
        # Polarity comes from what the y axis measures (__peaks_point_down)
        # and, for the second pass, from `negative_peaks`. Never from
        # draw_y_inverted: invert_y is a viewport flip and the picker sees
        # the data as stored.
        max_y = np.max(self.ys)
        height = (0.2 * max_y if refresh_solvent
                  else self.peak_threshold * max_y)

        corr_data_ys = self.ys
        corr_height = height
        if self.peaks_point_down:
            corr_data_ys = 1 - self.ys
            corr_height = 1 - height

        peak_idxs = signal.find_peaks(corr_data_ys, height=corr_height)[0]

        min_y = np.min(self.ys)
        if self.technique.negative_peaks and (max_y * 0.4 < -min_y):
            dept_corr_data_ys = 1 - self.ys
            dept_corr_height = height
            dept_peak_idxs = signal.find_peaks(dept_corr_data_ys, height=dept_corr_height)[0]
            peak_idxs = np.unique(np.concatenate((peak_idxs, dept_peak_idxs)))
        return peak_idxs

    # Half-width of the widest deuterated-solvent multiplet, in Hz: the 13C
    # septets of DMSO-d6, methanol-d4 and acetonitrile-d3 reach +-64 Hz
    # (3 x J(C,D) ~ 21 Hz). In Hz, not ppm, because the spread in ppm
    # depends on the spectrometer.
    SOLVENT_MULTIPLET_HALF_WIDTH_HZ = 75.0

    def __reference_window(self):
        """Which of `solv_peaks` holds the solvent signal used as reference.

        A solvent with two signals (acetone-d6 and acetonitrile-d3 in 13C)
        has a window for each, and the reference can be either: the window
        nearest the reference value. That value is the request's, or else the
        one the file records; without either, the first window, which the
        table lists first.
        """
        if len(self.solv_peaks) == 1:
            return 0
        reference = None
        if self.params.get('ref_name') not in (None, '', '- - -'):
            reference = self.params.get('ref_value')
        if reference in (None, ''):
            reference = self.dic.get('$CSSOLVENTVALUE', [None])[0]
        try:
            reference = float(reference)
        except (TypeError, ValueError):
            return 0
        centers = [(low + high) / 2 for low, high in self.solv_peaks]
        return min(range(len(centers)),
                   key=lambda i: abs(centers[i] - reference))

    def __filter_solvent_peaks(self, peaks):
        """Collapse the reference solvent multiplet to its strongest peak,
        and drop the solvent's other signals.

        The solvent window is wide (+-3 ppm for 13C) so that a spectrum
        referenced off by a little still finds its solvent. A peak in the
        window counts as solvent only if it also lies within one multiplet
        half-width of the window's strongest peak; a sample signal elsewhere
        in the window is kept. Without an observe frequency the half-width
        cannot be put in ppm, and the whole window counts.

        Only the reference window keeps a line: it is what the reference is
        set on, and the editor leaves exactly that line out of the reported
        peaks. A second solvent signal (acetone-d6's carbonyl, acetonitrile-d3's
        nitrile) is not a sample peak, and nothing else would remove it.
        """
        if not self.solv_peaks:
            return peaks
        reference_window = self.__reference_window()
        obs_freq = getattr(self, 'obs_freq', None)
        half_width = (self.SOLVENT_MULTIPLET_HALF_WIDTH_HZ / obs_freq
                      if obs_freq else None)

        assigned_peak_indices = set()
        kept_solvent_peaks = []

        for window, (lower_bound, upper_bound) in enumerate(self.solv_peaks):
            peaks_in_range = [
                (idx, peak) for idx, peak in enumerate(peaks)
                if lower_bound < peak['x'] < upper_bound
            ]
            if not peaks_in_range:
                continue

            range_center = (lower_bound + upper_bound) / 2
            keep_idx, keep_peak = min(
                peaks_in_range,
                key=lambda item: (
                    -abs(item[1]['y']),
                    abs(item[1]['x'] - range_center),
                ),
            )
            assigned_peak_indices.update(
                idx for idx, peak in peaks_in_range
                if half_width is None
                or abs(peak['x'] - keep_peak['x']) <= half_width
            )
            if window == reference_window:
                kept_solvent_peaks.append((keep_idx, keep_peak))

        filtered_peaks = [
            peak for idx, peak in enumerate(peaks)
            if idx not in assigned_peak_indices
        ]
        filtered_peaks.extend(peak for _, peak in kept_solvent_peaks)
        filtered_peaks.sort(key=lambda d: d['y'], reverse=True)
        return filtered_peaks

    def __run_auto_pick_peak(self):
        peak_idxs = self.__exec_peak_picking_logic()
        auto_peaks = [{'x': self.xs[idx], 'y': self.ys[idx]} for idx in peak_idxs]
        auto_peaks.sort(key=lambda d: d['y'], reverse=True)

        if self.peaks_point_down:
            # sorted by descending y, so the deepest dips are at the end
            auto_peaks = auto_peaks[-100:]
        elif self.ncl == '13C':
            simu_length = len(self.simu_peaks)
            simu_length = simu_length if simu_length > 1 else 50
            auto_peaks = auto_peaks[:200]
            auto_peaks = self.__filter_solvent_peaks(auto_peaks)
            # as - 26.90 (range: 26.80 - 26.95)
            # bs, cs - 207.1 (207.0-207.2) + 30.9 (30.8 - 31.0)
            # ds, es, fs, gs - 60.4 (60.3 - 60.5) + 14.2 (14.1 - 14.3) + 21.1 (20.9 - 21.2) + 171.3 (171.2-171.4)
            # rm impurity peaks
            imp_as, imp_bs, imp_cs, imp_ds, imp_es, imp_fs, imp_gs, edit_pure_peaks = [], [], [], [], [], [], [], []
            i, capacity, l = 0, simu_length + 10, len(auto_peaks)
            while i < capacity and i < l:
                target = auto_peaks[i]
                if 26.80 <= target['x'] <= 27.0:
                    imp_as.append(target)
                elif 207.0 <= target['x'] <= 207.2:
                    imp_bs.append(target)
                elif 30.8 <= target['x'] <= 31.0:
                    imp_cs.append(target)
                elif 60.3 <= target['x'] <= 60.5:
                    imp_ds.append(target)
                elif 14.1 <= target['x'] <= 14.3:
                    imp_es.append(target)
                elif 20.9 <= target['x'] <= 21.2:
                    imp_fs.append(target)
                elif 171.1 <= target['x'] <= 171.4:
                    imp_gs.append(target)
                else:
                    edit_pure_peaks.append(target)
                    i += 1
                    continue
                i += 1
                capacity += 1
            if not (imp_bs and imp_cs):
                edit_pure_peaks = edit_pure_peaks + imp_bs + imp_cs
            if not (imp_ds and imp_es and imp_fs and imp_gs):
                edit_pure_peaks = edit_pure_peaks + imp_ds + imp_es + imp_fs + imp_gs
            edit_pure_peaks.sort(key=lambda d: d['y'], reverse=True)
            edit_peaks = edit_pure_peaks[:simu_length]
            # assign to edit_peaks
            edit_x = [peak['x'] for peak in edit_peaks]
            edit_y = [peak['y'] for peak in edit_peaks]
            self.edit_peaks = {'x': edit_x, 'y': edit_y}
            auto_peaks = auto_peaks[:100]
        elif self.ncl == '1H':
            auto_peaks = auto_peaks[:100]
            auto_peaks = self.__filter_solvent_peaks(auto_peaks)
            edit_x = [peak['x'] for peak in auto_peaks]
            edit_y = [peak['y'] for peak in auto_peaks]
            self.edit_peaks = {'x': edit_x, 'y': edit_y}
        else:
            auto_peaks = auto_peaks[:100]

        auto_x = [peak['x'] for peak in auto_peaks]
        auto_y = [peak['y'] for peak in auto_peaks]
        self.auto_peaks = {'x': auto_x, 'y': auto_y}

    def __set_datatable(self):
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

    def __read_peak_from_file(self):
        self.__read_auto_peaks()
        self.__read_edit_peaks()
        if self.converted_to_transmittance:
            # Every peak read so far was picked on the absorbance trace. The
            # automatic ones are re-picked, because an absorbance band and a
            # %T dip are not at the same place; the old table is wrong in
            # position as well as scale.
            self.auto_peaks = None
        if not self.auto_peaks or not self.params['delta'] == 0.0:
            self.__run_auto_pick_peak()
        if self.params['peaks_str'] is not None:
            self.__parse_edit()
        if self.converted_to_transmittance:
            # Edited peaks are the user's choice, so they keep their x and
            # only change units -- whether they came from the file or from
            # this request's peaks_str, which was sent by an editor showing
            # the absorbance trace. Converted once, and only the table that
            # survives: converting a stored table the request is about to
            # replace could refuse the whole conversion over numbers that
            # were on their way out.
            self.edit_peaks = self.__peaks_to_transmittance(self.edit_peaks)

    def __peaks_to_transmittance(self, peaks):
        """The same guards the trace gets. A stored table that is not
        absorbance -- y = -400, or 75 -- became inf or 1e-73 and was written
        into ##PEAKTABLE as a coordinate."""
        if not peaks or not peaks.get('y'):
            return peaks
        scale = getattr(self, 'absorbance_scale', 1.0)
        values = [y * scale for y in peaks['y']]
        return {
            'x': peaks['x'],
            'y': self.__to_percent(values, 'the stored peak table').tolist(),
        }

    def __read_voltammetry_data_from_file(self):
        target = self.dic.get('$CSCYCLICVOLTAMMETRYDATA')
        if target:
            target = target[0].split('\n')
            if (len(target) > 0):
                for item in target:
                    splitted_item = item.replace('(', '').replace(')', '')
                    splitted_item = [x.strip() for x in splitted_item.split(',')]
                    splitted_item = [float(x) if x != '' else x for x in splitted_item]
                    max_peak = {'x': splitted_item[0], 'y': splitted_item[1]}
                    min_peak = {'x': splitted_item[2], 'y': splitted_item[3]}
                    pecker = {'x': splitted_item[6], 'y': splitted_item[7]}
                    if pecker['x'] != '':
                        self.max_min_peaks_table.append({'max': max_peak, 'min': min_peak, 'pecker': pecker})
                    else:   
                        self.max_min_peaks_table.append({'max': max_peak, 'min': min_peak})


    # Read by shape, not by position: the first line used to be dropped from
    # integrals as a header, and kept from multiplets as data. Files from
    # MestReNova carry a header on all three records and ChemSpectra's own
    # on integrals only, so a Mnova multiplet header reached the composer as
    # a row and failed there as float('X').
    def __read_integration_from_file(self):
        target = self.dic.get('$OBSERVEDINTEGRALS')
        if target:
            self.itg_table = [peak_table_rows(target[0]), '\n']

    def __read_multiplicity_from_file(self):
        target1 = self.dic.get('$OBSERVEDMULTIPLETS')
        if target1:
            self.mpy_itg_table = [peak_table_rows(target1[0]), '\n']
        target2 = self.dic.get('$OBSERVEDMULTIPLETSPEAKS')
        if target2:
            self.mpy_pks_table = [peak_table_rows(target2[0]), '\n']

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

    def __refresh_solvent(self):
        if self.ncl == '13C':
            ref_name = (
                self.params['ref_name'] or
                self.dic.get('$CSSOLVENTNAME', [''])[0]
            )
            if ref_name and ref_name != '- - -':
                return
            # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            peak_idxs = self.__exec_peak_picking_logic(refresh_solvent=True)[:100]  # noqa: E501
            auto_peaks = [{'x': self.xs[idx], 'y': self.ys[idx], 'idx': idx} for idx in peak_idxs]  # noqa: E501
            auto_peaks.sort(key=lambda d: d['y'], reverse=True)
            # is acetone
            left, right = auto_peaks[0], auto_peaks[1]
            if left['x'] < right['x']: left, right = right, left    # noqa: E701
            diff = abs(left['x'] - right['x'])
            if 175 < diff < 177:
                self.dic['$CSSOLVENTNAME'] = ['Acetone-d6 (sep)']
                self.dic['$CSSOLVENTVALUE'] = ['29.84']
                self.dic['$CSSOLVENTX'] = ['0']
                self.solv_peaks = [(27.0, 33.0), (203.7, 209.7)]
                shift = 29.84 - right['x']
                self.xs = self.xs + shift
                return True  # self.clear
            # is chloroform
            for hpk in auto_peaks[:10]:
                x_c = hpk['x']
                peaks = [p for p in auto_peaks if x_c - 2.0 < p['x'] < x_c + 2.0]   # noqa: E501
                if len(peaks) == 3:
                    pxs = sorted(map(lambda p: p['x'], peaks))
                    diff_one = abs(pxs[0] - pxs[1])
                    diff_two = abs(pxs[1] - pxs[2])
                    if 0.2 < diff_one < 0.6 and 0.2 < diff_two < 0.6:
                        self.dic['$CSSOLVENTNAME'] = ['Chloroform-d (t)']
                        self.dic['$CSSOLVENTVALUE'] = ['77.16']
                        self.dic['$CSSOLVENTX'] = ['0']
                        self.solv_peaks = [(74.0, 80.0)]
                        shift = 77.16 - pxs[1]
                        self.xs = self.xs + shift
                        return True  # self.clear

        return False  # self.clear

    def __set_first_last_xs(self):
        self.first_x = self.xs[0]
        self.last_x = self.xs[-1]

    def __check_cylic_volta_shifted_info(self):
        if not self.technique.cyclic_voltammetry:
            return
        
        cyclicvolta_data = self.params['cyclicvolta']
        current_jcamp_idx = self.params['jcamp_idx']
        offset = cal_cyclic_volta_shift_prev_offset_at_index(cyclicvolta_data, current_jcamp_idx)
        self.xs = np.array([x - offset for x in self.xs])
