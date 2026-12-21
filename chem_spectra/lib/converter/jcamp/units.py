"""The y units a file declares, and absorbance read or converted as percent transmittance.

A mixin of JcampCurveConverter (jcamp/curve.py), which it reads its state
from: the methods move here by concern, the class keeps every attribute.
"""

import numpy as np

from chem_spectra.lib.converter.share import UnconvertibleSpectrum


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


# The unit this app writes when it has to name one itself: a file that
# declares no y unit, or a Bruker FID it reads. JCAMP-DX 4.24 (6.2.2) spells it
# this way; `ARBITRARY` alone is not a unit the standard defines.
ARBITRARY_UNITS = 'ARBITRARY UNITS'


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
    """Whether the unit names absorbance, scaled ones (mAU) included: the
    same answer `absorbance_scale`, which the conversion uses, gives. It
    tested ABSORBANCE_UNITS alone, so mAU was not absorbance here."""
    return absorbance_scale(unit) is not None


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


class UnitsMixin:
    def _declared_units(self):
        """The x and y units the *file* declares for the target block, each
        None when it declares none.

        One reader for both: the transmittance guard and _set_label used to
        read them separately, so in a multi-block file the unit the guard
        refused on and the unit the composed file was labelled with could
        disagree.

        ##XUNITS=/##YUNITS= first, then the JCAMP 6 ##UNITS= triple, which
        overrides them -- but only the target block's own. Deliberately
        ignores the caller's `axesUnits`: that is a display preference, and
        the guard is about what the data already is.

        Runs before _set_label, which is why the guard cannot read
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

    def _absorbance_extremes(self):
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

    def _to_transmittance(self, ys):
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
        declared = self._declared_units()['y']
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
        if self._carries_integrals():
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
        ys = self._refuse_unless_absorbance(ys)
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
        transmittance = self._to_percent(ys)

        self.converted_to_transmittance = True
        self.transmittance_recorded = True
        # kept for the peak tables: they are in the file's declared unit
        # too, so they need the same scaling the trace just had
        self.absorbance_scale = scale or 1.0
        return transmittance

    @staticmethod
    def _refuse_unless_absorbance(values, what=None):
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
    def _to_percent(cls, values, what=None):
        """Guarded conversion. The finiteness check on the result is a
        backstop for anything the input checks do not anticipate."""
        where = f'{what}: ' if what else ''
        values = cls._refuse_unless_absorbance(values, what)
        converted = absorbance_to_percent_transmittance(values)
        if converted.size and not np.isfinite(converted).all():
            raise UnconvertibleSpectrum(
                where + 'the conversion produced non-finite values; the '
                'series is not absorbance'
            )
        return converted

    def _set_x_unit(self):
        x_unit = None
        
        if 'axesUnits' in self.params and self.params.axes_units is not None:
          axesUnits = self.params.axes_units
          xUnit = axesUnits['xUnit']
          if xUnit != '':
            return xUnit

        try: # jcamp version 6
            # Trap A: this used to read UNITS[0], which for an NMR LINK file is
            # the *FID* block's SECONDS. That wrong answer happened to be load
            # bearing -- it stopped the Hz->ppm division below from running a
            # second time after FIRST/LAST were already divided by the observe
            # frequency. Reading the target block gives the honest HZ, so the
            # single-conversion rule is now enforced by _read_xs tracking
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

    def _peaks_to_transmittance(self, peaks):
        """The same guards the trace gets. A stored table that is not
        absorbance -- y = -400, or 75 -- became inf or 1e-73 and was written
        into ##PEAKTABLE as a coordinate."""
        if not peaks or not peaks.get('y'):
            return peaks
        scale = getattr(self, 'absorbance_scale', 1.0)
        values = [y * scale for y in peaks['y']]
        return {
            'x': peaks['x'],
            'y': self._to_percent(values, 'the stored peak table').tolist(),
        }
