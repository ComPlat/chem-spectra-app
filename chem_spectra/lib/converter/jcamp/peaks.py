"""Peaks: the tables a file stores, the picker, and the solvent signals left out of what it picks.

A mixin of JcampCurveConverter (jcamp/curve.py), which it reads its state
from: the methods move here by concern, the class keeps every attribute.
"""

import numpy as np
from scipy import signal

from chem_spectra.lib.converter.jcamp.units import absorbance_scale


# Real absorbance runs roughly 0-3; beyond this T = 10**(-A) underflows and
# the spectrum becomes a flat line.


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


class PeaksMixin:
    def _peaks_point_down(self):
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
        declared = self._declared_units()['y']
        if absorbance_scale(declared) is not None:
            # every unit with a known absorbance scale, not only the
            # unscaled spellings: an infrared trace in mAU is absorbance
            # and its bands are maxima, whatever the technique defaults to
            return False
        return self.technique.peaks_inverted

    def _peak_threshold(self):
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
            absorbance = self._absorbance_extremes()
            if absorbance is not None:
                a_min, a_max = absorbance
                return round(float(10.0 ** (a_min - self.threshold * a_max)), 6)
        if self.technique.peaks_inverted and not self.peaks_point_down:
            # Stored as absorbance, for a technique whose threshold is a %T
            # fraction (infrared: "dips below 93% of the maximum"). The linear
            # mirror (0.07 of the absorbance maximum) dropped weak bands as
            # the strongest one grew, so the same measurement picked fewer
            # peaks stored in A than converted to %T. Carried through
            # Beer-Lambert instead: T <= threshold * T_max is
            # A >= A_min - log10(threshold).
            fraction = self._absorbance_cut_fraction()
            if fraction is not None:
                return fraction
        # rounded so the value stays legible wherever it is logged or
        # compared: 1.0 - 0.93 is 0.06999999999999995 in binary floating
        # point.
        return round(1.0 - self.threshold, 6)

    def _absorbance_cut_fraction(self):
        """The %T threshold as a fraction of the stored absorbance maximum,
        or None where the file does not declare absorbance (the quantity is
        then unknown, and the linear fallback stays) or the trace cannot
        carry it."""
        scale = absorbance_scale(self._declared_units()['y'])
        if scale is None or not 0.0 < self.threshold < 1.0:
            return None
        ys = np.asarray(self.ys, dtype=float)
        if ys.size == 0 or not np.isfinite(ys).all():
            return None
        y_min, y_max = float(np.min(ys)), float(np.max(ys))
        if y_max <= 0:
            return None
        # in the stored units: mAU and the like are scaled to A and back
        cut = y_min - float(np.log10(self.threshold)) / scale
        return round(cut / y_max, 6)

    def _peak_table(self, key, position):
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

    def _read_auto_peaks(self):
        if self.params.clear or self.clear:
            return

        try:  # legacy
            auto_x = []
            auto_y = []
            pas = self._peak_table('PEAKASSIGNMENTS', 0).split('\n')[1:]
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
                pas = self._peak_table('PEAKTABLE', 1).split('\n')[1:]
                for pa in pas:
                    info = pa.replace(' ', '').split(',')
                    auto_x.append(float(info[0]))
                    auto_y.append(float(info[1]))
                if len(auto_x) == 0:
                    return
                self.auto_peaks = {'x': auto_x, 'y': auto_y}
        except (AttributeError, IndexError, ValueError):
            pass

    def _read_edit_peaks(self):
        if self.params.clear or self.clear:
            return

        try:  # legacy
            edit_x = []
            edit_y = []
            pas = self._peak_table('PEAKASSIGNMENTS', 1).split('\n')[1:]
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
                pas = self._peak_table('PEAKTABLE', 0).split('\n')[1:]
                for pa in pas:
                    info = pa.replace(' ', '').split(',')
                    edit_x.append(float(info[0]))
                    edit_y.append(float(info[1]))
                if len(edit_x) == 0:
                    return
                self.edit_peaks = {'x': edit_x, 'y': edit_y}
        except (AttributeError, IndexError, ValueError):
            pass

    def _parse_edit(self):
        peaks_str = self.params.peaks_str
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

    def _exec_peak_picking_logic(self, refresh_solvent=False):
        # Polarity comes from what the y axis measures (_peaks_point_down)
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

    def _reference_window(self):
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

    def _filter_solvent_peaks(self, peaks):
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
        reference_window = self._reference_window()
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

    def _run_auto_pick_peak(self):
        peak_idxs = self._exec_peak_picking_logic()
        auto_peaks = [{'x': self.xs[idx], 'y': self.ys[idx]} for idx in peak_idxs]
        auto_peaks.sort(key=lambda d: d['y'], reverse=True)

        if self.peaks_point_down:
            # sorted by descending y, so the deepest dips are at the end
            auto_peaks = auto_peaks[-100:]
        elif self.ncl == '13C':
            simu_length = len(self.simu_peaks)
            simu_length = simu_length if simu_length > 1 else 50
            auto_peaks = auto_peaks[:200]
            auto_peaks = self._filter_solvent_peaks(auto_peaks)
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
            auto_peaks = self._filter_solvent_peaks(auto_peaks)
            edit_x = [peak['x'] for peak in auto_peaks]
            edit_y = [peak['y'] for peak in auto_peaks]
            self.edit_peaks = {'x': edit_x, 'y': edit_y}
        else:
            auto_peaks = auto_peaks[:100]

        auto_x = [peak['x'] for peak in auto_peaks]
        auto_y = [peak['y'] for peak in auto_peaks]
        self.auto_peaks = {'x': auto_x, 'y': auto_y}

    def _read_peak_from_file(self):
        self._read_auto_peaks()
        self._read_edit_peaks()
        if self.converted_to_transmittance:
            # Every peak read so far was picked on the absorbance trace. The
            # automatic ones are re-picked, because an absorbance band and a
            # %T dip are not at the same place; the old table is wrong in
            # position as well as scale.
            self.auto_peaks = None
        if not self.auto_peaks or not self.params.delta == 0.0:
            self._run_auto_pick_peak()
        if self.params.peaks_str is not None:
            self._parse_edit()
        if self.converted_to_transmittance:
            # Edited peaks are the user's choice, so they keep their x and
            # only change units -- whether they came from the file or from
            # this request's peaks_str, which was sent by an editor showing
            # the absorbance trace. Converted once, and only the table that
            # survives: converting a stored table the request is about to
            # replace could refuse the whole conversion over numbers that
            # were on their way out.
            self.edit_peaks = self._peaks_to_transmittance(self.edit_peaks)

    def _refresh_solvent(self):
        if self.ncl == '13C':
            ref_name = (
                self.params.ref_name or
                self.dic.get('$CSSOLVENTNAME', [''])[0]
            )
            if ref_name and ref_name != '- - -':
                return
            # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            peak_idxs = self._exec_peak_picking_logic(refresh_solvent=True)[:100]  # noqa: E501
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
