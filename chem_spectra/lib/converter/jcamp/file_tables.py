"""Integrals, multiplets and cyclic-voltammetry pairs a file carries.

A mixin of JcampCurveConverter (jcamp/curve.py), which it reads its state
from: the methods move here by concern, the class keeps every attribute.
"""

import numpy as np

from chem_spectra.lib.converter.share import json_object
from chem_spectra.lib.converter.jcamp.peaks import peak_table_rows
from chem_spectra.lib.shared.calc import (cal_cyclic_volta_shift_prev_offset_at_index)


# Real absorbance runs roughly 0-3; beyond this T = 10**(-A) underflows and
# the spectrum becomes a flat line.


class FileTablesMixin:
    def _carries_integrals(self):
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
        cleared = self._table_is_cleared(
            json_object(self.params.get('integration')))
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
            if self._record_has_rows(record):
                return True
        return False

    @staticmethod
    def _table_is_cleared(sent):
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

    def _record_has_rows(self, record):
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

    def _read_voltammetry_data_from_file(self):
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
    def _read_integration_from_file(self):
        target = self.dic.get('$OBSERVEDINTEGRALS')
        if target:
            self.itg_table = [peak_table_rows(target[0]), '\n']

    def _read_multiplicity_from_file(self):
        target1 = self.dic.get('$OBSERVEDMULTIPLETS')
        if target1:
            self.mpy_itg_table = [peak_table_rows(target1[0]), '\n']
        target2 = self.dic.get('$OBSERVEDMULTIPLETSPEAKS')
        if target2:
            self.mpy_pks_table = [peak_table_rows(target2[0]), '\n']

    def _check_cylic_volta_shifted_info(self):
        if not self.technique.cyclic_voltammetry:
            return
        
        cyclicvolta_data = self.params.cyclicvolta
        current_jcamp_idx = self.params.jcamp_idx
        offset = cal_cyclic_volta_shift_prev_offset_at_index(cyclicvolta_data, current_jcamp_idx)
        self.xs = np.array([x - offset for x in self.xs])
