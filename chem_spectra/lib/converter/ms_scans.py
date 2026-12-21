"""What the JCAMP and netCDF mass-spectrum readers share.

Both read a file into scans and then do the same thing with them: take the
target m/z, the edited scan and the peak threshold from the request or the
file, pick the scan to show automatically, and write a data table per scan.
They differ only in how the scans are read, so that is all a subclass gives:
`_read_data`, `_read_runs`, and how a scan is prepared (`_scan`, `_reduce`).

The msconvert reader (converter/msconvert.py) picks its scan with extra
tie-breaks of its own, and is not built on this.
"""

from chem_spectra.lib.converter.jcamp.techniques import technique_for
from chem_spectra.lib.shared.ms_scan import scan_ratios
from chem_spectra.lib.shared.number_text import xy_lines

# the m/z window around the target the auto-pick weighs, either side
MARGIN = 1
# the default peak threshold, as a fraction of the strongest peak
THRESHOLD_MS = 0.05


class MSScanConverter:
    def __init__(self, base):
        self.params = base.params
        self.datatypes = base.datatypes
        self.datatype = base.datatype
        self.typ = base.typ
        self.dic = base.dic
        self.title = base.title
        self.fname = base.fname
        self.data = self._read_data(base)
        # MS is a technique in SPECTRUM_TECHNIQUES like any other. Carrying
        # the descriptor is what lets BaseComposer._technique() resolve this
        # core directly. A JCAMP base may already carry it; a netCDF base is
        # MS by construction and never goes through JCAMP classification.
        self.technique = getattr(base, 'technique', None) or technique_for(self.typ)
        self.exact_mz, self.edit_scan, self.thres = self._read_params(base.params)
        self.bound_high = self.exact_mz + MARGIN
        self.bound_low = self.exact_mz - MARGIN
        self.runs = self._read_runs()
        self.spectra, self.auto_scan = self._decode(self.runs)
        self.datatables = self._datatables()

    # - - - what a subclass gives - - -

    def _read_data(self, base):
        raise NotImplementedError

    def _read_runs(self):
        raise NotImplementedError

    def _scan(self, run):
        """A run as a scan array of (m/z, intensity) rows."""
        return run

    def _reduce(self, scan):
        """The scan as stored and drawn."""
        return scan

    # - - - shared - - -

    def _read_params(self, params):
        exact_mz = params.get('mass', 0) if params else 0
        pscan = params.get('scan', None) if params else None
        escan = self.dic.get('$CSSCANEDITTARGET', [])
        escan = int(escan[0]) if len(escan) > 0 else None
        edit_scan = pscan or escan or None
        pthres = params.get('thres', None) if params else None
        ethres = self.dic.get('$CSTHRESHOLD', [])
        ethres = float(ethres[0]) * 100.0 if len(ethres) > 0 else None
        thres = pthres or ethres or (THRESHOLD_MS * 100.0)
        return exact_mz, edit_scan, thres

    def _decode(self, runs):
        """Every scan, and the 1-based index of the one to show: the
        strongest signal at the target m/z among the quiet scans, else the
        strongest at all."""
        spectra = []
        best_ratio, best_idx, backup_ratio, backup_idx = 0, 0, 0, 0
        # a file without a data table has no runs; it decodes to no scans,
        # which the callers refuse or leave out
        for idx, run in enumerate(runs or []):
            scan = self._scan(run)
            spectra.append(self._reduce(scan))
            ratio, noise_ratio, _ = scan_ratios(
                scan, self.bound_low, self.bound_high)
            if (best_ratio < ratio) and (noise_ratio <= 50.0):
                best_idx = idx
                best_ratio = ratio
            if backup_ratio < ratio:
                backup_idx = idx
                backup_ratio = ratio
        output_idx = best_idx if best_ratio > 10.0 else backup_idx
        return spectra, (output_idx + 1)

    def _datatables(self):
        dts = []
        for spc in self.spectra:
            xs = spc[:, 0]
            ys = spc[:, 1]
            dts.append({'dt': xy_lines(xs, ys), 'pts': xs.shape[0]})
        return dts
