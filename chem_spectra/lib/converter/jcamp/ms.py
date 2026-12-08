import numpy as np

from chem_spectra.lib.converter.jcamp.data_parse import make_ms_data_xsys
from chem_spectra.lib.converter.ms_scans import MSScanConverter
from chem_spectra.lib.converter.share import reduce_pts


class JcampMSConverter(MSScanConverter):
    """A mass spectrum read from JCAMP: one scan per page."""

    def _read_data(self, base):
        return make_ms_data_xsys(base)

    def _read_runs(self):
        return self.data

    def _scan(self, run):
        # a page can arrive wrapped in a leading axis of one
        if isinstance(run, np.ndarray) and run.ndim == 3 and run.shape[0] == 1:
            return run[0]
        return run

    def _reduce(self, scan):
        return reduce_pts(scan)
