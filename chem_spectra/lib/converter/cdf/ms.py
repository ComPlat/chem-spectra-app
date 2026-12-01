import numpy as np

from chem_spectra.lib.converter.ms_scans import MSScanConverter


class CdfMSConverter(MSScanConverter):
    """A mass spectrum read from netCDF (AIA): the points of every scan in
    one array, with each scan's first index."""

    def _read_data(self, base):
        return base.data

    def _read_runs(self):
        xs, ys, idxs = self.data['XS'], self.data['YS'], self.data['SCANINDEXS']
        # scan_index holds each scan's first point; the last scan runs to the
        # end of the data. Pairing consecutive starts alone dropped it.
        ends = list(idxs[1:]) + [len(xs)]
        runs = []
        for head, tail in zip(idxs, ends, strict=True):
            dxs, dys = xs[head:tail].data, ys[head:tail].data
            runs.append(np.transpose(np.array([dxs, dys])))
        return runs
