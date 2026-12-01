import nmrglue as ng
import numpy as np  # noqa: F401

from chem_spectra.lib.converter.share import Params, parse_params, parse_solvent
from chem_spectra.lib.converter.jcamp.techniques import SPECTRUM_TECHNIQUES
from chem_spectra.lib.converter.jcamp.reader import block_from_headers


class FidBaseConverter:
    def __init__(self, dic, data, params=False, fname=''):
        # The processed-Bruker path hands parse_params' result; the raw-FID
        # path (TransformerModel.zip2cvp) the request's own dict. Wrapped,
        # not parsed, so both read alike and the values stay as they were.
        if isinstance(params, dict) and not isinstance(params, Params):
            params = Params(params)
        self.params = params
        self.dic = dic
        self.data = data
        self._set_properties()

    @classmethod
    def from_directory(cls, target_dir, params=False, fname=''):
        """Read a raw Bruker directory -- an upload with no processed data.

        This logic was written and then unreachable. A second `__init__`
        shadowed the one that called it, so the reader below was dead and the
        only caller, `zip2cvp`, passed `(target_dir, params, fname)` into the
        surviving `(dic, data, params, fname)` signature -- binding a path
        string to `dic`. A Bruker zip carrying no `pdata` therefore raised
        AttributeError out of the request. Both fixtures here ship processed
        data, so no test reached it.
        """
        params = parse_params(params)
        dic, data = cls._read_directory(params, target_dir, fname)
        return cls(dic, data, params, fname)

    @staticmethod
    def _read_directory(params, target_dir, fname):
        dic, data = ng.bruker.read(target_dir)
        udic = ng.bruker.guess_udic(dic, data).get(0) or {}
        # process dic
        dic['.OBSERVENUCLEUS'] = f"^{udic.get('label')}"
        dic['.OBSERVEFREQUENCY'] = [udic.get('obs')]
        dic['.SOLVENTNAME'] = dic.get('acqus', {}).get('SOLVENT')
        dic['.SHIFTREFERENCE'] = dic.get('acqus', {}).get('SOLVENT')
        dic['.PULSESEQUENCE'] = dic.get('acqus', {}).get('PULPROG')
        num_pts = data.shape[-1]
        offset = (float(dic['acqus']['SW']) / 2) - (float(dic['acqus']['O1']) / float(dic['acqus']['BF1']))     # noqa: E501
        pt_head = float(dic['acqus']['SW']) - offset
        pt_tail = -offset
        dic['$OFFSET'] = [offset]
        dic['FIRSTX'] = [pt_head]
        dic['LASTX'] = [pt_tail]
        dic['XUNITS'] = ['PPM']
        dic['YUNITS'] = ['ARBITRARY']
        dic['TITLE'] = [f"FID {'.'.join(fname.split('.')[:-1])}"]
        dic['$CSSOLVENTX']     = [f'{offset:.6f}']
        dic['$CSSOLVENTVALUE'] = ['0.000000']
        dic['$CSSOLVENTNAME']  = ['AUTO-OFFSET']
        # process data (i.e. ys)
        data = ng.bruker.remove_digital_filter(dic, data)  # remove the digital filter   # noqa: E501
        data = ng.proc_base.zf_size(data, num_pts)    # zero fill to 32768 points   # noqa: E501
        data = ng.proc_base.fft(data)               # Fourier transform
        # p0, p1 = ng.process.proc_autophase.manual_ps(data)
        # data = ng.proc_base.ps(data, p0=-60, p1=200)
        # `PULPROG` only decides whether the DEPT phasing applies. An `acqus`
        # that does not name one is not a DEPT experiment as far as anything
        # here can tell, so it takes the ordinary phasing.
        if 'dept' not in (dic['.PULSESEQUENCE'] or ''):
            data_am = ng.process.proc_autophase.autops(data, 'acme')  # phase correction    # noqa: E501
            data_pm = ng.process.proc_autophase.autops(data, 'peak_minima')  # phase correction     # noqa: E501
            data = data_am if (data_am.min() > data_pm.min()) else data_pm
        else:
            data = ng.proc_base.ps(data, p0=0, p1=210)
            data_pm = ng.process.proc_autophase.autops(data, 'peak_minima')  # phase correction     # noqa: E501
            data = data_pm
        data = ng.process.proc_bl.baseline_corrector(data, wd=20)  # baseline correction     # noqa: E501
        data = ng.proc_base.di(data)                # discard the imaginaries
        data = ng.proc_base.rev(data)               # reverse the data
        return dic, data


    def _set_properties(self):
        self.datatypes = ['NMR SPECTRUM']
        self.datatype = 'NMR SPECTRUM'
        # Not a JCAMP file: this core's own header dict is its only block.
        self.target = block_from_headers(self.dic)
        self.dataclass = None
        self.data_format = None
        self.title = self.dic.get('TITLE', [''])[0]
        self.typ = 'NMR'
        # A FID is NMR by construction, so the descriptor is known here
        # without consulting data_type.json. It has to be set: this converter
        # is handed to JcampCurveConverter (model/transformer.py:213),
        # which reads the descriptor off whatever base it is given.
        self.technique = SPECTRUM_TECHNIQUES['NMR']
        self.fname = '.'.join(self.params.get('fname').split('.')[:-1])
        self.is_em_wave = self._is_em_wave()
        self.is_ir = self._is_ir()
        self.is_tga = self._is_tga()
        self.is_gc = self._is_gc()
        self.is_uv_vis = self._is_uv_vis()
        self.is_hplc_uv_vis = self._is_hplc_uv_vis()
        self.is_xrd = self._is_xrd()
        self.is_cyclic_volta = self._is_cyclic_volta()
        self.is_cds = self._is_cds()
        # A free induction decay is an NMR measurement by definition, and
        # self.typ is the literal 'NMR' above. This used to call a predicate
        # testing typ against ten other techniques, which could never match:
        # dead code that read like live dispatch.
        self.non_nmr = False
        self.ncl = self._ncl()
        self.simu_peaks = self._read_simu_peaks()
        self.solv_peaks = []
        self._read_solvent()

    def _is_em_wave(self):
        return self.typ in ['INFRARED', 'RAMAN', 'UVVIS']

    def _is_ir(self):
        return self.typ in ['INFRARED']

    def _is_tga(self):
        return self.typ in ['THERMOGRAVIMETRIC ANALYSIS']

    def _is_gc(self):
        return self.typ in ['GAS CHROMATOGRAPHY']

    def _is_uv_vis(self):
        return self.typ in ['UVVIS']

    def _is_hplc_uv_vis(self):
        return self.typ in ['HPLC UVVIS']

    def _is_xrd(self):
        return self.typ in ['X-RAY DIFFRACTION']

    def _is_cyclic_volta(self):
        return self.typ in ['CYCLIC VOLTAMMETRY']

    def _is_cds(self):
        return self.typ in ['CIRCULAR DICHROISM SPECTROSCOPY']

    def _ncl(self):
        try:
            ncls = self.dic.get('NUC1') or self.dic.get('.OBSERVENUCLEUS')
            if '^1H' in ncls:
                return '1H'
            elif '13C' in ncls:
                return '13C'
            elif '19F' in ncls:
                return '19F'
            elif '31P' in ncls:
                return '31P'
            elif '15N' in ncls:
                return '15N'
            elif '29Si' in ncls:
                return '29Si'
        except TypeError:  # no nucleus recorded
            pass
        return '13C'

    def _read_simu_peaks(self):
        target = self.dic.get('$CSSIMULATIONPEAKS', [])
        if target:
            target = [float(t) for t in target[0].split('\n')]
            return sorted(target)
        return []

    def _read_solvent(self):
        parse_solvent(self)

