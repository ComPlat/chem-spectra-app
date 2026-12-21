import csv
import json
import re
import tempfile

import matplotlib.path as mpath
import numpy as np
from matplotlib import ticker
from matplotlib.patches import FancyArrowPatch

from chem_spectra.lib.converter.share import json_object
from chem_spectra.lib.composer.base import (  # noqa: F401
    extrac_dic, calc_npoints, BaseComposer
)
from chem_spectra.lib.composer.integration_utils import group_visual_splits
from chem_spectra.lib.shared.calc import (
    calc_mpy_center, calc_ks, get_curve_endpoint, cal_slope,
)
from chem_spectra.lib.shared.figure import (
    drawing, label_in_powers_of_ten, new_figure, power_of_ten, save_png,
)


TEXT_SPECTRUM_ORIG = '$$ === CHEMSPECTRA SPECTRUM ORIG ===\n'
TEXT_INTEGRATION = '$$ === CHEMSPECTRA INTEGRATION ===\n'
TEXT_MULTIPLICITY = '$$ === CHEMSPECTRA MULTIPLICITY ===\n'


def flip_overlay_if_inverted(ax, inverted):
    """Draw an overlay the other way up when every curve asks for it.

    The overlay counterpart of the `draw_y_inverted` flip in `tf_img`: the
    data is never mirrored, so an overlay that skipped this would draw an
    inverted file upright beside others and inverted on its own. A figure
    has one y axis, so it flips only when all curves agree; a mixed overlay
    stays upright rather than misdrawing some of them. `inverted` holds one
    flag per plotted curve. Returns whether the curves disagreed.
    """
    if inverted and all(inverted):
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(ymax, ymin)
    return any(inverted) and not all(inverted)


class CurveComposer(BaseComposer):
    """The JCAMP and image writer for a 1D curve.

    Its core is a `JcampCurveConverter`, or an `NMRiumDataConverter` for
    `tf_jcamp` only. Every core declares what this class reads
    unconditionally -- `technique`, `params`, `transmittance_recorded`,
    `draw_y_inverted`, `peaks_point_down` -- so nothing here guesses a
    default for a missing attribute.
    """

    def __init__(self, core):
        super().__init__(core)
        self.title = core.fname
        self._cv_density_scale = 1.0
        self._cv_axis_base = 1.0
        self._cv_axis_exp = 0
        self._override_cv_density_label()
        self.meta = self._compose()

    def _cv_display_info(self):
        if not self._technique().cyclic_voltammetry:
            return None

        params = self.core.params

        cv_state = (
            params.get('cyclicvoltaSt')
            or params.get('cyclicvolta')
            or params.get('cyclic_volta')
        )
        cv_state = cv_state or {}
        if isinstance(cv_state, str):
            try:
                cv_state = json.loads(cv_state)
            except ValueError:
                cv_state = {}

        axis_display = cv_state.get('axisDisplay') or {}
        cv_display = cv_state.get('cvDisplay', None)
        if isinstance(cv_display, str):
            try:
                cv_display = json.loads(cv_display)
            except ValueError:
                cv_display = None

        return {
            'axis_display': axis_display,
            'cv_display': cv_display,
            'area_unit': cv_state.get('areaUnit'),
            'use_current_density': cv_state.get('useCurrentDensity'),
        }

    def _override_cv_density_label(self):
        try:
            info = self._cv_display_info()
            if not info:
                return
            axis_display = info.get('axis_display') or {}
            cv_display = info.get('cv_display') or {}

            x_label = axis_display.get('xLabel')
            if x_label:
                self.core.label['x'] = x_label

            y_label = axis_display.get('yLabel')
            if y_label:
                mode = str(cv_display.get('mode') or '').lower()
                use_density = bool(info.get('use_current_density')) or mode == 'density'
                if use_density:
                    lowered = str(y_label).lower()
                    if 'density' in lowered or '/' in lowered:
                        self.core.label['y'] = y_label
                    else:
                        area_unit = info.get('area_unit') or 'cm²'
                        self.core.label['y'] = f"Current density ({y_label}/{area_unit})"
                else:
                    self.core.label['y'] = y_label
        except (AttributeError, TypeError):
            pass

    def _header_base(self):
        return [
            '\n',
            TEXT_SPECTRUM_ORIG,
            f'##TITLE={self.title}\n',
            '##JCAMP-DX=5.00\n',
            f'##DATA TYPE={self.core.datatype}\n',
            '##DATA CLASS=XYDATA\n',
            '##$CSCATEGORY=SPECTRUM\n',
            f"##ORIGIN={extrac_dic(self.core, 'ORIGIN')}\n",
            f"##OWNER={extrac_dic(self.core, 'OWNER')}\n",
        ]

    def _calc_nucleus_by_boundary(self):
        delta = self.core.boundary['x']['max'] - self.core.boundary['x']['min']
        nucleus = '^1H' if abs(delta) < 40.0 else '^13C'
        return nucleus

    def _get_nucleus(self):
        nuc_orig = extrac_dic(self.core, '.OBSERVENUCLEUS')
        nuc_modf = re.sub('[^A-Za-z0-9]+', '', nuc_orig).lower()
        is_valid = ('13c' in nuc_modf) or ('1h' in nuc_modf) or ('19f' in nuc_modf) or ('31p' in nuc_modf) or ('15n' in nuc_modf) or ('29si' in nuc_modf)   # noqa: E501
        nucleus = nuc_orig if is_valid else self._calc_nucleus_by_boundary()
        return nucleus

    def _header_nmr(self):
        header_lines = []

        # Append each line only if the extracted value is not empty
        observe_frequency = extrac_dic(self.core, '.OBSERVEFREQUENCY')
        if observe_frequency:
            header_lines.append(f'##.OBSERVE FREQUENCY={observe_frequency}\n')

        observe_nucleus = self._get_nucleus()
        if observe_nucleus:
            header_lines.append(f'##.OBSERVE NUCLEUS={observe_nucleus}\n')

        spectrometer_data_system = extrac_dic(self.core, 'SPECTROMETER/DATASYSTEM')
        if spectrometer_data_system:
            header_lines.append(f'##SPECTROMETER/DATA SYSTEM={spectrometer_data_system}\n')

        shift_reference = extrac_dic(self.core, '.SHIFTREFERENCE')
        if shift_reference:
            header_lines.append(f'##.SHIFT REFERENCE={shift_reference}\n')

        solvent_name = extrac_dic(self.core, '.SOLVENTNAME')
        if solvent_name:
            header_lines.append(f'##.SOLVENT NAME={solvent_name}\n')

        pulse_sequence = extrac_dic(self.core, '.PULSESEQUENCE')
        if pulse_sequence:
            header_lines.append(f'##.PULSE SEQUENCE={pulse_sequence}\n')

        return header_lines

    def _header_params(self):
        return [
            f"##XUNITS={self.core.label['x']}\n",
            f"##YUNITS={self.core.label['y']}\n",
            f"##XFACTOR={self.core.factor['x']}\n",
            f"##YFACTOR={self.core.factor['y']}\n",
            f'##FIRSTX={self.core.first_x}\n',
            f'##LASTX={self.core.last_x}\n',
            f"##MAXX={self.core.boundary['x']['max']}\n",
            f"##MAXY={self.core.boundary['y']['max']}\n",
            f"##MINX={self.core.boundary['x']['min']}\n",
            f"##MINY={self.core.boundary['y']['min']}\n"
        ] + self._header_processing()

    def _header_processing(self):
        """What the client asked us to do to the signal, if anything.

        Emitted only when asked for: absence means the instruction was not
        given, which is different from being given as false.
        """
        lines = []
        # transmittance_recorded alone: a conversion on this request sets
        # both, so the second was never the one that answered.
        if self.core.transmittance_recorded:
            lines.append('##$CSTRANSMITTANCE=true\n')
        if self.core.draw_y_inverted:
            lines.append('##$CSINVERTY=true\n')
        return lines

    def _gen_headers_spectrum_orig(self):
        if self._technique().em_wave or not self._technique().nmr_headers:
            return self._header_base() + self._header_params()
        else:
            return self._header_base() + \
                self._header_nmr() + self._header_params()

    def _gen_headers_im(self):
        return [
            '$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ===\n',
        ]

    def _gen_headers_integration(self):
        return [
            '##$OBSERVEDINTEGRALS= (X Y Z)\n',
        ]

    def _gen_headers_integration_groups(self):
        return [
            '##$OBSERVEDINTEGRALSGROUPS= (X Y)\n',
        ]

    def _gen_headers_csit_factor(self):
        return [
            '##$CSITFACTOR=\n',
        ]

    def _gen_headers_csit_area(self):
        return [
            '##$CSITAREA=\n',
        ]

    def _gen_headers_mpy_integ(self):
        return [
            '##$OBSERVEDMULTIPLETS=\n',
        ]

    def _gen_headers_mpy_peaks(self):
        return [
            '##$OBSERVEDMULTIPLETSPEAKS=\n',
        ]

    def _gen_header_simulation(self):
        return [
            '$$ === CHEMSPECTRA SIMULATION ===\n',
            '##$CSSIMULATIONPEAKS=\n',
        ]

    def _gen_header_cyclic_voltammetry(self):
        return [
            '$$ === CHEMSPECTRA CYCLIC VOLTAMMETRY ===\n',
        ]

    def _gen_header_sec(self):
        core_dic = self.core.dic
        sec_data_key = ['MN', 'MW', 'MP', 'D']
        result = []
        for key in sec_data_key:
            dic_value = core_dic.get(key, [])
            key_str = f"##{key}={dic_value[0]}\n" if len(dic_value) > 0 else f'##{key}=\n'
            result.append(key_str)
        return result

    def _gen_header_user_input_meta_data(self):
        if self._technique().dsc_metadata:
            dsc_meta_data = self.core.params.get('dsc_meta_data', None)
            melting_point, tg_value = '', ''
            if dsc_meta_data is not None:
                melting_point = dsc_meta_data.get('meltingPoint', '')
                tg_value = dsc_meta_data.get('tg', '')
            else:
                melting_point_arr = self.core.dic.get('MELTINGPOINT', [''])
                tg_value_arr = self.core.dic.get('TG', [''])
                melting_point = melting_point_arr[0]
                tg_value = tg_value_arr[0]
            return [
                f'##MELTINGPOINT={melting_point}\n',
                f'##TG={tg_value}\n'
            ]
        return []

    def _get_xy_of_peak(self, peak):
        if peak is None:
            return '', ''
        x = peak['x'] or ''
        y = peak['y'] or ''
        return x, y

    def _gen_cyclic_voltammetry_medadata(self):
        meta = []
        scan_rate = self.core.dic.get('SCANRATE', [0.1])[0]
        x_values = self.core.xs
        spectrum_direction = ''
        if len(x_values) > 2:
            spectrum_direction = 'NEGATIVE' if x_values[0] > x_values[1] else 'POSITIVE'

        cv_params = self.core.params.get('cyclicvolta', {}) or {}
        if isinstance(cv_params, str):
            cv_params = json.loads(cv_params)

        area_value = cv_params.get('areaValue', '')
        area_unit = cv_params.get('areaUnit', '')
        use_current_density = cv_params.get('useCurrentDensity', False)

        meta.append(f"##$CSSCANRATE={scan_rate}\n")
        meta.append(f"##$CSSPECTRUMDIRECTION={spectrum_direction}\n")
        meta.append(f"##$CSWEAREAVALUE={area_value}\n")
        meta.append(f"##$CSWEAREAUNIT={area_unit}\n")
        meta.append(f"##$CSCURRENTMODE={'DENSITY' if use_current_density else 'CURRENT'}\n")
        return meta

    def _gen_cyclic_voltammetry_data_peaks(self):
        content = ['##$CSCYCLICVOLTAMMETRYDATA=\n']
        if self._technique().cyclic_voltammetry:
            listMaxMinPeaks = self.core.max_min_peaks_table
            if self.core.params.list_max_min_peaks is not None:
                listMaxMinPeaks = self.core.params.list_max_min_peaks

            x_max = np.max(self.core.xs)
            arr_max_x_indices = np.where(self.core.xs == x_max)
            y_pecker = 0
            if (arr_max_x_indices[0][0]):
                idx = arr_max_x_indices[0][0]
                y_pecker = self.core.ys[idx]

            for peak in listMaxMinPeaks:
                max_peak, min_peak = None, None
                if 'max' in peak:
                    max_peak = peak['max']
                if 'min' in peak:
                    min_peak = peak['min']
                x_max_peak, y_max_peak = self._get_xy_of_peak(max_peak)
                x_min_peak, y_min_peak = self._get_xy_of_peak(min_peak)

                x_pecker = ''
                if 'pecker' in peak and peak['pecker'] is not None:
                    pecker = peak['pecker']
                    x_pecker = pecker['x']
                    y_pecker = pecker['y']
                    x_pecker = f"{float(x_pecker)}"

                if (x_max_peak == '' and x_min_peak == '' and x_pecker == ''):
                    # ignore if missing both max and min peak
                    continue

                if (x_max_peak == '' or x_min_peak == ''):
                    delta = ''
                else:
                    delta = abs(x_max_peak - x_min_peak)

                # calculate ratio
                if (y_min_peak == '' or y_max_peak == ''):
                    ratio = ''
                else:
                    first_expr = abs(y_min_peak) / abs(y_max_peak)
                    second_expr = 0.485 * abs(y_pecker) / abs(y_max_peak)
                    ratio = first_expr + second_expr + 0.086
                    if (y_pecker) == 0:
                        y_pecker = ''

                is_ref = peak.get('isRef', False)
                is_ref_in_number = 1 if is_ref else 0
                content.append(
                    f'({x_max_peak}, {y_max_peak}, {x_min_peak}, {y_min_peak}, {ratio}, {delta}, {x_pecker}, {y_pecker}, {is_ref_in_number})\n'  # noqa: E501
                )

        return content

    def _compose(self):
        meta = []
        meta.extend(self._gen_headers_spectrum_orig())
        if self._technique().sec_headers:
            meta.extend(self._gen_header_sec())
        meta.extend(self._gen_header_user_input_meta_data())
        meta.extend(self.gen_spectrum_orig())
        meta.extend(self._gen_headers_im())
        integration_info = self.gen_integration_info()
        if integration_info:
            meta.extend(self._gen_headers_integration())
            meta.extend(integration_info)
        integration_groups = self.gen_integration_groups_info()
        if integration_groups:
            meta.extend(self._gen_headers_integration_groups())
            meta.extend(integration_groups)
        csit_factor = self.gen_csit_factor_info()
        if csit_factor:
            meta.extend(self._gen_headers_csit_factor())
            meta.extend(csit_factor)
        csit_area = self.gen_csit_area_info()
        if csit_area:
            meta.extend(self._gen_headers_csit_area())
            meta.extend(csit_area)
        if self._technique().multiplicity:
            meta.extend(self._gen_headers_mpy_integ())
            meta.extend(self.gen_mpy_integ_info())
            meta.extend(self._gen_headers_mpy_peaks())
            meta.extend(self.gen_mpy_peaks_info())
        meta.extend(self._gen_header_simulation())
        meta.extend(self.gen_simulation_info())
        if self._technique().cyclic_voltammetry:
            meta.extend(self._gen_header_cyclic_voltammetry())
            meta.extend(self._gen_cyclic_voltammetry_medadata())
            meta.extend(self._gen_cyclic_voltammetry_data_peaks())
        meta.extend(self.gen_ending())

        meta.extend(self.gen_headers_peaktable_edit())
        meta.extend(self.gen_edit_peaktable())
        meta.extend(self.gen_ending())

        meta.extend(self.gen_headers_peaktable_auto())
        meta.extend(self.gen_auto_peaktable())
        meta.extend(self.gen_ending())

        meta.extend(self.generate_original_metadata())

        meta.extend(self.gen_ending())
        # the root header goes on last: it has to declare how many children
        # the body turned out to have
        return self.gen_headers_root(self.count_child_blocks(meta)) + meta

    def _plt_nbins(self):
        return 20

    def _label_headroom(self):
        """How far above the trace the plot extends, for the peak labels.

        Upward bands carry their labels above the trace and need the room;
        dips carry them below and do not. It follows the picker, as the
        marker direction does: keyed on the technique, an infrared file in
        absorbance got a dip's 1.1 and clipped its labels, and a UV/VIS trace
        converted to %T got the reverse.
        """
        return 1.1 if self.core.peaks_point_down else 1.5

    def _fakto(self):
        """Which way the peak marker points, on screen.

        It follows the picker, so a marker cannot sit on the opposite side
        of the trace from the peak it marks; keyed on the technique, it did
        exactly that for an infrared file in absorbance.

        And it follows the viewport. `draw_y_inverted` flips the y axis, so
        a trace that dips in the data rises on screen -- but the marker is
        a Path in points, which the flip does not touch. It kept pointing
        the way it had, straight into the body of the peak.
        """
        points_down = self.core.peaks_point_down
        if self.core.draw_y_inverted:
            points_down = not points_down
        return -1 if points_down else 1

    def _rotated_anchor(self):
        """`ha`/`va` for the rotated data labels, the way the viewport shows
        them.

        The multiplet and integral labels sit just below their feature in
        *data* space and are anchored `right`/`top` in *screen* space, which
        the inverted ylim does not touch. Unflipped, `7.111 (m)` ran across
        the cluster it names and the integral value reached into the trace
        instead of its margin.

        With `rotation=90` and `rotation_mode='anchor'` the two alignments
        swap axes: `ha` places the text vertically on screen and `va` places
        it horizontally (measured: `right`/`top` sits +0..+10.3 px across and
        -48..0 px down; `left`/`bottom` sits -10.3..0 across and 0..+48 down).
        Only the vertical side belongs to the flip -- `invert_y` inverts the
        y axis, not the x -- so `va` stays `top` and the label keeps its side
        of its own centre line. This is the defect the integral label had.
        """
        if self.core.draw_y_inverted:
            return {'ha': 'left', 'va': 'top'}
        return {'ha': 'right', 'va': 'top'}

    def _integral_anchor(self):
        """The same, for the integral value label, which carried no `va` at
        all and so used matplotlib's `baseline`.

        Its own pair rather than the multiplet's: giving it `va='top'`
        upright moved every integral label across its centre line on every
        upright preview, which is the common case and nothing to do with
        inversion.
        """
        if self.core.draw_y_inverted:
            return {'ha': 'left'}
        return {'ha': 'right'}

    def _label_offset(self, points):
        """A label offset in points, the way the viewport shows it.

        The annotations sit beyond the peak in *data* space, which the
        inverted ylim carries along with everything else, and are then
        nudged outwards by an offset in *screen* space, which it does not.
        Unflipped, that nudge pulled every label back over the peak it
        names.
        """
        if self.core.draw_y_inverted:
            return (0, -points)
        return (0, points)

    def _ensure_itg_mpy_from_core_tables(self):
        """Read the integrals and multiplets the file itself carries.

        Only when the request brought none of its own, and it is not an
        edit. Lines too short to hold a record, or whose numbers do not
        parse, are skipped, and so is a multiplet with no peaks:
        `calc_mpy_center` divides by the peak count.
        """
        refShift = self.refShift
        integration = json_object(self.core.params.integration)
        from_file = (not integration.get('edited')
                     and 'originStack' not in integration)
        if len(self.all_itgs) == 0 and len(self.core.itg_table) > 0 and from_file:
            for itg in self.core.itg_table[0].split('\n'):
                split_itg = itg.replace('(', '').replace(')', '').split(',')
                if len(split_itg) > 2:
                    try:
                        self.all_itgs.append({
                            'xL': float(split_itg[0].strip()),
                            'xU': float(split_itg[1].strip()),
                            'area': float(split_itg[2].strip()),
                        })
                    except ValueError:
                        continue  # not a data row

        if (self._technique().multiplicity and len(self.mpys) == 0
                and len(self.core.mpy_itg_table) > 0
                and len(self.core.mpy_pks_table) > 0 and from_file):
            tmp_dic_mpy_peaks = {}
            for peak in self.core.mpy_pks_table[0].split('\n'):
                split_peak = peak.replace('(', '').replace(')', '').split(',')
                if len(split_peak) < 3:
                    continue
                try:
                    peak_xy = {
                        'x': float(split_peak[1].strip()),
                        'y': float(split_peak[2].strip()),
                    }
                except ValueError:
                    continue  # not a data row
                tmp_dic_mpy_peaks.setdefault(split_peak[0].strip(), []).append(peak_xy)

            for mpy in self.core.mpy_itg_table[0].split('\n'):
                split_mpy = mpy.replace('(', '').replace(')', '').split(',')
                if len(split_mpy) <= 7:
                    continue
                peaks = tmp_dic_mpy_peaks.get(split_mpy[0].strip(), [])
                if not peaks:
                    continue
                try:
                    bounds = [float(v.strip()) for v in split_mpy[1:5]]
                except ValueError:
                    continue  # not a data row
                self.mpys.append({
                    'mpyType': split_mpy[6].strip(),
                    'xExtent': {
                        'xL': bounds[0] + refShift,
                        'xU': bounds[1] + refShift,
                    },
                    'yExtent': {
                        'yL': bounds[2] + refShift,
                        'yU': bounds[3] + refShift,
                    },
                    'peaks': peaks,
                    'area': 1.0,
                })

    def _peak_markers(self):
        """`(peak marker, reference marker)`: a tick above the peak, and the
        same tick with a circle for a CV reference pair."""
        faktor = self._fakto()
        path_data = [
            (mpath.Path.MOVETO, (0, faktor * 5)),
            (mpath.Path.LINETO, (0, faktor * 20)),
        ]
        codes, verts = zip(*path_data, strict=True)
        marker = mpath.Path(verts, codes)

        circle = mpath.Path.unit_circle()
        cirle_verts = np.concatenate([circle.vertices, verts])
        cirle_codes = np.concatenate([circle.codes, codes])
        cut_star_marker = mpath.Path(cirle_verts, cirle_codes)
        return marker, cut_star_marker

    def _cv_peaks(self, ax, h):
        """The CV max/min pairs, as `(x, y)` lists of peaks, peckers and the
        reference pair, scaled for display; each peak and reference labelled
        with its values."""
        display_scale = getattr(self, '_cv_density_scale', 1.0)
        x_peaks, y_peaks = [], []
        x_peckers, y_peckers = [], []
        x_peaks_ref, y_peaks_ref = [], []
        for peak in self.core.params.list_max_min_peaks or []:
            x_max_peak, y_max_peak = self._get_xy_of_peak(peak.get('max'))
            x_min_peak, y_min_peak = self._get_xy_of_peak(peak.get('min'))
            if x_max_peak == '' and x_min_peak == '':
                # ignore if missing both max and min peak
                continue
            if x_max_peak == '' and y_max_peak == '':
                x_peaks.append(x_min_peak)
                y_peaks.append(y_min_peak)
            elif x_min_peak == '' and y_min_peak == '':
                x_peaks.append(x_max_peak)
                y_peaks.append(y_max_peak)
            elif peak.get('isRef', False):
                x_peaks_ref.extend([x_max_peak, x_min_peak])
                y_peaks_ref.extend([y_max_peak, y_min_peak])
            else:
                x_peaks.extend([x_max_peak, x_min_peak])
                y_peaks.extend([y_max_peak, y_min_peak])

            if peak.get('pecker') is not None:
                x_peckers.append(peak['pecker']['x'])
                y_peckers.append(peak['pecker']['y'])

        if display_scale != 1.0:
            y_peaks = [y * display_scale for y in y_peaks]
            y_peckers = [y * display_scale for y in y_peckers]
            y_peaks_ref = [y * display_scale for y in y_peaks_ref]

        # display the x and y value of each peak, the reference pair too
        for xs_, ys_ in ((x_peaks, y_peaks), (x_peaks_ref, y_peaks_ref)):
            for x_pos, y_peak in zip(xs_, ys_, strict=False):
                peak_label = f'x: {x_pos:.2e}\ny: {y_peak:.2e}'
                ax.text(x_pos, y_peak + h * 0.1, peak_label)
        return x_peaks, y_peaks, x_peckers, y_peckers, x_peaks_ref, y_peaks_ref

    def _draw_multiplets(self, ax, refShift, y_min, h):
        """Each multiplet's extent, centre and type, below the trace."""
        mpy_h = y_min - h * 0.03
        for mpy in self.mpys:
            xL, xU, typ = mpy['xExtent']['xL'] - refShift, mpy['xExtent']['xU'] - refShift, mpy['mpyType']    # noqa: E501
            ax.plot([xL, xU], [mpy_h, mpy_h], color='#DA70D6')
            ax.plot([xL, xL], [mpy_h + h * 0.01, mpy_h - h * 0.01], color='#DA70D6')   # noqa: E501
            ax.plot([xU, xU], [mpy_h + h * 0.01, mpy_h - h * 0.01], color='#DA70D6')   # noqa: E501
            ax.text((xL + xU) / 2, mpy_h - h * 0.01, f"{calc_mpy_center(mpy['peaks'], refShift, typ):0.3f} ({typ})", color='#DA70D6', size=7, rotation=90., rotation_mode='anchor', **self._rotated_anchor())  # noqa: E501
            for p in mpy['peaks']:
                x = p['x'] - refShift
                ax.plot([x, x], [mpy_h, mpy_h + h * 0.02], color='#DA70D6')

    def plot_overlays(self, ax, y_values=None, adjust_xlim=True):
        """Draw this spectrum's annotations onto the current figure.

        Peaks, cyclic voltammetry max/min pairs, integrals, multiplets and
        the info box -- everything `tf_img` draws on top of the trace. A
        combined image calls it for its active spectrum alone, with
        `adjust_xlim=False` so the peak labels do not narrow the x range
        the other curves share.

        Returns `(y_boundary_min, y_boundary_max)`: the y range the
        annotations need.
        """
        y_values = self.core.ys if y_values is None else y_values
        y_max, y_min = np.max(y_values), np.min(y_values)
        h = y_max - y_min
        w = self.core.boundary['x']['max'] - self.core.boundary['x']['min']

        # PLOT peaks
        marker, cut_star_marker = self._peak_markers()

        x_peaks, y_peaks = [], []
        if self.core.edit_peaks:
            x_peaks = self.core.edit_peaks['x']
            y_peaks = self.core.edit_peaks['y']
        elif self.core.auto_peaks:
            x_peaks = self.core.auto_peaks['x']
            y_peaks = self.core.auto_peaks['y']

        x_peckers, y_peckers = [], []
        x_peaks_ref, y_peaks_ref = [], []
        if self._technique().cyclic_voltammetry:
            (x_peaks, y_peaks, x_peckers, y_peckers,
             x_peaks_ref, y_peaks_ref) = self._cv_peaks(ax, h)

        if x_peaks:
            ax.plot(x_peaks, y_peaks, 'r', ls='', marker=marker, markersize=50)
        if x_peckers:
            ax.plot(x_peckers, y_peckers, 'g', ls='', marker=marker, markersize=50)
        if x_peaks_ref:
            ax.plot(x_peaks_ref, y_peaks_ref, 'r', ls='', marker=cut_star_marker, markersize=50)

        # ----- PLOT integration -----
        refShift, refArea = self.refShift, self.refArea
        self._ensure_itg_mpy_from_core_tables()
        itg_value_position_y = y_min - h * 0.25
        if len(self.mpys) == 0:
            itg_value_position_y = y_min - h * 0.05
        y_boundary_max = self._draw_integrals(ax, refShift, refArea, y_max, h, itg_value_position_y)
        y_boundary_min = itg_value_position_y - h * 0.1

        # ----- PLOT multiplicity (NMR only) -----
        if self._technique().multiplicity:
            self._draw_multiplets(ax, refShift, y_min, h)

        self._generate_info_box(ax)
        if self._technique().peak_annotation:
            # room above the trace for the peak labels _draw_peaks writes
            headroom = y_boundary_max * self._label_headroom()
        else:
            # Nothing is written above the trace, so a margin of the range is
            # enough. Multiplying the maximum left a narrow trace -- an IR
            # spectrum between 0.96 and 1.0 -- squeezed under twice its own
            # height of blank space, and drew a 0.83 maximum up to 1.25.
            headroom = y_boundary_max + 0.05 * (h or abs(y_boundary_max) or 1.0)
        y_boundary_max = self._draw_peaks(
            ax, x_peaks, y_peaks, h, w, headroom,
            adjust_xlim=adjust_xlim,
        )
        return y_boundary_min, y_boundary_max

    @drawing()
    def tf_img(self):
        fig, ax = new_figure()
        technique = self._technique()

        self._cv_density_scale = (
            self._cv_display_scale() if technique.cyclic_voltammetry else 1.0)
        y_values = self.core.ys
        if technique.cyclic_voltammetry and self._cv_density_scale != 1.0:
            y_values = self.core.ys * self._cv_density_scale

        ax.plot(self.core.xs, y_values)
        self._orient_x(ax)
        y_boundary_min, y_boundary_max = self.plot_overlays(ax, y_values)
        self._label_axes(ax)
        ax.locator_params(nbins=self._plt_nbins())
        ax.grid(False)
        self._orient_y(ax, y_boundary_min, y_boundary_max)
        self._format_y_ticks(ax, y_boundary_min, y_boundary_max)
        return save_png(fig)

    def _cv_display_scale(self):
        """The y scale factor the editor's CV display applies; 1 if none."""
        cv_info = self._cv_display_info()
        if not cv_info:
            return 1.0
        cv_display = cv_info.get('cv_display') or {}
        scale = cv_display.get('yScaleFactor', 1.0) if isinstance(cv_display, dict) else 1.0
        try:
            return float(scale)
        except (TypeError, ValueError):
            return 1.0

    def _orient_x(self, ax):
        # high -> low is the NMR/IR convention; every other technique reads
        # forward. This was a twelve-flag or-chain that had to be extended by
        # hand for each new technique -- and was not, which is how DSC and
        # LC/MS came to be drawn reversed (BUG-6, BUG-7). Both read forward
        # now: the descriptor carries the orientation, so there is no chain
        # left to forget to extend.
        x_max, x_min = self.core.boundary['x']['max'], self.core.boundary['x']['min']
        if self._technique().x_reversed:
            ax.set_xlim(x_max, x_min)
        else:
            ax.set_xlim(x_min, x_max)

    def _label_axes(self, ax):
        if self._technique().x_axis == 'xrd':
            wave_length = self.core.params.wave_length
            label = f"X ({self.core.label['x']}), WL={wave_length['value']} {wave_length['unit']}"
            ax.set_xlabel(label, fontsize=18)
        else:
            ax.set_xlabel(self._x_label(), fontsize=18)
        ax.set_ylabel(self._y_label(), fontsize=18)

    def _orient_y(self, ax, y_boundary_min, y_boundary_max):
        # Drawn the other way up when asked. The data is untouched, so the
        # axis ticks and the peak table still read in the units the file
        # declares -- this only changes which end of the plot is at the top.
        # Standard practice where the convention is regional or the signal is
        # a dip: DSC exo-up against exo-down, cyclic voltammetry's IUPAC
        # against Texas sign, indirect photometric HPLC.
        if self.core.draw_y_inverted:
            ax.set_ylim(y_boundary_max, y_boundary_min)
        else:
            ax.set_ylim(y_boundary_min, y_boundary_max)

    def _format_y_ticks(self, ax, y_boundary_min, y_boundary_max):
        if self._technique().cyclic_voltammetry:
            # in a power of ten taken from the drawn range, overlays included
            self._cv_axis_exp = power_of_ten(
                max(abs(y_boundary_min), abs(y_boundary_max)))
            self._cv_axis_base = (
                (10.0 ** self._cv_axis_exp) if self._cv_axis_exp != 0 else 1.0)
            label_in_powers_of_ten(ax, self._cv_axis_exp)
        else:
            fmt = ticker.ScalarFormatter(useMathText=True)
            fmt.set_scientific(True)
            fmt.set_powerlimits((-1, 1))
            ax.yaxis.set_major_formatter(fmt)
    

    def _x_label(self):
        style = self._technique().x_axis
        if style == 'raw':
            return f"{self.core.label['x']}"
        if style == 'chemical_shift':
            return f"Chemical shift ({self.core.label['x'].lower()})"
        return f"X ({self.core.label['x']})"

    def _y_label(self):
        style = self._technique().y_axis
        if style == 'raw':
            return f"{self.core.label['y']}"
        if style == 'intensity':
            return f"Intensity ({self.core.label['y'].lower()})"
        return f"Y ({self.core.label['y']})"

    def _uses_auc_drawing(self):
        return self._technique().visual_split

    def _baseline_y_at(self, x, x_left, y_left, x_right, y_right):
        if x_right == x_left:
            return y_left
        slope = cal_slope(x_left, y_left, x_right, y_right)
        return slope * (x - x_left) + y_left

    def _y_on_curve_at(self, x, xs, ys):
        if len(xs) == 0:
            return 0
        idx = int(np.argmin(np.abs(xs - x)))
        return ys[idx]

    def _draw_hplc_auc_region(self, ax, xL, xU, split_xs=None):
        iL, iU = get_curve_endpoint(self.core.xs, self.core.ys, xL, xU)
        cxs = self.core.xs[iL:iU]
        cys = self.core.ys[iL:iU]
        if len(cxs) == 0:
            return
        slope = cal_slope(cxs[0], cys[0], cxs[-1], cys[-1])
        aucys = [cys[0]]
        for i in range(1, len(cys)):
            aucys.append(slope * (cxs[i] - cxs[0]) + cys[0])
        ax.fill_between(cxs, y1=cys, y2=aucys, alpha=0.2, color='#FF0000')
        for x_split in (split_xs or []):
            if x_split <= xL or x_split >= xU:
                continue
            baseline_y = self._baseline_y_at(x_split, cxs[0], cys[0], cxs[-1], cys[-1])
            curve_y = self._y_on_curve_at(x_split, cxs, cys)
            y_lo, y_hi = sorted([baseline_y, curve_y])
            ax.plot(
                [x_split, x_split], [y_lo, y_hi],
                color='#FF0000', linewidth=1.5, solid_capstyle='butt',
            )

    def _draw_integrals(self, ax, refShift, refArea, y_max, h, itg_value_position_y):
        y_boundary_max = y_max
        if self._uses_auc_drawing():
            draw_groups = group_visual_splits(self.all_itgs, ref_shift=refShift)
        else:
            draw_groups = [
                {'items': [itg], 'split_xs': []}
                for itg in self.all_itgs
            ]
        for group in draw_groups:
            items = group['items']
            split_xs = group['split_xs']
            xL = items[0]['xL'] - refShift
            xU = items[-1]['xU'] - refShift

            if self._uses_auc_drawing():
                self._draw_hplc_auc_region(ax, xL, xU, split_xs)
                continue

            ks = calc_ks(self.core.ys, y_max, h)
            iL, iU = get_curve_endpoint(self.core.xs, self.core.ys, xL, xU)
            ref = ks[iL]
            cxs = self.core.xs[iL:iU]

            for itg in items:
                itg_xL = itg['xL'] - refShift
                itg_xU = itg['xU'] - refShift
                itg_area = float(itg.get('area') or 0) * refArea
                ax.plot([itg_xL, itg_xU], [itg_value_position_y, itg_value_position_y], color='#228B22')
                ax.plot([itg_xL, itg_xL], [itg_value_position_y + h * 0.01, itg_value_position_y - h * 0.01], color='#228B22')   # noqa: E501
                ax.plot([itg_xU, itg_xU], [itg_value_position_y + h * 0.01, itg_value_position_y - h * 0.01], color='#228B22')   # noqa: E501
                ax.text((itg_xL + itg_xU) / 2, itg_value_position_y - h * 0.01, f'{itg_area:0.2f}', color='#228B22', rotation_mode='anchor', size=7, rotation=90., **self._integral_anchor())   # noqa: E501

            cys = (ks[iL:iU] - ref) * 1.5 + h * 0.15
            ax.plot(cxs, cys, color='#228B22')
            try:
                cys_max = np.max(cys)
                y_boundary_max = max(y_boundary_max, cys_max + h * 0.1)
            except ValueError:
                pass

        return y_boundary_max
        

    def _draw_peaks(self, ax, x_peaks, y_peaks, h, w, y_boundary_max, adjust_xlim=True):
        if not self._technique().peak_annotation or len(x_peaks) == 0:
            return y_boundary_max

        params = self.core.params
        if params['ref_name'] is None or params['peaks_str'] is None or params['peaks_str'] == '':
            return y_boundary_max
        differences = np.diff(x_peaks)
        grouping_threshold = np.mean(differences)
        groups_x = []
        groups_y = []
        current_group_x = [x_peaks[0]]
        current_group_y = [y_peaks[0]]
        
        for i in range(1, len(x_peaks)):
            if (x_peaks[i] - current_group_x[-1] < grouping_threshold):
                current_group_x.append(x_peaks[i])
                current_group_y.append(y_peaks[i])
            else:
                groups_x.append(current_group_x)
                current_group_x = [x_peaks[i]]
                groups_y.append(current_group_y)
                current_group_y = [y_peaks[i]]

        groups_x.append(current_group_x)
        groups_y.append(current_group_y)
        max_values = [np.max(items) for items in groups_y]
        x_boundary_min, x_boundary_max = np.min(x_peaks), np.max(x_peaks)

        highest_peak_anotation = 0

        for i in range(len(groups_x)):
            mygroup_x, mygroup_y = groups_x[i], groups_y[i]
            len_group_x = len(mygroup_x)
            if len_group_x > 1:
                max_current_group = max_values[i] + h * 0.25
                if (i > 0):
                    prev_max_group = max_values[i-1] + h * 0.25
                    my_gap = abs(max_current_group - prev_max_group)
                    if my_gap < h*0.1:
                        max_current_group = max_current_group + h * 0.45
                middle_idx = int(len_group_x/2)
                gap_value = np.mean(mygroup_x)
                x_text = 0
                for j in range(len_group_x):
                    x_pos = mygroup_x[j]
                    y_pos = mygroup_y[j] + h * 0.5
                    x_float = f'{x_pos:.2f}'
                    peak_label = x_float
                    if j >= middle_idx:
                        x_text = -(w * 0.01) * (middle_idx - j)
                    elif j < middle_idx:
                        x_text = w * 0.01 * (j-middle_idx)

                    ax.add_patch(FancyArrowPatch((x_pos, max_current_group), (x_pos, max_current_group  + h * 0.05), linewidth=0.1))
                    ax.add_patch(FancyArrowPatch((x_pos, max_current_group  + h * 0.05), (gap_value + x_text, max_current_group  + h * 0.11), linewidth=0.1))

                    x_boundary_min = min(gap_value + x_text, x_boundary_min)
                    x_boundary_max = max(gap_value + x_text, x_boundary_max)

                    ax.annotate(peak_label,
                        xy=(gap_value + x_text, max_current_group  + h * 0.11), xycoords='data',
                        xytext=self._label_offset(12), textcoords='offset points',
                        arrowprops=dict(arrowstyle="-", linewidth=0.2),
                        rotation=90, size=6)

                    highest_peak_anotation = max(highest_peak_anotation, max_current_group  + h * 0.25)
            else:
                x_pos = mygroup_x[0]
                y_pos = mygroup_y[0] + h * 0.18
                x_float = f'{x_pos:.2f}'
                peak_label = x_float
                ax.annotate(peak_label,
                    xy=(x_pos, y_pos), xycoords='data',
                    xytext=self._label_offset(20), textcoords='offset points',
                    arrowprops=dict(arrowstyle="-", linewidth=0.2),
                    rotation=90, size=6)

                highest_peak_anotation = max(highest_peak_anotation, y_pos + h * 0.15)

        x_boundary_min = x_boundary_min - w * 0.01
        x_boundary_max = x_boundary_max + w * 0.02
        if self.core.ncl == '13C':
            x_boundary_min = min(x_boundary_min, -10.0)
            x_boundary_max = max(x_boundary_max, 195.0)
        elif self.core.ncl == '1H':
            x_boundary_min = min(x_boundary_min, -0.2)
            x_boundary_max = max(x_boundary_max, 9.0)
        if adjust_xlim:
            ax.set_xlim(
                x_boundary_max,
                x_boundary_min,
            )
        y_boundary_max = min(y_boundary_max, highest_peak_anotation)
        
        return y_boundary_max


    def _generate_info_box(self, ax):
        if not self._technique().info_box:
            return
        core_dic = self.core.dic
        result = []
        if self._technique().info_box == 'sec':
            sec_data_key = ['MN', 'MW', 'MP', 'D']
            for key in sec_data_key:
                dic_value = core_dic.get(key, [])
                key_str = f"{key}={dic_value[0]}" if len(dic_value) > 0 else None
                if key_str is not None:
                    result.append(key_str)
        else:
            dsc_meta_data = self.core.params.get('dsc_meta_data', None)
            melting_point, tg_value = '', ''
            if dsc_meta_data is not None:
                melting_point = dsc_meta_data.get('meltingPoint', '')
                tg_value = dsc_meta_data.get('tg', '')
            else:
                melting_point_arr = self.core.dic.get('MELTINGPOINT', [''])
                tg_value_arr = self.core.dic.get('TG', [''])
                melting_point = melting_point_arr[0]
                tg_value = tg_value_arr[0]
            
            melting_point_str = f"MELTING POINT={melting_point}"
            tg_str = f"TG={tg_value}"
            result.extend([melting_point_str, tg_str])

        info_str = '\n'.join(result)
        props = dict(boxstyle='round', facecolor='wheat', alpha=0.5)
        ax.text(0.05, 0.95, info_str, fontsize=14, verticalalignment='top', bbox=props, transform=ax.transAxes)


    def _prepare_metadata_info_for_csv(self, csv_writer: csv.DictWriter):
        csv_writer.writerow({
            'Anodic E(V)': 'Measurement type',
            'Cathodic E(V)': 'Cyclic Voltammetry',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Measurement type ID',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Sample ID',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Analysis ID',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Dataset ID',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Dataset name',
        })
        csv_writer.writerow({
            'Anodic E(V)': 'Link to sample',
        })
        csv_writer.writerow({
        })

    def tf_csv(self):
        if not self._technique().cyclic_voltammetry:
            return None
        tf_csv = tempfile.NamedTemporaryFile(suffix='.csv')
        tf_csv.flush()
        tf_csv.seek(0)

        listMaxMinPeaks = self.core.max_min_peaks_table
        if self.core.params.list_max_min_peaks is not None:
            listMaxMinPeaks = self.core.params.list_max_min_peaks

        with open(tf_csv.name, 'w', newline='', encoding='utf-8') as csvfile:
            fieldnames = ['Anodic E(V)', 'Anodic I(A)', 'Cathodic E(V)', 'Cathodic I(A)', 'I lambda0(A)', 'I ratio', 'E1/2(V)', 'Delta Ep(mV)']
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

            self._prepare_metadata_info_for_csv(writer)

            writer.writeheader()

            x_max = np.max(self.core.xs)
            arr_max_x_indices = np.where(self.core.xs == x_max)
            y_pecker = 0
            if (arr_max_x_indices[0][0]):
                idx = arr_max_x_indices[0][0]
                y_pecker = self.core.ys[idx]

            for peak in listMaxMinPeaks:
                max_peak, min_peak, e12 = None, None, None
                if 'max' in peak:
                    max_peak = peak['max']
                if 'min' in peak:
                    min_peak = peak['min']
                if 'e12' in peak:
                    e12 = peak['e12']
                x_max_peak, y_max_peak = self._get_xy_of_peak(max_peak)
                x_min_peak, y_min_peak = self._get_xy_of_peak(min_peak)

                if (x_max_peak == '' and x_min_peak == ''):
                    # ignore if missing both max and min peak
                    continue

                if (x_max_peak == '' or x_min_peak == ''):
                    delta = ''
                else:
                    delta = abs(x_max_peak - x_min_peak) * 1000

                # calculate ratio
                if (y_min_peak == '' or y_max_peak == ''):
                    ratio = ''
                else:
                    if 'pecker' in peak and peak['pecker'] is not None:
                        pecker = peak['pecker']
                        y_pecker = pecker['y']
                    first_expr = abs(y_min_peak) / abs(y_max_peak)
                    second_expr = 0.485 * abs(y_pecker) / abs(y_max_peak)
                    ratio = first_expr + second_expr + 0.086
                    if (y_pecker) == 0:
                        y_pecker = ''

                writer.writerow({
                    'Anodic E(V)': f'{x_max_peak}',
                    'Anodic I(A)': f'{y_max_peak}',
                    'Cathodic E(V)': f'{x_min_peak}',
                    'Cathodic I(A)': f'{y_min_peak}',
                    'I lambda0(A)': f'{y_pecker}',
                    'I ratio': f'{ratio}',
                    'E1/2(V)': f'{e12}',
                    'Delta Ep(mV)': f'{delta}'
                })
        return tf_csv

