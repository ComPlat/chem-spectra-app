# Reference
# https://github.com/jjhelmus/nmrglue/blob/master/nmrglue/fileio/jcampdx.py#L125
DICT_DIGITS = {"0": "@",
               "1": "A", "2": "B", "3": "C", "4": "D", "5": "E",
               "6": "F", "7": "G", "8": "H", "9": "I",
               "-1": "a", "-2": "b", "-3": "c", "-4": "d", "-5": "e",
               "-6": "f", "-7": "g", "-8": "h", "-9": "i"}


class DatatableModel:
    def _to_encode_str(self, num):
        num_abs_lst = list(str(abs(int(num))))
        if num < 0:
            num_abs_lst[0] = DICT_DIGITS['-' + num_abs_lst[0]]
        else:
            num_abs_lst[0] = DICT_DIGITS[num_abs_lst[0]]
        return ''.join(num_abs_lst)

    def _encode_row(self, x, ys):
        output = [str(x)]
        for y in ys:
            output.append(self._to_encode_str(y))

        return ''.join(output) + '\n'

    def encode(self, arr_ys, y_factor, arr_xs=None, is_xypoints=False):
        total_count = arr_ys.shape[0]
        calculate_ys = []

        if (is_xypoints):
            for idx in range(len(arr_xs)):
                line = f'{arr_xs[idx]}, {arr_ys[idx]}\n'
                calculate_ys.append(line)
        else:
            ys = []
            line = None
            line_x = None
            for i, v in enumerate(arr_ys):
                v = int(v / float(y_factor))
                ys.append(v)
                if line is None:
                    line = str(i)
                    line_x = i
                line += str(abs(v))
                if len(line) > 66 or i+1 == total_count:
                    output = self._encode_row(total_count - line_x, ys)
                    calculate_ys.append(output)
                    ys = []
                    line = None
                    line_x = None

        return calculate_ys


def boundary_of(xs, ys):
    """The x and y extremes, as every curve core reports them."""
    return {
        'x': {'max': xs.max(), 'min': xs.min()},
        'y': {'max': ys.max(), 'min': ys.min()},
    }


def encode_datatable(xs, ys, factor, data_format):
    """The `##XYDATA` / `##XYPOINTS` body for a curve.

    `(XY..XY)` data is written back as points; anything else as compressed
    `(X++(Y..Y))` rows, scaled by the y factor (1.0 when there is none).
    """
    y_factor = (factor and factor['y']) or 1.0
    if data_format == '(XY..XY)':
        return DatatableModel().encode(ys, y_factor, xs, True)
    return DatatableModel().encode(ys, y_factor)
