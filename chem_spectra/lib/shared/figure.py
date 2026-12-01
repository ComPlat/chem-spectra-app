"""One matplotlib `Figure` per image, and the style it is drawn in.

Images used to be drawn with pyplot, on the process's one current figure,
with `rcParams` set by whichever renderer ran. Both outlived the request:
curves left on the figure by a failed render appeared in the next image the
worker drew, and a style one renderer set applied to every later one. A
`Figure` made here belongs to the image being drawn, and `STYLE` is applied
only while it is drawn and saved.

    with drawing():
        fig, ax = new_figure()
        ax.plot(xs, ys)
        return save_png(fig)
"""

import tempfile
from contextlib import contextmanager

import matplotlib
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

# 16:9 at 200 dpi: 3200 x 1800 pixels.
FIGSIZE = (16, 9)
DPI = 200
STYLE = {'font.size': 14}


@contextmanager
def drawing(**extra):
    """The style an image is drawn and saved in, and nothing after."""
    with matplotlib.rc_context({**STYLE, **extra}):
        yield


def new_figure(nrows=1, ncols=1):
    """A figure of its own, with its axes: one `Axes`, or an array of them."""
    fig = Figure(figsize=FIGSIZE, dpi=DPI)
    FigureCanvasAgg(fig)
    return fig, fig.subplots(nrows, ncols)


def save_png(fig):
    """The figure as a PNG, in a temporary file positioned at its start."""
    tf = tempfile.NamedTemporaryFile(suffix='.png')
    fig.savefig(tf, format='png')
    tf.seek(0)
    return tf
