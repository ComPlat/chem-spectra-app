"""One renderer for the images that overlay several spectra.

`/combine_images` (TransformerModel.tf_combine) and a BagIt archive's
combined image (BagItModel) each draw several curves on one figure,
with the active spectrum's peaks and integrals on top. They used to do it in
two copies of the same code. Each now reads its own inputs into `Curve`s and
draws them here.

They still differ where they always did, and the differences are named
parameters rather than copies: `fit_x`, the CV exponent's source
(`cv_abs_max`), and the legend's placement (set by each caller's style).
"""

import json
import logging
from dataclasses import dataclass

import numpy as np
from chem_spectra.lib.composer.curve import flip_overlay_if_inverted
from chem_spectra.lib.shared.figure import (
    label_in_powers_of_ten, new_figure, power_of_ten, save_png,
)

logger = logging.getLogger(__name__)


@dataclass
class Curve:
    """One spectrum as drawn: x, the y values to draw, and how."""
    xs: object
    ys: object
    label: str
    marker: str = ''
    # drawn as vertical sticks from zero (mass spectra), not a line
    sticks: bool = False
    # the file asks to be drawn the other way up
    inverted: bool = False
    # the technique reads x high -> low
    x_reversed: bool = False


def cv_state_of(*sources):
    """The first CV state found in `sources` (dicts of params or extras),
    as a dict. It can arrive as a JSON string."""
    state = {}
    for source in sources:
        if not source:
            continue
        state = (
            source.get('cyclicvoltaSt')
            or source.get('cyclicvolta')
            or source.get('cyclic_volta')
        ) or {}
        if state:
            break
    if isinstance(state, str):
        try:
            state = json.loads(state)
        except ValueError:
            state = {}
    return state


def cv_scale_of(cv_state):
    """The y scale factor the editor's CV display applies; 1 if none."""
    cv_display = cv_state.get('cvDisplay') or {}
    if isinstance(cv_display, str):
        try:
            cv_display = json.loads(cv_display)
        except ValueError:
            cv_display = {}
    try:
        return float(cv_display.get('yScaleFactor', 1.0))
    except (AttributeError, TypeError, ValueError):
        return 1.0


def sorption_branch(xs, label):
    """A sorption isotherm is named by its branch: x rising is adsorption."""
    if xs[0] <= xs[len(xs) - 1]:
        return 'ADSORPTION', '^'
    return 'DESORPTION', 'v'


def render_overlay(curves, xlabel, ylabel, active=None, active_y_values=None,
                   fit_x=False, cv=False, cv_abs_max=None, grid=None):
    """Draw `curves` on one figure and return it as a PNG.

    `active` is the composer whose peaks, integrals and multiplets are drawn
    on top, from `active_y_values`. With `fit_x`, the x axis spans every
    curve, high -> low only when every curve reads so; otherwise matplotlib
    fits it. With `cv`, the y axis is labelled in a power of ten taken from
    `cv_abs_max`, or from the drawn y limits when that is None.
    """
    fig, ax = new_figure()
    for curve in curves:
        if curve.sticks:
            # the next colour of the cycle the lines take theirs from
            color = ax._get_lines.get_next_color()
            ax.vlines(curve.xs, 0, curve.ys, colors=color, label=curve.label)
        else:
            ax.plot(curve.xs, curve.ys, label=curve.label, marker=curve.marker)

    if fit_x:
        spans = [(np.min(c.xs), np.max(c.xs), c.x_reversed)
                 for c in curves if len(c.xs)]
        if spans:
            x_min = min(lo for lo, _, _ in spans)
            x_max = max(hi for _, hi, _ in spans)
            # explicit, so the overlays drawn next cannot widen it
            if all(rev for _, _, rev in spans):
                ax.set_xlim(x_max, x_min)
            else:
                ax.set_xlim(x_min, x_max)

    inverted = [c.inverted for c in curves]
    if active is not None:
        _draw_active(ax, active, active_y_values, inverted)

    ax.set_xlabel(xlabel, fontsize=18)
    ax.set_ylabel(ylabel, fontsize=18)
    if flip_overlay_if_inverted(ax, inverted):
        logger.info('overlay mixes inverted and upright spectra; drawing it '
                    'upright')
    if cv:
        if cv_abs_max is None:
            ymin, ymax = ax.get_ylim()
            cv_abs_max = max(abs(ymin), abs(ymax))
        if cv_abs_max > 0:
            label_in_powers_of_ten(ax, power_of_ten(cv_abs_max))
    if grid is not None:
        ax.grid(grid)
    ax.legend()
    return save_png(fig)


def _draw_active(ax, composer, y_values, inverted):
    # A figure has one y axis, and flip_overlay_if_inverted turns it only
    # when every curve asks. When it stays upright, the active spectrum is
    # drawn upright too: its markers and labels follow draw_y_inverted, and
    # would otherwise point into its peaks. Restored after, since a caller
    # may keep the composer.
    core = composer.core
    was_inverted = core.draw_y_inverted
    if not all(inverted):
        core.draw_y_inverted = False
    try:
        y_boundary_min, y_boundary_max = composer.plot_overlays(
            ax, y_values, adjust_xlim=False,
        )
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(min(ymin, y_boundary_min), max(ymax, y_boundary_max))
    except Exception:
        # Broad on purpose: the active spectrum's markers are drawn on top of
        # an overlay that is complete without them.
        logger.exception('failed to draw the active spectrum\'s overlays')
    finally:
        core.draw_y_inverted = was_inverted

