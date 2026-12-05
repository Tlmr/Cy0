"""Cy0: threshold-free quantification of real-time PCR curves.

Each amplification curve is fitted with the five-parameter Richards function

    F(x) = Fb + Fmax / (1 + exp(-(x - c) / b)) ** d

and Cy0 is the cycle at which the tangent drawn through the inflection point
of the fitted curve crosses the abscissa (Guescini et al., BMC Bioinformatics
2008, 9:326). No fluorescence threshold is chosen by the user.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy.optimize import least_squares

__all__ = ["richards", "cy0_from_params", "fit_curve", "Cy0Result"]

MIN_R2 = 0.99          # below this the fit is flagged
MIN_SIGNAL_TO_NOISE = 10.0   # fitted rise over the run / residual SD


def richards(x, fb, fmax, b, c, d):
    """Five-parameter Richards curve."""
    x = np.asarray(x, dtype=float)
    z = np.clip(-(x - c) / b, -500.0, 500.0)
    return fb + fmax * np.exp(-d * np.log1p(np.exp(z)))


def cy0_from_params(fb, fmax, b, c, d, baseline="zero"):
    """Cy0 and tangent geometry from Richards parameters.

    Returns (cy0, x_inflection, y_inflection, slope).

    baseline="zero" follows the original definition: the tangent is extended
    to F = 0. baseline="fb" extends it to the fitted baseline Fb instead,
    which makes Cy0 independent of any constant background offset.
    """
    x_i = c + b * np.log(d)
    ratio = d / (d + 1.0)
    y_i = fb + fmax * ratio ** d
    slope = (fmax / b) * ratio ** (d + 1.0)
    target = 0.0 if baseline == "zero" else fb
    return x_i - (y_i - target) / slope, x_i, y_i, slope


@dataclass
class Cy0Result:
    cy0: float
    fb: float
    fmax: float
    b: float
    c: float
    d: float
    x_inflection: float
    y_inflection: float
    slope: float
    r2: float
    status: str  # "ok", "no amplification", "poor fit", "inflection out of range"

    def as_dict(self):
        return asdict(self)


def _initial_guess(x, y):
    n = len(y)
    k = max(3, n // 10)
    ys = np.sort(y)
    fb = float(np.mean(ys[:k]))
    fmax = max(float(np.mean(ys[-k:])) - fb, 1e-9)
    above = np.nonzero(y >= fb + 0.5 * fmax)[0]
    c = float(x[above[0]]) if len(above) else float(np.median(x))
    return fb, fmax, 1.5, c


def fit_curve(cycles, fluorescence, baseline="zero"):
    """Fit one amplification curve and return a :class:`Cy0Result`."""
    x = np.asarray(cycles, dtype=float)
    y = np.asarray(fluorescence, dtype=float)
    keep = np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    if len(x) < 8:
        raise ValueError("need at least 8 valid cycles to fit a curve")
    if baseline not in ("zero", "fb"):
        raise ValueError("baseline must be 'zero' or 'fb'")

    fb0, fmax0, b0, c0 = _initial_guess(x, y)
    scale = fmax0  # work in units of the plateau so the problem is well scaled
    span = x.max() - x.min()
    lower = [-np.inf, 1e-6, 0.05, x.min() - span, 0.01]
    upper = [np.inf, np.inf, span, x.max() + span, 100.0]

    best = None
    for d0 in (1.0, 0.3, 3.0):
        # keep the half-height position fixed while trying different asymmetries
        c_start = c0 + b0 * np.log(2.0 ** (1.0 / d0) - 1.0)
        p0 = [fb0 / scale, 1.0, b0, c_start, d0]
        try:
            sol = least_squares(
                lambda p: richards(x, *p) - y / scale, p0, bounds=(lower, upper)
            )
        except ValueError:
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    if best is None:
        nan = float("nan")
        return Cy0Result(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, "poor fit")

    fb, fmax, b, c, d = best.x
    fb, fmax = fb * scale, fmax * scale
    resid = y - richards(x, fb, fmax, b, c, d)
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else float("nan")
    noise = float(np.sqrt(np.mean(resid ** 2)))
    cy0, x_i, y_i, slope = cy0_from_params(fb, fmax, b, c, d, baseline)

    # rise of the fitted curve inside the measured cycles (not the extrapolated plateau)
    rise = float(richards(x.max(), fb, fmax, b, c, d) - richards(x.min(), fb, fmax, b, c, d))
    if not np.isfinite(r2) or (noise > 0 and rise / noise < MIN_SIGNAL_TO_NOISE):
        status = "no amplification"
    elif not (x.min() <= x_i <= x.max()):
        status = "inflection out of range"
    elif r2 < MIN_R2:
        status = "poor fit"
    else:
        status = "ok"
    if status == "no amplification":
        cy0 = float("nan")
    return Cy0Result(float(cy0), float(fb), float(fmax), float(b), float(c), float(d),
                     float(x_i), float(y_i), float(slope), float(r2), status)
