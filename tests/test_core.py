import io
from pathlib import Path

import numpy as np
import pytest

from cy0 import analyze_table, cy0_from_params, fit_curve, read_table, richards, write_results
from cy0.cli import main

PARAMS = dict(fb=120.0, fmax=4200.0, b=1.55, c=20.0, d=1.6)
CYCLES = np.arange(1, 41)
EXAMPLE = Path(__file__).parent.parent / "examples" / "example_run.csv"


def test_tangent_geometry_matches_numerical_derivative():
    cy0, x_i, y_i, slope = cy0_from_params(**PARAMS)
    h = 1e-4
    f = lambda x: float(richards(x, **PARAMS))
    assert y_i == pytest.approx(f(x_i))
    assert slope == pytest.approx((f(x_i + h) - f(x_i - h)) / (2 * h), rel=1e-6)
    # inflection: second derivative changes sign
    second = lambda x: f(x + h) - 2 * f(x) + f(x - h)
    assert second(x_i - 0.1) > 0 > second(x_i + 0.1)
    # the tangent reaches zero at cy0
    assert y_i + slope * (cy0 - x_i) == pytest.approx(0.0, abs=1e-8)


def test_recovers_parameters_from_noise_free_curve():
    res = fit_curve(CYCLES, richards(CYCLES, **PARAMS))
    expected = cy0_from_params(**PARAMS)[0]
    assert res.status == "ok"
    assert res.cy0 == pytest.approx(expected, abs=1e-3)
    assert res.d == pytest.approx(PARAMS["d"], rel=1e-2)


def test_shift_in_cycles_shifts_cy0_equally():
    a = fit_curve(CYCLES, richards(CYCLES, **PARAMS))
    shifted = dict(PARAMS, c=PARAMS["c"] + 3.3219)
    b = fit_curve(CYCLES, richards(CYCLES, **shifted))
    assert b.cy0 - a.cy0 == pytest.approx(3.3219, abs=1e-3)


def test_fb_baseline_ignores_background_offset():
    y = richards(CYCLES, **PARAMS)
    a = fit_curve(CYCLES, y, baseline="fb")
    b = fit_curve(CYCLES, y + 5000.0, baseline="fb")
    assert a.cy0 == pytest.approx(b.cy0, abs=1e-3)


def test_noisy_curve_is_close():
    rng = np.random.default_rng(0)
    y = richards(CYCLES, **PARAMS) + rng.normal(0, 15.0, CYCLES.size)
    res = fit_curve(CYCLES, y)
    assert res.status == "ok"
    assert res.cy0 == pytest.approx(cy0_from_params(**PARAMS)[0], abs=0.15)


def test_flat_well_is_flagged():
    rng = np.random.default_rng(1)
    res = fit_curve(CYCLES, 100.0 + rng.normal(0, 10.0, CYCLES.size))
    assert res.status != "ok"


def test_too_few_points_raises():
    with pytest.raises(ValueError):
        fit_curve([1, 2, 3], [1, 2, 3])


def test_reads_semicolon_table_with_decimal_commas():
    text = "cycle;A1\n1;10,5\n2;11,5\n"
    cycles, wells = read_table(text, is_text=True)
    assert list(cycles) == [1.0, 2.0]
    assert list(wells["A1"]) == [10.5, 11.5]


def test_cli_writes_well_results(tmp_path):
    out = tmp_path / "res.csv"
    assert main([str(EXAMPLE), "-o", str(out)]) == 0
    lines = out.read_text().splitlines()
    assert lines[0].startswith("well,cy0,status")
    assert len(lines) == 30


def test_write_results_roundtrip():
    buf = io.StringIO()
    write_results(analyze_table(EXAMPLE), buf)
    assert "D2" in buf.getvalue()
