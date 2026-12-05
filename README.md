# Cy0

Threshold-free quantification of real-time PCR (qPCR) curves with the Cy0 method,
as a small Python package, a command line tool and a single-file browser app.

![Browser app: amplification curves, standard curve with a removed outlier, and the trusted Cy0 limit](docs/screenshot.png)

## Why

The usual Ct/Cq value depends on where the analyst (or the instrument) puts the
fluorescence threshold. Cy0 removes that choice: the whole amplification curve
is fitted with a five-parameter Richards function

```
F(x) = Fb + Fmax / (1 + exp(-(x - c) / b))^d
```

and Cy0 is the cycle at which the tangent through the inflection point of the
fitted curve crosses the abscissa:

```
x_infl = c + b·ln(d)
Cy0    = x_infl − F(x_infl) / F'(x_infl)
```

Because the tangent carries the slope of the curve, Cy0 also reacts to changes
in curve shape, which is why the method was proposed for runs with slight
amplification inhibition (Guescini et al., 2008).

## What it does

1. **Cy0 per well** from the Richards fit, with fit quality (R²) and a status flag.
2. **Replicates** are collapsed to a mean and SD, with outlier removal.
3. **Standard curve** from a dilution series: slope, efficiency, R², and
   quantities for unknown samples.
4. **Latest trusted Cy0**: the latest Cy0 that the run can still quantify.
   Samples later than this are flagged instead of being reported as if they
   were reliable.

Steps 2 to 4 need a sample sheet.

## Sample sheet

A CSV with one row per well (see `examples/example_sheet.csv`):

```
well,sample,type,concentration
A1,Std 1e6,standard,1000000
A2,Std 1e6,standard,1000000
C1,Sample 1,unknown,
D1,NTC,ntc,
```

Only `well` is required. Wells with the same sample are replicates; standards
are grouped by concentration. If `type` is missing, a well with a
concentration is a standard and a sample called NTC is a no-template control.

## Browser app

Open `docs/index.html` in any browser. There is nothing to install and no
server; everything runs locally in JavaScript and no data leaves the page.

- Paste or open the fluorescence table (first column cycle, one column per
  well) and, optionally, the sample sheet.
- See all curves, the fit and tangent of the selected well, the standard
  curve with removed outliers marked, and the trusted limit.
- Download per-well and per-sample results as CSV.

With GitHub Pages enabled for the `docs/` folder, the same page works as a
hosted demo.

## Python

```bash
pip install -e .
```

```python
from cy0 import fit_curve, analyze_table, read_sheet, summarize

result = fit_curve(cycles, fluorescence)          # one curve
print(result.cy0, result.r2, result.status)

wells = analyze_table("examples/example_run.csv")  # one dict per well
res = summarize(wells, read_sheet("examples/example_sheet.csv"))
res["samples"]      # replicate means, quantities, flags
res["curve"]        # slope, intercept, efficiency, r2, ...
res["cy0_limit"]    # latest trusted Cy0
```

Command line:

```bash
cy0 examples/example_run.csv -o wells.csv
cy0 examples/example_run.csv --sheet examples/example_sheet.csv -o wells.csv --samples samples.csv
```

Output for the bundled example (simulated plate: 10-fold dilution series in
triplicate with one planted outlier and an unreliable lowest level, three
unknown samples, two NTCs):

```
standard curve: Cy0 = 32.018 + -3.327 * log10(conc), efficiency 99.8 %, R2 0.9999, 5 levels, 14 wells
latest trusted Cy0: 25.35 (latest replicate of the lowest trusted standard (100))
```

| sample | used | mean Cy0 | SD | quantity | flag |
|--------|------|----------|----|----------|------|
| Std 1e6 | 3 of 3 | 12.05 | 0.01 | | ok |
| Std 1e5 | 3 of 3 | 15.37 | 0.07 | | ok |
| Std 1e4 | 2 of 3 | 18.73 | 0.04 | | outlier removed (A9) |
| Std 1e3 | 3 of 3 | 22.08 | 0.01 | | ok |
| Std 1e2 | 3 of 3 | 25.33 | 0.03 | | ok |
| Std 1e1 | 2 of 3 | 29.30 | 1.07 | | 2 of 3 amplified; replicates disagree; outside trusted range |
| Sample 1 | 3 of 3 | 17.14 | 0.04 | 29,700 | ok |
| Sample 2 | 3 of 3 | 23.36 | 0.07 | 400 | ok |
| Sample 3 | 3 of 3 | 27.63 | 0.06 | 20.8 | later than trusted limit |
| NTC | 0 of 2 | | | | ok |

## Rules

All thresholds are options (`cy0.Options`, CLI flags); the replicate
tolerance is also a field in the app.

**Replicates and outliers**

- Wells that did not amplify, or whose fit is flagged, are left out of the mean.
- Replicates agree when their Cy0 values span at most 0.5 cycles
  (`replicate_tol`).
- If they do not agree and there are at least three, the value farthest from
  the median is removed, provided a majority remains (one of three, one of
  four, two of five) **and** the remaining values then agree. A triplicate
  with one stray well becomes a duplicate.
- If removal does not restore agreement, nothing is removed and the sample is
  flagged `replicates disagree`. Duplicates are never reduced to one well.

**Standard curve**

- Dilution levels are checked from the highest concentration down. A level is
  trusted when every replicate amplified and the replicates agree (after at
  most the outlier removal above). The first level that fails ends the
  trusted range; lower levels are not used.
- The lowest trusted level must also lie within 0.5 cycles (`linearity_tol`)
  of the line through the levels above it, otherwise it is removed too (at
  least three levels are kept).
- The line Cy0 = intercept + slope · log10(concentration) is fitted to the
  individual wells of the trusted levels. Efficiency = 10^(−1/slope) − 1.

**Latest trusted Cy0**

- The latest Cy0 among the used replicates of the lowest trusted standard.
- If an NTC well amplifies, the limit is also capped at that NTC Cy0 minus
  3 cycles (`ntc_margin`).
- Unknown samples with a later mean Cy0 get `later than trusted limit`; their
  extrapolated quantity is still shown but should not be reported. Samples
  earlier than the highest standard get `earlier than highest standard`.
- Without standards and without an amplified NTC no limit can be set.

These rules are conventions chosen for this package, not part of the Cy0
publication; adjust the tolerances to your lab's acceptance criteria.

## Details

- **Baseline option.** By default the tangent is extended to F = 0, as in the
  original method, so raw fluorescence with a large constant background shifts
  Cy0. `baseline="fb"` (CLI `--baseline fb`, or the selector in the app)
  extends the tangent to the fitted baseline `Fb` instead, which makes Cy0
  independent of a constant offset.
- **Well status.** `no amplification` when the fitted rise over the measured
  cycles is under 10× the residual noise; `inflection out of range` when the
  inflection lies outside the measured cycles (run too short); `poor fit`
  when R² < 0.99.
- **Fitting.** Bounded least squares (SciPy) from three starting asymmetries;
  the best solution is kept. The browser app uses its own Levenberg–Marquardt
  implementation of the same model.

## Tests

```bash
pip install -e ".[dev]"
pytest
node tests/check_ui_fit.mjs examples/example_run.csv examples/example_sheet.csv   # same analysis from the browser code
```

The Python tests check the tangent geometry against numerical derivatives,
parameter recovery on noise-free and noisy curves, the replicate and outlier
rules, the standard curve and the trusted limit. On the example plate the
browser and Python implementations give the same per-well Cy0, sample means,
quantities, flags, curve and limit.

## Limitations

- The example data are simulated; the package has not yet been validated here
  against instrument exports or a reference implementation.
- No baseline drift correction: a sloping baseline is not part of the model.
- Input is a plain table. Instrument-specific formats (RDML, vendor exports)
  need converting first.
- Absolute quantification from a standard curve only; no relative (ΔΔ) quantification
  and no confidence intervals on quantities.
- One target per run: all standards in a sheet are treated as one dilution series.

## Reference

Guescini M, Sisti D, Rocchi MBL, Stocchi L, Stocchi V. A new real-time PCR
method to overcome significant quantitative inaccuracy due to slight
amplification inhibition. *BMC Bioinformatics* 2008, 9:326.

## License

MIT
