"""Command line entry point.

    cy0 run.csv -o wells.csv
    cy0 run.csv --sheet sheet.csv -o wells.csv --samples samples.csv
"""
from __future__ import annotations

import argparse
import math
import sys

from .io import analyze_table, write_results, write_samples
from .quant import Options, read_sheet, summarize


def _open(path):
    return open(path, "w", newline="", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="cy0",
        description="Threshold-free qPCR quantification (Cy0 method).",
    )
    parser.add_argument("table", help="CSV/TSV: first column cycle, other columns wells")
    parser.add_argument("-o", "--output", help="write per-well results CSV here")
    parser.add_argument("--baseline", choices=["zero", "fb"], default="zero",
                        help="extend the tangent to F=0 (original method) or to the fitted baseline")
    parser.add_argument("--sheet", help="sample sheet CSV: well, sample, type, concentration")
    parser.add_argument("--samples", help="write the per-sample summary CSV here (needs --sheet)")
    parser.add_argument("--replicate-tol", type=float, default=0.5,
                        help="max Cy0 range in cycles among agreeing replicates (default 0.5)")
    parser.add_argument("--linearity-tol", type=float, default=0.5,
                        help="max deviation of the lowest standard from the line (default 0.5)")
    parser.add_argument("--ntc-margin", type=float, default=3.0,
                        help="cycles kept between the trusted limit and an amplified NTC (default 3)")
    args = parser.parse_args(argv)

    rows = analyze_table(args.table, baseline=args.baseline)
    if not args.sheet:
        if args.samples:
            parser.error("--samples needs --sheet")
        if args.output:
            with _open(args.output) as fh:
                write_results(rows, fh)
        else:
            write_results(rows, sys.stdout)
        return 0

    res = summarize(rows, read_sheet(args.sheet),
                    Options(args.replicate_tol, args.linearity_tol, args.ntc_margin))
    if args.output:
        with _open(args.output) as fh:
            write_results(res["wells"], fh)
    if args.samples:
        with _open(args.samples) as fh:
            write_samples(res["samples"], fh)
    else:
        write_samples(res["samples"], sys.stdout)
    curve = res["curve"]
    if curve:
        print(f"standard curve: Cy0 = {curve['intercept']:.3f} + {curve['slope']:.3f} * log10(conc), "
              f"efficiency {100 * curve['efficiency']:.1f} %, R2 {curve['r2']:.4f}, "
              f"{curve['n_levels']} levels, {curve['n_points']} wells", file=sys.stderr)
    else:
        print("standard curve: not available (needs at least two trusted standard levels)",
              file=sys.stderr)
    if math.isfinite(res["cy0_limit"]):
        print(f"latest trusted Cy0: {res['cy0_limit']:.2f} ({res['limit_reason']})", file=sys.stderr)
    else:
        print("latest trusted Cy0: not determined (no standards and no amplified NTC)",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
