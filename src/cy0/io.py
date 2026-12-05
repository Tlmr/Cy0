"""Reading run tables and writing results (plain CSV, no pandas needed)."""
from __future__ import annotations

import csv
import io

import numpy as np

from .core import fit_curve

FIELDS = ["well", "cy0", "status", "r2", "fb", "fmax", "b", "c", "d",
          "x_inflection", "y_inflection", "slope"]


def to_number(text, decimal_comma=False):
    text = (text or "").strip()
    if decimal_comma:
        text = text.replace(",", ".")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def split_table(path_or_text, is_text=False):
    """Split a delimited table into (header, rows, delimiter).

    Comma, semicolon and tab delimiters are detected automatically.
    """
    if is_text:
        text = path_or_text
    else:
        with open(path_or_text, newline="", encoding="utf-8-sig") as fh:
            text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError("table needs a header row and data rows")
    delim = max(("\t", ";", ","), key=lambda ch: lines[0].count(ch))
    rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim))
    header = [h.strip() for h in rows[0]]
    body = [(r + [""] * len(header))[:len(header)] for r in rows[1:]]
    return header, body, delim


def read_table(path_or_text, is_text=False):
    """Read a table whose first column is the cycle and other columns are wells.

    With a semicolon or tab delimiter, decimal commas are accepted.
    Returns (cycles, {well_name: fluorescence array}).
    """
    header, rows, delim = split_table(path_or_text, is_text)
    if len(header) < 2:
        raise ValueError("table needs a cycle column and at least one well column")
    data = np.array([[to_number(v, delim != ",") for v in r] for r in rows])
    return data[:, 0], {name: data[:, i] for i, name in enumerate(header) if i > 0}


def analyze_table(path_or_text, is_text=False, baseline="zero"):
    """Fit every well in a table. Returns a list of dict rows."""
    cycles, wells = read_table(path_or_text, is_text=is_text)
    out = []
    for name, values in wells.items():
        row = {"well": name}
        row.update(fit_curve(cycles, values, baseline=baseline).as_dict())
        out.append(row)
    return out


SHEET_FIELDS = ["sample", "type", "concentration", "used"]
SAMPLE_FIELDS = ["sample", "type", "concentration", "n_total", "n_amplified", "n_used",
                 "dropped", "mean_cy0", "sd_cy0", "quantity", "flag"]


def _write(rows, fh, fields):
    writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: (f"{row[k]:.6g}" if isinstance(row[k], float) else row[k])
                         for k in fields})


def write_results(rows, fh):
    """Write per-well results. Sample sheet columns are added when present."""
    extra = SHEET_FIELDS if rows and "used" in rows[0] else []
    _write(rows, fh, FIELDS[:1] + extra + FIELDS[1:])


def write_samples(samples, fh):
    """Write the per-sample summary produced by :func:`cy0.summarize`."""
    _write(samples, fh, SAMPLE_FIELDS)
