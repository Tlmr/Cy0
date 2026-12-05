"""Generate the simulated example run shipped with the repo (not instrument data).

Plate layout
  A1-B6   10-fold dilution series, 1e6 to 1e1 copies, in triplicate
          (100 % efficiency, so levels are 3.32 cycles apart)
          - A9 (1e4) is a deliberate outlier, 1.3 cycles late
          - the 1e1 level is unreliable: B5 is 1.4 cycles late, B6 does not amplify
  C1-C9   three unknown samples in triplicate (about 3e4, 400 and 20 copies)
  D1-D2   no-template controls
"""
import csv

import numpy as np

from cy0 import richards

rng = np.random.default_rng(7)
cycles = np.arange(1, 41)
C_AT_1E6 = 14.0
STEP = np.log2(10.0)


def curve(log10_copies, shift=0.0):
    c = C_AT_1E6 + STEP * (6.0 - log10_copies) + shift + rng.normal(0, 0.04)
    return richards(cycles, 120.0, 4200.0, 1.55, c, 1.6) + rng.normal(0, 12.0, cycles.size)


def flat():
    return 120.0 + 0.4 * cycles + rng.normal(0, 12.0, cycles.size)


wells, sheet = [], []
names = [f"{row}{i}" for row in "AB" for i in range(1, 13)]
k = 0
for level in (6, 5, 4, 3, 2, 1):
    for rep in range(3):
        name = names[k]; k += 1
        if name == "A9":
            y = curve(level, 1.3)
        elif name == "B5":
            y = curve(level, 1.4)
        elif name == "B6":
            y = flat()
        else:
            y = curve(level)
        wells.append((name, y))
        sheet.append((name, f"Std 1e{level}", "standard", 10 ** level))
for s, (label, log_copies) in enumerate([("Sample 1", 4.48), ("Sample 2", 2.6), ("Sample 3", 1.3)]):
    for rep in range(3):
        name = f"C{3 * s + rep + 1}"
        wells.append((name, curve(log_copies)))
        sheet.append((name, label, "unknown", ""))
for name in ("D1", "D2"):
    wells.append((name, flat()))
    sheet.append((name, "NTC", "ntc", ""))

with open("examples/example_run.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["cycle"] + [n for n, _ in wells])
    for j, cyc in enumerate(cycles):
        w.writerow([cyc] + [f"{y[j]:.1f}" for _, y in wells])
with open("examples/example_sheet.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["well", "sample", "type", "concentration"])
    w.writerows(sheet)
