"""Replicates, standard curve and the trusted Cy0 limit.

A sample sheet assigns each well to a sample. Replicates are collapsed to a
mean after removing outliers, standards (a dilution series) give a standard
curve, and the curve gives the latest Cy0 that can still be quantified.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .io import split_table, to_number

__all__ = ["Options", "read_sheet", "collapse", "summarize"]

NAN = float("nan")


@dataclass
class Options:
    replicate_tol: float = 0.5   # max Cy0 range (cycles) among replicates that agree
    linearity_tol: float = 0.5   # max deviation (cycles) of the lowest standard from the line
    ntc_margin: float = 3.0      # cycles kept between the limit and an amplified NTC


def read_sheet(path_or_text, is_text=False):
    """Read a sample sheet: columns well, sample, type, concentration.

    Only ``well`` is required. ``type`` is standard, unknown or ntc; when it is
    missing, a well with a concentration is a standard and a sample called
    NTC is a no-template control. Returns {well: {sample, type, concentration}}.
    """
    header, rows, delim = split_table(path_or_text, is_text)
    names = [h.lower() for h in header]

    def col(*options):
        for name in options:
            if name in names:
                return names.index(name)
        return None

    i_well = col("well")
    if i_well is None:
        raise ValueError("sample sheet needs a 'well' column")
    i_sample, i_type = col("sample", "name"), col("type", "role")
    i_conc = col("concentration", "conc", "quantity", "copies")
    sheet = {}
    for row in rows:
        well = row[i_well].strip()
        if not well:
            continue
        sample = row[i_sample].strip() if i_sample is not None else ""
        conc_text = row[i_conc].strip() if i_conc is not None else ""
        conc = to_number(conc_text, delim != ",")
        kind = row[i_type].strip().lower() if i_type is not None else ""
        if kind.startswith("st"):
            kind = "standard"
        elif kind in ("ntc", "nc", "blank", "negative"):
            kind = "ntc"
        elif kind:
            kind = "unknown"
        elif conc > 0:
            kind = "standard"
        elif sample.lower() in ("ntc", "nc", "blank"):
            kind = "ntc"
        else:
            kind = "unknown"
        if kind == "standard" and not conc > 0:
            raise ValueError(f"standard well {well} needs a positive concentration")
        if not sample:
            sample = {"standard": "Standard " + conc_text, "ntc": "NTC"}.get(kind, well)
        sheet[well] = {"sample": sample, "type": kind,
                       "concentration": conc if kind == "standard" else NAN}
    return sheet


def _range(values):
    return max(values) - min(values) if values else 0.0


def _median(values):
    v = sorted(values)
    mid = len(v) // 2
    return v[mid] if len(v) % 2 else 0.5 * (v[mid - 1] + v[mid])


def collapse(replicates, tol=0.5):
    """Collapse replicate wells into one value.

    ``replicates`` is a list of (well, cy0, amplified). Wells that did not
    amplify are left out. If the remaining Cy0 values span more than ``tol``
    cycles, the value farthest from the median is removed, as long as a
    majority stays (one of three, one of four, two of five) and the rest then
    agree. If that does not restore agreement nothing is removed and the
    group is reported as discordant.
    """
    valid = [(w, c) for w, c, ok in replicates if ok and math.isfinite(c)]
    used, dropped = list(valid), []
    if len(valid) >= 3 and _range([c for _, c in valid]) > tol:
        trial, out = list(valid), []
        for _ in range((len(valid) - 1) // 2):
            med = _median([c for _, c in trial])
            worst = max(trial, key=lambda t: abs(t[1] - med))
            trial.remove(worst)
            out.append(worst[0])
            if _range([c for _, c in trial]) <= tol:
                used, dropped = trial, out
                break
    values = [c for _, c in used]
    n = len(values)
    mean = sum(values) / n if n else NAN
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1)) if n > 1 else NAN
    return {"used": used, "dropped": dropped, "n_total": len(replicates),
            "n_amplified": len(valid), "mean": mean, "sd": sd,
            "concordant": _range(values) <= tol}


def _line(points):
    n = len(points)
    mx = sum(x for x, _ in points) / n
    my = sum(y for _, y in points) / n
    sxx = sum((x - mx) ** 2 for x, _ in points)
    if sxx == 0:
        return NAN, NAN, NAN
    slope = sum((x - mx) * (y - my) for x, y in points) / sxx
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for _, y in points)
    ss_res = sum((y - intercept - slope * x) ** 2 for x, y in points)
    return slope, intercept, (1 - ss_res / ss_tot if ss_tot > 0 else NAN)


def summarize(well_rows, sheet=None, options=None):
    """Combine per-well fits with a sample sheet.

    Returns a dict with ``wells`` (input rows plus sample, type, concentration
    and used = yes / outlier / failed), ``samples`` (one row per replicate
    group), ``curve`` (standard curve or None), ``cy0_limit`` (latest trusted
    Cy0, NaN when it cannot be determined) and ``limit_reason``.
    """
    opts = options or Options()
    sheet = sheet or {}
    wells, groups = [], {}
    for row in well_rows:
        info = sheet.get(row["well"]) or {"sample": row["well"], "type": "unknown",
                                          "concentration": NAN}
        well = {**row, **info, "used": "failed"}
        wells.append(well)
        key = ("standard", well["concentration"]) if well["type"] == "standard" \
            else (well["type"], well["sample"])
        groups.setdefault(key, []).append(well)

    samples = []
    for members in groups.values():
        c = collapse([(w["well"], w["cy0"], w["status"] == "ok") for w in members],
                     opts.replicate_tol)
        used_names = {w for w, _ in c["used"]}
        for w in members:
            if w["well"] in used_names:
                w["used"] = "yes"
            elif w["well"] in c["dropped"]:
                w["used"] = "outlier"
        flags = []
        if c["n_amplified"] == 0:
            flags.append("no amplification")
        else:
            if c["n_amplified"] < c["n_total"]:
                flags.append(f"{c['n_amplified']} of {c['n_total']} amplified")
            if c["dropped"]:
                flags.append("outlier removed")
            if not c["concordant"]:
                flags.append("replicates disagree")
        samples.append({
            "sample": members[0]["sample"], "type": members[0]["type"],
            "concentration": members[0]["concentration"],
            "n_total": c["n_total"], "n_amplified": c["n_amplified"], "n_used": len(c["used"]),
            "dropped": ";".join(c["dropped"]), "mean_cy0": c["mean"], "sd_cy0": c["sd"],
            "quantity": NAN, "flags": flags, "in_curve": False,
            "_values": [v for _, v in c["used"]], "_concordant": c["concordant"],
        })

    standards = sorted((s for s in samples if s["type"] == "standard"),
                       key=lambda s: -s["concentration"])
    trusted = []
    for s in standards:  # walk down the dilution series until a level fails
        if not (s["n_amplified"] == s["n_total"] and s["_concordant"]
                and s["n_used"] >= min(2, s["n_total"])):
            break
        trusted.append(s)
    while len(trusted) > 3:  # the lowest level must stay on the line of the others
        slope, intercept, _ = _line([(math.log10(s["concentration"]), s["mean_cy0"])
                                     for s in trusted[:-1]])
        last = trusted[-1]
        if abs(last["mean_cy0"] - (intercept + slope * math.log10(last["concentration"]))) \
                <= opts.linearity_tol:
            break
        trusted.pop()

    curve = None
    if len(trusted) >= 2:
        points = [(math.log10(s["concentration"]), v) for s in trusted for v in s["_values"]]
        slope, intercept, r2 = _line(points)
        if slope < 0:
            curve = {"slope": slope, "intercept": intercept, "r2": r2,
                     "efficiency": 10 ** (-1 / slope) - 1,
                     "n_levels": len(trusted), "n_points": len(points),
                     "highest_concentration": trusted[0]["concentration"],
                     "lowest_concentration": trusted[-1]["concentration"],
                     "cy0_earliest": min(trusted[0]["_values"]),
                     "cy0_limit": max(trusted[-1]["_values"])}
            for s in trusted:
                s["in_curve"] = True
    for s in standards:
        if not s["in_curve"]:
            s["flags"].append("outside trusted range")

    limit, reason = NAN, ""
    if curve:
        limit = curve["cy0_limit"]
        reason = f"latest replicate of the lowest trusted standard ({curve['lowest_concentration']:g})"
    ntc_hits = [w["cy0"] for w in wells
                if w["type"] == "ntc" and w["status"] == "ok" and math.isfinite(w["cy0"])]
    if ntc_hits and not (min(ntc_hits) - opts.ntc_margin >= limit):
        limit = min(ntc_hits) - opts.ntc_margin
        reason = f"NTC amplified at Cy0 {min(ntc_hits):.2f}, minus {opts.ntc_margin:g} cycles"

    for s in samples:
        if s["type"] == "ntc":
            s["flags"] = ["NTC amplified"] if s["n_amplified"] else []
        elif s["type"] == "unknown" and math.isfinite(s["mean_cy0"]):
            if curve:
                s["quantity"] = 10 ** ((s["mean_cy0"] - curve["intercept"]) / curve["slope"])
                if s["mean_cy0"] < curve["cy0_earliest"]:
                    s["flags"].append("earlier than highest standard")
            if s["mean_cy0"] > limit:
                s["flags"].append("later than trusted limit")
        s["flag"] = "; ".join(s["flags"]) or "ok"
        del s["_values"], s["_concordant"]

    order = {"standard": 0, "unknown": 1, "ntc": 2}
    samples.sort(key=lambda s: (order[s["type"]],
                                -s["concentration"] if s["type"] == "standard" else 0))
    return {"wells": wells, "samples": samples, "curve": curve,
            "cy0_limit": limit, "limit_reason": reason}
