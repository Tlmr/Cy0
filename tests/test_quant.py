import math
from pathlib import Path

import pytest

from cy0 import Options, analyze_table, collapse, read_sheet, summarize
from cy0.cli import main

EX = Path(__file__).parent.parent / "examples"


def reps(*values):
    return [(f"w{i}", v, not math.isnan(v)) for i, v in enumerate(values)]


def test_concordant_triplicate_keeps_all():
    c = collapse(reps(20.0, 20.1, 20.3))
    assert len(c["used"]) == 3 and not c["dropped"]
    assert c["mean"] == pytest.approx(20.1333, abs=1e-3)


def test_triplicate_drops_one_and_keeps_two():
    c = collapse(reps(20.0, 20.1, 21.5))
    assert c["dropped"] == ["w2"]
    assert c["mean"] == pytest.approx(20.05)
    assert c["concordant"]


def test_scattered_triplicate_drops_nothing_and_is_flagged():
    c = collapse(reps(20.0, 21.0, 22.0))
    assert not c["dropped"] and len(c["used"]) == 3 and not c["concordant"]


def test_duplicate_is_never_reduced_to_one():
    c = collapse(reps(20.0, 21.5))
    assert not c["dropped"] and not c["concordant"]


def test_five_replicates_may_lose_two():
    c = collapse(reps(20.0, 20.1, 20.2, 23.0, 24.0))
    assert sorted(c["dropped"]) == ["w3", "w4"] and len(c["used"]) == 3


def test_failed_wells_are_not_counted_as_outliers():
    c = collapse(reps(20.0, 20.1, float("nan")))
    assert c["n_amplified"] == 2 and len(c["used"]) == 2 and not c["dropped"]


def wells(**cy0):
    return [{"well": k, "cy0": v, "status": "ok" if math.isfinite(v) else "no amplification"}
            for k, v in cy0.items()]


def sheet_for(levels, extra=None):
    sheet = {}
    for conc, names in levels.items():
        for n in names:
            sheet[n] = {"sample": f"S{conc:g}", "type": "standard", "concentration": conc}
    sheet.update(extra or {})
    return sheet


def test_standard_curve_and_quantity():
    # perfect line: cy0 = 35 - 3.3219 * log10(conc)
    w = wells(a=15.07, b=15.07, c=18.39, d=18.39, e=21.71, f=21.71, u=20.05)
    res = summarize(w, sheet_for({1e6: "ab", 1e5: "cd", 1e4: "ef"}))
    curve = res["curve"]
    assert curve["slope"] == pytest.approx(-3.32, abs=0.01)
    assert curve["efficiency"] == pytest.approx(1.0, abs=0.01)
    unknown = [s for s in res["samples"] if s["type"] == "unknown"][0]
    assert unknown["quantity"] == pytest.approx(10 ** 4.5, rel=0.02)
    assert res["cy0_limit"] == pytest.approx(21.71)


def test_level_with_failed_replicate_ends_trusted_range():
    w = wells(a=15.0, b=15.1, c=18.3, d=18.4, e=21.6, f=21.7, g=25.0, h=float("nan"), u=24.0)
    res = summarize(w, sheet_for({1e6: "ab", 1e5: "cd", 1e4: "ef", 1e3: "gh"}))
    assert res["curve"]["n_levels"] == 3
    assert res["cy0_limit"] == pytest.approx(21.7)
    unknown = [s for s in res["samples"] if s["type"] == "unknown"][0]
    assert "later than trusted limit" in unknown["flag"]


def test_lowest_level_off_the_line_is_excluded():
    w = wells(a=15.0, b=15.0, c=18.3, d=18.3, e=21.6, f=21.6, g=24.9, h=24.9, i=30.0, j=30.0)
    res = summarize(w, sheet_for({1e6: "ab", 1e5: "cd", 1e4: "ef", 1e3: "gh", 1e2: "ij"}))
    assert res["curve"]["lowest_concentration"] == 1e3
    assert res["cy0_limit"] == pytest.approx(24.9)


def test_amplified_ntc_lowers_the_limit():
    w = wells(a=15.0, b=15.0, c=18.3, d=18.3, e=21.6, f=21.6, n=23.0)
    extra = {"n": {"sample": "NTC", "type": "ntc", "concentration": float("nan")}}
    res = summarize(w, sheet_for({1e6: "ab", 1e5: "cd", 1e4: "ef"}, extra), Options(ntc_margin=3.0))
    assert res["cy0_limit"] == pytest.approx(20.0)
    assert "NTC" in res["limit_reason"]


def test_no_sheet_gives_no_limit():
    res = summarize(wells(a=20.0, b=21.0))
    assert res["curve"] is None and math.isnan(res["cy0_limit"])
    assert [s["flag"] for s in res["samples"]] == ["ok", "ok"]


def test_sheet_type_is_inferred():
    sheet = read_sheet("well;sample;concentration\nA1;;1000\nA2;NTC;\nA3;liver;\n", is_text=True)
    assert [sheet[k]["type"] for k in ("A1", "A2", "A3")] == ["standard", "ntc", "unknown"]


def test_example_plate():
    res = summarize(analyze_table(EX / "example_run.csv"), read_sheet(EX / "example_sheet.csv"))
    by = {s["sample"]: s for s in res["samples"]}
    assert by["Std 1e4"]["dropped"] == "A9" and by["Std 1e4"]["n_used"] == 2
    assert "outside trusted range" in by["Std 1e1"]["flag"]
    assert res["curve"]["n_levels"] == 5
    assert res["curve"]["efficiency"] == pytest.approx(1.0, abs=0.03)
    assert by["Sample 1"]["quantity"] == pytest.approx(10 ** 4.48, rel=0.1)
    assert by["Sample 2"]["quantity"] == pytest.approx(10 ** 2.6, rel=0.1)
    assert by["Sample 3"]["flag"] == "later than trusted limit"
    assert by["NTC"]["flag"] == "ok"
    assert {w["well"]: w["used"] for w in res["wells"]}["B6"] == "failed"


def test_cli_with_sheet(tmp_path, capsys):
    out, samples = tmp_path / "w.csv", tmp_path / "s.csv"
    assert main([str(EX / "example_run.csv"), "--sheet", str(EX / "example_sheet.csv"),
                 "-o", str(out), "--samples", str(samples)]) == 0
    assert out.read_text().splitlines()[0].startswith("well,sample,type,concentration,used,cy0")
    assert len(samples.read_text().splitlines()) == 11
    assert "latest trusted Cy0: 25." in capsys.readouterr().err
