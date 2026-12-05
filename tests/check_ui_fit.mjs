// Runs the analysis code embedded in docs/index.html under Node and prints the
// results, so they can be compared with the Python package:
//   node tests/check_ui_fit.mjs examples/example_run.csv [examples/example_sheet.csv]
import { readFileSync } from "node:fs";

const html = readFileSync(new URL("../docs/index.html", import.meta.url), "utf8");
const core = html.split("/* CY0-CORE-START")[1].split("/* CY0-CORE-END */")[0].replace(/^[^\n]*\n/, "");
const api = new Function(core + "; return { fitCurve, parseTable, parseSheet, summarize };")();

const table = api.parseTable(readFileSync(process.argv[2], "utf8"));
const sheet = process.argv[3] ? api.parseSheet(readFileSync(process.argv[3], "utf8")) : null;
for (const baseline of ["zero", "fb"]) {
  const rows = table.wells.map(w => Object.assign({ well: w.name }, api.fitCurve(table.cycles, w.values, baseline)));
  for (const r of rows) console.log(["well", baseline, r.well, r.cy0.toFixed(4), r.status].join(","));
  const res = api.summarize(rows, sheet);
  for (const s of res.samples)
    console.log(["sample", baseline, s.sample, s.nUsed, s.dropped, s.meanCy0.toFixed(4), s.quantity.toPrecision(5), s.flag].join(","));
  const c = res.curve;
  console.log(["curve", baseline, c ? c.slope.toFixed(4) : "none", c ? c.intercept.toFixed(4) : "none", res.cy0Limit.toFixed(4)].join(","));
}
