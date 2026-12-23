// Run with `node test.js`: recomputes every result and compares it with the Python run.
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const page = path.join(__dirname, "..", "EEG_Explorer.html");
const html = fs.readFileSync(page, "utf8");
const data = html.match(/<script id="data">([\s\S]*?)<\/script>/)[1];
const code = ["dsp.js", "analysis.js"].map((f) =>
	fs.readFileSync(path.join(__dirname, f), "utf8"),
);
const rows = vm.runInNewContext(
	[data, ...code, "compareWithPython()"].join("\n"),
	{ atob },
);
const bad = rows.filter((r) => !r.ok);
const exact = rows.filter((r) => !r.name.startsWith("Permutation"));
const worst = Math.max(
	...exact.map(
		(r) => Math.abs(r.app - r.ref) / Math.max(Math.abs(r.ref), 1e-12),
	),
);
for (const r of bad) console.log("DIFFERS", r.group, "|", r.name, r.app, r.ref);
for (const r of rows.filter((r) => r.name.startsWith("Permutation"))) {
	console.log(r.group, r.name, r.app.toFixed(4), "Python", r.ref.toFixed(4));
}
console.log(
	`${rows.length - bad.length} of ${rows.length} values match; largest relative difference ${worst.toExponential(1)}`,
);
process.exit(bad.length ? 1 : 0);
