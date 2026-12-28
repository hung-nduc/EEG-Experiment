"use strict";

const REPORT_COLORS = ["#007eae", "#be541c", "#19785d", "#644eb1", "#364b67"];
const reportFormat = new Intl.NumberFormat(LOCALE, { maximumSignificantDigits: 5 });
const reportNum = (v) => Number.isFinite(v)
	? Math.abs(v) < .001 && v !== 0 ? v.toExponential(2) : reportFormat.format(v)
	: "—";
const reportAttr = (s) => String(s).replace(/[&<>"']/g, (c) =>
	({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);

function reportFraction(v, range, log) {
	return log ? Math.log(v / range[0]) / Math.log(range[1] / range[0])
		: (v - range[0]) / (range[1] - range[0]);
}

function reportCoordinate(f, range, log) {
	return log ? range[0] * (range[1] / range[0]) ** f
		: range[0] + f * (range[1] - range[0]);
}

function reportDecode(encoded) {
	if (typeof encoded !== "string") return encoded;
	const bytes = Uint8Array.from(atob(encoded), (c) => c.charCodeAt(0));
	return new Float32Array(bytes.buffer);
}

function unpackReportPanel(panel) {
	const named = (item) => ({ ...item, label: translateLabel(item.label) });
	const unpackXY = (s) => ({ ...named(s), x: reportDecode(s.x), y: reportDecode(s.y) });
	return {
		...panel,
		title: translateLabel(panel.title),
		xlabel: translateLabel(panel.xlabel),
		ylabel: translateLabel(panel.ylabel),
		series: panel.series.map(unpackXY),
		heatmaps: (panel.heatmaps || []).map((m) => ({ ...unpackXY(m), z: reportDecode(m.z) })),
		envelopes: (panel.envelopes || []).map(unpackXY),
		spans: (panel.spans || []).map(named),
		guides: (panel.guides || []).map(named),
		intervals: (panel.intervals || []).map(named),
		xticks: (panel.xticks || []).map(([v, text]) => [v, translateLabel(text)]),
	};
}

function reportBin(edges, v) {
	let low = 0;
	let high = edges.length - 1;
	const inc = edges[0] < edges[high];
	if (inc ? v < edges[0] || v > edges[high] : v > edges[0] || v < edges[high]) return -1;
	while (high - low > 1) {
		const mid = (low + high) >> 1;
		if (inc ? v >= edges[mid] : v <= edges[mid]) low = mid;
		else high = mid;
	}
	return low;
}

function reportSearch(values, v, a, b) {
	while (a < b) {
		const i = (a + b) >> 1;
		if (values[i] < v) a = i + 1;
		else b = i;
	}
	return a;
}

function reportRuns(series) {
	if (series.runs) return series.runs;
	const runs = [];
	let start = -1;
	for (let i = 0; i <= series.x.length; i++) {
		if (Number.isFinite(series.x[i]) && Number.isFinite(series.y[i])) {
			if (start < 0) start = i;
		} else if (start >= 0) {
			runs.push([start, i]);
			start = -1;
		}
	}
	series.runs = runs;
	return runs;
}

function reportClosest(series, x, y, scale) {
	let picked = -1;
	let distance = Infinity;
	const { X, Y } = scale;
	const px = X(x);
	const py = Y(y);
	function consider(i) {
		if (!Number.isFinite(series.y[i])) return;
		const dx = X(series.x[i]) - px;
		const d = series.kind === "points" ? Math.hypot(dx, Y(series.y[i]) - py) : Math.abs(dx);
		if (d < distance) {
			distance = d;
			picked = i;
		}
	}
	if (series.kind === "bar") return Math.abs(x - series.x[0]) <= series.width / 2 ? 0 : -1;
	if (series.kind === "points") {
		for (let i = 0; i < series.x.length; i++) consider(i);
		return distance <= 24 ? picked : -1;
	}
	for (const [start, end] of reportRuns(series)) {
		if (x < series.x[start] || x > series.x[end - 1]) continue;
		const at = reportSearch(series.x, x, start, end);
		if (at > start) consider(at - 1);
		if (at < end) consider(at);
	}
	return picked;
}

function reportTicks(range, log, count) {
	const [lo, hi] = [...range].sort((a, b) => a - b);
	if (log) {
		const limits = [Math.floor(Math.log10(lo)), Math.ceil(Math.log10(hi))];
		const logTicks = [];
		for (let k = limits[0]; k <= limits[1]; k++) {
			for (const step of limits[1] - limits[0] > 4 ? [1] : [1, 2, 5]) {
				const v = step * 10 ** k;
				if (v >= lo && v <= hi) logTicks.push(v);
			}
		}
		if (logTicks.length > 1) {
			const stride = Math.ceil(logTicks.length / (count + 1));
			return logTicks.filter((_, i) => i % stride === 0).map((v) => [v, reportNum(v)]);
		}
	}
	const approx = (hi - lo) / count;
	const magnitude = 10 ** Math.floor(Math.log10(approx));
	const step = [1, 2, 2.5, 5, 10].find((v) => v * magnitude >= approx) * magnitude;
	const entries = [];
	for (let i = Math.ceil(lo / step); i <= Math.floor(hi / step); i++) {
		const v = i * step;
		entries.push([v, reportNum(v)]);
	}
	return entries;
}

function reportSeriesPath(series, state, scale) {
	const { X, Y, innerWidth } = scale;
	const [lo, hi] = state.xrange;
	const parts = [];
	const stepPoint = (i, command) => {
		const x = X(series.x[i]), y = Y(series.y[i]);
		if (Number.isFinite(x) && Number.isFinite(y))
			parts.push(`${command}${x.toFixed(2)},${y.toFixed(2)}`);
		return Number.isFinite(x) && Number.isFinite(y);
	};
	for (const [start, end] of reportRuns(series)) {
		if (series.x[end - 1] < lo || series.x[start] > hi) continue;
		const first = Math.max(start, reportSearch(series.x, lo, start, end) - 1);
		const last = Math.min(end, reportSearch(series.x, hi, first, end) + 1);
		let pen = "M";
		const every = Math.max(1, Math.floor((last - first) / (innerWidth * 1.4)));
		for (let i = first; i < last; i += every) {
			let low = i;
			let high = i;
			for (let j = i + 1; j < Math.min(last, i + every); j++) {
				if (series.y[j] < series.y[low]) low = j;
				if (series.y[j] > series.y[high]) high = j;
			}
			for (const j of low === high ? [low] : [Math.min(low, high), Math.max(low, high)])
				pen = stepPoint(j, pen) ? "L" : "M";
		}
	}
	return parts.join("");
}

function reportHeatImage(heat) {
	if (heat.image) return heat.image;
	const canvas = document.createElement("canvas");
	canvas.width = heat.x.length - 1;
	canvas.height = heat.y.length - 1;
	const ctx = canvas.getContext("2d");
	const image = ctx.createImageData(canvas.width, canvas.height);
	const colors = heat.palette.map((hex) => [1, 3, 5, 7].map((i) => parseInt(hex.slice(i, i + 2), 16) || (i === 7 && hex.length < 9 ? 255 : 0)));
	const [a, b] = heat.scale;
	for (let i = 0; i < heat.z.length; i++) {
		const v = heat.z[i];
		if (!Number.isFinite(v)) continue;
		const ratio = Math.max(0, Math.min(1, (v - a) / (b - a || 1)));
		image.data.set(colors[Math.round(ratio * (colors.length - 1))], 4 * i);
	}
	ctx.putImageData(image, 0, 0);
	heat.image = canvas.toDataURL("image/png");
	return heat.image;
}

function reportRenderPanel(state) {
	const { model, svg, xrange, yrange, hidden, id } = state;
	const W = Math.max(320, Math.min(1100, svg.parentElement.clientWidth || 820));
	const H = W < 500 ? 315 : 365;
	const pad = { l: 74, r: model.heatmaps.length ? 68 : 23, t: 17, b: 55 };
	const w = W - pad.l - pad.r;
	const h = H - pad.t - pad.b;
	const X = (v) => pad.l + w * reportFraction(v, xrange, model.xlog);
	const Y = (v) => pad.t + h * (1 - reportFraction(v, yrange, model.ylog));
	state.scale = { X, Y, W, H, pad, innerWidth: w, innerHeight: h };
	state.toX = (v) => reportCoordinate((v - pad.l) / w, xrange, model.xlog);
	state.toY = (v) => reportCoordinate(1 - (v - pad.t) / h, yrange, model.ylog);
	const xml = [];
	const rect = (x, y, width, height, color, extra = "") =>
		`<rect x="${x}" y="${y}" width="${width}" height="${height}" fill="${color}" ${extra}/>`;
	const ln = (x, y, u, v, color, extra = "") =>
		`<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${color}" ${extra}/>`;
	const text = (x, y, value, extra = "") =>
		`<text x="${x}" y="${y}" ${extra}>${reportAttr(value)}</text>`;
	xml.push(rect(0, 0, W, H, "#fff"),
		`<defs><clipPath id="rp-clip-${id}">${rect(pad.l, pad.t, w, h, "white")}</clipPath></defs>`);
	const xticks = model.xticks.length
		? model.xticks.filter(([v]) => v >= xrange[0] && v <= xrange[1])
		: reportTicks(xrange, model.xlog, W < 500 ? 4 : 8);
	// Category names that would touch each other are put on two lines.
	const crowded = model.xticks.some(([, lab]) => lab.length * 6.5 > w / xticks.length);
	const tickLines = (lab) => {
		const cut = crowded ? String(lab).lastIndexOf(" ") : -1;
		return cut < 0 ? [lab] : [lab.slice(0, cut), lab.slice(cut + 1)];
	};
	xml.push('<g fill="#30465b" font-family="Segoe UI, Arial, sans-serif" font-size="11">');
	for (const [v, lab] of reportTicks(yrange, model.ylog, 6)) {
		const y = Y(v);
		xml.push(ln(pad.l, y, pad.l + w, y, "#e1e7ed"),
			text(pad.l - 6, y + 4, lab, 'text-anchor="end"'));
	}
	for (const [v, lab] of xticks) {
		const x = X(v);
		xml.push(ln(x, pad.t + h, x, pad.t + h + 4, "#697d8f"),
			...tickLines(lab).map((line, i) =>
				text(x, pad.t + h + 17 + 12 * i, line, 'text-anchor="middle"')));
	}
	xml.push(text(pad.l + w / 2, H - 9, model.xlabel, 'text-anchor="middle" font-size="12"'),
		text(14, pad.t + h / 2, model.ylabel,
			`text-anchor="middle" font-size="12" transform="rotate(-90 14 ${pad.t + h / 2})"`),
		'</g>', `<g clip-path="url(#rp-clip-${id})">`);
	for (const m of model.heatmaps) {
		const x = X(m.x[0]), y = Y(m.y[0]);
		const dx = X(m.x.at(-1)) - x, dy = Y(m.y.at(-1)) - y;
		xml.push(`<image href="${reportHeatImage(m)}" width="${Math.abs(dx)}" height="${Math.abs(dy)}" preserveAspectRatio="none" style="image-rendering:pixelated" transform="translate(${x} ${y}) scale(${Math.sign(dx)} ${Math.sign(dy)})"/>`);
	}
	for (const b of model.spans) {
		const a = X(b.x[0]), z = X(b.x[1]);
		const top = pad.t + h * (1 - b.y[1]);
		xml.push(rect(Math.min(a, z), top, Math.abs(z - a), h * (b.y[1] - b.y[0]), b.color));
	}
	for (const envelope of model.envelopes) {
		if (hidden.has(envelope.owner)) continue;
		const points = [];
		for (let i = 0; i < envelope.x.length; i++) {
			const x = X(envelope.x[i]), y = Y(envelope.y[i]);
			if (Number.isFinite(x) && Number.isFinite(y)) points.push(`${x.toFixed(1)},${y.toFixed(1)}`);
		}
		xml.push(`<polygon points="${points.join(" ")}" fill="${envelope.color}"/>`);
	}
	for (const line of model.guides) {
		const vertical = line.kind === "vertical";
		const xx = (v) => vertical ? X(v) : pad.l + w * v;
		const yy = (v) => vertical ? pad.t + h * (1 - v) : Y(v);
		xml.push(ln(xx(line.x[0]), yy(line.y[0]), xx(line.x.at(-1)), yy(line.y.at(-1)),
			line.color, line.dash ? 'stroke-dasharray="4 3"' : ""));
	}
	for (const i of model.intervals) {
		xml.push(ln(X(i.x[0]), Y(i.y[0]), X(i.x[1]), Y(i.y[1]), i.color || "#324a65"));
	}
	for (const [i, s] of model.series.entries()) {
		if (hidden.has(i)) continue;
		if (s.kind === "bar") {
			const x = X(s.x[0] - s.width / 2);
			const width = X(s.x[0] + s.width / 2) - x;
			const y = Y(s.y[0]);
			const base = Y(model.ylog ? Math.min(...yrange) : 0);
			if (Number.isFinite(y)) xml.push(rect(x, Math.min(y, base), width, Math.abs(base - y), s.color, `data-series="${i}"`));
			continue;
		}
		if (s.kind === "line") {
			xml.push(`<path data-series="${i}" d="${reportSeriesPath(s, state, state.scale)}" fill="none" stroke="${s.color}" stroke-width="1.45" ${s.dash ? 'stroke-dasharray="6 4"' : ""}/>`);
		}
		if (s.kind === "points" || s.marker) {
			for (let j = 0; j < s.x.length; j++) {
				if (s.x[j] < xrange[0] || s.x[j] > xrange[1]) continue;
				const x = X(s.x[j]), y = Y(s.y[j]);
				if (Number.isFinite(x) && Number.isFinite(y))
					xml.push(`<circle data-series="${i}" cx="${x.toFixed(2)}" cy="${y.toFixed(2)}" r="2.7" fill="${s.color}"/>`);
			}
		}
	}
	xml.push('</g>', rect(pad.l, pad.t, w, h, "none", 'stroke="#8292a2"'));
	const heat = model.heatmaps[0];
	if (heat) {
		const barH = h / heat.palette.length;
		heat.palette.forEach((color, i) =>
			xml.push(rect(pad.l + w + 9, pad.t + h - (i + 1) * barH, 12, barH + .3, color)));
		xml.push('<g font-family="Segoe UI, Arial, sans-serif" font-size="10" fill="#30465b">',
			text(pad.l + w + 25, pad.t + 10, reportNum(heat.scale[1])),
			text(pad.l + w + 25, pad.t + h, reportNum(heat.scale[0])), '</g>');
	}
	xml.push('<g data-overlay="" pointer-events="none"></g>');
	svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
	svg.innerHTML = xml.join("");
	reportDrawOverlay(state);
}

function reportDrawOverlay(state) {
	const { X, Y, pad, innerHeight: h, innerWidth: w } = state.scale;
	const clip = (v) => Math.max(pad.l, Math.min(pad.l + w, X(v)));
	const items = [];
	const brush = state.drag?.mode === "select" ? state.drag.bounds : state.selection;
	if (brush) {
		const [a, b] = brush.map(clip).sort((l, r) => l - r);
		items.push(`<rect x="${a}" y="${pad.t}" width="${b - a}" height="${h}" fill="#2a86ba" fill-opacity=".18" stroke="#007eae" stroke-width="1"/>`);
	}
	if (state.cursor && state.cursor.x >= state.xrange[0] && state.cursor.x <= state.xrange[1]) {
		const x = X(state.cursor.x);
		items.push(`<path d="M${x} ${pad.t}v${h}" stroke="#9c2843" stroke-dasharray="4 3"/>`);
		if (state.model.heatmaps.length) {
			const y = Y(state.cursor.y);
			if (y >= pad.t && y <= pad.t + h)
				items.push(`<path d="M${pad.l} ${y}h${w}" stroke="#9c2843" stroke-dasharray="4 3"/>`);
		}
	}
	state.svg.querySelector("[data-overlay]").innerHTML = items.join("");
}

function reportRange(state, from, to) {
	const [a, b] = state.model.xlim;
	const lower = Math.max(a, Math.min(from, to));
	const upper = Math.min(b, Math.max(from, to));
	const normalized = reportFraction(upper, [a, b], state.model.xlog) -
		reportFraction(lower, [a, b], state.model.xlog);
	if (!(upper > lower && normalized > 1e-5)) return false;
	state.xrange = [lower, upper];
	return true;
}

function reportFitY(state) {
	const { model, xrange, hidden } = state;
	const finite = [];
	for (const [i, s] of model.series.entries()) {
		if (hidden.has(i)) continue;
		for (let j = 0; j < s.y.length; j++) {
			if (s.x[j] < xrange[0] || s.x[j] > xrange[1] || !Number.isFinite(s.y[j])) continue;
			if (!model.ylog || s.y[j] > 0) finite.push(s.y[j]);
		}
		if (s.kind === "bar" && !model.ylog) finite.push(0);
	}
	if (!finite.length) return;
	let lo = Infinity, hi = -Infinity;
	for (const v of finite) {
		lo = Math.min(lo, v);
		hi = Math.max(hi, v);
	}
	if (model.ylog) {
		const pad = Math.max(1.1, (hi / lo) ** .08);
		state.yrange = [lo / pad, hi * pad];
	} else {
		const pad = Math.max((hi - lo) * .08, Math.abs(hi) * 1e-4, 1e-8);
		state.yrange = [lo - pad, hi + pad];
	}
}

