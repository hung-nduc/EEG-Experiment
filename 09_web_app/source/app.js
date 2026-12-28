// The page itself: controls, charts and tables. All numbers come from analysis.js.

const $ = (id) => document.getElementById(id);
const settings = structuredClone(DEFAULTS);
const DATA_RATE = FS;
const views = {
	exp1: { stage: "clean", start: 0, length: 0 },
	exp2: { stage: "clean", start: 30, length: 10 },
	exp3: { stage: "clean", start: 60, length: 30 },
	file: { stage: "clean", start: 0, length: 10 },
};
const num = (v, digits = 1) =>
	v === null || v === undefined || !Number.isFinite(v)
		? "–"
		: v
				.toLocaleString(LOCALE, {
					minimumFractionDigits: digits,
					maximumFractionDigits: digits,
				})
				.replace("-", "−");
const signed = (v, digits = 0) => (v > 0 ? "+" : "") + num(v, digits);
const pText = (p) => {
	if (p === null || p === undefined) return t("p not given: too few windows");
	if (p < 0.001) return t("p < 0.001");
	return `p = ${num(p, 3)}`;
};

// ---------------------------------------------------------------- small HTML helpers
function table(head, body) {
	const cells = (tag, list) =>
		list.map((c) => `<${tag}>${c}</${tag}>`).join("");
	return `<div class="scroll"><table><thead><tr>${cells("th", head)}</tr></thead><tbody>${body
		.map((r) => `<tr>${cells("td", r)}</tr>`)
		.join("")}</tbody></table></div>`;
}
const numbers = (head, body) =>
	`<details><summary>${t("Show the numbers")}</summary>${table(head, body)}</details>`;
const legend = (items) =>
	`<div class="legend">${items
		.map(
			([label, color, kind = ""]) =>
				`<span><i class="${kind}" style="--c:var(--${color})"></i>${label}</span>`,
		)
		.join("")}</div>`;

function showTip(event, title, lines) {
	const tip = $("tip");
	tip.innerHTML = `<strong>${title}</strong>${lines.map((l) => `<span>${l}</span>`).join("")}`;
	tip.hidden = false;
	const x = Math.min(event.clientX + 14, innerWidth - tip.offsetWidth - 8);
	const y =
		event.clientY + 14 + tip.offsetHeight > innerHeight
			? event.clientY - tip.offsetHeight - 10
			: event.clientY + 14;
	tip.style.left = `${Math.max(8, x)}px`;
	tip.style.top = `${y}px`;
}
const hideTip = () => {
	$("tip").hidden = true;
};

// ---------------------------------------------------------------------------- charts
function ticks(lo, hi, count) {
	const raw = (hi - lo) / count;
	const mag = 10 ** Math.floor(Math.log10(raw));
	const step = [1, 2, 5, 10].find((m) => m * mag >= raw) * mag;
	const out = [];
	for (
		let v = Math.ceil(lo / step - 1e-9) * step;
		v <= hi + step * 1e-9;
		v += step
	)
		out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
	return out;
}
const plain = (v) => String(Number(v.toPrecision(6))).replace("-", "−");

function frame(box, o) {
	const W = Math.max(280, box.clientWidth);
	const H = o.height ?? 300;
	const m = { l: 56, r: o.right ?? 16, t: 12, b: 42 };
	const f = o.log ? Math.log10 : (v) => v;
	const X = (v) => m.l + ((v - o.x[0]) / (o.x[1] - o.x[0])) * (W - m.l - m.r);
	const Y = (v) =>
		H - m.b - ((f(v) - f(o.y[0])) / (f(o.y[1]) - f(o.y[0]))) * (H - m.t - m.b);
	const yt = o.log
		? [0.01, 0.1, 1, 10, 100, 1000, 1e4, 1e5, 1e6].filter(
				(v) => v >= o.y[0] && v <= o.y[1],
			)
		: ticks(o.y[0], o.y[1], 5);
	let s = "";
	for (const v of yt) {
		s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(${v === 0 ? "--ink-2" : "--grid"})"/>`;
		s += `<text x="${m.l - 8}" y="${Y(v) + 4}" text-anchor="end">${plain(v)}</text>`;
	}
	if (o.xLabel) {
		for (const v of ticks(o.x[0], o.x[1], W < 500 ? 5 : 9)) {
			s += `<text x="${X(v)}" y="${H - m.b + 18}" text-anchor="middle">${plain(v)}</text>`;
		}
		s += `<text x="${(m.l + W - m.r) / 2}" y="${H - 4}" text-anchor="middle">${o.xLabel}</text>`;
	}
	s += `<text transform="translate(13 ${(H - m.b + m.t) / 2}) rotate(-90)" text-anchor="middle">${o.yLabel}</text>`;
	return { W, H, m, X, Y, s };
}

/** Line chart with shaded spans, error bands and a crosshair read-out. */
function lineChart(box, o) {
	const { W, H, m, X, Y, s } = frame(box, o);
	const id = `clip-${box.id}`;
	let body = "";
	for (const b of o.spans ?? []) {
		const a = Math.max(b.from, o.x[0]);
		const z = Math.min(b.to, o.x[1]);
		if (z > a)
			body += `<rect x="${X(a)}" y="${m.t}" width="${X(z) - X(a)}" height="${H - m.t - m.b}" fill="var(--${b.color})" opacity="${b.opacity ?? 0.13}"/>`;
	}
	for (const line of o.lines) {
		if (line.se) {
			const up = line.x.map((x, i) => `${X(x)},${Y(line.y[i] + line.se[i])}`);
			const down = line.x
				.map((x, i) => `${X(x)},${Y(line.y[i] - line.se[i])}`)
				.reverse();
			body += `<polygon points="${up.concat(down).join(" ")}" fill="var(--${line.color})" opacity="0.18"/>`;
		}
		body += `<path d="${line.path ?? `M${line.x.map((x, i) => `${X(x).toFixed(1)},${Y(line.y[i]).toFixed(1)}`).join("L")}`}" fill="none" stroke="var(--${line.color})" stroke-width="${line.width ?? 2}" stroke-linejoin="round" ${line.dash ? 'stroke-dasharray="6 4"' : ""}/>`;
	}
	for (const v of o.markers ?? [])
		body += `<line x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H - m.b}" stroke="var(--ink-2)"/>`;
	box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" height="${H}" role="img" aria-label="${o.label}"><clipPath id="${id}"><rect x="${m.l}" y="${m.t}" width="${W - m.l - m.r}" height="${H - m.t - m.b}"/></clipPath>${s}<g clip-path="url(#${id})">${body}<line class="cross" y1="${m.t}" y2="${H - m.b}" stroke="var(--ink-2)" stroke-dasharray="3 3" visibility="hidden"/></g></svg>`;
	if (!o.tip) return;
	const svg = box.firstChild;
	const cross = svg.querySelector(".cross");
	svg.onpointermove = (e) => {
		const r = svg.getBoundingClientRect();
		const px = ((e.clientX - r.left) / r.width) * W;
		if (px < m.l || px > W - m.r) return svg.onpointerleave();
		const v = o.x[0] + ((px - m.l) / (W - m.l - m.r)) * (o.x[1] - o.x[0]);
		const t = o.tip(v);
		if (!t) return svg.onpointerleave();
		cross.setAttribute("x1", X(t.at));
		cross.setAttribute("x2", X(t.at));
		cross.setAttribute("visibility", "visible");
		showTip(e, t.title, t.lines);
	};
	svg.onpointerleave = () => {
		cross.setAttribute("visibility", "hidden");
		hideTip();
	};
}

/** Grouped bars, labelled with their values. */
function barChart(box, o) {
	const { W, H, m, X, Y, s } = frame(box, { ...o, x: [0, o.groups.length] });
	let body = "";
	const tips = [];
	o.groups.forEach((g, i) => {
		const w = Math.min(64, ((X(1) - X(0)) * 0.72) / g.bars.length);
		const left = X(i + 0.5) - (w * g.bars.length) / 2;
		body += `<text x="${X(i + 0.5)}" y="${H - m.b + 20}" text-anchor="middle">${g.short && X(1) - X(0) < 100 ? g.short : g.name}</text>`;
		g.bars.forEach((b, j) => {
			if (b.value === null) return;
			const x = left + j * w + 1;
			const y0 = Y(Math.max(0, o.y[0]));
			const y1 = Y(b.value);
			const down = b.value < 0;
			const h = Math.abs(y1 - y0);
			const r = Math.min(4, h);
			const d = down ? -1 : 1;
			body += `<path data-tip="${tips.length}" fill="var(--${b.color})" d="M${x},${y0}V${y1 + d * r}Q${x},${y1} ${x + r},${y1}H${x + w - 2 - r}Q${x + w - 2},${y1} ${x + w - 2},${y1 + d * r}V${y0}Z"/>`;
			body += `<text class="value" x="${x + w / 2 - 1}" y="${down ? y1 + 16 : y1 - 6}" text-anchor="middle" style="font-size:${w < 32 ? 11 : 13}px">${b.text}</text>`;
			tips.push(b.tip);
		});
	});
	box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" height="${H}" role="img" aria-label="${o.label}">${s}${body}</svg>`;
	for (const el of box.querySelectorAll("[data-tip]")) {
		const [title, ...lines] = tips[el.dataset.tip];
		el.onpointermove = (e) => showTip(e, title, lines);
		el.onpointerleave = hideTip;
	}
}

// --------------------------------------------------------------------- signal viewer
const STAGES = {
	raw: t("Electrode as recorded"),
	referenced: t("After the linked-ear reference"),
	clean: t("After the notch and band-pass"),
};

function viewerCard(name) {
	const v = views[name];
	const lengths = [2, 10, 30, 60, 0];
	return `<div class="card wide"><h3>${t("Signal at")} <span data-channel></span></h3>
  <div class="row"><label>${t("Show")} <select data-view="stage">${Object.entries(
		STAGES,
	)
		.map(
			([k, t]) =>
				`<option value="${k}" ${k === v.stage ? "selected" : ""}>${t}</option>`,
		)
		.join("")}</select></label>
  <label>${t("Length")} <select data-view="length">${lengths
		.map(
			(l) =>
				`<option value="${l}" ${l === v.length ? "selected" : ""}>${l ? `${l} s` : t("Whole recording")}</option>`,
		)
		.join("")}</select></label>
  <input type="range" data-view="start" min="0" step="0.5" aria-label="${t("Start time")}"></div>
  <div data-legend></div><div class="plot" id="${name}-trace"></div>
  <p class="note">${t("Each piece is shown with its median removed. Gaps are recording pauses. Steps switched off above are skipped.")}</p></div>`;
}

function drawViewer(name, spans, zero, items, marks = []) {
	const FS = recording(name).fs ?? DATA_RATE;
	const first = recording(name).segments[0].t0;
	const v = views[name];
	const panel = $(name);
	const segs = signal(name, settings[name], v.stage);
	const last = segs[segs.length - 1];
	const end = last.t0 + last.x.length / FS;
	const origin = Math.min(0, first);
	const length = v.length || end - origin;
	const slider = panel.querySelector('[data-view="start"]');
	slider.min = origin;
	slider.max = Math.max(origin, end - length);
	slider.disabled = !v.length;
	const from = v.length
		? Math.max(origin, Math.min(v.start, end - length))
		: origin;
	slider.value = from;
	const to = from + length;
	panel.querySelector("[data-channel]").textContent = settings[name].channel;
	panel.querySelector("[data-legend]").innerHTML = legend(items);
	const box = $(`${name}-trace`);
	const plotWidth = Math.max(200, box.clientWidth - 72);
	const visible = [];
	for (const { t0, x } of segs) {
		const a = Math.max(0, Math.ceil((from - t0) * FS));
		const b = Math.min(x.length, Math.floor((to - t0) * FS) + 1);
		if (b > a) visible.push({ t0, x, a, b });
	}
	const sizes = visible
		.flatMap(({ x, a, b }) => Array.from(x.subarray(a, b), Math.abs))
		.sort((p, q) => p - q);
	const top = Math.max(
		10,
		1.25 * (sizes[Math.floor(sizes.length * 0.995)] ?? 10),
	);
	const o = {
		height: 240,
		x: [from - zero, to - zero],
		y: [-top, top],
		xLabel: zero ? t("Time from the SYNC beep (s)") : t("Time in the recording (s)"),
		yLabel: "µV",
		label: t`${settings[name].channel} signal over time`,
		spans,
		markers: marks.map((t) => t - zero),
	};
	const { X, Y } = frame(box, o);
	// One low-high pair per pixel column keeps every spike visible.
	const step = Math.max(1, Math.floor((length * FS) / plotWidth / 2));
	let d = "";
	for (const { t0, x, a, b } of visible) {
		let pen = "M";
		for (let i = a; i < b; i += step) {
			let lo = i;
			let hi = i;
			for (let j = i; j < Math.min(b, i + step); j++) {
				if (x[j] < x[lo]) lo = j;
				if (x[j] > x[hi]) hi = j;
			}
			for (const j of lo === hi ? [lo] : [Math.min(lo, hi), Math.max(lo, hi)]) {
				d += `${pen}${X(t0 + j / FS - zero).toFixed(1)},${Y(x[j]).toFixed(1)}`;
				pen = "L";
			}
		}
	}
	o.lines = [{ path: d, color: "ink", width: 1 }];
	o.tip = (t) => {
		const at = t + zero;
		const seg = visible.find((s) => at >= s.t0 && at < s.t0 + s.x.length / FS);
		if (!seg) return null;
		const i = Math.min(seg.x.length - 1, Math.round((at - seg.t0) * FS));
		return { at: t, title: `${num(t, 2)} s`, lines: [`${num(seg.x[i])} µV`] };
	};
	lineChart(box, o);
}

// -------------------------------------------------------------------------- controls
function controls(name, channels, rejectText, extra = "") {
	const pick =
		channels.length > 1
			? `<label>${t("Electrode")}<select data-set="channel">${channels.map((c) => `<option>${c}</option>`).join("")}</select></label>`
			: "";
	return `<div class="controls">${pick}
  <label class="tick"><input type="checkbox" data-set="reference">${t("Linked-ear reference")}</label>
  <label class="tick"><input type="checkbox" data-set="notch">${t("50 Hz notch")}</label>
  ${sharedControls(rejectText)}
  ${extra}<button type="button" data-reset>${t("Reset")}</button><p class="state" data-state></p>
  <p class="state">${t("Save as CSV:")} <button type="button" data-save="signal">${t("Cleaned signal")}</button> <button type="button" data-save="chart">${name === "exp2" ? t("Average responses") : t("Spectra")}</button> <button type="button" data-save="results">${t("Results")}</button></p></div>`;
}

function sharedControls(rejectText) {
	return `<label>${t("Band from (Hz)")}<input type="number" data-set="lo" min="0.1" max="30" step="0.1"></label>
  <label>${t("to (Hz)")}<input type="number" data-set="hi" min="2" max="100" step="1"></label>
  <label><span>${rejectText} <output data-out="reject"></output> µV</span><input type="range" data-set="reject" min="20" max="400" step="5"></label>`;
}

function syncControls(name) {
	const panel = $(name);
	const s = settings[name];
	for (const el of panel.querySelectorAll("[data-set]")) {
		if (el === document.activeElement && el.type === "number") continue;
		if (el.type === "checkbox") el.checked = s[el.dataset.set];
		else el.value = s[el.dataset.set];
	}
	for (const el of panel.querySelectorAll("[data-out]"))
		el.textContent = num(s[el.dataset.out], 0);
	const same = Object.keys(s).every(
		(k) => k === "channel" || s[k] === DEFAULTS[name][k],
	);
	panel.querySelector("[data-reset]").disabled = same;
	panel.querySelector("[data-state]").textContent = same
		? t("These are the settings used in the report.")
		: t("Settings changed: the numbers below no longer match the report.");
}

function changeSetting(name, el) {
	const s = settings[name];
	const key = el.dataset.set;
	if (el.type === "checkbox") s[key] = el.checked;
	else if (el.tagName === "SELECT") s[key] = el.value;
	else {
		const v = Number(el.value);
		if (el.value === "" || v < Number(el.min) || v > Number(el.max))
			return false;
		if (key === "lo" && v >= s.hi - 0.5) return false;
		if (key === "hi" && v <= s.lo + 0.5) return false;
		s[key] = v;
	}
	return true;
}

// ---------------------------------------------------------------------- experiment 1
function buildExp1() {
	$("exp1").innerHTML = `<h2>${t("Closing the eyes brings out the alpha rhythm")}</h2>
  <p>${t("Electrode O1, over the visual cortex. Two rounds of about 30 s with the eyes open, then closed.")}</p>
  ${controls("exp1", ["O1"], t("Drop 2-s windows above"))}
  <div class="stats" data-stats></div>
  <div class="grid">
    <div class="card"><h3>${t("Spectrum")}</h3>${legend([
			[t("Eyes open"), "blue"],
			[t("Eyes closed"), "orange"],
			[t("Alpha band, 8–13 Hz"), "ink-2", "area"],
		])}<div class="plot" id="exp1-psd"></div><div data-psd></div></div>
    <div class="card"><h3>${t("Alpha power in each block")}</h3>${legend([
			[t("Eyes open"), "blue", "box"],
			[t("Eyes closed"), "orange", "box"],
		])}<div class="plot" id="exp1-bars"></div><div data-bars></div></div>
    ${viewerCard("exp1")}
  </div>`;
}

const stat = (value, label) =>
	`<div><b>${value}</b><span>${label}</span></div>`;

function spectrumChart(id, lines, spans, df = 0.5) {
	const size = Math.min(
		Math.round(45 / df),
		lines.find((l) => l.p)?.p.length - 1 || 90,
	);
	const freq = Array.from({ length: size }, (_, i) => (i + 1) * df);
	const used = lines.filter((l) => l.p);
	const top = Math.max(
		1,
		...used.flatMap((l) => freq.map((_, i) => l.p[i + 1])),
	);
	lineChart($(id), {
		x: [0, 45],
		y: [0.01, 10 ** Math.ceil(Math.log10(top))],
		log: true,
		xLabel: t("Frequency (Hz)"),
		yLabel: t("Power density (µV²/Hz)"),
		label: t("Spectrum"),
		spans,
		lines: used.map((l) => ({
			x: freq,
			y: freq.map((_, i) => Math.max(1e-6, l.p[i + 1])),
			color: l.color,
		})),
		tip: (v) => {
			const i = Math.min(size, Math.max(1, Math.round(v / df)));
			return {
				at: i * df,
				title: `${num(i * df)} Hz`,
				lines: used.map((l) => `${l.name}: ${num(l.p[i], 2)} µV²/Hz`),
			};
		},
	});
	return numbers(
		[t("Frequency (Hz)"), ...used.map((l) => l.name)],
		freq.flatMap((f, i) =>
			Math.abs(f - Math.round(f)) < 1e-6 && f < 30.5
				? [[Math.round(f), ...used.map((l) => num(l.p[i + 1], 2))]]
				: [],
		),
	);
}

const STATE_COLOR = { open: "blue", closed: "orange" };

function drawExp1() {
	const r = runExp1(settings.exp1);
	const panel = $("exp1");
	const closed = r.blocks
		.filter((b) => b.state === "closed")
		.map((b) => b.peak);
	const peaks = [...new Set(closed.filter((p) => p !== null))]
		.map((p) => num(p))
		.join(t(" and "));
	panel.querySelector("[data-stats]").innerHTML =
		stat(
			r.ratio === null ? "–" : `${num(r.ratio)}×`,
			t("alpha power, eyes closed over open"),
		) +
		stat(peaks ? `${peaks} Hz` : "–", t("alpha peak, eyes closed")) +
		stat(pText(r.p), t("Mann–Whitney test on 2-s windows")) +
		stat(
			r.blocks.reduce((t, b) => t + b.rejected, 0),
			t("windows dropped"),
		);
	panel.querySelector("[data-psd]").innerHTML = spectrumChart(
		"exp1-psd",
		[
			{ name: t("Eyes open"), p: r.spectra.open, color: "blue" },
			{ name: t("Eyes closed"), p: r.spectra.closed, color: "orange" },
		],
		[{ from: 8, to: 13, color: "ink-2" }],
	);
	barChart($("exp1-bars"), {
		y: [0, Math.max(1, ...r.blocks.map((b) => b.alpha ?? 0)) * 1.12],
		yLabel: t("Alpha power (µV²)"),
		label: t("Alpha power in each block"),
		groups: r.blocks.map((b) => ({
			name: translateBlockName(b.name),
			bars: [
				{
					value: b.alpha,
					text: num(b.alpha),
					color: STATE_COLOR[b.state],
					tip: [
						translateBlockName(b.name),
						`${num(b.alpha)} µV²`,
						t`${b.n} windows, ${b.rejected} dropped`,
					],
				},
			],
		})),
	});
	panel.querySelector("[data-bars]").innerHTML = numbers(
		[
			t("Block"),
			"Alpha (µV²)",
			t("Share of 1–30 Hz"),
			t("Peak (Hz)"),
			t("Windows"),
			t("Dropped"),
		],
		r.blocks.map((b) => [
			translateBlockName(b.name),
			num(b.alpha, 2),
			b.relative === null ? "–" : `${num(100 * b.relative, 0)}%`,
			num(b.peak),
			b.n,
			b.rejected,
		]),
	);
	drawViewer(
		"exp1",
		r.blocks.map((b) => ({
			from: b.from,
			to: b.to,
			color: STATE_COLOR[b.state],
			opacity: 0.16,
		})),
		0,
		[
			[t("Eyes open"), "blue", "area"],
			[t("Eyes closed"), "orange", "area"],
		],
	);
}

// ---------------------------------------------------------------------- experiment 2
function buildExp2() {
	$("exp2").innerHTML = `<h2>${t("Rare target tones evoke a P300 at Cz")}</h2>
  <p>${t("200 tones: 166 standards at 1 kHz and 34 targets at 2 kHz. The subject pressed a key for each target.")}</p>
  ${controls("exp2", ["Cz", "Oz"], t("Drop epochs above"), `<label><span>${t("Shift the tone times by <output data-out=\"shift\"></output> ms")}</span><input type="range" data-set="shift" min="-500" max="500" step="5"></label>`)}
  <div class="stats" data-stats></div>
  <div class="grid">
    <div class="card wide"><h3>${t("Average response to the tones")}</h3>${legend([
			[t("Standard"), "blue"],
			[t("Target"), "orange"],
			[t("Target − standard"), "ink", "dash"],
			[t("300–500 ms test window"), "ink-2", "area"],
		])}<div class="plot" id="exp2-erp"></div>
    <p class="note">${t("Coloured bands show ± 1 standard error. No trigger was recorded, so the tone times were fitted to the N1–P2 response to the standards. The absolute latencies depend on that fit. Shift the tone times to see the response fall apart.")}</p><div data-erp></div></div>
    <div class="card wide"><h3>${t("Key presses")}</h3><div data-keys></div></div>
    ${viewerCard("exp2")}
  </div>`;
}

function drawExp2() {
	const r = runExp2(settings.exp2);
	const panel = $("exp2");
	const both = r.standard && r.target;
	panel.querySelector("[data-stats]").innerHTML =
		stat(
			both ? `${signed(r.p3.uv, 1)} µV` : "–",
			both
				? t`largest difference, at ${num(r.p3.ms, 0)} ms`
				: t("too few epochs left"),
		) +
		stat(
			both ? `${signed(r.lateTarget - r.lateStandard, 1)} µV` : "–",
			t("mean difference, 300–500 ms"),
		) +
		stat(r.p === undefined ? "–" : pText(r.p), t("one-sided permutation test")) +
		stat(`${r.n.target} + ${r.n.standard}`, t("targets + standards averaged")) +
		stat(`${r.rejected} + ${r.lost}`, t("epochs dropped + lost at a pause"));
	const lines = [];
	if (r.standard)
		lines.push({ x: LAT, y: r.standard.avg, se: r.standard.se, color: "blue" });
	if (r.target)
		lines.push({ x: LAT, y: r.target.avg, se: r.target.se, color: "orange" });
	if (both)
		lines.push({
			x: LAT,
			y: r.difference,
			color: "ink",
			dash: true,
			width: 1.5,
		});
	const size =
		Math.max(
			5,
			...lines.flatMap((l) =>
				l.y.map((v, i) => Math.abs(v) + (l.se?.[i] ?? 0)),
			),
		) * 1.08;
	lineChart($("exp2-erp"), {
		height: 340,
		x: [-200, 800],
		y: [-size, size],
		xLabel: t("Time from the tone (ms)"),
		yLabel: t("µV, positive up"),
		label: t("Average response to standard and target tones"),
		spans: [{ from: 300, to: 500, color: "ink-2" }],
		markers: [0],
		lines,
		tip: (v) => {
			const i = Math.min(
				LAT.length - 1,
				Math.max(0, Math.round((v / 1000) * FS) + PRE),
			);
			const out = [];
			if (r.standard) out.push(t`Standard: ${num(r.standard.avg[i])} µV`);
			if (r.target) out.push(t`Target: ${num(r.target.avg[i])} µV`);
			if (both) out.push(t`Difference: ${num(r.difference[i])} µV`);
			return { at: LAT[i], title: `${num(LAT[i], 0)} ms`, lines: out };
		},
	});
	panel.querySelector("[data-erp]").innerHTML = both
		? numbers(
				[
					t("Tone"),
					"N1 (µV)",
					"N1 (ms)",
					"P2 (µV)",
					"P2 (ms)",
					t("Mean 300–500 ms (µV)"),
				],
				[
					[t("Standard"), r.peaks.standard, r.lateStandard],
					[t("Target"), r.peaks.target, r.lateTarget],
				].map(([n, p, l]) => [
					n,
					num(p.N1.uv, 2),
					num(p.N1.ms, 0),
					num(p.P2.uv, 2),
					num(p.P2.ms, 0),
					num(l, 2),
				]),
			)
		: "";
	const b = DATA.exp2.behaviour;
	panel.querySelector("[data-keys]").innerHTML = table(
		[t("Targets answered"), t("False alarms"), t("Mean reaction time"), t("SD")],
		[
			[
				`${b.hits}/${b.targets}`,
				`${b.false_alarms}/${b.standards}`,
				`${num(b.RT_mean_ms, 0)} ms`,
				`${num(b.RT_sd_ms, 0)} ms`,
			],
		],
	);
	const start = DATA.exp2.start + settings.exp2.shift / 1000;
	drawViewer(
		"exp2",
		DATA.exp2.tones.map(([t, k]) => ({
			from: t + start,
			to: t + start + 0.1,
			color: k ? "orange" : "blue",
			opacity: 0.5,
		})),
		0,
		[
			[t("Standard"), "blue", "area"],
			[t("Target"), "orange", "area"],
		],
	);
}

// ---------------------------------------------------------------------- experiment 3
const KIND = {
	rest: [t("Clean rest"), "blue"],
	check: [t("Rest after an answer"), "aqua"],
	math: ["Collatz", "orange"],
};

function buildExp3() {
	const kinds = Object.values(KIND).map(([n, c]) => [n, c, "area"]);
	$("exp3").innerHTML =
		`<h2>${t("Mental arithmetic lowers alpha, even with the eyes closed")}</h2>
  <p>${t("Three 15-s Collatz calculations with the eyes closed. In the rests after trials 2 and 3 the subject was re-checking the answer, so all rests after an answer are kept apart from clean rest.")}</p>
  ${controls("exp3", ["Oz", "Cz"], t("Drop 2-s windows above"), `<label class="tick"><input type="checkbox" data-set="trim">${t("Leave out the last 4 s of each calculation")}</label>`)}
  <div class="stats" data-stats></div>
  <div class="grid">
    <div class="card wide"><h3>${t("Alpha power over time")}</h3>${legend(kinds)}<div class="plot" id="exp3-alpha"></div><p class="note">${t("8–13 Hz power, averaged over 2 s.")}</p></div>
    <div class="card"><h3>${t("Change from clean rest")}</h3>${legend([
			["Collatz", "orange", "box"],
			[t("Rest after an answer"), "aqua", "box"],
		])}<div class="plot" id="exp3-bars"></div><p class="note">${t("* p &lt; 0.05, Mann–Whitney test on 2-s windows, not corrected for the number of bands.")}</p><div data-bars></div></div>
    <div class="card"><h3>${t("The three trials")}</h3><div data-trials></div><p class="note">${t("Alpha is compared with the rest just before for trial 1, and with the mean of the two clean rests for trials 2 and 3, as in the report. An answer is correct when it lies on the Collatz sequence of the start number.")}</p></div>
    ${viewerCard("exp3")}
  </div>`;
}

function drawExp3() {
	const r = runExp3(settings.exp3);
	const panel = $("exp3");
	const change = (b, k) =>
		r.bands[b][k].change === null ? "–" : `${signed(r.bands[b][k].change)}%`;
	panel.querySelector("[data-stats]").innerHTML =
		stat(
			change("alpha", "math"),
			t`alpha in Collatz, ${pText(r.bands.alpha.math.p)}`,
		) +
		stat(
			change("alpha", "check"),
			t`alpha in rests after an answer, ${pText(r.bands.alpha.check.p)}`,
		) +
		stat(
			change("theta", "math"),
			t`theta in Collatz, ${pText(r.bands.theta.math.p)}`,
		) +
		stat(
			r.perBlock.reduce((t, b) => t + b.rejected, 0),
			t("windows dropped"),
		);
	const spans = r.perBlock.map((b) => ({
		from: b.from,
		to: b.to,
		color: KIND[b.kind][1],
		opacity: 0.18,
	}));
	const run = r.alpha.find((s) => s.t0 <= 0 && s.t0 + s.x.length / FS > 190);
	const step = 32;
	const xs = [];
	const ys = [];
	for (let i = 0; i < run.x.length; i += step) {
		const t = run.t0 + i / FS;
		if (t >= 0 && t <= 196) {
			xs.push(t);
			ys.push(run.x[i]);
		}
	}
	lineChart($("exp3-alpha"), {
		height: 260,
		x: [0, 196],
		y: [0, Math.max(...ys) * 1.08],
		xLabel: t("Time from the SYNC beep (s)"),
		yLabel: t("Alpha power (µV²)"),
		label: t("Alpha power over time"),
		spans,
		lines: [{ x: xs, y: ys, color: "ink", width: 1.5 }],
		tip: (v) => {
			const i = Math.min(
				xs.length - 1,
				Math.max(0, Math.round(((v - xs[0]) * FS) / step)),
			);
			const b = r.perBlock.find((k) => xs[i] >= k.from && xs[i] < k.to);
			return {
				at: xs[i],
				title: `${num(xs[i])} s`,
				lines: [`${num(ys[i], 0)} µV²`, b ? KIND[b.kind][0] : t("Not analysed")],
			};
		},
	});
	const names = Object.keys(BANDS);
	const values = names.flatMap((b) => [
		r.bands[b].math.change ?? 0,
		r.bands[b].check.change ?? 0,
	]);
	barChart($("exp3-bars"), {
		height: 320,
		y: [
			Math.min(-20, Math.min(...values) * 1.2),
			Math.max(15, Math.max(...values) * 1.2),
		],
		yLabel: t("Change (%)"),
		label: t("Band power change from clean rest"),
		groups: names.map((b) => ({
			name: `${b} ${BANDS[b].join("–")} Hz`,
			short: b,
			bars: ["math", "check"].map((k) => {
				const v = r.bands[b][k];
				return {
					value: v.change,
					text: `${signed(v.change)}${v.p !== null && v.p < 0.05 ? "*" : ""}`,
					color: KIND[k][1],
					tip: [
						`${KIND[k][0]}, ${b}`,
						t`${signed(v.change, 1)}% from clean rest`,
						pText(v.p),
						t`${v.n} windows`,
					],
				};
			}),
		})),
	});
	panel.querySelector("[data-bars]").innerHTML = numbers(
		[t("Band"), t("Rest (µV²)"), "Collatz (µV²)", "p", t("After answer (µV²)"), "p"],
		names.map((b) => {
			const { rest, math, check } = r.bands[b];
			const p = (v) =>
				v.p === null ? "–" : pText(v.p).replace("p = ", "").replace("p ", "");
			return [b, num(rest), num(math.mean), p(math), num(check.mean), p(check)];
		}),
	);
	const rests = r.perBlock.filter((b) => b.kind === "rest").map((b) => b.alpha);
	const maths = r.perBlock.filter((b) => b.kind === "math").map((b) => b.alpha);
	panel.querySelector("[data-trials]").innerHTML = table(
		[t("Trial"), t("Start"), t("Answer"), t("Correct"), t("Alpha change")],
		DATA.exp3.trials.map((trial, i) => {
			const base =
				i === 0
					? rests[1]
					: rests.every((v) => v !== null)
						? mean(rests)
						: null;
			const ok = maths[i] !== null && base !== null;
			return [
				i + 1,
				trial.start,
				trial.answer,
				trial.correct ? t("Yes") : t("No"),
				ok ? `${signed(100 * (maths[i] / base - 1))}%` : "–",
			];
		}),
	);
	drawViewer(
		"exp3",
		spans,
		DATA.exp3.sync,
		Object.values(KIND).map(([n, c]) => [n, c, "area"]),
	);
}

// ------------------------------------------------------------------------------ export
function describe(name) {
	const s = settings[name];
	const refs = (s.refs ?? (s.reference ? ["A1", "A2"] : [])).filter(Boolean);
	const mains = s.mains ?? (s.notch ? 50 : 0);
	return [
		`${t`channel ${s.channel}, reference ${refs.length ? t`mean of ${refs.join(t(" and "))}` : t("as recorded")}, notch ${mains ? `${mains} Hz` : t("off")}, band-pass ${s.lo}-${s.hi} Hz, rejection above ${s.reject} uV peak-to-peak${s.shift ? ` ${t`, tone times shifted by ${s.shift} ms`}` : ""}${s.trim ? t(", last 4 s of each calculation left out") : ""}`}`,
	];
}

function saveSignal(prefix, name, from = -Infinity, to = Infinity) {
	const s = settings[name];
	const fs = recording(name).fs ?? FS;
	const rows = [];
	signal(name, s).forEach(({ t0, x }, k) => {
		for (let i = 0; i < x.length; i++) {
			const t = t0 + i / fs;
			if (t >= from && t < to)
				rows.push([Number(t.toFixed(6)), k + 1, Number(x[i].toFixed(4))]);
		}
	});
	saveCsv(
		`${prefix}_${s.channel}_clean_${s.lo}-${s.hi}Hz.csv`,
		describe(name),
		["time_s", "segment", `${s.channel}_uV`],
		rows,
	);
}

const spectrumRows = (list, df = 0.5) =>
	Array.from(list.find(Boolean) ?? [], (_, i) => [
		i * df,
		...list.map((p) => p?.[i] ?? null),
	]);

function saveExperiment(name, what) {
	const s = settings[name];
	const file = (kind) => `${name}_${s.channel}_${kind}.csv`;
	const note = describe(name);
	if (what === "signal") return saveSignal(name, name);
	if (name === "exp1") {
		const r = runExp1(s);
		if (what === "chart")
			return saveCsv(
				file("spectra"),
				note,
				["freq_Hz", "eyes_open_uV2_per_Hz", "eyes_closed_uV2_per_Hz"],
				spectrumRows([r.spectra.open, r.spectra.closed]),
			);
		return saveCsv(
			file("results"),
			note,
			[
				"block",
				"from_s",
				"to_s",
				"alpha_uV2",
				"alpha_relative",
				"alpha_peak_Hz",
				"windows",
				"dropped",
			],
			r.blocks.map((b) => [
				b.name,
				b.from,
				b.to,
				b.alpha,
				b.relative,
				b.peak,
				b.n,
				b.rejected,
			]),
		);
	}
	if (name === "exp2") {
		const r = runExp2(s);
		if (what === "chart")
			return saveCsv(
				file("average_responses"),
				note,
				["time_ms", "standard_uV", "target_uV", "target_minus_standard_uV"],
				LAT.map((t, i) => [
					t,
					r.standard?.avg[i],
					r.target?.avg[i],
					r.difference?.[i],
				]),
			);
		const rows = [
			["standards averaged", r.n.standard],
			["targets averaged", r.n.target],
			["epochs dropped", r.rejected],
			["epochs lost at a pause", r.lost],
		];
		if (r.difference) {
			for (const k of ["standard", "target"])
				for (const pk of ["N1", "P2"])
					rows.push(
						[`${pk} ${k} (uV)`, r.peaks[k][pk].uv],
						[`${pk} ${k} (ms)`, r.peaks[k][pk].ms],
					);
			rows.push(
				["largest difference (uV)", r.p3.uv],
				["largest difference (ms)", r.p3.ms],
				["mean 300-500 ms target (uV)", r.lateTarget],
				["mean 300-500 ms standard (uV)", r.lateStandard],
				["Welch t", r.t],
				["permutation p, one-sided", r.p],
			);
		}
		return saveCsv(file("results"), note, ["measure", "value"], rows);
	}
	const r = runExp3(s);
	if (what === "chart")
		return saveCsv(
			file("spectra"),
			note,
			["freq_Hz", "rest_uV2_per_Hz", "check_uV2_per_Hz", "math_uV2_per_Hz"],
			spectrumRows(["rest", "check", "math"].map((k) => r.spectra[k])),
		);
	const bands = Object.keys(BANDS);
	saveCsv(
		file("results"),
		[...note, t("times are seconds from the SYNC beep")],
		[
			"category",
			"block",
			"from_s",
			"to_s",
			"windows",
			"dropped",
			...bands.map((b) => `${b}_uV2`),
		],
		r.perBlock.map((b) => [
			b.kind,
			b.block,
			b.from,
			b.to,
			b.n,
			b.rejected,
			...bands.map((k) => b[k]),
		]),
	);
}

// ------------------------------------------------------------------------- open a file
let fileName = "";

function buildFile() {
	$("file").innerHTML = `<h2>${t("Open a recording")}</h2>
  <p>${t("Choose an EDF or EDF+ file, or a CSV with a <code>time_s</code> column followed by one column per signal in µV. The file is read by this page and is not sent anywhere.")}</p>
  <div class="controls" id="drop"><label>${t("EDF or CSV file, or drop one here")}<input type="file" id="pick" accept=".edf,.csv"></label><p class="state" id="file-state" role="status">${t("No file is open.")}</p></div>
  <div id="file-body"></div>`;
	$("pick").addEventListener("click", (e) => {
		e.target.value = "";
	});
	$("pick").addEventListener(
		"change",
		(e) => e.target.files[0] && openFile(e.target.files[0]),
	);
	$("file").addEventListener("dragover", (e) => e.preventDefault());
	$("file").addEventListener("drop", (e) => {
		e.preventDefault();
		if (e.dataTransfer.files[0]) openFile(e.dataTransfer.files[0]);
	});
}

const safe = (text) =>
	String(text).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);

/** The first channel with the most usable 2-s windows, so an unconnected input is not shown first. */
function clearest(names) {
	const { segments } = recording("file");
	if (segments.reduce((t, s) => t + s.n, 0) > 500000) return names[0];
	const usable = names.map((n) => runFile({ ...settings.file, channel: n }).n);
	return names[usable.indexOf(Math.max(...usable))];
}

async function openFile(file) {
	$("file-state").textContent = t`Reading ${file.name}…`;
	try {
		const rec = /\.csv$/i.test(file.name)
			? readCsv(await file.text())
			: readEdf(await file.arrayBuffer());
		const names = Object.keys(rec.channels);
		const live = names.filter((n) => !rec.flat.includes(n));
		const ears = ["A1", "A2"].every((n) => live.includes(n))
			? ["A1", "A2"]
			: ["", ""];
		const last = rec.segments.at(-1);
		const start = rec.segments[0].t0;
		decoded.file = rec;
		fileName = file.name.replace(/\.\w+$/, "");
		settings.file = {
			...DEFAULTS.file,
			channel: live.find((n) => !ears.includes(n)) ?? names[0],
			refs: ears,
			hi: Math.min(45, Math.floor(rec.fs * 0.45)),
			mains: rec.fs > 110 ? 50 : 0,
			from: Number(start.toFixed(3)),
			to: Number((last.t0 + last.n / rec.fs).toFixed(3)),
		};
		views.file = { stage: "clean", start, length: 10 };
		const seconds = rec.segments.reduce((t, s) => t + s.n, 0) / rec.fs;
		$("file-state").textContent =
			`${t`${file.name}: ${names.length} channels at ${plain(rec.fs)} Hz, ${num(seconds, 0)} s of signal, pieces: ${rec.segments.length}.${rec.flat.length ? ` ${t`Channels that look unconnected: ${rec.flat.length}.`}` : ""}${rec.skipped ? ` ${t`Channels left out because of a different sampling rate: ${rec.skipped}.`}` : ""}`}`;
		settings.file.channel =
			clearest(live.filter((n) => !ears.includes(n))) ?? settings.file.channel;
		showFileControls(rec, names);
		redraw();
	} catch (error) {
		delete decoded.file;
		$("file-body").innerHTML = "";
		$("file-state").textContent =
			t`${file.name} could not be opened. ${error.message}`;
	}
}

function showFileControls(rec, names) {
	const s = settings.file;
	const options = (chosen, none) =>
		(none ? `<option value="">${t("None")}</option>` : "") +
		names
			.map(
				(n) =>
					`<option value="${safe(n)}" ${n === chosen ? "selected" : ""}>${safe(n)}${rec.flat.includes(n) ? t(" (unconnected?)") : ""}</option>`,
			)
			.join("");
	$("file-body").innerHTML = `<div class="controls">
  <label>${t("Channel")}<select data-set="channel">${options(s.channel)}</select></label>
  <label>${t("Reference")}<select data-ref="0">${options(s.refs[0], true)}</select></label>
  <label>${t("averaged with")}<select data-ref="1">${options(s.refs[1], true)}</select></label>
  <label>${t("Mains notch")}<select data-set="mains"><option value="0">${t("Off")}</option>${rec.fs > 110 ? '<option value="50">50 Hz</option>' : ""}${rec.fs > 130 ? '<option value="60">60 Hz</option>' : ""}</select></label>
  ${sharedControls(t("Drop 2-s windows above")).replace('max="100"', `max="${Math.min(100, Math.floor(rec.fs * 0.45))}"`)}
  <label>${t("Analyse from (s)")}<input type="number" data-set="from" step="0.1"></label>
  <label>${t("to (s)")}<input type="number" data-set="to" step="0.1"></label>
  <p class="state">${t("Save as CSV:")} <button type="button" data-file-save="signal">${t("Cleaned signal")}</button> <button type="button" data-file-save="spectrum">${t("Spectrum")}</button> <button type="button" data-file-save="bands">${t("Band power")}</button></p></div>
  <div class="stats" data-stats></div>
  <div class="grid">
    <div class="card"><h3>${t("Spectrum")}</h3>${legend([
			[t("Selected time"), "blue"],
			[t("Alpha band, 8–13 Hz"), "ink-2", "area"],
		])}<div class="plot" id="file-psd"></div><div data-psd></div></div>
    <div class="card"><h3>${t("Band power")}</h3><div class="plot" id="file-bars"></div></div>
    ${viewerCard("file")}
    ${
			rec.events.length
				? `<div class="card wide"><h3>${t("Markers in the file")}</h3>${table(
						[t("Marker"), t("Time (s)")],
						rec.events.slice(0, 200).map((e) => [safe(e.label), num(e.t, 2)]),
					)}</div>`
				: ""
		}
  </div>`;
	for (const b of $("file-body").querySelectorAll("[data-file-save]")) {
		b.addEventListener("click", () => saveFile(b.dataset.fileSave));
	}
}

function saveFile(what) {
	const s = settings.file;
	if (what === "signal") return saveSignal(fileName, "file", s.from, s.to);
	const r = runFile(s);
	const note = [
		...describe("file"),
		t`analysed from ${s.from} to ${s.to} s, ${r.n} windows of 2 s, ${r.rejected} dropped`,
	];
	if (what === "spectrum")
		return saveCsv(
			`${fileName}_${s.channel}_spectrum.csv`,
			note,
			["freq_Hz", `${s.channel}_uV2_per_Hz`],
			spectrumRows([r.spectrum], r.df),
		);
	saveCsv(
		`${fileName}_${s.channel}_band_power.csv`,
		note,
		["band", "from_Hz", "to_Hz", "power_uV2"],
		Object.entries(BANDS).map(([b, [lo, hi]]) => [b, lo, hi, r.bands[b]]),
	);
}

function drawFile() {
	if (!decoded.file) return;
	const s = settings.file;
	const panel = $("file");
	for (const el of panel.querySelectorAll("[data-set]")) {
		if (el === document.activeElement && el.type === "number") continue;
		el.value = s[el.dataset.set];
	}
	panel.querySelector('[data-out="reject"]').textContent = s.reject;
	const r = runFile(s);
	const total = Object.values(r.bands).reduce((t, v) => t + (v ?? 0), 0);
	panel.querySelector("[data-stats]").innerHTML =
		stat(
			r.bands.alpha === null ? "–" : `${num(r.bands.alpha)} µV²`,
			t("alpha power"),
		) +
		stat(
			total ? `${num((100 * r.bands.alpha) / total, 0)}%` : "–",
			t("alpha share of 1–30 Hz"),
		) +
		stat(
			r.peak === null ? "–" : `${num(r.peak)} Hz`,
			t("strongest frequency, 7–14 Hz"),
		) +
		stat(`${r.n} + ${r.rejected}`, t("2-s windows used + dropped"));
	panel.querySelector("[data-psd]").innerHTML = r.spectrum
		? spectrumChart(
				"file-psd",
				[{ name: s.channel, p: r.spectrum, color: "blue" }],
				[{ from: 8, to: 13, color: "ink-2" }],
				r.df,
			)
		: "";
	if (!r.spectrum)
		$("file-psd").innerHTML =
			`<p class="note">${t("No 2-s window is left. Try another channel, a longer time or a higher limit.")}</p>`;
	const values = Object.values(r.bands).map((v) => v ?? 0);
	barChart($("file-bars"), {
		y: [0, Math.max(1e-3, ...values) * 1.12],
		yLabel: t("Power (µV²)"),
		label: t("Power in each band"),
		groups: Object.entries(r.bands).map(([b, v]) => ({
			name: `${b} ${BANDS[b].join("–")} Hz`,
			short: b,
			bars: [
				{ value: v, text: num(v), color: "blue", tip: [b, `${num(v, 2)} µV²`] },
			],
		})),
	});
	drawViewer(
		"file",
		[{ from: s.from, to: s.to, color: "blue" }],
		0,
		[
			[t("Selected time"), "blue", "area"],
			...(recording("file").events.length
				? [[t("Marker in the file"), "ink-2"]]
				: []),
		],
		recording("file").events.map((e) => e.t),
	);
}

function changeFile(el) {
	const s = settings.file;
	if (el.dataset.ref)
		s.refs = s.refs.map((r, i) =>
			i === Number(el.dataset.ref) ? el.value : r,
		);
	else if (el.dataset.set === "mains") s.mains = Number(el.value);
	else if (el.dataset.set === "from" || el.dataset.set === "to") {
		const v = Number(el.value);
		if (
			el.value === "" ||
			(el.dataset.set === "from" ? v >= s.to : v <= s.from)
		)
			return false;
		s[el.dataset.set] = v;
	} else return changeSetting("file", el);
	return true;
}

// ----------------------------------------------------------------------------- check
function drawCheck() {
	if ($("check").innerHTML) return;
	const rows = compareWithPython();
	const good = rows.filter((r) => r.ok).length;
	const show = (v) =>
		Number.isInteger(v)
			? String(v)
			: Math.abs(v) < 0.001
				? v.toExponential(3)
				: num(v, 4);
	$("check").innerHTML =
		`<h2>${t`${good} of ${rows.length} results match the Python analysis`}</h2>
  <p>${t("This page repeats the report's analysis in JavaScript, with the report's settings, and compares each result with the one saved by <code>eeg_analysis.py</code>. A match means a relative difference below one in a million. The permutation tests shuffle at random, so those two only have to agree within the shuffling error. For the P300 at Cz the report gives p = 0.008 from 10,000 shuffles; this page uses 100,000, which settles near 0.006.")}</p>
  ${table(
		[t("Part"), t("Results"), t("This page"), "Python", t("Match")],
		rows.map((r) => [
			r.group,
			r.name,
			show(r.app),
			show(r.ref),
			r.ok ? `<span class="ok">${t("✓ Yes")}</span>` : `<span class="bad">${t("✗ No")}</span>`,
		]),
	)}`;
}

// ------------------------------------------------------------------------ page wiring
const DRAW = {
	report: drawReport,
	exp1: drawExp1,
	exp2: drawExp2,
	exp3: drawExp3,
	file: drawFile,
	check: drawCheck,
};
let current = "report";
let queued = 0;

function redraw() {
	cancelAnimationFrame(queued);
	queued = requestAnimationFrame(() => {
		hideTip();
		if (current.startsWith("exp")) syncControls(current);
		DRAW[current]();
	});
}

function openTab(name) {
	current = Object.hasOwn(DRAW, name) ? name : "report";
	for (const key of Object.keys(DRAW)) {
		const on = key === current;
		$(key).hidden = !on;
		$(`tab-${key}`).setAttribute("aria-selected", on);
		$(`tab-${key}`).tabIndex = on ? 0 : -1;
	}
	redraw();
}

translateStaticTexts();
buildExp1();
buildExp2();
buildExp3();
buildReport();
buildFile();
for (const name of ["exp1", "exp2", "exp3", "file"]) {
	$(name).addEventListener("input", (e) => {
		const el = e.target;
		if (
			name === "file"
				? (el.dataset.set || el.dataset.ref) && changeFile(el)
				: el.dataset.set && changeSetting(name, el)
		)
			redraw();
		if (el.dataset.view) {
			views[name][el.dataset.view] =
				el.dataset.view === "stage" ? el.value : Number(el.value);
			redraw();
		}
	});
	$(name).addEventListener("focusout", (e) => {
		if (e.target.type === "number")
			e.target.value = settings[name][e.target.dataset.set];
	});
	if (name === "file") continue;
	for (const b of $(name).querySelectorAll("[data-save]"))
		b.addEventListener("click", () => saveExperiment(name, b.dataset.save));
	$(name)
		.querySelector("[data-reset]")
		.addEventListener("click", () => {
			settings[name] = { ...DEFAULTS[name], channel: settings[name].channel };
			redraw();
		});
}
const tabs = Object.keys(DRAW);
for (const key of tabs) {
	$(`tab-${key}`).addEventListener("click", () => {
		const fragment = key === "report" && reportView.key ? `report-${reportView.key}` : key;
		history.replaceState(null, "", `#${fragment}`);
		openTab(key);
	});
	$(`tab-${key}`).addEventListener("keydown", (e) => {
		const move = { ArrowRight: 1, ArrowLeft: -1 }[e.key];
		if (!move) return;
		const next = tabs[(tabs.indexOf(key) + move + tabs.length) % tabs.length];
		$(`tab-${next}`).focus();
		$(`tab-${next}`).click();
	});
}
addEventListener("resize", redraw);
const initial = location.hash.slice(1);
if (initial.startsWith("report-") && REPORT[initial.slice(7)]) {
	selectReport(initial.slice(7));
	openTab("report");
} else {
	openTab(initial);
}
