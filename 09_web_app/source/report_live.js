"use strict";

const REPORT_LIVE = {
	"7.4": "noise1", "7.5": "noise2", "7.6": "noise3",
	"7.13": "eyes",
	"7.14": "erp", "7.15": "erp", "7.16": "trials",
	"7.17": "math", "7.21": "blocks",
	"8.4": "averages", "8.5": "averages", "8.6": "averages",
};

const reportLine = (label, x, y, color, extra = {}) =>
	({ label, x, y, color, kind: "line", ...extra });
const reportBand = (x, color, label = "") => ({ x, y: [0, 1], color, label });
const reportYGuide = (y, color, label = "") =>
	({ y: [y, y], x: [0, 1], kind: "horizontal", color, label, dash: true });
const reportXGuide = (x, color, label = "") =>
	({ x: [x, x], y: [0, 1], kind: "vertical", color, label, dash: true });

function reportSamples(segs) {
	const length = segs.reduce((n, s) => n + s.x.length + 1, 0);
	const x = new Float64Array(length);
	const y = new Float64Array(length);
	let at = 0;
	for (const seg of segs) {
		for (let i = 0; i < seg.x.length; i++) x[at + i] = seg.t0 + i / FS;
		y.set(seg.x, at);
		at += seg.x.length;
		x[at] = NaN;
		y[at++] = NaN;
	}
	return { x, y };
}

function reportWelch(segs, size = 1024) {
	const power = new Float64Array(size / 2 + 1);
	let total = 0;
	for (const { x } of segs) {
		if (x.length < size) continue;
		const step = size / 2;
		const weight = x.length / (1 + Math.floor((x.length - size) / step));
		for (let i = 0; i + size <= x.length; i += step) {
			const p = psd(x.subarray(i, i + size), FS);
			for (let j = 0; j < p.length; j++) power[j] += weight * p[j];
			total += weight;
		}
	}
	return total ? power.map((v) => v / total) : power;
}

function reportSpectrogram(segs) {
	const size = 512;
	const hop = 64;
	const rows = 61;
	const df = FS / size;
	return segs.filter(({ x }) => x.length >= size).map(({ t0, x }) => {
		const cols = Math.floor((x.length - size) / hop) + 1;
		const z = new Float32Array(cols * rows);
		for (let c = 0; c < cols; c++) {
			const p = psd(x.subarray(c * hop, c * hop + size), FS);
			for (let r = 0; r < rows; r++) z[r * cols + c] = 10 * Math.log10(p[r] + 1e-6);
		}
		return {
			x: Float64Array.from({ length: cols + 1 }, (_, i) => t0 + (size / 2 + (i - .5) * hop) / FS),
			y: Float64Array.from({ length: rows + 1 }, (_, i) => (i - .5) * df),
			z, label: "PSD (dB re 1 µV²/Hz)", scale: [-15, 20],
			palette: ["#f7fbff", "#d9e8f5", "#a6cbe4", "#62a6d1", "#2978b7", "#084a92", "#052b5c"],
		};
	});
}

function reportBar(label, x, y, color, width = .34) {
	return { kind: "bar", label, x: [x], y: [y ?? NaN], width, color };
}

function reportModel(panel, changes) {
	return { ...panel, series: [], heatmaps: [], envelopes: [],
		intervals: [], ...changes };
}

function reportLiveNoise(base, config, s) {
	const exp = "exp" + config.at(-1);
	const stageSigma = [
		[t("Raw signal"), signal(exp, s, "raw"), "#798593"],
		[s.reference ? t("After the linked-ear reference") : t("Natus reference kept"), signal(exp, s, "referenced"), REPORT_COLORS[0]],
		[t("After the chosen filters"), signal(exp, s), REPORT_COLORS[1]],
	];
	const series = stageSigma.map(([name, segs, col]) => {
		const p = reportWelch(segs);
		return reportLine(name, p.map((_, i) => i / 4), p, col);
	});
	const rms = series.map((a) => Math.sqrt(bandPower(a.y, .25, 49, 51)));
	return {
		models: [reportModel(base[0], {
			title: t`Spectrum at ${s.channel} after each step`, series, spans: [reportBand([49, 51], "#e6982633", "49–51 Hz")],
		})],
		result: t`49–51 Hz RMS over the three steps · ${rms.map((v) => reportNum(v)).join(" → ")} µV`,
	};
}

function reportLiveEyes(base, s) {
	const r = runExp1(s);
	const samples = reportSamples(r.segs);
	const bars = r.blocks.map((b, i) => reportBar(translateBlockName(b.name), i, b.alpha,
		b.state === "open" ? REPORT_COLORS[0] : REPORT_COLORS[1], .62));
	const spectra = r.blocks.filter((b) => b.spectrum).map((b) =>
		reportLine(translateBlockName(b.name), b.spectrum.map((_, i) => i / 2), b.spectrum,
			b.state === "open" ? REPORT_COLORS[0] : REPORT_COLORS[1], { dash: b.name.endsWith("2") }));
	const models = [
		reportModel(base[0], { title: t("O1 signal after the chosen steps"),
			series: [reportLine(t("Processed O1"), samples.x, samples.y, "#233445")] }),
		reportModel(base[1], { title: t("Spectrogram of processed O1"),
			heatmaps: reportSpectrogram(r.segs) }),
		reportModel(base[2], { series: spectra }),
		reportModel(base[3], { title: t("Alpha power in each block"), series: bars,
			ylim: [0, Math.max(1, ...r.blocks.map((b) => b.alpha || 0)) * 1.15] }),
	];
	return { models, result: t`Alpha power, eyes closed over open · ${reportNum(r.ratio)} times. ${r.blocks.reduce((n, b) => n + b.n, 0)} windows of 2 s kept.` };
}

function reportErpModel(base, r, channel) {
	const rows = [
		[t("Standard"), r.standard, r.n.standard, REPORT_COLORS[0]],
		[t("Target"), r.target, r.n.target, REPORT_COLORS[1]],
	].filter(([, curve]) => curve);
	const series = rows.map(([label, curve, n, color]) =>
		reportLine(t`${label} · ${n} trials`, LAT, curve.avg, color));
	const envelopes = rows.map(([, curve, , color], owner) => ({
		x: [...LAT, ...LAT.slice().reverse()],
		y: [...curve.avg.map((v, i) => v + curve.se[i]),
			...curve.avg.map((v, i) => v - curve.se[i]).reverse()],
		owner, color: color + "30",
	}));
	if (r.difference) series.push(reportLine(t("Target − standard"), LAT, r.difference, "#152b3d", { dash: true }));
	const top = Math.max(4, ...series.flatMap((s) => s.y.map(Math.abs)),
		...envelopes.flatMap((s) => s.y.map(Math.abs))) * 1.1;
	return reportModel(base, { title: t`ERP at ${channel}`, series, envelopes, ylim: [-top, top],
		spans: [reportBand([300, 500], "#e6982633", "300–500 ms")],
		guides: [reportXGuide(0, "#637c92", t("Tone")), reportYGuide(0, "#91a3b2")],
	});
}

function reportLiveOddball(base, s, config, key) {
	const r = runExp2(s, { keepEpochs: true, test: false });
	const delta = r.difference ? r.lateTarget - r.lateStandard : NaN;
	const result = t`${r.n.target} targets and ${r.n.standard} standards kept. Mean difference at 300–500 ms · ${reportNum(delta)} µV.`;
	if (config === "erp") return { models: [reportErpModel(base[0], r, s.channel)], result };
	const targets = r.epochs.target;
	const all = [...r.epochs.standard, ...targets];
	if (config === "trials") {
		const template = base[0].heatmaps[0];
		const start = LAT[0] - 500 / FS;
		const heatmaps = all.length ? [{
			...template, image: null,
			x: Array.from({ length: LAT.length + 1 }, (_, i) => start + i * 1000 / FS),
			y: Array.from({ length: all.length + 1 }, (_, i) => i),
			z: Float32Array.from(all.flatMap((epoch) => Array.from(epoch))),
		}] : [];
		return {
			models: [reportModel(base[0], { title: t`Kept trials at ${s.channel}`,
				ylim: [Math.max(1, all.length), 0], heatmaps,
				guides: [reportYGuide(r.n.standard, "#193043", t("Standards above, targets below"))] })],
			result,
		};
	}
	function average(group, caption, index) {
		return group.length
			? reportLine(caption, LAT, averageEpochs(group).avg, REPORT_COLORS[index % REPORT_COLORS.length])
			: null;
	}
	const kept = Math.min(s.count, targets.length);
	const picked = targets.slice(0, kept);
	const models = [];
	const panel = (index, series, title) => reportModel(base[index] || base[0], {
		title, series: series.filter(Boolean), xlabel: t("Time from tone onset (ms)"), ylabel: `${s.channel} (µV)`,
	});
	if (key === "8.4") {
		picked.forEach((e, i) => models.push(panel(i, [reportLine(t`Target trial ${i + 1}`, LAT, e, REPORT_COLORS[0])], t`Trial ${i + 1}`)));
		models.push(panel(0, [average(picked, t`Average of ${kept} trials`, 1)], t`Average of ${kept} trials`));
	} else if (key === "8.5") {
		picked.slice(0, 6).forEach((e, i) => models.push(panel(i, [reportLine(t`Target trial ${i + 1}`, LAT, e, REPORT_COLORS[0])], t`Trial ${i + 1}`)));
		models.push(panel(6, [average(picked.slice(0, 6), t`Average of ${Math.min(6, kept)} trials`, 1)], t("Average of the first group")));
		models.push(panel(7, [average(picked, t`Average of ${kept} trials`, 1)], t`Average of the ${kept} chosen trials`));
	} else {
		for (const [i, n] of [6, 8, 12, kept].entries()) {
			const series = [];
			const size = Math.min(n, kept);
			if (size) for (let j = 0; j + size <= kept; j += size) {
				series.push(average(picked.slice(j, j + size), t`Trials ${j + 1}–${j + size}`, series.length));
			}
			models.push(panel(i, series, t`Groups of ${size} trials`));
		}
	}
	const top = models.reduce((max, m) => m.series.reduce((a, l) =>
		l.y.reduce((p, v) => Math.max(p, Math.abs(v)), a), max), 1) * 1.1;
	models.forEach((m) => { m.ylim = [-top, top]; });
	return { models, result: t`First ${kept} of ${targets.length} kept targets used. ${result}` };
}

function reportLiveMath(base, s, config) {
	const channels = ["Oz", "Cz"];
	const resultByChannel = Object.fromEntries(channels.map((ch) => [ch, runExp3({ ...s, channel: ch })]));
	const selected = s.channel;
	const r = resultByChannel[selected];
	const delta = (ch) => `${ch} ${reportNum(resultByChannel[ch].bands.alpha.math.change)}%`;
	const spans = r.perBlock.map(({ from, to, kind }) => reportBand([from, to],
		{ math: "#dc681b33", rest: "#0087b422", check: "#5e5d741e" }[kind],
		{ math: t("Collatz"), rest: t("Clean rest"), check: t("Check rest") }[kind]));
	const result = t`Alpha change in Collatz against clean rest · ${channels.map(delta).join(" · ")}.`;
	if (config === "blocks") {
		// One position per block, in time order, as in the report's figure.
		const ordered = channels.map((ch) =>
			resultByChannel[ch].perBlock.slice().sort((first, second) => first.from - second.from));
		const models = Object.keys(BANDS).map((band, i) => reportModel(base[i], {
			series: channels.map((ch, j) => reportLine(ch, ordered[j].map((_, k) => k),
				ordered[j].map((v) => v[band] ?? NaN), REPORT_COLORS[j], { marker: true })),
			ylim: [0, 1.1 * Math.max(1, ...ordered.flat().map((v) => v[band] || 0))],
		}));
		return { models, result };
	}
	const smoothed = channels.map((ch, i) => {
		const v = reportSamples(resultByChannel[ch].alpha);
		return reportLine(t`Alpha at ${ch}`, v.x, v.y, REPORT_COLORS[i], { dash: i === 1 });
	});
	const models = [
		reportModel(base[0], { title: t`Spectrogram of processed ${selected}`,
			heatmaps: reportSpectrogram(r.segs.map((seg) => ({ ...seg, t0: seg.t0 - DATA.exp3.sync }))),
			spans: spans.filter((p) => p.label === t("Collatz")).map((p) => ({ ...p, y: [.95, 1] })) }),
		reportModel(base[1], { series: smoothed, spans }),
		...channels.map((ch, j) => reportModel(base[j + 2], {
			title: t`${ch} · Band power against clean rest`,
			series: Object.keys(BANDS).flatMap((b, i) => ["check", "math"].map((k, p) =>
				reportBar(`${k === "math" ? "Collatz" : t("Check rest")} · ${b}`,
					i + (p ? .18 : -.18), resultByChannel[ch].bands[b][k].change, REPORT_COLORS[p + 1]))),
		})),
	];
	return { models, result };
}

function reportInitialSettings(key) {
	const config = REPORT_LIVE[key];
	if (!config) return null;
	const noise = config.startsWith("noise");
	const exp = noise ? `exp${config.at(-1)}`
		: config === "eyes" ? "exp1"
			: config === "math" || config === "blocks" ? "exp3" : "exp2";
	const defaults = { ...DEFAULTS[exp] };
	if (noise) {
		Object.assign(defaults, { lo: .5, hi: 45 });
		if (config === "noise3") defaults.channel = "Oz";
	}
	if (key === "7.15") defaults.channel = "Oz";
	return { ...defaults, count: key === "8.4" ? 33 : 24 };
}

function reportRecompute(key, base, s) {
	const config = REPORT_LIVE[key];
	if (config.startsWith("noise")) return reportLiveNoise(base, config, s);
	if (config === "eyes") return reportLiveEyes(base, s);
	if (config === "math" || config === "blocks") return reportLiveMath(base, s, config);
	return reportLiveOddball(base, s, config, key);
}

