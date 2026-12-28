// The three analyses, following 04_source_code/analysis/eeg_analysis.py step by step.
// DATA is filled in by build.py: the original integer samples, the event tables and
// the analysis windows.

const FS = 256;
const WINDOW = 2 * FS; // 2-s windows
const BANDS = { delta: [1, 4], theta: [4, 8], alpha: [8, 13], beta: [13, 30] };
const PRE = 51; // samples before the tone (-199 ms)
const POST = 205; // samples after the tone (+797 ms)
const LAT = Array.from(
	{ length: PRE + POST },
	(_, i) => ((i - PRE) / FS) * 1000,
);

const DEFAULTS = {
	exp1: {
		channel: "O1",
		reference: true,
		notch: true,
		lo: 0.5,
		hi: 45,
		reject: 150,
	},
	exp2: {
		channel: "Cz",
		reference: true,
		notch: true,
		lo: 0.3,
		hi: 20,
		reject: 100,
		shift: 0,
	},
	exp3: {
		channel: "Oz",
		reference: true,
		notch: true,
		lo: 0.5,
		hi: 45,
		reject: 150,
		trim: false,
	},
	file: {
		channel: "",
		refs: ["", ""],
		mains: 50,
		lo: 0.5,
		hi: 45,
		reject: 150,
		from: 0,
		to: 0,
	},
};

const decoded = {};

/** Unpack the 16-bit samples of a recording and scale them to microvolts. */
function recording(name) {
	if (decoded[name]) return decoded[name];
	const src = DATA[name].recording;
	const channels = {};
	for (const [ch, c] of Object.entries(src.channels)) {
		const text = atob(c.samples);
		const uv = new Float64Array(text.length / 2);
		for (let i = 0; i < uv.length; i++) {
			const u = text.charCodeAt(2 * i) | (text.charCodeAt(2 * i + 1) << 8);
			uv[i] = ((u > 32767 ? u - 65536 : u) - c.dmin) * c.gain + c.pmin;
		}
		channels[ch] = uv;
	}
	let at = 0;
	const segments = src.segments.map(([t0, n]) => {
		const s = { t0, from: at, n };
		at += n;
		return s;
	});
	decoded[name] = { channels, segments };
	return decoded[name];
}

/** The signal at one processing stage: "raw", "referenced" or "clean".
 *  Each continuous segment is handled on its own, so no filter crosses a pause. */
function signal(name, s, stage = "clean", band = [s.lo, s.hi]) {
	const { channels, segments, fs = FS } = recording(name);
	const refs = (s.refs ?? (s.reference ? ["A1", "A2"] : []))
		.filter(Boolean)
		.map((r) => channels[r]);
	const mains = s.mains ?? (s.notch ? 50 : 0);
	const all = channels[s.channel];
	return segments.map(({ t0, from, n }) => {
		let x = all.slice(from, from + n);
		if (stage !== "raw" && refs.length) {
			for (let i = 0; i < n; i++) {
				let sum = 0;
				for (const r of refs) sum += r[from + i];
				x[i] -= sum / refs.length;
			}
		}
		const m = median(x);
		x = x.map((v) => v - m);
		if (stage === "clean") {
			if (mains) x = filtfilt(notch(mains, 30, fs), x);
			x = filtfilt(butterBandpass(4, band[0], band[1], fs), x);
		}
		return { t0, x };
	});
}

/** Samples with from <= time < to. */
function cut(segs, from, to, fs = FS) {
	const out = [];
	for (const { t0, x } of segs) {
		let i = Math.max(0, Math.floor((from - t0) * fs) - 2);
		while (i < x.length && t0 + i / fs < from) i++;
		for (; i < x.length && t0 + i / fs < to; i++) out.push(x[i]);
	}
	return out;
}

/** Split into 2-s windows, drop those over the limit, and measure each spectrum. */
function windows(x, reject, fs = FS) {
	const size = Math.round(2 * fs);
	const spectra = [];
	let rejected = 0;
	for (let i = 0; i + size <= x.length; i += size) {
		const w = x.slice(i, i + size);
		if (peakToPeak(w) <= reject) spectra.push(psd(w, fs));
		else rejected++;
	}
	const power = {};
	for (const [b, [lo, hi]] of Object.entries(BANDS)) {
		power[b] = spectra.map((p) => bandPower(p, fs / size, lo, hi));
	}
	return { spectra, power, rejected };
}

function averageSpectrum(spectra) {
	if (!spectra.length) return null;
	return Array.from(spectra[0], (_, i) => mean(spectra.map((p) => p[i])));
}

// ------------------------------------------------- experiment 1: eyes open / closed
function runExp1(s) {
	const segs = signal("exp1", s);
	const pooled = { open: [], closed: [] };
	const spectra = { open: [], closed: [] };
	const blocks = DATA.exp1.blocks.map(({ name, from, to }) => {
		const w = windows(cut(segs, from, to), s.reject);
		const state = name.includes("closed") ? "closed" : "open";
		pooled[state].push(...w.power.alpha);
		spectra[state].push(...w.spectra);
		const avg = averageSpectrum(w.spectra);
		let peak = null;
		if (avg)
			for (let i = 14; i <= 28; i++)
				if (peak === null || avg[i] > avg[peak]) peak = i;
		return {
			name,
			state,
			from,
			to,
			n: w.spectra.length,
			rejected: w.rejected,
			alpha: w.spectra.length ? mean(w.power.alpha) : null,
			relative: w.spectra.length
				? mean(
						w.power.alpha.map(
							(v, i) =>
								v / Object.values(w.power).reduce((t, b) => t + b[i], 0),
						),
					)
				: null,
			peak: peak === null ? null : (peak * FS) / WINDOW,
			spectrum: avg,
		};
	});
	const enough = pooled.open.length > 8 && pooled.closed.length > 8;
	return {
		segs,
		blocks,
		spectra: {
			open: averageSpectrum(spectra.open),
			closed: averageSpectrum(spectra.closed),
		},
		ratio:
			pooled.open.length && pooled.closed.length
				? mean(pooled.closed) / mean(pooled.open)
				: null,
		p: enough ? mannWhitney(pooled.closed, pooled.open, "greater") : null,
	};
}

// ------------------------------------------------------ experiment 2: oddball, P300
function epochAt(segs, onset) {
	for (const { t0, x } of segs) {
		if (onset > t0 + (x.length - 1) / FS) continue;
		let i = Math.max(0, Math.floor((onset - t0) * FS) - 1);
		while (t0 + i / FS < onset) i++;
		if (i - PRE < 0 || i + POST > x.length) return null;
		const e = x.slice(i - PRE, i + POST);
		const base = mean(e.subarray(0, PRE));
		return e.map((v) => v - base);
	}
	return null;
}

function averageEpochs(list) {
	if (!list.length) return null;
	const n = list.length;
	const avg = LAT.map((_, i) => mean(list.map((e) => e[i])));
	const se = LAT.map((_, i) => {
		const v = list.map((e) => e[i]);
		return n > 1 ? Math.sqrt((variance(v) * (n - 1)) / n / n) : 0;
	});
	return { avg, se };
}

/** Largest (sign +1) or smallest (sign -1) value between two latencies. */
function peakBetween(y, from, to, sign) {
	let best = -1;
	LAT.forEach((t, i) => {
		if (t > from && t < to && (best < 0 || sign * y[i] > sign * y[best]))
			best = i;
	});
	return { uv: y[best], ms: LAT[best] };
}

function runExp2(s, { keepEpochs = false, test = true } = {}) {
	const segs = signal("exp2", s);
	const kept = { standard: [], target: [] };
	let lost = 0;
	let rejected = 0;
	for (const [onset, isTarget] of DATA.exp2.tones) {
		const e = epochAt(segs, onset + DATA.exp2.start + s.shift / 1000);
		if (!e) lost++;
		else if (peakToPeak(e) > s.reject) rejected++;
		else kept[isTarget ? "target" : "standard"].push(e);
	}
	const standard = averageEpochs(kept.standard);
	const target = averageEpochs(kept.target);
	const out = {
		segs,
		n: { standard: kept.standard.length, target: kept.target.length },
		lost,
		rejected,
		standard,
		target,
	};
	if (keepEpochs) out.epochs = kept;
	if (!standard || !target) return out;
	const late = LAT.flatMap((t, i) => (t >= 300 && t <= 500 ? [i] : []));
	const means = (list) => list.map((e) => mean(late.map((i) => e[i])));
	const a = means(kept.target);
	const b = means(kept.standard);
	out.difference = target.avg.map((v, i) => v - standard.avg[i]);
	out.p3 = peakBetween(out.difference, 250, 600, 1);
	out.lateTarget = mean(a);
	out.lateStandard = mean(b);
	out.peaks = {
		standard: {
			N1: peakBetween(standard.avg, 70, 150, -1),
			P2: peakBetween(standard.avg, 150, 260, 1),
		},
		target: {
			N1: peakBetween(target.avg, 70, 150, -1),
			P2: peakBetween(target.avg, 150, 260, 1),
		},
	};
	if (test && a.length > 1 && b.length > 1) {
		out.t =
			(mean(a) - mean(b)) /
			Math.sqrt(variance(a) / a.length + variance(b) / b.length);
		out.p = permutationTest(a, b, 100000);
	}
	return out;
}

// ----------------------------------------------- experiment 3: Collatz, eyes closed
function runExp3(s) {
	const segs = signal("exp3", s);
	const { sync, blocks } = DATA.exp3;
	const kinds = {};
	const spectra = { rest: [], check: [], math: [] };
	const perBlock = [];
	for (const [kind, spans] of Object.entries(blocks)) {
		kinds[kind] = Object.fromEntries(Object.keys(BANDS).map((b) => [b, []]));
		spans.forEach(([from, to], i) => {
			const end = kind === "math" && s.trim ? to - 4 : to;
			const w = windows(cut(segs, sync + from, sync + end), s.reject);
			spectra[kind].push(...w.spectra);
			for (const b of Object.keys(BANDS)) kinds[kind][b].push(...w.power[b]);
			const row = {
				kind,
				block: i + 1,
				from,
				to: end,
				n: w.spectra.length,
				rejected: w.rejected,
			};
			for (const b of Object.keys(BANDS))
				row[b] = w.spectra.length ? mean(w.power[b]) : null;
			perBlock.push(row);
		});
	}
	const bands = {};
	for (const b of Object.keys(BANDS)) {
		const rest = kinds.rest[b];
		bands[b] = { rest: rest.length ? mean(rest) : null, nRest: rest.length };
		for (const kind of ["math", "check"]) {
			const v = kinds[kind][b];
			const ok = v.length && rest.length;
			bands[b][kind] = {
				n: v.length,
				mean: v.length ? mean(v) : null,
				change: ok ? 100 * (mean(v) / mean(rest) - 1) : null,
				p:
					v.length > 8 && rest.length > 8
						? mannWhitney(v, rest, "two-sided")
						: null,
			};
		}
	}
	const alpha = signal("exp3", s, "clean", BANDS.alpha).map(({ t0, x }) => ({
		t0: t0 - sync,
		x: movingAverage(
			x.map((v) => v * v),
			WINDOW,
		),
	}));
	for (const k of Object.keys(spectra))
		spectra[k] = averageSpectrum(spectra[k]);
	return { segs, bands, perBlock, alpha, spectra };
}

// ----------------------------------------------------------------- a file of the user
/** Spectrum and band power of one channel between two times. Each continuous piece is
 *  windowed on its own, so no window spans a pause. */
function runFile(s) {
	const { fs, segments } = recording("file");
	const segs = signal("file", s);
	const spectra = [];
	const power = Object.fromEntries(Object.keys(BANDS).map((b) => [b, []]));
	let rejected = 0;
	segments.forEach((_, i) => {
		const w = windows(cut([segs[i]], s.from, s.to, fs), s.reject, fs);
		spectra.push(...w.spectra);
		rejected += w.rejected;
		for (const b of Object.keys(BANDS)) power[b].push(...w.power[b]);
	});
	const spectrum = averageSpectrum(spectra);
	const df = fs / Math.round(2 * fs);
	let peak = null;
	if (spectrum) {
		spectrum.forEach((v, i) => {
			if (i * df >= 7 && i * df <= 14 && (peak === null || v > spectrum[peak]))
				peak = i;
		});
	}
	const bands = {};
	for (const b of Object.keys(BANDS))
		bands[b] = power[b].length ? mean(power[b]) : null;
	return {
		fs,
		segs,
		spectrum,
		df,
		bands,
		n: spectra.length,
		rejected,
		peak: peak === null ? null : peak * df,
	};
}

// ------------------------------------------------------- comparison with the Python run
/** Rows of [group, quantity, app value, Python value, relative tolerance]. */
function translateBlockName(name) {
	return name.replace("Eyes open", t("Eyes open")).replace("Eyes closed", t("Eyes closed"));
}

function compareWithPython() {
	const py = DATA.python;
	const rows = [];
	const exact = 1e-6;
	const add = (group, name, app, ref, tol = exact) =>
		rows.push({ group, name, app, ref, tol });

	const e1 = runExp1(DEFAULTS.exp1);
	for (const b of e1.blocks) {
		const ref = py.exp1.conditions[b.name];
		add(t("Experiment 1"), t`${translateBlockName(b.name)}: windows`, b.n, ref.n_windows);
		add(t("Experiment 1"), t`${translateBlockName(b.name)}: alpha power (µV²)`, b.alpha, ref.alpha_uV2);
		add(t("Experiment 1"), t`${translateBlockName(b.name)}: relative alpha`, b.relative, ref.alpha_rel);
		add(
			t("Experiment 1"),
			t`${translateBlockName(b.name)}: alpha peak (Hz)`,
			b.peak,
			ref.peak_alpha_Hz,
		);
	}
	add(
		t("Experiment 1"),
		t("Alpha, closed / open"),
		e1.ratio,
		py.exp1.alpha_ratio_closed_over_open,
	);
	add(t("Experiment 1"), t("Mann-Whitney p"), e1.p, py.exp1.mannwhitney_p);

	for (const ch of ["Cz", "Oz"]) {
		const g = t`Experiment 2, ${ch}`;
		const e2 = runExp2({ ...DEFAULTS.exp2, channel: ch });
		const ref = py.exp2[ch];
		add(g, t("Standard tones averaged"), e2.n.standard, ref.n_standard);
		add(g, t("Target tones averaged"), e2.n.target, ref.n_target);
		add(g, t("Tones lost at a pause or edge"), e2.lost, ref.lost_in_gap_or_edge);
		add(g, t("Epochs rejected"), e2.rejected, ref["rejected_p2p>100uV"]);
		for (const kind of ["standard", "target"]) {
			for (const pk of ["N1", "P2"]) {
				add(
					g,
					t`${pk} to ${kind === "standard" ? t("standards") : t("targets")} (µV)`,
					e2.peaks[kind][pk].uv,
					ref.erp[kind][`${pk}_uV`],
				);
				add(
					g,
					t`${pk} to ${kind === "standard" ? t("standards") : t("targets")} (ms)`,
					e2.peaks[kind][pk].ms,
					ref.erp[kind][`${pk}_ms`],
				);
			}
		}
		add(g, t("Difference peak (µV)"), e2.p3.uv, ref.erp.P3_diff_peak_uV);
		add(g, t("Difference peak (ms)"), e2.p3.ms, ref.erp.P3_diff_peak_ms);
		add(
			g,
			t("300–500 ms, targets (µV)"),
			e2.lateTarget,
			ref.erp.mean_300_500_target_uV,
		);
		add(
			g,
			t("300–500 ms, standards (µV)"),
			e2.lateStandard,
			ref.erp.mean_300_500_standard_uV,
		);
		add(g, "Welch t", e2.t, ref.erp.welch_t);
		// Random shuffles differ between the two programs: allow the shuffling error.
		const p = ref.erp.perm_p_one_sided;
		add(
			g,
			t("Permutation p (random shuffles)"),
			e2.p,
			p,
			(4 * Math.sqrt((p * (1 - p)) / 10000 + (p * (1 - p)) / 100000)) / p,
		);
	}

	for (const ch of ["Oz", "Cz"]) {
		const g = t`Experiment 3, ${ch}`;
		const e3 = runExp3({ ...DEFAULTS.exp3, channel: ch });
		const trimmed = runExp3({ ...DEFAULTS.exp3, channel: ch, trim: true });
		for (const b of Object.keys(BANDS)) {
			const ref = py.exp3[ch][b];
			add(g, t`${b}: clean rest (µV²)`, e3.bands[b].rest, ref.rest_mean);
			for (const kind of ["math", "check"]) {
				add(
					g,
					t`${b}: ${kind === "math" ? t("Collatz") : t("check rest")} vs clean rest (%)`,
					e3.bands[b][kind].change,
					ref[`${kind}_change_pct`],
				);
				add(
					g,
					t`${b}: ${kind === "math" ? t("Collatz") : t("check rest")} vs clean rest, p`,
					e3.bands[b][kind].p,
					ref[`${kind}_mw_p`],
				);
			}
			const cutRef = py.exp3.sensitivity_math_without_last_4s[ch][b];
			add(
				g,
				t`${b}: math without last 4 s (%)`,
				trimmed.bands[b].math.change,
				cutRef.math_trim4s_change_pct,
			);
		}
	}
	for (const r of rows) {
		r.ok =
			Number.isFinite(r.app) &&
			Math.abs(r.app - r.ref) <= r.tol * Math.max(Math.abs(r.ref), 1e-12);
	}
	return rows;
}
