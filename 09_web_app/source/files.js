// Reading EDF, EDF+ and CSV files chosen by the user, and writing CSV files.

/** Split a list of record start times into continuous runs: [first record, end record]. */
function runs(starts, step) {
	const out = [];
	let first = 0;
	for (let i = 1; i <= starts.length; i++) {
		if (
			i === starts.length ||
			Math.abs(starts[i] - starts[i - 1] - step) > step * 1e-3
		) {
			out.push([first, i]);
			first = i;
		}
	}
	return out;
}

/** EDF and EDF+ (continuous or with pauses). Each record keeps its own start time. */
function readEdf(buffer) {
	const bytes = new Uint8Array(buffer);
	if (bytes[0] === 255)
		throw new Error(
			t("This is a BDF file (24-bit). Only EDF and CSV can be opened."),
		);
	const text = (from, n) =>
		String.fromCharCode(...bytes.subarray(from, from + n)).trim();
	if (text(0, 8) !== "0" || bytes.length < 512)
		throw new Error(t("This is not an EDF file."));
	const headerSize = Number(text(184, 8));
	const seconds = Number(text(244, 8));
	const count = Number(text(252, 4));
	if (!(count > 0) || headerSize !== 256 * (count + 1) || !(seconds > 0))
		throw new Error(t("The EDF header is damaged."));
	const field = (offset, width, i) =>
		text(256 + count * offset + width * i, width);
	let at = 0;
	const all = Array.from({ length: count }, (_, i) => {
		const ch = {
			label: field(0, 16, i),
			unit: field(96, 8, i),
			pmin: Number(field(104, 8, i)),
			pmax: Number(field(112, 8, i)),
			dmin: Number(field(120, 8, i)),
			dmax: Number(field(128, 8, i)),
			n: Number(field(216, 8, i)),
			at,
		};
		at += ch.n;
		return ch;
	});
	const recordBytes = at * 2;
	const records = Math.floor((bytes.length - headerSize) / recordBytes);
	if (records < 1) throw new Error(t("The EDF file holds no data records."));
	const view = new DataView(buffer);
	const sample = (ch, r, i) =>
		view.getInt16(headerSize + r * recordBytes + (ch.at + i) * 2, true);

	// Record start times and event markers come from the annotation signal of EDF+.
	const starts = Array.from({ length: records }, (_, r) => r * seconds);
	const events = [];
	const notes = all.filter((ch) => ch.label === "EDF Annotations");
	const utf8 = new TextDecoder();
	notes.forEach((ch, k) => {
		for (let r = 0; r < records; r++) {
			const from = headerSize + r * recordBytes + ch.at * 2;
			const lists = utf8
				.decode(bytes.subarray(from, from + ch.n * 2))
				.split("\0");
			lists.forEach((list, j) => {
				const [when, ...labels] = list.split("\x14");
				const t = Number.parseFloat(when);
				if (!Number.isFinite(t)) return;
				if (k === 0 && j === 0) starts[r] = t;
				for (const label of labels)
					if (label) events.push({ t, label: label.replace(/\s+/g, " ") });
			});
		}
	});

	const signals = all.filter(
		(ch) => ch.label !== "EDF Annotations" && ch.n > 0,
	);
	if (!signals.length) throw new Error(t("The EDF file holds no signals."));
	const rates = {};
	for (const ch of signals) rates[ch.n] = (rates[ch.n] ?? 0) + 1;
	const n = Number(Object.keys(rates).sort((a, b) => rates[b] - rates[a])[0]);
	const channels = {};
	const flat = [];
	for (const ch of signals.filter((c) => c.n === n)) {
		let name = ch.label || t("Signal");
		for (let k = 2; name in channels; k++) name = `${ch.label} (${k})`;
		const toMicrovolt = { mV: 1000, V: 1e6 }[ch.unit] ?? 1;
		const gain = (ch.pmax - ch.pmin) / (ch.dmax - ch.dmin);
		Object.defineProperty(channels, name, {
			enumerable: true,
			get() {
				const out = new Float64Array(records * n);
				for (let r = 0, o = 0; r < records; r++) {
					for (let i = 0; i < n; i++)
						out[o++] =
							((sample(ch, r, i) - ch.dmin) * gain + ch.pmin) * toMicrovolt;
				}
				return out;
			},
		});
		// An input that sits at the amplifier limit, or never moves, was not connected.
		let stuck = 0;
		const every = Math.max(1, Math.floor(records / 200));
		let looked = 0;
		for (let r = 0; r < records; r += every, looked++) {
			const v = sample(ch, r, 0);
			if (
				v <= ch.dmin ||
				v >= ch.dmax ||
				(v === sample(ch, r, n >> 1) && v === sample(ch, r, n - 1))
			)
				stuck++;
		}
		if (stuck > 0.9 * looked) flat.push(name);
	}
	return {
		channels,
		segments: runs(starts, seconds).map(([a, b]) => ({
			t0: starts[a],
			from: a * n,
			n: (b - a) * n,
		})),
		fs: n / seconds,
		events: events.sort((a, b) => a.t - b.t),
		flat,
		skipped: signals.length - Object.keys(channels).length,
	};
}

/** CSV with a time column in seconds first, then one column per signal in microvolts. */
function readCsv(text) {
	const lines = text
		.replace(/^\uFEFF/, "")
		.split(/\r?\n/)
		.filter((l) => l && !l.startsWith("#"));
	const names = (lines.shift() ?? "")
		.split(",")
		.map((v) => v.trim().replace(/^"|"$/g, ""));
	const rows = lines.map((l) => l.split(",").map(Number));
	if (!/^time/i.test(names[0]) || names.length < 2 || rows.length < 16) {
		throw new Error(
			t("The CSV needs a first column named time_s, then one column per signal."),
		);
	}
	if (
		rows.some((r) => r.length !== names.length || !r.every(Number.isFinite))
	) {
		throw new Error(
			t("The CSV has empty or non-numeric cells, so it is not a continuous signal."),
		);
	}
	const t = rows.map((r) => r[0]);
	const typical = median(t.slice(1).map((v, i) => v - t[i]));
	if (!(typical > 0)) throw new Error(t("The time column does not increase."));
	const pieces = [];
	let first = 0;
	for (let i = 1; i <= t.length; i++) {
		if (i === t.length || t[i] - t[i - 1] > 1.6 * typical || t[i] <= t[i - 1]) {
			pieces.push([first, i]);
			first = i;
		}
	}
	const [a, b] = pieces.reduce((p, q) => (q[1] - q[0] > p[1] - p[0] ? q : p));
	const channels = {};
	names.forEach((name, k) => {
		if (k > 0 && name !== "segment")
			channels[name.replace(/_uV$/, "")] = Float64Array.from(rows, (r) => r[k]);
	});
	return {
		channels,
		segments: pieces.map(([p, q]) => ({ t0: t[p], from: p, n: q - p })),
		fs: Math.round((100 * (b - 1 - a)) / (t[b - 1] - t[a])) / 100,
		events: [],
		flat: [],
		skipped: 0,
	};
}

function toCsv(comments, head, rows) {
	const cell = (v) => {
		if (v === null || v === undefined) return "";
		const s =
			typeof v === "number" ? String(Number(v.toPrecision(10))) : String(v);
		return /[",\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s;
	};
	return [
		...comments.map((c) => `# ${c}`),
		head.join(","),
		...rows.map((r) => r.map(cell).join(",")),
	].join("\n");
}

function saveCsv(name, comments, head, rows) {
	const link = document.createElement("a");
	link.href = URL.createObjectURL(
		new Blob(["\uFEFF", toCsv(comments, head, rows), "\n"], {
			type: "text/csv",
		}),
	);
	link.download = name.replaceAll(/[^\w.+-]+/g, "_");
	link.click();
	setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}
