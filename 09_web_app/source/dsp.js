// Signal processing in plain JavaScript, written to give the same numbers as the
// SciPy functions used in 04_source_code/analysis (named in each comment).

const cx = {
	add: (a, b) => [a[0] + b[0], a[1] + b[1]],
	sub: (a, b) => [a[0] - b[0], a[1] - b[1]],
	mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]],
	div: (a, b) => {
		const d = b[0] * b[0] + b[1] * b[1];
		return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d];
	},
	sqrt: (a) => {
		const r = Math.hypot(a[0], a[1]);
		const re = Math.sqrt((r + a[0]) / 2);
		const im = Math.sqrt((r - a[0]) / 2);
		return [re, a[1] < 0 ? -im : im];
	},
	abs: (a) => Math.hypot(a[0], a[1]),
};

/** Butterworth band-pass as second-order sections (scipy.signal.butter, output="sos"). */
function butterBandpass(order, lo, hi, fs) {
	const w1 = 2 * fs * Math.tan((Math.PI * lo) / fs);
	const w2 = 2 * fs * Math.tan((Math.PI * hi) / fs);
	const bw = w2 - w1;
	const w0sq = w1 * w2;
	// Keep one pole of each conjugate pair: z-plane poles with positive imaginary part.
	const poles = [];
	for (let k = 0; k < order; k++) {
		const th = (Math.PI * (2 * k + order + 1)) / (2 * order);
		const p = [(Math.cos(th) * bw) / 2, (Math.sin(th) * bw) / 2];
		const root = cx.sqrt(cx.sub(cx.mul(p, p), [w0sq, 0]));
		for (const s of [cx.add(p, root), cx.sub(p, root)]) {
			poles.push(cx.div(cx.add([2 * fs, 0], s), cx.sub([2 * fs, 0], s)));
		}
	}
	const upper = poles.filter((p) => p[1] > 1e-14);
	const real = poles
		.filter((p) => Math.abs(p[1]) <= 1e-14)
		.sort((a, b) => a[0] - b[0]);
	const den = upper.map((p) => [1, -2 * p[0], p[0] * p[0] + p[1] * p[1]]);
	for (let i = 0; i + 1 < real.length; i += 2) {
		den.push([1, -(real[i][0] + real[i + 1][0]), real[i][0] * real[i + 1][0]]);
	}
	den.sort((a, b) => a[2] - b[2]);
	// Unit gain at the centre frequency, shared between the sections.
	const wc = 2 * Math.atan(Math.sqrt(w0sq) / (2 * fs));
	const z1 = [Math.cos(wc), -Math.sin(wc)];
	const z2 = cx.mul(z1, z1);
	return den.map((a) => {
		const num = cx.sub([1, 0], z2);
		const d = cx.add(
			[1, 0],
			cx.add(cx.mul([a[1], 0], z1), cx.mul([a[2], 0], z2)),
		);
		const g = cx.abs(d) / cx.abs(num);
		return { b: [g, 0, -g], a };
	});
}

/** Notch filter as one second-order section (scipy.signal.iirnotch). */
function notch(f0, q, fs) {
	const w0 = (2 * Math.PI * f0) / fs;
	const gain = 1 / (1 + Math.tan(w0 / q / 2));
	const c = -2 * Math.cos(w0) * gain;
	return [{ b: [gain, c, gain], a: [1, c, 2 * gain - 1] }];
}

/** Filter state for a constant input of 1 (scipy.signal.sosfilt_zi). */
function steadyState(sos) {
	let level = 1;
	return sos.map(({ b, a }) => {
		const out = (level * (b[0] + b[1] + b[2])) / (a[0] + a[1] + a[2]);
		const s2 = b[2] * level - a[2] * out;
		const s1 = b[1] * level - a[1] * out + s2;
		level = out;
		return [s1, s2];
	});
}

function sosFilter(sos, x, zi, scale) {
	const y = Float64Array.from(x);
	sos.forEach(({ b, a }, k) => {
		let s1 = zi[k][0] * scale;
		let s2 = zi[k][1] * scale;
		for (let i = 0; i < y.length; i++) {
			const v = y[i];
			const o = b[0] * v + s1;
			s1 = b[1] * v - a[1] * o + s2;
			s2 = b[2] * v - a[2] * o;
			y[i] = o;
		}
	});
	return y;
}

/** Zero-phase filter: forward, then backward (scipy.signal.sosfiltfilt / filtfilt). */
function filtfilt(sos, x) {
	const n = x.length;
	const pad = Math.min(3 * (2 * sos.length + 1), n - 1);
	const ext = new Float64Array(n + 2 * pad);
	for (let i = 0; i < pad; i++) {
		ext[i] = 2 * x[0] - x[pad - i];
		ext[n + pad + i] = 2 * x[n - 1] - x[n - 2 - i];
	}
	ext.set(x, pad);
	const zi = steadyState(sos);
	let y = sosFilter(sos, ext, zi, ext[0]);
	y.reverse();
	y = sosFilter(sos, y, zi, y[0]);
	y.reverse();
	return y.slice(pad, pad + n);
}

/** In-place radix-2 FFT. The length must be a power of two. */
function fft(re, im) {
	const n = re.length;
	for (let i = 1, j = 0; i < n; i++) {
		let bit = n >> 1;
		for (; j & bit; bit >>= 1) j ^= bit;
		j ^= bit;
		if (i < j) {
			[re[i], re[j]] = [re[j], re[i]];
			[im[i], im[j]] = [im[j], im[i]];
		}
	}
	for (let len = 2; len <= n; len <<= 1) {
		const half = len / 2;
		for (let k = 0; k < half; k++) {
			const wr = Math.cos((-2 * Math.PI * k) / len);
			const wi = Math.sin((-2 * Math.PI * k) / len);
			for (let i = k; i < n; i += len) {
				const j = i + half;
				const tr = re[j] * wr - im[j] * wi;
				const ti = re[j] * wi + im[j] * wr;
				re[j] = re[i] - tr;
				im[j] = im[i] - ti;
				re[i] += tr;
				im[i] += ti;
			}
		}
	}
}

/** Fourier transform of any length: radix-2 where possible, otherwise Bluestein's method. */
function dft(re, im) {
	const n = re.length;
	if ((n & (n - 1)) === 0) return fft(re, im);
	let size = 1;
	while (size < 2 * n) size *= 2;
	const [ar, ai, br, bi] = Array.from(
		{ length: 4 },
		() => new Float64Array(size),
	);
	const chirp = Array.from(re, (_, i) => (Math.PI * ((i * i) % (2 * n))) / n);
	for (let i = 0; i < n; i++) {
		const c = Math.cos(chirp[i]);
		const s = Math.sin(chirp[i]);
		ar[i] = re[i] * c + im[i] * s;
		ai[i] = im[i] * c - re[i] * s;
		br[i] = c;
		bi[i] = s;
		if (i) {
			br[size - i] = c;
			bi[size - i] = s;
		}
	}
	fft(ar, ai);
	fft(br, bi);
	for (let i = 0; i < size; i++) {
		const r = ar[i] * br[i] - ai[i] * bi[i];
		ai[i] = -(ar[i] * bi[i] + ai[i] * br[i]);
		ar[i] = r;
	}
	fft(ar, ai);
	for (let i = 0; i < n; i++) {
		const c = Math.cos(chirp[i]);
		const s = Math.sin(chirp[i]);
		const r = ar[i] / size;
		const j = -ai[i] / size;
		re[i] = r * c + j * s;
		im[i] = j * c - r * s;
	}
}

/** Power spectral density of one Hann-weighted window, uV^2/Hz (scipy.signal.welch). */
function psd(x, fs) {
	const n = x.length;
	const avg = mean(x);
	const re = new Float64Array(n);
	const im = new Float64Array(n);
	let wss = 0;
	for (let i = 0; i < n; i++) {
		const w = 0.5 - 0.5 * Math.cos((2 * Math.PI * i) / n);
		re[i] = (x[i] - avg) * w;
		wss += w * w;
	}
	dft(re, im);
	const half = Math.floor(n / 2);
	const p = new Float64Array(half + 1);
	for (let i = 0; i <= half; i++) {
		const oneSided = i === 0 || i === n / 2 ? 1 : 2;
		p[i] = (oneSided * (re[i] * re[i] + im[i] * im[i])) / (fs * wss);
	}
	return p;
}

/** Trapezoid area of a spectrum over lo <= f < hi. */
function bandPower(p, df, lo, hi) {
	let sum = 0;
	let prev = null;
	for (let i = 0; i < p.length; i++) {
		const f = i * df;
		if (f < lo || f >= hi) continue;
		if (prev !== null) sum += ((prev + p[i]) / 2) * df;
		prev = p[i];
	}
	return sum;
}

function mean(x) {
	let s = 0;
	for (let i = 0; i < x.length; i++) s += x[i];
	return s / x.length;
}

function median(x) {
	const s = Float64Array.from(x).sort();
	const h = s.length >> 1;
	return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2;
}

function peakToPeak(x) {
	let lo = Infinity;
	let hi = -Infinity;
	for (let i = 0; i < x.length; i++) {
		if (x[i] < lo) lo = x[i];
		if (x[i] > hi) hi = x[i];
	}
	return hi - lo;
}

/** Sample variance (n - 1). */
function variance(x) {
	const m = mean(x);
	let s = 0;
	for (const v of x) s += (v - m) * (v - m);
	return s / (x.length - 1);
}

/** Upper tail of the standard normal distribution, accurate far into the tail. */
function normalTail(z) {
	if (z < 0) return 1 - normalTail(-z);
	const phi = Math.exp((-z * z) / 2) / Math.sqrt(2 * Math.PI);
	if (z < 3) {
		let term = z;
		let sum = z;
		for (let k = 1; k < 200; k++) {
			term *= (z * z) / (2 * k + 1);
			sum += term;
		}
		return 0.5 - phi * sum;
	}
	let cf = z;
	for (let k = 200; k > 0; k--) cf = z + k / cf;
	return phi / cf;
}

/** Mann-Whitney U test, normal approximation with continuity and tie correction. */
function mannWhitney(a, b, alternative) {
	const all = [...a.map((v) => [v, 0]), ...b.map((v) => [v, 1])].sort(
		(p, q) => p[0] - q[0],
	);
	const n = all.length;
	let rankA = 0;
	let ties = 0;
	for (let i = 0; i < n; ) {
		let j = i;
		while (j < n && all[j][0] === all[i][0]) j++;
		const rank = (i + 1 + j) / 2;
		for (let k = i; k < j; k++) if (all[k][1] === 0) rankA += rank;
		ties += (j - i) ** 3 - (j - i);
		i = j;
	}
	const n1 = a.length;
	const n2 = b.length;
	const u1 = rankA - (n1 * (n1 + 1)) / 2;
	const u = alternative === "greater" ? u1 : Math.max(u1, n1 * n2 - u1);
	const sd = Math.sqrt(((n1 * n2) / 12) * (n + 1 - ties / (n * (n - 1))));
	const tail = normalTail((u - (n1 * n2) / 2 - 0.5) / sd);
	return alternative === "greater" ? tail : Math.min(1, 2 * tail);
}

/** One-sided permutation test of mean(a) - mean(b), with a fixed random seed. */
function permutationTest(a, b, rounds) {
	const all = Float64Array.from([...a, ...b]);
	const total = mean(all) * all.length;
	const observed = mean(a) - mean(b);
	let seed = 12345;
	const random = () => {
		seed = (seed + 0x6d2b79f5) | 0;
		let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
		t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
		return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
	};
	let hits = 0;
	for (let r = 0; r < rounds; r++) {
		let s = 0;
		for (let i = 0; i < a.length; i++) {
			const j = i + Math.floor(random() * (all.length - i));
			[all[i], all[j]] = [all[j], all[i]];
			s += all[i];
		}
		if (s / a.length - (total - s) / b.length >= observed) hits++;
	}
	return (hits + 1) / (rounds + 1);
}

/** Centred moving average (numpy.convolve with a flat window, mode "same"). */
function movingAverage(x, width) {
	const y = new Float64Array(x.length);
	const before = Math.floor(width / 2);
	const sums = new Float64Array(x.length + 1);
	for (let i = 0; i < x.length; i++) sums[i + 1] = sums[i] + x[i];
	for (let i = 0; i < x.length; i++) {
		const lo = Math.max(0, i - before);
		const hi = Math.min(x.length, i - before + width);
		y[i] = (sums[hi] - sums[lo]) / width;
	}
	return y;
}
