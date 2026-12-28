"use strict";

const REPORT_CATALOG = [
	["7.1", t("Signal processing pipeline"), t("Follows the data from the EDF+D file and the event log to the spectra, band power and ERP. Recording pauses are kept when the signal is cut.")],
	["7.2", t("Clock alignment scan"), t("The highest point is at 30.755 s in EDF time. The grey area is the range of run starts that the two clocks allow."), 0, 30.755],
	["7.3", t("SYNC blinks at Cz"), t("Three deliberate blinks make a group of slow waves near 0 s. The blue line marks the close-eyes prompt after 4 s."), 0, 0],
	["7.4", t("O1 spectrum after each cleaning step"), t("Compare the 50 Hz peak in the raw signal, after the linked-ear reference, and after the notch and band-pass. The 100 Hz harmonic is visible too."), 0, 50],
	["7.5", t("Cz spectrum after each cleaning step"), t("Mains interference is still present after re-referencing. Follow the filtered spectrum near 50 Hz."), 0, 50],
	["7.6", t("Oz spectrum after each cleaning step"), t("Compare the region near 50 Hz with the alpha peak near 10 Hz. Re-referencing and filtering affect the two very differently."), 0, 50],
	["7.7", t("Artefact check at O1"), t("Each dot is the peak-to-peak size of one 2-s window. Compare the dots with the 100 and 150 µV limits and check whether they fall inside an analysed block.")],
	["7.8", t("Artefact check at Cz, oddball"), t("The shaded area is the oddball run. Windows above the limit but outside the run still count in the quality check of the recording.")],
	["7.9", t("Artefact check at Cz, Collatz"), t("The three shaded areas are the calculations. Point at the high dots to read the time and size of a noisy window.")],
	["7.10", t("Speech artefact, Collatz"), t("Compare the 60–95 Hz RMS just before and after STOP in each trial. Dotted lines mark when the answer was typed. Some muscle activity rises before STOP."), 0, 0],
	["7.11", t("Alpha peak above the 1/f background"), t("At O1 with the eyes closed, the peak near 10 Hz is about 22.4 dB above the 1/f background. Point at 10 Hz to compare the two curves."), 0, 10],
	["7.12", t("Residual noise against number of trials"), t("The residual noise falls roughly as 1/√n. The vertical line marks the number of targets in the average."), 0, 33],
	["7.13", t("Exp. 1 · Signal, spectrum and alpha power"), t("Compare the O1 spectra between 8 and 13 Hz. Mean alpha power is about 54 times higher with the eyes closed than open. The spectrogram keeps the recording pause."), 2, 10],
	["7.14", t("Average response to the tones at Cz"), t("Between 300 and 500 ms the response to targets is on average about 5.9 µV higher than to standards. The dashed line is target minus standard."), 0, 400],
	["7.15", t("Average response to the tones at Oz"), t("The same 300–500 ms window as at Cz. The difference at Oz is smaller, without the clear late positive peak seen at Cz."), 0, 400],
	["7.16", t("Single trials at Cz"), t("Rows above the line are standards, rows below are targets. Point at a cell to read its value, or click it to see that trial.")],
	["7.17", t("Exp. 3 · Spectrogram, alpha and band changes"), t("Orange marks the calculations. Against clean rest, alpha falls by about 38% at Oz and 53% at Cz. The time courses show that the blocks differ."), 1, 73],
	["7.18", t("Mean spectrum of each state"), t("Compare the peaks near 10 Hz with the eyes open and closed. At Cz, also look at the peak near 7.5 Hz during clean rest."), 1, 7.5],
	["7.19", t("Band power in each state"), t("Dots are means. The lines run from the first to the third quartile of the 2-s windows. The power axis is logarithmic.")],
	["7.20", t("Alpha power of every 2-s window"), t("Black lines are medians. The eyes-open and eyes-closed windows at O1 are clearly apart. The Collatz and rest windows overlap more.")],
	["7.21", t("Band power block by block, Exp. 3"), t("In the alpha plot, compare the three shaded calculation blocks with the rests next to them."), 2, 2],
	["8.1", t("Two 10-s windows of O1"), t("The last plot puts eyes open and eyes closed on the same scale. The regular alpha waves stand out with the eyes closed."), 2, 4],
	["8.2", t("Peak detection at O1"), t("Markers are peaks after a 7-sample moving average: at least 15 µV above the surroundings and 60 ms apart. Compare how many there are in the two states."), 1, 4],
	["8.3", t("SYNC blink detector at Cz"), t("After filtering, differentiation, squaring and a 0.4-s moving integration, the blinks cross the threshold at 30% of the maximum."), 4, 0],
	["8.4", t("All target epochs at Cz"), t("Choose a trial in the plot list to see it alone. The last plot is the average of the kept trials on the same scale.")],
	["8.5", t("Six target trials and their average"), t("The last two plots show the averages of the first 6 and the first 24 trials on the same scale as the single trials.")],
	["8.6", t("Averages of 6, 8, 12 and 24 trials"), t("Each plot has one group size. Compare how far the lines spread and how stable they are at 300–500 ms."), 3, 400],
	["8.7", t("Eight 10-s segments and their PSD"), t("Signal and Welch spectrum of each segment. With the eyes closed there is an alpha peak near 10 Hz, clearest at O1 and Oz."), 3, 10],
	["8.8", t("PSD of single trials and of the average"), t("Compare the spectrum of one trial, the mean spectrum of all single trials, and the spectrum of the averaged signal. Averaging lowers the parts that are not locked to the tone.")],
	["8.9", t("One second of O1 before and after filtering"), t("After the reference, after the notch and after the band-pass. Read the axis of each plot to see the noise fall and the alpha waves appear.")],
	["8.10", t("Gain of the three filters"), t("Look near 50 Hz to compare how wide the notch, the 48–52 Hz band-stop and the FIR low-pass (129 coefficients, 40 Hz) cut."), 0, 50],
	["8.11", t("Wavelet denoising of one trial"), t("The black line is the average ERP, taken as the true response. Compare the denoised line with it for real EEG background and for simulated white noise.")],
	["8.12", t("Eye closing seen by FFT, STFT and wavelet"), t("The FFT shows a 10 Hz peak. The STFT and the wavelet show that this band grows around eye closing at 31.4 s. Each colour map has its own scale."), 2, 31.4],
];

const REPORT = JSON.parse(document.getElementById("report-data").textContent);
const reportView = { key: "", panel: -1, active: null, states: [], live: null };
const REPORT_ZONES = {
	"7.3": [-1.5, 2.5], "7.4": [49, 51], "7.5": [49, 51], "7.6": [49, 51],
	"7.11": [8, 13], "7.13": [8, 13], "7.14": [300, 500], "7.15": [300, 500],
	"7.17": [65.9, 79.9], "8.6": [300, 500], "8.10": [48, 52], "8.12": [30, 35],
};

function buildReport() {
	$("report").innerHTML = `
		<div class="report-heading">
			<h2>${t("Explore the report figures")}</h2>
			<p>${t("Choose a figure, drag across a plot to measure a range, and click a name to show or hide its line.")}</p>
		</div>
		<div class="report-shortcuts" aria-label="${t("Quick figures")}">
			<button type="button" data-figure="7.4">${t("50 Hz interference")}</button>
			<button type="button" data-figure="7.13">${t("Alpha, eyes closed")}</button>
			<button type="button" data-figure="7.14">${t("P300 at Cz")}</button>
			<button type="button" data-figure="7.17">${t("Alpha, mental arithmetic")}</button>
		</div>
		<div class="report-controls">
			<label>${t("Report figure")} <select id="report-figure"></select></label>
			<label>${t("Plot")} <select id="report-panel"></select></label>
		</div>
		<article class="report-card">
			<div class="report-intro">
				<h3 id="report-title"></h3><p id="report-note"></p>
				<button type="button" id="report-focus" hidden>${t("Measure the main range")}</button>
			</div>
			<div id="report-live"></div>
			<div class="report-toolbar" id="report-toolbar">
				<button type="button" id="report-zoom">${t("Zoom to selection")}</button>
				<button type="button" id="report-fit">${t("Fit Y axis")}</button>
				<button type="button" id="report-reset">${t("Reset view")}</button>
				<button type="button" id="report-csv">${t("Save view as CSV")}</button>
				<button type="button" id="report-svg">${t("Save plot as SVG")}</button>
			</div>
			<div id="report-grid"></div>
			<section class="report-measure" id="report-measure" hidden aria-live="polite">
				<h4 id="report-measure-title"></h4><div id="report-measure-data"></div>
			</section>
			<div class="report-footer">
				<p id="report-source" class="note"></p>
				<button type="button" id="report-original">${t("Save the report's figure (SVG)")}</button>
			</div>
		</article>
	`;
	const picker = $("report-figure");
	for (const ch of [7, 8]) {
		const group = document.createElement("optgroup");
		group.label = t`Chapter ${ch}`;
		for (const [key, title] of REPORT_CATALOG.filter(([id]) => id.startsWith(ch + ".")))
			group.append(new Option(t`Figure ${key} · ${title}`, key));
		picker.add(group);
	}
	picker.onchange = () => selectReport(picker.value);
	$("report-panel").onchange = (e) => focusReport(Number(e.target.value));
	for (const btn of $("report").querySelectorAll("[data-figure]"))
		btn.onclick = () => selectReport(btn.dataset.figure);
	$("report-focus").onclick = showReportFinding;
	$("report-zoom").onclick = () => {
		const s = reportView.active;
		if (s?.selection && reportRange(s, ...s.selection)) reportRenderPanel(s);
	};
	$("report-fit").onclick = () => {
		const s = reportView.active;
		if (!s) return;
		reportFitY(s);
		reportRenderPanel(s);
	};
	$("report-reset").onclick = () => {
		for (const s of reportView.states) resetReportRange(s);
		if (reportView.active) updateReportMeasure(reportView.active);
	};
	$("report-original").onclick = () => downloadReportSvg(REPORT[reportView.key].svg,
		`Figure_${reportView.key}_report.svg`);
	$("report-svg").onclick = saveReportSvg;
	$("report-csv").onclick = saveReportCsv;
}

function drawReport() {
	if (!reportView.key) selectReport("7.13");
	else for (const s of reportView.states) reportRenderPanel(s);
}

function selectReport(key) {
	if (!Object.hasOwn(REPORT, key) || key === reportView.key) return;
	const [, title, note, focus] = REPORT_CATALOG.find(([id]) => id === key);
	reportView.key = key;
	reportView.live = null;
	reportView.base = REPORT[key].panels.map(unpackReportPanel);
	$("report-figure").value = key;
	$("report-title").textContent = t`Figure ${key} · ${title}`;
	$("report-note").textContent = note;
	$("report-focus").hidden = focus === undefined;
	$("report-source").textContent = key === "7.1"
		? t("Choose a step to open an example.")
		: t("S01 data with the report's settings. The plots are drawn from the numbers in this page.");
	history.replaceState(null, "", `#report-${key}`);
	$("report-original").hidden = !REPORT[key].svg;
	buildReportSettings();
	const defaultPanel = key === "7.13" ? 2 : -1;
	setReportModels(reportView.base, defaultPanel);
	if (key === "7.13") showReportFinding();
}

function setReportModels(models, focus) {
	reportView.models = models;
	const picker = $("report-panel");
	picker.replaceChildren(new Option(t("Whole figure"), "-1"));
	models.forEach((p, i) => picker.add(new Option(`${i + 1} · ${p.title || p.ylabel || t("Plot")}`, i)));
	picker.disabled = models.length < 2;
	$("report-toolbar").hidden = !models.length;
	focusReport(focus >= models.length ? -1 : focus);
}

function buildReportSettings() {
	const host = $("report-live");
	host.replaceChildren();
	const s = reportInitialSettings(reportView.key);
	if (!s) return;
	const config = REPORT_LIVE[reportView.key];
	const isNoise = config.startsWith("noise");
	const isErp = ["erp", "trials", "averages"].includes(config);
	const channels = ["Cz", "Oz"].includes(s.channel) ? ["Cz", "Oz"] : ["O1"];
	host.innerHTML = `<details class="report-live-settings" open>
		<summary>${t("Recalculate from the EDF recording")}</summary>
		<form>
			<label>${t("Channel")} <select name="channel">${channels.map((c) =>
				`<option ${c === s.channel ? "selected" : ""}>${c}</option>`).join("")}</select></label>
			<label class="rp-check"><input type="checkbox" name="reference" checked> ${t("Linked-ear reference")}</label>
			<label class="rp-check"><input type="checkbox" name="notch" checked> ${t("50 Hz notch")}</label>
			<label>${t("Band from (Hz)")} <input name="lo" type="number" step="0.1" min="0.1" max="30" value="${s.lo}" required></label>
			<label>${t("to (Hz)")} <input name="hi" type="number" step="0.1" min="1" max="100" value="${s.hi}" required></label>
			${isNoise ? "" : `<label>${t("Drop above (µV peak-to-peak)")} <input name="reject" type="number" min="20" max="400" value="${s.reject}" required></label>`}
			${isErp ? `<label>${t("Shift the tone times (ms)")} <input name="shift" type="number" value="0" min="-500" max="500" step="1" required></label>` : ""}
			${config === "averages" ? `<label>${t("Number of targets")} <input name="count" type="number" value="${s.count}" min="1" max="34" required></label>` : ""}
			${config === "math" || config === "blocks" ? `<label class="rp-check"><input type="checkbox" name="trim"> ${t("Leave out the last 4 s of each calculation")}</label>` : ""}
			<button type="submit">${t("Apply")}</button>
			<button type="reset">${t("Reset")}</button>
		</form>
		<p class="note" data-live-result role="status">${isErp ? t("Try shifting the tone times by 300 ms and compare the difference in the P300 window.") : t("Change a setting, then press Apply to recalculate from the raw signal.")}</p>
	</details>`;
	const form = host.querySelector("form");
	const status = host.querySelector("[data-live-result]");
	form.onsubmit = (event) => {
		event.preventDefault();
		const data = new FormData(form);
		const config = { ...s, channel: data.get("channel"), reference: data.has("reference"),
			notch: data.has("notch"), trim: data.has("trim") };
		for (const field of ["lo", "hi", "reject", "shift", "count"]) {
			if (data.has(field)) config[field] = Number(data.get(field));
		}
		if (config.hi <= config.lo + .4) {
			status.textContent = t("The upper limit must be at least 0.5 Hz above the lower limit.");
			return;
		}
		const { models, result } = reportRecompute(reportView.key, reportView.base, config);
		const previous = reportView.active?.selection;
		reportView.live = config;
		setReportModels(models, reportView.panel);
		if (previous && reportView.active) selectReportRegion(reportView.active, ...previous);
		status.textContent = result;
		$("report-source").textContent = t("Recalculated from the EDF samples in this page. The saved report figure still has the report's settings.");
	};
	form.onreset = () => {
		reportView.live = null;
		setReportModels(reportView.base, reportView.panel);
		status.textContent = t("Back to the numbers in the report.");
		$("report-source").textContent = t("S01 data with the report's settings.");
	};
}

function focusReport(index) {
	reportView.panel = index;
	$("report-panel").value = index;
	const host = $("report-grid");
	host.after($("report-measure"));
	host.replaceChildren();
	host.className = index === -1 && reportView.models.length > 1 ? "rp-grid" : "rp-grid rp-single";
	reportView.states = [];
	reportView.active = null;
	$("report-measure").hidden = true;
	if (!reportView.models.length) {
		host.innerHTML = `<div class="rp-diagram">
			<button type="button" data-goto="7.2">${t("1. Read EDF+D and align the clocks")}</button>
			<button type="button" data-goto="7.4">${t("2. Reference and filter")}</button>
			<button type="button" data-goto="7.7">${t("3. Check windows for artefacts")}</button>
			<button type="button" data-goto="7.13">${t("4. Calculate spectra and band power")}</button>
			<button type="button" data-goto="7.14">${t("5. Cut epochs around the tones and average")}</button>
		</div>`;
		for (const b of host.querySelectorAll("[data-goto]")) b.onclick = () => selectReport(b.dataset.goto);
		return;
	}
	reportView.models.forEach((model, i) => {
		if (index >= 0 && i !== index) return;
		reportView.states.push(createReportPanel(host, model, i));
	});
	activateReportPanel(reportView.states[0]);
}

function createReportPanel(host, model, index) {
	const card = document.createElement("div");
	card.className = "rp-panel";
	const title = model.title || model.ylabel || t`Plot ${index + 1}`;
	card.innerHTML = `
		<div class="rp-panel-head"><h4>${reportAttr(title)}</h4>
			${reportView.panel < 0 && reportView.models.length > 1 ? `<button type="button" data-isolate>${t("Open alone")}</button>` : ""}
		</div>
		<div class="rp-legend" aria-label="${t("Show or hide lines")}"></div>
		<div class="rp-domains">
			<label>${t("X from")} <input type="number" step="any" data-domain="from"></label>
			<label>${t("to")} <input type="number" step="any" data-domain="to"></label>
			<button type="button" data-select-range>${t("Measure range")}</button>
		</div>
		<div class="rp-stage"><svg class="rp-svg" xmlns="http://www.w3.org/2000/svg" role="img"
			aria-label="${reportAttr(title)}" tabindex="0"></svg></div>
		<div class="rp-cursor" aria-live="off" data-hint="${t("Point to read · Drag to select · Shift + drag to move")}"></div>
		${model.heatmaps.length ? `<div class="rp-slice" hidden><h4>${t("Slice through the selected cell")}</h4><div data-slice-plot></div><button type="button" data-slice-csv>${t("Save slice as CSV")}</button></div>` : ""}
	`;
	host.append(card);
	const state = {
		card, model, index, id: `p${index}`, svg: card.querySelector("svg"),
		xrange: [...model.xlim], yrange: [...model.ylim], hidden: new Set(),
		selection: null, cursor: null, pinned: false,
	};
	const groups = new Map();
	for (const [i, s] of model.series.entries()) {
		// For clustered columns, the legend controls a full category across all bins.
		const label = s.kind === "bar" && s.label.includes(" · ") ? s.label.split(" · ")[0] : s.label;
		if (!groups.has(label)) groups.set(label, { color: s.color, ids: [] });
		groups.get(label).ids.push(i);
	}
	const legend = card.querySelector(".rp-legend");
	for (const [label, { ids, color }] of groups) {
		const b = document.createElement("button");
		b.type = "button";
		b.style.setProperty("--trace-color", color);
		b.setAttribute("aria-pressed", "true");
		b.textContent = label;
		b.addEventListener("click", () => {
			const shown = b.getAttribute("aria-pressed") === "true";
			for (const i of ids) {
				if (shown) state.hidden.add(i);
				else state.hidden.delete(i);
			}
			b.setAttribute("aria-pressed", String(!shown));
			activateReportPanel(state);
			reportRenderPanel(state);
			if (state.cursor) updateReportCursor(state);
		});
		legend.append(b);
	}
	if (card.querySelector("[data-isolate]")) card.querySelector("[data-isolate]").onclick = () => focusReport(index);
	card.querySelector("[data-select-range]").onclick = () => {
		const from = card.querySelector('[data-domain="from"]');
		const to = card.querySelector('[data-domain="to"]');
		if (!from.value || !to.value || !selectReportRegion(state, from.valueAsNumber, to.valueAsNumber)) {
			card.querySelector(".rp-cursor").textContent = t("Choose two different values inside the X axis.");
		}
	};
	for (const field of card.querySelectorAll("[data-domain]")) field.onkeydown = (e) => {
		if (e.key === "Enter") card.querySelector("[data-select-range]").click();
	};
	setReportDomainInputs(state);
	reportRenderPanel(state);
	wireReportPanel(state);
	return state;
}

function activateReportPanel(state) {
	reportView.active = state;
	for (const p of reportView.states) p.card.classList.toggle("rp-active", p === state);
	$("report-zoom").disabled = !state.selection;
	$("report-fit").disabled = !state.model.series.length;
	state.card.append($("report-measure"));
	updateReportMeasure(state);
}

function setReportDomainInputs(state) {
	const [from, to] = state.selection || state.xrange;
	const display = (v) => Math.abs(v - Math.round(v)) < 1e-4 ? Math.round(v) : Number(v.toPrecision(6));
	state.card.querySelector('[data-domain="from"]').value = display(from);
	state.card.querySelector('[data-domain="to"]').value = display(to);
}

function selectReportRegion(state, from, to) {
	const lower = Math.max(state.model.xlim[0], Math.min(from, to));
	const upper = Math.min(state.model.xlim[1], Math.max(from, to));
	if (!(upper > lower)) return false;
	state.selection = [lower, upper];
	setReportDomainInputs(state);
	reportDrawOverlay(state);
	activateReportPanel(state);
	return true;
}

function resetReportRange(state) {
	state.selection = null;
	state.cursor = null;
	state.pinned = false;
	state.xrange = [...state.model.xlim];
	state.yrange = [...state.model.ylim];
	setReportDomainInputs(state);
	state.card.querySelector(".rp-cursor").replaceChildren();
	$("report-zoom").disabled = true;
	reportRenderPanel(state);
}

function showReportFinding() {
	const [, , , index, x] = REPORT_CATALOG.find(([id]) => id === reportView.key);
	if (index >= reportView.models.length) return;
	if (reportView.panel !== index) focusReport(index);
	const state = reportView.active;
	const y = reportCoordinate(.5, state.yrange, state.model.ylog);
	state.cursor = { x, y };
	state.pinned = true;
	const zone = REPORT_ZONES[reportView.key];
	if (zone) selectReportRegion(state, ...zone);
	updateReportCursor(state);
}

function wireReportPanel(state) {
	const svg = state.svg;
	function point(e) {
		const p = new DOMPoint(e.clientX, e.clientY).matrixTransform(svg.getScreenCTM().inverse());
		const { pad, innerHeight: h, innerWidth: w } = state.scale;
		const x = Math.max(pad.l, Math.min(pad.l + w, p.x));
		return { screenX: p.x, x: state.toX(x), y: state.toY(p.y),
			inside: p.x === x && p.y >= pad.t && p.y <= pad.t + h };
	}
	svg.onpointerdown = (e) => {
		if (e.button !== 0) return;
		const p = point(e);
		if (!p.inside) return;
		e.preventDefault();
		svg.focus({ preventScroll: true });
		activateReportPanel(state);
		svg.setPointerCapture(e.pointerId);
		state.drag = { mode: e.shiftKey ? "pan" : "select", start: p,
			range: [...state.xrange], bounds: [p.x, p.x], moved: false };
	};
	svg.onpointermove = (e) => {
		const p = point(e);
		const d = state.drag;
		if (d) {
			d.moved ||= Math.abs(p.screenX - d.start.screenX) > 4;
			if (d.mode === "select") {
				d.bounds[1] = p.x;
				reportDrawOverlay(state);
			} else if (d.moved) {
				reportPan(state, (d.start.screenX - p.screenX) / state.scale.innerWidth, d.range);
			}
			return;
		}
		if (p.inside && !state.pinned) {
			state.cursor = p;
			updateReportCursor(state);
		}
	};
	svg.onpointerup = (e) => {
		const d = state.drag;
		if (!d) return;
		state.drag = null;
		const p = point(e);
		if (d.moved && d.mode === "select") selectReportRegion(state, d.start.x, p.x);
		else if (!d.moved) {
			state.pinned = true;
			state.cursor = p;
			updateReportCursor(state);
			if (state.model.heatmaps.length) showReportSlice(state);
		}
		reportDrawOverlay(state);
	};
	svg.onpointercancel = () => { state.drag = null; reportDrawOverlay(state); };
	svg.onpointerleave = () => {
		if (!state.pinned && !state.drag) {
			state.cursor = null;
			updateReportCursor(state);
		}
	};
	svg.addEventListener("wheel", (e) => {
		const p = point(e);
		if (!p.inside || !(e.ctrlKey || e.metaKey)) return;
		e.preventDefault();
		const fraction = reportFraction(p.x, state.xrange, state.model.xlog);
		const f = e.deltaY > 0 ? 1.26 : .8;
		const next = [fraction - fraction * f, fraction + (1 - fraction) * f]
			.map((n) => reportCoordinate(n, state.xrange, state.model.xlog));
		if (reportRange(state, ...next)) {
			activateReportPanel(state);
			if (!state.selection) setReportDomainInputs(state);
			reportRenderPanel(state);
		}
	}, { passive: false });
	svg.onkeydown = (e) => {
		if (e.key === "Escape") {
			resetReportRange(state);
			activateReportPanel(state);
		} else if (e.key === "ArrowLeft" || e.key === "ArrowRight") {
			e.preventDefault();
			reportPan(state, e.key === "ArrowLeft" ? -.1 : .1);
		}
	};
}

function reportPan(state, distance, range = state.xrange) {
	const next = [distance, distance + 1].map((f) => reportCoordinate(f, range, state.model.xlog));
	if (reportRange(state, ...next)) {
		if (!state.selection) setReportDomainInputs(state);
		reportRenderPanel(state);
	}
}

function reportHeatCell(state) {
	if (!state.cursor) return null;
	for (const heat of state.model.heatmaps) {
		const col = reportBin(heat.x, state.cursor.x);
		const row = reportBin(heat.y, state.cursor.y);
		if (col >= 0 && row >= 0)
			return { heat, col, row, value: heat.z[row * (heat.x.length - 1) + col] };
	}
	return null;
}

function updateReportCursor(state) {
	const host = state.card.querySelector(".rp-cursor");
	if (!state.cursor) {
		host.replaceChildren();
		reportDrawOverlay(state);
		return;
	}
	const { x, y } = state.cursor;
	const lines = [`${state.model.xlabel || "X"} · ${reportNum(x)}`];
	const cell = reportHeatCell(state);
	if (cell) {
		lines.push(`${state.model.ylabel || "Y"} · ${reportNum(y)}`,
			`${cell.heat.label} · ${reportNum(cell.value)}`);
	}
	state.model.series.forEach((s, i) => {
		if (state.hidden.has(i)) return;
		const j = reportClosest(s, x, y, state.scale);
		if (j >= 0) lines.push(`${s.label} · ${reportNum(s.y[j])}`);
	});
	host.replaceChildren(...lines.map((line) => {
		const span = document.createElement("span");
		span.textContent = line;
		return span;
	}));
	reportDrawOverlay(state);
}

function reportSlice(state, mode) {
	const cell = reportHeatCell(state);
	if (!cell) return null;
	const { heat, col, row } = cell;
	const n = heat.x.length - 1;
	const center = (edges, i) => (edges[i] + edges[i + 1]) / 2;
	if (mode === "row") return {
		x: Array.from({ length: n }, (_, i) => center(heat.x, i)),
		y: Array.from(heat.z.subarray(row * n, (row + 1) * n)),
		label: t`At ${state.model.ylabel || "Y"} = ${reportNum(center(heat.y, row))}`,
		xlabel: state.model.xlabel,
		ylabel: heat.label,
	};
	const pairs = Array.from({ length: heat.y.length - 1 }, (_, i) =>
		[center(heat.y, i), heat.z[i * n + col]]).sort((a, b) => a[0] - b[0]);
	return { x: pairs.map((p) => p[0]), y: pairs.map((p) => p[1]),
		label: t`At ${state.model.xlabel || "X"} = ${reportNum(center(heat.x, col))}`,
		xlabel: state.model.ylabel, ylabel: heat.label };
}

function showReportSlice(state) {
	if (!reportHeatCell(state)) return;
	const host = state.card.querySelector(".rp-slice");
	host.hidden = false;
	host.querySelector("h4").textContent = reportView.key === "7.16" ? t("Waveform of the selected trial") : t("Slice through the selected cell");
	const mode = reportView.key === "7.16" ? "row" : "column";
	const slice = reportSlice(state, mode);
	const box = host.querySelector("[data-slice-plot]");
	box.replaceChildren();
	const caption = document.createElement("p");
	caption.className = "note";
	caption.textContent = slice.label;
	box.append(caption);
	const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
	svg.classList.add("rp-svg");
	box.append(svg);
	const model = unpackReportPanel({
		xlim: [slice.x[0], slice.x.at(-1)], ylim: [-1, 1], xlabel: slice.xlabel, ylabel: slice.ylabel,
		series: [reportLine(slice.label, slice.x, slice.y, REPORT_COLORS[0])],
	});
	const profile = { model, svg, xrange: model.xlim, yrange: model.ylim, hidden: new Set(), id: `slice-${state.index}` };
	reportFitY(profile);
	reportRenderPanel(profile);
	host.querySelector("[data-slice-csv]").onclick = () =>
		saveCsv(`Figure_${reportView.key}_slice.csv`, [slice.label, slice.xlabel, slice.ylabel],
			["x", "value"], slice.x.map((v, i) => [v, Number.isFinite(slice.y[i]) ? slice.y[i] : null]));
}

function reportStats(s, from, to, isSpectrum) {
	let n = 0, total = 0, sq = 0, lo = Infinity, hi = -Infinity, peakX = NaN, area = 0;
	let lastX = NaN, lastY = NaN;
	for (let i = 0; i < s.x.length; i++) {
		const x = s.x[i], y = s.y[i];
		if (x < from || x > to || !Number.isFinite(x) || !Number.isFinite(y)) {
			lastX = NaN;
			continue;
		}
		n++;
		total += y;
		sq += y * y;
		lo = Math.min(lo, y);
		if (y > hi) { hi = y; peakX = x; }
		if (isSpectrum && s.kind === "line" && x > lastX) area += (x - lastX) * (y + lastY) / 2;
		lastX = x;
		lastY = y;
	}
	return { n, avg: n ? total / n : NaN, rms: n ? Math.sqrt(sq / n) : NaN,
		lo, hi, peakX, area: isSpectrum && n > 1 ? area : NaN };
}

function updateReportMeasure(state) {
	const box = $("report-measure");
	box.hidden = !state.selection;
	if (!state.selection) return;
	const [from, to] = state.selection;
	const model = state.model;
	const linearPSD = model.ylabel.includes("µV²/Hz") && !model.ylabel.includes("dB");
	const voltage = /^µV(?:$|[ (,])|\(µV\)$/.test(model.ylabel);
	const xLabel = model.xlabel || "X";
	$("report-measure-title").textContent = t`Selected range · ${reportNum(from)} to ${reportNum(to)}`;
	const rows = model.series.flatMap((s, i) => {
		if (state.hidden.has(i)) return [];
		const v = reportStats(s, from, to, linearPSD);
		if (!v.n) return [];
		return [[s.label, v.n, v.avg, v.lo, v.hi, v.peakX, ...(linearPSD ? [v.area] : voltage ? [v.rms] : [])]];
	});
	const heat = model.heatmaps.filter(Boolean);
	const heatRows = [];
	for (const m of heat) {
		const w = m.x.length - 1;
		let n = 0, total = 0, min = Infinity, max = -Infinity;
		for (let c = 0; c < w; c++) {
			const x = (m.x[c] + m.x[c + 1]) / 2;
			if (x < from || x > to) continue;
			for (let r = 0; r < m.y.length - 1; r++) {
				const v = m.z[r * w + c];
				if (!Number.isFinite(v)) continue;
				n++;
				total += v;
				min = Math.min(min, v);
				max = Math.max(max, v);
			}
		}
		if (n) heatRows.push([m.label, n, total / n, min, max]);
	}
	const host = $("report-measure-data");
	const safeRows = (data) => data.map((row) => row.map((v) => typeof v === "number" ? reportNum(v) : reportAttr(v)));
	host.innerHTML =
		(rows.length ? table([t("Line"), t("Points"), t("Mean"), t("Lowest"), t("Highest"), t`Highest at: ${reportAttr(xLabel)}`,
			...(linearPSD ? [t("Power in range (µV²)")] : voltage ? ["RMS (µV)"] : [])], safeRows(rows)) : "") +
		(heatRows.length ? table([t("Colour map"), t("Cells"), t("Mean"), t("Lowest"), t("Highest")], safeRows(heatRows)) : "");
	if (!rows.length && !heatRows.length) host.textContent = t("The shown lines have no samples in this range.");
}

function downloadReportSvg(svg, name) {
	const link = document.createElement("a");
	link.href = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
	link.download = name;
	link.click();
	setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}

function saveReportSvg() {
	if (!reportView.states.length) return;
	const width = 900;
	const blocks = [];
	let height = 36;
	for (const s of reportView.states) {
		const view = s.svg.cloneNode(true);
		const h = width * s.scale.H / s.scale.W;
		blocks.push(`<text x="14" y="${height}" font-family="Segoe UI, Arial" font-size="14">${reportAttr(s.model.title || s.model.ylabel)}</text>`);
		height += 8;
		const labels = [...new Set(s.model.series.filter((_, i) => !s.hidden.has(i))
			.map((line) => line.kind === "bar" ? line.label.split(" · ")[0] : line.label))];
		const rows = [""];
		for (const label of labels) {
			const i = rows.length - 1;
			if (!rows[i] || rows[i].length + label.length < 115)
				rows[i] += (rows[i] ? "  ·  " : "") + label;
			else rows.push(label);
		}
		for (const label of rows.filter(Boolean)) {
			height += 14;
			blocks.push(`<text x="14" y="${height - 3}" fill="#30465b" font-family="Segoe UI, Arial" font-size="11">${reportAttr(label)}</text>`);
		}
		view.setAttribute("x", 0);
		view.setAttribute("y", height);
		view.setAttribute("width", width);
		view.setAttribute("height", h);
		blocks.push(new XMLSerializer().serializeToString(view));
		height += h + 22;
	}
	const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}"><rect width="100%" height="100%" fill="white"/><text x="14" y="19" font-family="Segoe UI, Arial" font-size="15">${t`Figure ${reportView.key}`}</text>${blocks.join("")}</svg>`;
	downloadReportSvg(svg, `Figure_${reportView.key}_view.svg`);
}

function saveReportCsv() {
	const rows = [];
	const notes = ["S01", t`Figure ${reportView.key}`];
	if (reportView.live) notes.push(t`Recalculated with ${JSON.stringify(reportView.live)}`);
	const active = reportView.active;
	const states = active?.selection ? [active] : reportView.states;
	for (const s of states) {
		const [from, to] = s.selection || s.xrange;
		notes.push(t`Plot ${s.index + 1} · X from ${from} to ${to}`);
		const model = s.model;
		for (const [i, series] of model.series.entries()) {
			if (s.hidden.has(i)) continue;
			for (let j = 0; j < series.x.length; j++) {
				const x = series.x[j], y = series.y[j];
				if (!(x >= from && x <= to && Number.isFinite(y))) continue;
				rows.push([s.index + 1, model.title, series.label, series.kind, model.xlabel, x, model.ylabel, y, null]);
			}
		}
		for (const m of model.heatmaps) {
			const w = m.x.length - 1;
			for (let r = 0; r < m.y.length - 1; r++) {
				for (let c = 0; c < w; c++) {
					const x = (m.x[c] + m.x[c + 1]) / 2;
					const z = m.z[r * w + c];
					if (!(x >= from && x <= to && Number.isFinite(z))) continue;
					rows.push([s.index + 1, model.title, m.label, "heatmap", model.xlabel, x,
						model.ylabel, (m.y[r] + m.y[r + 1]) / 2, z]);
				}
			}
		}
	}
	saveCsv(`Figure_${reportView.key}_view.csv`, notes,
		["panel", "title", "series", "kind", "x_label", "x", "y_label", "y", "z"], rows);
}
