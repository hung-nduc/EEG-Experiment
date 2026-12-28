"use strict";

// The page is written in English. vi.json holds the Vietnamese for each text.
const LANGUAGE = (() => {
	if (typeof location === "undefined") return "en";
	const asked = new URLSearchParams(location.search).get("lang");
	if (asked === "en" || asked === "vi") return asked;
	try {
		return localStorage.getItem("eeg-language") === "vi" ? "vi" : "en";
	} catch {
		return "en";
	}
})();
const LOCALE = LANGUAGE === "vi" ? "vi-VN" : "en";

// t("Mean") or t`${n} windows`. The key of the second one is "{0} windows".
function t(text, ...values) {
	const key = typeof text === "string" ? text : text.reduce((all, part, i) => `${all}{${i - 1}}${part}`);
	const found = LANGUAGE === "vi" ? (VIETNAMESE.page[key] ?? key) : key;
	return found.replace(/\{(\d)\}/g, (mark, i) => (i in values ? values[i] : mark));
}

// Labels of the report figures: numbers are left out of the key, so a label
// is still found when a rebuild changes its numbers.
function translateLabel(label) {
	if (LANGUAGE !== "vi" || !label) return label;
	const numbers = [];
	const key = label.replace(/\d+(?:\.\d+)?/g, (n) => `{${numbers.push(n.replace(".", ",")) - 1}}`);
	const found = VIETNAMESE.figures[key];
	if (found !== undefined) return found.replace(/\{(\d)\}/g, (_, i) => numbers[i]);
	for (const mark of [" · ", ", "]) {
		if (label.includes(mark)) return label.split(mark).map(translateLabel).join(mark);
	}
	return label;
}

function setLanguage(language) {
	try {
		localStorage.setItem("eeg-language", language);
	} catch {
		// Some browsers keep no settings for local files; the address is enough.
	}
	const address = new URL(location.href);
	address.searchParams.set("lang", language);
	location.replace(address);
}

function translateStaticTexts() {
	document.documentElement.lang = LANGUAGE;
	document.title = t("EEG Explorer · offline EEG analysis");
	for (const el of document.querySelectorAll("[data-t]")) el.textContent = t(el.textContent.trim());
	for (const el of document.querySelectorAll("[data-only]")) el.hidden = el.dataset.only !== LANGUAGE;
	for (const el of document.querySelectorAll("[data-language]")) {
		el.setAttribute("aria-pressed", String(el.dataset.language === LANGUAGE));
		el.addEventListener("click", () => {
			if (el.dataset.language !== LANGUAGE) setLanguage(el.dataset.language);
		});
	}
}
