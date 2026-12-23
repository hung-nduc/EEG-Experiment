# EEG Explorer (offline web app)

Open `EEG_Explorer.html` with a double-click. It is one file: the code and the S01 data are inside it, and it needs no internet, server or installation.

## What it does

| Guideline item | Where |
|---|---|
| Loading measurement data | **Open a file**: any EDF or EDF+ file (recording pauses included), or a CSV with a `time_s` column and one column per signal in µV. The three lab recordings are already loaded in their own tabs |
| Visualising and exploring | Signal viewer with zoom (as recorded, after the reference, after the filters), spectra, average responses, alpha over time, band power, file markers. Point at a chart to read its values |
| Basic processing | Reference, 50 Hz (or 60 Hz) notch, band-pass, rejection limit, spectra, band power, averaging, statistics. The controls recompute everything at once |
| Exporting results | **Save as CSV** in every experiment tab and in **Open a file**: cleaned signal, spectra or average responses, results. Lines that start with `#` record the settings |

## Try it

1. **Eyes open / closed:** switch off the linked-ear reference and look at the signal and the dropped windows.
2. **Oddball P300:** move the tone times by 300 ms. The P300 disappears, because the average depends on correct timing.
3. **Open a file:** choose `02_raw_data/exp1_eyes_open_closed/experiment_1.edf`, channel O1, from 32.4 to 62.1 s. Alpha power is 275.6 µV², as in the report.

## Is it correct?

The page repeats the analysis of `eeg_analysis.py` in JavaScript, starting from the original samples. The tab **Check against Python** compares 102 results with the Python run: 100 agree to better than one part in a million, and the two permutation tests agree within their random shuffling error. The report gives p = 0.008 for the P300 at Cz from 10,000 shuffles; the page uses 100,000 and gives p = 0.006.

## Source

| File | Content |
|---|---|
| `source/dsp.js` | Butterworth and notch filters, zero-phase filtering, FFT, spectra, statistical tests |
| `source/analysis.js` | The three analyses and the comparison with Python |
| `source/files.js` | EDF and CSV reader, CSV export |
| `source/app.js`, `style.css`, `template.html` | The page: controls, charts, tables |
| `source/build.py` | Puts the code and the data into `EEG_Explorer.html` |
| `source/test.js` | Repeats the comparison with Python outside the browser |

To rebuild after a change, from the folder that holds `02_raw_data` (Python with NumPy; Node.js for the test):

```powershell
python 09_web_app/source/build.py
```

```powershell
node 09_web_app/source/test.js
```

The app was written with an AI assistant. The prompts are listed in Appendix C of the report.
