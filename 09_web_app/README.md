# EEG Explorer (offline web app)

Open `EEG_Explorer.html` with a double-click. It is one file (14 MB): the code, the 33 report figures and the S01 data are inside it, and it needs no internet, server or installation. The buttons at the top right switch between English and Vietnamese. Switching reloads the page, so a file you opened has to be opened again.

`giaithichhinhanh.html` explains each figure in Vietnamese: the data, the calculation steps and how to read the plots.

## What it does

| Guideline item | Where |
|---|---|
| Loading measurement data | **Open a file**: any EDF or EDF+ file (recording pauses included), or a CSV with a `time_s` column and one column per signal in µV. The three lab recordings are already loaded in their own tabs |
| Visualising and exploring | **Report figures**: Figures 7.1–7.21 and 8.1–8.12. Zoom, measure a range, show or hide lines, read a slice of a colour map. **Experiment tabs**: signal viewer, spectra, average responses, alpha over time, band power |
| Basic processing | Reference, 50 Hz (or 60 Hz) notch, band-pass, rejection limit, spectra, band power, averaging, statistics. Figures 7.4–7.6, 7.13–7.17, 7.21 and 8.4–8.6 can be recalculated from the EDF recordings with other settings |
| Exporting results | **Save as CSV** in every experiment tab and in **Open a file**. **Save view as CSV** and **Save plot as SVG** for the report figures. Lines that start with `#` record the settings |

The prompts used to develop the app are in a table at the bottom of the page.

## Try it

1. **Figure 7.13:** the page opens here, with 8–13 Hz measured. Compare the eyes-open and eyes-closed blocks.
2. **Figure 7.14:** set **Shift the tone times** to 300 ms and press **Apply**. The mean difference at Cz changes from +5.86 to −1.34 µV, because the average depends on correct timing.
3. **Figure 7.16:** click a row to see that trial as a waveform.
4. **Open a file:** choose `02_raw_data/exp1_eyes_open_closed/experiment_1.edf`, channel O1, from 32.4 to 62.1 s. Alpha power is 275.6 µV², as in the report.

## Is it correct?

The figures are not copies made by hand: `source/build.py` runs the report's own programs in `04_source_code/analysis` and reads the numbers behind each plot.

The experiment tabs repeat the analysis in JavaScript, starting from the original samples. The tab **Check against Python** compares 102 results with the Python run: 100 agree to better than one part in a million, and the two permutation tests agree within their random shuffling error. The report gives p = 0.008 for the P300 at Cz from 10,000 shuffles; the page uses 100,000 and gives p = 0.006.

## Source

| File | Content |
|---|---|
| `source/dsp.js` | Butterworth and notch filters, zero-phase filtering, FFT, spectra, statistical tests |
| `source/analysis.js` | The three analyses and the comparison with Python |
| `source/files.js` | EDF and CSV reader, CSV export |
| `source/app.js`, `style.css`, `template.html` | The page: controls, charts, tables |
| `source/report.js`, `report_plot.js`, `report_live.js` | The figure tab: choosing and measuring, drawing, recalculating |
| `source/i18n.js`, `vi.json` | Language switch and the Vietnamese texts |
| `source/report_build.py` | Runs the report's programs and collects the 33 figures |
| `source/build.py` | Puts everything into `EEG_Explorer.html` |
| `source/test.js` | Repeats the comparison with Python outside the browser |

To rebuild after a change (about one minute), run this from the folder that holds this README. Python needs NumPy, SciPy, pandas, Matplotlib, PyWavelets, openpyxl and scikit-learn.

```powershell
python source/build.py
```

```powershell
node source/test.js
```
