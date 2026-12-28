# EEG analysis code

Six Python files turn the raw Natus recordings and the stimulus logs into the results, tables and figures of the report. This guide covers how to run them, how they are organised, what each function does, what every setting means, and how to reuse the code.

- For the processing steps in order, see `../README.md`.
- For the formulas behind the functions, see Appendix D of the report.

## Contents

1. [Quick start](#1-quick-start)
2. [The six files](#2-the-six-files)
3. [Input data](#3-input-data)
4. [How the data flow](#4-how-the-data-flow)
5. [Words, units and time axes](#5-words-units-and-time-axes)
6. [Settings](#6-settings)
7. [Function guide](#7-function-guide)
8. [Output files](#8-output-files)
9. [Reference numbers](#9-reference-numbers)
10. [Using the functions in your own script](#10-using-the-functions-in-your-own-script)
11. [Changing the analysis](#11-changing-the-analysis)
12. [Problems and solutions](#12-problems-and-solutions)
13. [Limits](#13-limits)

## 1. Quick start

You need Python 3.11 or later. No EEG toolbox is needed. The code was last tested with Python 3.13.14 and these versions:

| Package | Tested version | Needed by |
|---|---|---|
| NumPy | 2.5.4 | all files |
| SciPy | 1.18.1 | all except `edfd.py` |
| pandas | 2.3.3 | all except `edfd.py` |
| Matplotlib | 3.11.2 | all except `edfd.py` |
| openpyxl | 3.1.5 | `compare_states.py`, `signal_exercises.py` (Excel files) |
| scikit-learn | 1.9.1 | `signal_exercises.py` (ICA) |
| PyWavelets | 1.8.0 | `signal_exercises.py` (wavelets) |

Install them with [uv](https://docs.astral.sh/uv/), from the repository root:

```powershell
uv sync
```

Then run the five programs **in this order**:

```powershell
uv run python 04_source_code/analysis/eeg_analysis.py
```

```powershell
uv run python 04_source_code/analysis/noise_analysis.py
```

```powershell
uv run python 04_source_code/analysis/export_processed.py
```

```powershell
uv run python 04_source_code/analysis/compare_states.py
```

```powershell
uv run python 04_source_code/analysis/signal_exercises.py
```

All five together take about one minute on a laptop. The programs find the raw files by themselves, so the current folder does not matter.

**Running the programs replaces existing results.** They write into `03_results` and next to the scripts without asking. To keep the submitted results, give the last three programs another folder:

```powershell
uv run python 04_source_code/analysis/export_processed.py my_results/processed_data
```

```powershell
uv run python 04_source_code/analysis/compare_states.py my_results
```

```powershell
uv run python 04_source_code/analysis/signal_exercises.py my_results/tables
```

`signal_exercises.py` puts its charts in a `charts` folder beside the table folder you give. The JSON files and the `figures` folder are always written next to the scripts.

## 2. The six files

| File | Purpose | Needs first |
|---|---|---|
| `edfd.py` | Reads EDF+D files with the true time of every record | – |
| `eeg_analysis.py` | Main analysis of the three experiments. Also holds the shared functions | `edfd.py` |
| `noise_analysis.py` | Signal quality: hum, drift, artefacts, signal-to-noise, speech | `results.json` |
| `export_processed.py` | Writes cleaned signals, epochs, spectra and band powers as CSV | `results.json`, `noise_results.json` |
| `compare_states.py` | Compares all states, bands and electrodes with one method | `results.json` |
| `signal_exercises.py` | The signal processing exercises of report Chapter 8 | `results.json` |

`edfd.py` is a module that the others import. It can also describe one recording (sampling rate, pauses, operator marks):

```powershell
uv run python 04_source_code/analysis/edfd.py 02_raw_data/exp1_eyes_open_closed/experiment_1.edf
```

## 3. Input data

`find_raw_file` looks for five files. It searches the lab folder layout first, then the submission folder `02_raw_data`.

| Key in the code | File in `02_raw_data` | Content |
|---|---|---|
| `exp1_edf` | `exp1_eyes_open_closed/*.edf` | Experiment 1 recording, with the operator's marks |
| `exp2_edf` | `exp2_auditory_oddball/*.edf` | Experiment 2 recording |
| `exp2_events` | `exp2_auditory_oddball/p300_events*.csv` | Tones and key presses, laptop clock |
| `exp3_edf` | `exp3_collatz_arithmetic/*.edf` | Experiment 3 recording |
| `exp3_log` | `exp3_collatz_arithmetic/G_S01*.csv` | Collatz task log, laptop clock |

The recordings have 103 channels at 256 Hz, but only these were connected:

| Experiment | Scalp electrodes | Ear electrodes |
|---|---|---|
| 1. Eyes open / closed | O1 | A1, A2 |
| 2. Auditory oddball | Cz, Oz | A1, A2 |
| 3. Collatz arithmetic | Cz, Oz | A1, A2 |

### Why a special EDF reader

The files are **EDF+D**, where D means discontinuous: the operator paused and resumed the recording. Each 1-s record stores its own start time in the channel `EDF Annotations`. A reader that ignores those times joins the pieces and puts every event after a pause too early, by up to 41.8 s in these files. `read_edfd` returns the true start time of every record.

## 4. How the data flow

```text
02_raw_data (EDF+D, CSV logs)
      |
      v
edfd.read_edfd                   true record times, signals in µV
      |
      v
eeg_analysis.LinkedEarRecording  cut at pauses, minus (A1 + A2) / 2
      |
      v
  .get_filtered_signal           median removed, 50 Hz notch, band-pass
      |
      +--> 2-s windows --> Welch spectra --> band power    experiments 1 and 3
      |
      +--> 1-s epochs around tones --> average ERP         experiment 2
      |
      v
results.json --> noise_analysis, export_processed, compare_states, signal_exercises
```

`eeg_analysis.py` runs first because it finds the two event times that the others need: the start of the oddball run and the SYNC beep of experiment 3.

### How the clocks were matched

No trigger was recorded, so the times in the laptop logs had to be placed on the EEG afterwards.

1. `scan_run_start_times` tries every start of the tone sequence from 22 to 38 s in steps of 5 ms. It averages the EEG at Cz after the standard tones and scores the average with `score_n1_p2_complex`: mean of 150–260 ms minus mean of 70–140 ms.
2. The best start is 30.755 s. It lies inside the 28.5–31.3 s that the two computer clocks allow.
3. `calculate_clock_offset` turns it into an offset: the laptop is 525.51 s ahead of the Natus clock.
4. `analyse_collatz` uses the same offset for experiment 3, which was recorded with the same laptop on the same morning. This puts the SYNC beep at 10.14 s.

**What this means for the results:** the N1 falls inside its search window by construction, so absolute ERP latencies cannot be claimed. The report gives the P300 time relative to the N1.

## 5. Words, units and time axes

| Word | Meaning |
|---|---|
| segment | A piece of recording without a pause |
| block | A stretch of time with one condition, for example "Eyes closed #1" |
| window | A 2-s piece of a block; one spectrum is computed per window |
| epoch | 256 samples (1 s) around one tone, from −199 to +797 ms |
| rest | Clean rest: the two rests before the first Collatz trial |
| check | The rests after a trial, kept apart because the subject re-checked answers |
| math | The 15-s calculations, trimmed after the beeps |

Names of variables end in their unit:

| Ending | Unit |
|---|---|
| `_s`, `_ms` | seconds, milliseconds |
| `_hz` | hertz |
| `_uv` | microvolts |
| `_uV2`, `_pct` (tables) | µV² (power), percent |

Three time axes occur. Mixing them up is the easiest mistake to make:

| Time axis | Zero point | Used for |
|---|---|---|
| EDF time | Start of the EDF file, pauses included | All signals, experiment 1 blocks, exported CSV files |
| Run time | Start of the oddball run | Tone onsets in the experiment 2 log |
| SYNC time | SYNC beep of experiment 3 | `COLLATZ_BLOCKS_S` and the Collatz figures |

To change to EDF time, add `results["exp2"]["T0_edf_s"]` to run time, or `results["exp3"]["sync_edf_s"]` to SYNC time.

**Pauses are marked with NaN.** `get_filtered_signal` joins the segments with one NaN between them. `cut_time_window` removes it, and `cut_epochs` leaves out every epoch that contains one.

## 6. Settings

All settings are constants at the top of `eeg_analysis.py`. The other files import them, so a change there applies everywhere.

### Filters and rejection

| Constant | Value | Why |
|---|---|---|
| `SAMPLING_RATE_HZ` | 256 | Set by the amplifier; checked when a file is read |
| `MAINS_FREQUENCY_HZ`, `NOTCH_QUALITY_FACTOR` | 50, 30 | Narrow notch, about 1.7 Hz wide |
| `SPECTRUM_PASS_BAND_HZ` | 0.5–45 | Spectra: keeps delta to beta, removes drift and harmonics |
| `ERP_PASS_BAND_HZ` | 0.3–20 | ERPs: keeps the slow P300, removes muscle activity |
| `ALIGNMENT_PASS_BAND_HZ` | 1–20 | Clock scan: only the faster N1–P2 matters |
| `WINDOW_LENGTH_S` | 2 | Gives a frequency resolution of 0.5 Hz |
| `MAX_WINDOW_PEAK_TO_PEAK_UV` | 150 | High, because eyes-closed alpha alone reaches about 100 µV |
| `MAX_EPOCH_PEAK_TO_PEAK_UV` | 100 | Rejects blinks and movement in ERP epochs |

The band-pass is a 4th-order Butterworth filter. All filters run forward and backward, so they do not shift the signal in time.

### Bands, blocks and statistics

| Constant | Value |
|---|---|
| `FREQUENCY_BANDS_HZ` | delta 1–4, theta 4–8, alpha 8–13, beta 13–30 Hz |
| `EYE_STATE_BLOCKS_S` | The four blocks of experiment 1, trimmed about 1 s after each change |
| `COLLATZ_BLOCKS_S` | rest, check and math blocks, in seconds from the SYNC beep |
| `P300_WINDOW_MS` | 300–500 ms |
| `START_TIMES_TO_TRY_S` | 22 to 38 s in 5-ms steps |
| `NUMBER_OF_SHUFFLES` | 10 000 for the permutation test |
| `SPEECH_MARGIN_S` | 4 s left out before STOP in the sensitivity check |

Every random step has a fixed seed, so repeated runs give the same numbers.

## 7. Function guide

Every function has a docstring with its purpose, inputs, units and result. These tables show where to look.

### `edfd.py`

| Function | What it does |
|---|---|
| `read_edfd` | Main function: record times, signals in µV, sampling rate, marks, unit |
| `read_signal_headers` | Splits the header into label, scaling and samples per record |
| `convert_digital_to_microvolts` | Turns the stored integers into µV |
| `read_record_annotations` | Reads the start time and marks of one record |
| `print_summary` | Describes a file on the command line |

### `eeg_analysis.py`: shared functions

| Task | Functions |
|---|---|
| Load and clean | `find_raw_file`, `LinkedEarRecording`, `apply_notch_and_bandpass` |
| Cut the signal | `cut_time_window`, `split_into_clean_windows` |
| Spectra and power | `calculate_window_spectra`, `integrate_band_power`, `calculate_band_powers_per_window`, `find_peak_frequency` |
| Tone epochs | `load_tone_events`, `cut_epochs`, `cut_clean_tone_epochs`, `calculate_standard_error` |
| Figures | `save_panels`, `shade_time_spans`, `draw_spectrogram` |

### `eeg_analysis.py`: the experiments

| Experiment | Start here | It calls |
|---|---|---|
| 1 | `analyse_eyes_open_closed` | `analyse_eye_state_blocks`, `measure_alpha_rise_latencies`, `draw_eyes_figure` |
| 2 | `analyse_auditory_oddball` | `scan_run_start_times`, `calculate_clock_offset`, `measure_erp`, `calculate_permutation_p_value`, `summarise_behaviour`, `draw_oddball_figure`, `draw_single_trials` |
| 3 | `analyse_collatz` | `measure_collatz_blocks`, `compare_conditions_with_rest`, `calculate_alpha_change_by_trial`, `repeat_without_end_of_math_blocks`, `draw_collatz_figure` |

### `noise_analysis.py`

| Question | Functions |
|---|---|
| How strong are hum, drift and muscle activity? | `describe_channel_noise`, `calculate_band_rms`, `calculate_drift_rate` |
| Where are the artefacts? | `measure_peak_to_peak_per_window`, `count_large_windows` |
| How far does alpha stand out? | `fit_one_over_f_background`, `measure_alpha_peak_above_background` |
| How much noise is left in the ERP? | `calculate_alternating_sign_noise`, `measure_noise_against_trial_count`, `calculate_response_to_baseline_ratio` |
| Does speaking disturb the EEG? | `analyse_speech_artefact`, `measure_answer_bursts`, `measure_quiet_peaks` |

### `compare_states.py`

| Function | What it does |
|---|---|
| `list_all_blocks` | Lists every block of the three experiments with its state |
| `measure_all_blocks` | Band power and spectra of every block and electrode |
| `summarise_states` | Mean, SD, median and share of each band per state |
| `compare_states_at_same_channel` | Ratio, percent change and Mann–Whitney test |
| `compare_oz_with_cz` | Power at Oz divided by power at Cz |
| `compare_erp_windows` | Targets against standards in four time windows |

### `signal_exercises.py`

| Exercise (report section) | Functions |
|---|---|
| Signals, convolution, peaks (8.1) | `smooth_by_convolution`, `analyse_peaks`, `detect_blinks` |
| Epochs (8.2) | `load_tone_epochs_at_cz`, `draw_all_epochs` |
| Features (8.3) | `calculate_features` |
| Synchronized averaging (8.4) | `measure_averaging_quality`, `analyse_averaging` |
| Spectra in dB (8.5) | `find_dominant_rhythms`, `compare_trial_spectrum_with_average` |
| 50 Hz removal (8.6) | `design_line_filters`, `compare_line_filters`, `subtract_fitted_sine` |
| ICA (8.7) | `separate_independent_components`, `remove_line_components`, `analyse_ica` |
| Wavelets and time–frequency (8.8) | `denoise_with_wavelets`, `test_wavelet_denoising`, `calculate_morlet_power`, `measure_time_frequency_resolution` |

### `export_processed.py`

One function per experiment (`export_eyes_experiment`, `export_oddball_experiment`, `export_collatz_experiment`), and `write_readme`, which describes the exported files.

## 8. Output files

| Program | Writes |
|---|---|
| `eeg_analysis.py` | `results.json`, `exp3_block_bandpower.csv`, `figures/exp1_*`, `exp2_*`, `exp3_*` |
| `noise_analysis.py` | `noise_results.json`, `figures/noise_exp*`, `figures/speech_artefact_exp3.png` |
| `export_processed.py` | 15 CSV files, copies of both JSON files and a README in `03_results/processed_data` |
| `compare_states.py` | Tables 1–5 and `EEG_results_tables.xlsx` in `03_results/tables`; four charts and copies of the other figures in `03_results/charts` |
| `signal_exercises.py` | `exercise_results.json`, `figures/ex_*`, tables 6–12 and `Exercise_tables.xlsx`; copies of its figures in `03_results/charts` |

JSON files and figures without a folder in this table are written next to the scripts.

The main entries of `results.json`:

| Entry | Content |
|---|---|
| `exp1.conditions` | Per block: windows kept and rejected, alpha power, alpha share, peak frequency |
| `exp1.alpha_ratio_closed_over_open`, `exp1.mannwhitney_p` | The main result of experiment 1 |
| `exp2.T0_edf_s`, `exp2.laptop_minus_natus_s` | Start of the oddball run and the clock offset |
| `exp2.Cz`, `exp2.Oz` | Trial counts, N1, P2, the 300–500 ms means and both tests |
| `exp2.behaviour` | Hits, false alarms and reaction time |
| `exp3.sync_edf_s`, `exp3.blocks_s_from_sync` | Event times of experiment 3 |
| `exp3.Oz`, `exp3.Cz` | Per band: mean power, change from clean rest and p value |
| `exp3.alpha_change_by_trial` | Alpha change of each trial |
| `exp3.sensitivity_math_without_last_4s` | The same comparison without the end of each calculation |

## 9. Reference numbers

After a run, compare `results.json` with these values:

| Result | Value |
|---|---|
| Alpha at O1, eyes closed / open | 53.78 times, p = 1.0 × 10⁻¹⁰ |
| Alpha power, Eyes closed #1 | 275.56 µV² in 14 windows |
| Start of the oddball run | 30.755 s |
| Laptop clock minus Natus clock | 525.507 s |
| Epochs kept at Cz | 157 standards, 33 targets (6 lost at a pause or edge, 4 rejected) |
| 300–500 ms at Cz | targets 6.43 µV, standards 0.57 µV |
| Tests at Cz | permutation p = 0.0077 (one-sided); Welch t = 2.23, p = 0.032 |
| Reaction time | 563 ± 79 ms, 34 of 34 targets |
| SYNC beep of experiment 3 | 10.136 s |
| Alpha at Cz, Collatz against clean rest | −52.6 % (82.3 to 39.0 µV²) |
| Theta at Cz, Collatz against clean rest | −64.6 % |

The offline web app repeats the main analysis in JavaScript and compares 102 results with this code. 100 agree to better than one part in a million, and the two permutation tests agree within their random error.

## 10. Using the functions in your own script

This example measures alpha power in the first eyes-closed block. Save it in the repository root and run it from there:

```python
import sys

sys.path.insert(0, "04_source_code/analysis")

from eeg_analysis import (
    LinkedEarRecording,
    calculate_band_powers_per_window,
    cut_time_window,
    find_raw_file,
    split_into_clean_windows,
)

recording = LinkedEarRecording(find_raw_file("exp1_edf"), ["O1"])
time_s, o1_uv = recording.get_filtered_signal("O1", 0.5, 45)

block_uv = cut_time_window(time_s, o1_uv, 32.4, 62.1)  # first eyes-closed block
windows, number_rejected = split_into_clean_windows(block_uv)
powers = calculate_band_powers_per_window(windows)
print(f"{len(windows)} windows, alpha {powers['alpha'].mean():.1f} uV^2")
```

It prints `14 windows, alpha 275.6 uV^2`.

Importing `eeg_analysis` does not start the analysis. The other four programs read `results.json` when they are imported, so run `eeg_analysis.py` before importing from them.

## 11. Changing the analysis

| To change | Edit | Then |
|---|---|---|
| A filter, band or rejection limit | The constant in `eeg_analysis.py` | Run all five programs again |
| The blocks of experiment 1 or 3 | `EYE_STATE_BLOCKS_S`, `COLLATZ_BLOCKS_S` | Run all five programs again |
| The electrode | The channel lists in the `analyse_...` functions | Check that the electrode was connected |
| The recording | `RAW_FILE_PATTERNS` and the times listed below | See the list |

For a new recording, these values belong to the old one and must be replaced:

- the operator's marks and blocks: `EYES_CLOSED_MARKS_S`, `SECOND_EYES_OPEN_MARK_S`, `RECORDING_PAUSE_S`, `EYE_STATE_BLOCKS_S`;
- the start times on both clocks: `ODDBALL_EDF_START`, `COLLATZ_EDF_START`, `COLLATZ_LAPTOP_START`;
- the scan range: `START_TIMES_TO_TRY_S`, `START_WINDOW_ALLOWED_BY_CLOCKS_S`;
- the Collatz blocks: `COLLATZ_BLOCKS_S`;
- in `noise_analysis.py`: `ODDBALL_RUN_DURATION_S`, `COLLATZ_RUN_FROM_SYNC_S`, `ANSWER_WINDOWS_S`;
- in `signal_exercises.py`: `EYES_CLOSED_BLOCK_S`, `EYES_CLOSED_MARK_S` and the start times in `EXERCISE_WINDOWS`.

After a change, the numbers in the report and the web app no longer match. Rebuild the web app with `09_web_app/source/build.py`.

## 12. Problems and solutions

| Message or sign | Cause | Solution |
|---|---|---|
| `FileNotFoundError: ... results.json` | `eeg_analysis.py` has not run yet | Run it first |
| `FileNotFoundError: raw file for ... not found` | `02_raw_data` is not beside `04_source_code`, or a file was renamed | Restore the folder layout of section 3 |
| `ModuleNotFoundError: No module named 'pywt'` | The PyWavelets package is imported as `pywt` | Install `PyWavelets` |
| `ModuleNotFoundError: No module named 'sklearn'` | The scikit-learn package is imported as `sklearn` | Install `scikit-learn` |
| `AssertionError` when a file is loaded | The sampling rate is not 256 Hz | Change `SAMPLING_RATE_HZ`; the epoch lengths are in samples and need changing too |
| `PermissionError` for an `.xlsx` file | The workbook is open in Excel | Close it and run again |
| Events after a pause seem shifted | Another EDF reader ignored the pauses | Use `read_edfd` |

## 13. Limits

- **One subject, one or two scalp electrodes.** The p values describe this recording, not people in general.
- **Windows of one block are not independent**, so the Mann–Whitney p values are descriptive.
- **The band comparisons are not corrected for multiple testing.**
- **Event times are estimated.** They are good to about 0.5 s in experiment 3.
- **The early difference between tones:** targets are already 5.9 µV more positive than standards at 70–150 ms, so the P300 may be overestimated. `compare_erp_windows` shows this.
- **Side checks not in the code:** the two independent checks of the clock alignment (including the odd–even correlation) and the signal RMS at the end of the oddball run were calculated separately.
