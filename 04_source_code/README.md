# Source code and implementation steps

## Contents

| File | What it does |
|---|---|
| `stimulus/auditory_oddball.html` | Experiment 2 stimulus page (originally `code #2.html`). Plays 1 kHz standard and 2 kHz target beeps with a random 1.0–1.3 s spacing, records key presses, and exports the event log as CSV/JSON. Open it in a browser; it needs no server. |
| `stimulus/collatz_task_RECONSTRUCTED.html` | Experiment 3 task page, **reconstructed after the experiment** (see below). Runs the eyes-closed Collatz protocol, speaks the start number, takes the operator's entry of the spoken answer, scores it against the Collatz sequence and exports the event log in the same CSV format as the original. |
| `analysis/edfd.py` | Reads Natus EDF+D files record by record, with the true start time of each 1-s record |
| `analysis/eeg_analysis.py` | Main analysis of the three experiments: filtering, clock alignment, spectra, ERPs, statistics and result figures |
| `analysis/noise_analysis.py` | Signal-quality analysis: mains interference, drift, artefact screen, signal-to-noise, speech artefact |
| `analysis/export_processed.py` | Writes the processed EEG data as CSV files into `03_results/processed_data` |
| `analysis/compare_states.py` | Compares every state, band and channel; writes the tables and charts of `03_results` |
| `analysis/signal_exercises.py` | Signal processing exercises (report chapter 8): peaks, convolution, features, synchronized averaging, PSD in dB, 50 Hz filters, ICA, wavelets |

**About the Collatz page.** The page actually used in the experiment was not kept; only its event log survives. `collatz_task_RECONSTRUCTED.html` was rebuilt from that log: same segments and durations (instructions 7 s, SYNC beep 4 s, close-eyes prompt 5 s, settle 30 s, rest 20 ± 2 s, alert 4 s, calculation 15 s, answer window 4 s, final rest 20 s, end 4 s), same scoring text and same CSV format, and the same fixed start numbers (313, 171, 243) as defaults, checked by scoring the three recorded answers (it reproduces the original verdicts exactly) and by a short test run. As in the experiment, the start number is read out by a machine voice (the browser's speech synthesis), since the subject's eyes are closed. One detail is an assumption not recorded in the log: the beep frequencies. If the original page is found, it should replace this one.

## Requirements

Python 3.11 or later with NumPy, SciPy, pandas, Matplotlib, openpyxl, scikit-learn and PyWavelets. No EEG toolbox is needed.

```powershell
uv sync
```

## How to run

From the repository root (the scripts find the raw files in `02_raw_data` by themselves):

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

The first two write `results.json`, `noise_results.json`, `exp3_block_bandpower.csv` and the figures (`figures/`) next to the scripts. The third writes the processed data into `03_results/processed_data`, and the fourth and fifth the tables and charts into `03_results/tables` and `03_results/charts`.

## Implementation steps

Every function has a docstring with its purpose, inputs and units. `analysis/README.md` is the detailed guide to the code: settings, functions, outputs, reference numbers and examples. Appendix D of the report gives the formulas behind the functions.

### Step 1. Read the recordings with their true timing (`edfd.py`)

Natus exports **EDF+D** (discontinuous) files: recording was paused and resumed, and each 1-s data record carries its own start time in the "EDF Annotations" channel. A reader that treats them as continuous (MNE's `read_raw_edf`, for example) joins the pieces end to end, which puts every event after a pause too early (by up to 41.8 s here).

1. Parse the 256-byte header and the per-signal headers (labels, physical/digital ranges, samples per record).
2. Read the data records as 16-bit integers and scale each signal to µV with its gain and offset.
3. From each record's annotation block, take the first time stamp as that record's true start time, and collect the Natus annotations (Eyes Open, Eyes Closed, Start/Stop Recording).

### Step 2. Select channels and re-reference (`LinkedEarRecording` in `eeg_analysis.py`)

1. Keep the connected electrodes: O1 (experiment 1), Cz and Oz (experiments 2 and 3), and A1, A2. All other EEG inputs sit at the amplifier rail (±8711 µV) because they were not connected.
2. Split the data wherever two consecutive records are not exactly 1 s apart: each piece is a continuous segment.
3. Re-reference each scalp channel to linked ears, `x − (A1 + A2)/2`. With the patient ground floating, this cancels most of the 0.5–0.7 mV of common-mode mains interference.

### Step 3. Filter each segment separately (`LinkedEarRecording.get_filtered_signal`)

1. Remove the segment median (offsets differ between segments).
2. 50 Hz IIR notch (Q = 30), applied forward and backward (zero phase).
3. 4th-order Butterworth band-pass, zero phase: 0.5–45 Hz for spectra, 0.3–20 Hz for ERPs, 1–20 Hz for the alignment scan.
4. Segments are filtered one by one and separated by a NaN, so no filter runs across a recording pause.

### Step 4. Align the stimulus logs with the EEG (`analyse_auditory_oddball`, `analyse_collatz`)

No trigger was recorded, so the laptop clock had to be matched to the Natus clock.

1. Bound the offset from the two clocks: the Collatz run must fit inside its recording, which places the oddball run start between 28.5 and 31.3 s of its file.
2. Scan the assumed oddball start from 22 to 38 s in 5-ms steps. At each step, epoch the **standard** tones at Cz (1–20 Hz), average them, and score the average by mean(150–260 ms) − mean(70–140 ms), i.e. P2 minus N1.
3. Take the best-scoring start (30.755 s) and check it: the target-minus-standard difference (not used in the fit) peaks at the same offset, and odd/even split-half averages correlate at r = 0.93.
4. Convert to a laptop-minus-Natus offset (525.51 s) and apply it to the Collatz log, which places its SYNC beep at 10.14 s; confirm with the three sync blinks visible at Cz.

### Step 5. Analyse each experiment

- **Experiment 1 (`analyse_eyes_open_closed`).** Cut the eyes-open and eyes-closed blocks from the Natus markers (1 s after each change), split them into 2-s windows, drop windows over 150 µV peak-to-peak, compute Welch spectra and integrate 8–13 Hz power; compare conditions with a Mann–Whitney test; find the alpha peak and the alpha onset after each eye closure.
- **Experiment 2 (`analyse_auditory_oddball`).** Epoch −199 to +797 ms around every tone (0.3–20 Hz), subtract the pre-tone baseline, reject epochs over 100 µV peak-to-peak, average standards and targets, measure N1, P2 and the target-minus-standard difference, and test the 300–500 ms mean with a Welch t-test and a 10 000-shuffle permutation test.
- **Experiment 3 (`analyse_collatz`).** Cut clean-rest, check-rest and math windows (1–2 s after each beep, answers excluded), compute delta, theta, alpha and beta power in 2-s windows, compare each category with clean rest, compute the per-trial alpha change, and repeat the comparison without the last 4 s of each math block (sensitivity check against speech muscle bursts).

### Step 6. Assess signal quality (`noise_analysis.py`)

1. Spectra of each channel raw, re-referenced and cleaned; 50 Hz and 100 Hz amplitudes; A1 − A2 as a check of the reference pair.
2. DC offset and linear drift per segment.
3. Peak-to-peak screen of every 2-s window, inside and outside the analysed blocks.
4. Alpha peak above a fitted 1/f background; ERP residual noise against the number of trials (sign-alternating average).
5. Speech artefact: 0.5-s RMS envelopes in 1–4, 30–45 and 60–95 Hz around each spoken answer, compared with a null built from quiet stretches.

### Step 7. Export the processed data (`export_processed.py`)

Cleaned continuous signals, aligned event tables, epochs and averaged ERPs, spectra and band-power tables, as CSV with the true EDF time in seconds. `03_results/processed_data/README.md` describes each file.

### Step 8. Compare states and channels (`compare_states.py`)

1. Cut every state of the three experiments into 2-s windows with the same filter and rejection limit, at every connected channel and the ear pair A1 − A2.
2. Compute delta, theta, alpha and beta power for each window; summarise by block and by state.
3. Compare states at the same channel (ratio, % change, Mann–Whitney test) and Oz with Cz in the same state.
4. Compare the oddball response to standards and targets in four time windows at Cz and Oz (Welch t-test).

### Step 9. Signal processing exercises (`signal_exercises.py`)

1. Cut 10-s windows, plot them separately and together, smooth them by convolution and mark the peaks.
2. Detect the SYNC blinks with a band-pass filter, differentiator, squaring and moving-window integrator.
3. Plot every epoch and the average; compute mean, variance, SD, MS and RMS.
4. Average target trials in groups of 6, 8, 12 and 24; compute the SNR and the Euclidean distance.
5. Compute the PSD in dB of each segment and find the dominant rhythm.
6. Compare four ways of removing the 50 Hz interference.
7. Try ICA on the four connected channels and wavelet denoising on single trials; compare FFT, STFT and wavelet transform.
