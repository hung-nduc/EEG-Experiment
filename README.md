# EEG lab experiments

Data and code of three EEG experiments with one subject (S01), recorded on a Natus system at 256 Hz:

1. **Eyes open / closed:** the alpha rhythm at O1.
2. **Auditory oddball:** the P300 at Cz.
3. **Collatz arithmetic, eyes closed:** alpha during mental calculation at Oz and Cz.

| Folder | Content |
|---|---|
| `02_raw_data` | EEG recordings (EDF+, name removed) and stimulus logs |
| `03_results` | Processed data (signals, epochs, spectra, band power), tables and charts |
| `04_source_code` | Stimulus pages and Python analysis; its README explains each step, and `analysis/README.md` is the detailed code guide |
| `09_web_app` | `EEG_Explorer.html`: offline app (English / Vietnamese) to load, explore, process and export EEG data, with interactive result figures. `giaithichhinhanh.html` explains the figures in Vietnamese |

## Run

Open `09_web_app/EEG_Explorer.html` with a double-click, or repeat the Python analysis:

```powershell
uv sync
```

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

## Privacy

The recordings are identified only as S01, and the recording dates are replaced by 1 January 1985. The times of day are real. Keep this repository private unless the subject has agreed to publication. Never add original Natus exports: their headers hold the subject's name and the recording date.
