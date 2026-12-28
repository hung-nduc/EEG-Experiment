# Processed data

Produced by `04_source_code/analysis/export_processed.py` from the files in `02_raw_data`.
Times are seconds from the start of each EDF recording (true time, recording pauses included).
Units: µV for signals, µV² for band power, µV²/Hz for spectra.

| File | Content |
|---|---|
| `exp1_O1_clean_0.5-45Hz.csv` | Exp. 1 continuous O1, linked-ear reference, 50 Hz notch, 0.5-45 Hz; `segment` numbers the pieces between recording pauses |
| `exp1_O1_spectrum_by_condition.csv` | Exp. 1 mean Welch spectrum (2-s windows) for eyes open and eyes closed |
| `exp1_alpha_by_block.csv` | Exp. 1 alpha power, relative alpha and peak frequency per block |
| `exp1_blocks.csv` | Exp. 1 eye-state blocks from the Natus markers and the windows analysed |
| `exp2_Cz_Oz_clean_0.3-20Hz.csv` | Exp. 2 continuous Cz and Oz, linked-ear reference, notch, 0.3-20 Hz |
| `exp2_epochs_-200_800ms.csv` | Exp. 2 single epochs, baseline-corrected, one row per tone and channel; `kept` = passed the 100 µV rejection |
| `exp2_erp_averages.csv` | Exp. 2 averaged ERPs (standard, target, difference) at Cz and Oz |
| `exp2_events_aligned.csv` | Exp. 2 tones and key presses with their aligned EDF time (`edf_time_s`) |
| `exp3_Cz_Oz_clean_0.5-45Hz.csv` | Exp. 3 continuous Cz and Oz, linked-ear reference, notch, 0.5-45 Hz |
| `exp3_Cz_spectrum_by_category.csv` | Exp. 3 mean Welch spectrum at Cz for rest, check and math |
| `exp3_Oz_spectrum_by_category.csv` | Exp. 3 mean Welch spectrum at Oz for rest, check and math |
| `exp3_analysis_blocks.csv` | Exp. 3 rest, check and math windows analysed (from SYNC and in EDF time) |
| `exp3_band_power_by_block.csv` | Exp. 3 delta, theta, alpha, beta power per channel and block |
| `exp3_band_power_summary.csv` | Exp. 3 band power per category with % change from clean rest and Mann-Whitney p |
| `exp3_events_aligned.csv` | Exp. 3 task log with the aligned EDF time of every event |
| `noise_results.json` | Signal-quality results (line noise, drift, artefacts, SNR, speech artefact) |
| `results.json` | All analysis results (alignment, ERP measures, statistics) |
