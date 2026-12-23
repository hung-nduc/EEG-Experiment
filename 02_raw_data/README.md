# Raw data

Files exactly as exported by the Natus software (EDF+D) and the stimulus laptop (CSV), unchanged. A fourth EDF in the lab folder was a byte-for-byte copy of `experiment_1.edf` and is not included.

| Folder | File | Content |
|---|---|---|
| `exp1_eyes_open_closed` | `experiment_1.edf` | Experiment 1, eyes open / closed; O1, A1, A2 connected |
| `exp2_auditory_oddball` | `part1.edf` | Experiment 2, auditory oddball; Cz, Oz, A1, A2 connected |
| `exp2_auditory_oddball` | `p300_events.csv` | Oddball event log: every tone and key press, laptop clock |
| `exp3_collatz_arithmetic` | `exp3_collatz_arithmetic.edf` | Experiment 3, Collatz mental arithmetic; Cz, Oz, A1, A2 connected |
| `exp3_collatz_arithmetic` | `G_S01_exp2-math_run1.csv` | Collatz task log: beeps, start numbers, answers, laptop clock |

The EDF files are discontinuous (recording paused and resumed); read them with each record's own time stamp (`04_source_code/analysis/edfd.py`). Only the channels listed above carry EEG; every other EEG input was not connected. The files are unchanged except for anonymisation: the patient field of each EDF header (bytes 8–88), which held the subject's name, now reads `S01 M X X` (subject code, sex, unknown birth date, no name), and the experiment 3 file, originally named after the subject, was renamed. No other byte differs from the files the Natus software exported.

The recording dates were removed: every date reads 1 January 1985, the placeholder for anonymised EDF files. The times of day are real, because the analysis needs them to align the stimulus logs with the EEG.
