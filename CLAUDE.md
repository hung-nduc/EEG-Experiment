# EEG lab experiments

Three EEG experiments, uv-managed Python 3.13, and an offline web app.

- Never modify, rename or delete anything in `02_raw_data`.
- **Privacy:** the subject is S01. Never add a name, and never add an EDF file that has not had its patient field and dates cleared. `.gitignore` allows only the three cleared recordings.
- Run the scripts from the repository root with `uv run python 04_source_code/analysis/<name>.py`: `eeg_analysis.py`, then `noise_analysis.py`, `export_processed.py`, `compare_states.py` and `signal_exercises.py`. Never `pip install`.
- The web app is built: edit `09_web_app/source`, run `uv run python 09_web_app/source/build.py`, then `node 09_web_app/source/test.js`, which must report that all results match Python.
- The folder numbers match the course submission, and the scripts rely on them.
