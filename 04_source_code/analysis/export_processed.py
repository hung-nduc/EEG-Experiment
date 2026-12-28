"""Export the processed EEG data of the three experiments as CSV files.

    python export_processed.py [OUTPUT_FOLDER]

Run ``eeg_analysis.py`` and ``noise_analysis.py`` first. The output folder is
03_results/processed_data unless another one is given. The script writes the cleaned
signals, the event times, the epochs, the spectra and the band powers, plus a README.md
that describes every file.

Every time column is the true time in the EDF recording: seconds from the start of the
file, recording pauses included.
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eeg_analysis import (
    ANALYSIS_FOLDER,
    EPOCH_TIMES_MS,
    ERP_PASS_BAND_HZ,
    EYE_STATE_BLOCKS_S,
    FREQUENCY_BANDS_HZ,
    MAX_EPOCH_PEAK_TO_PEAK_UV,
    PROJECT_FOLDER,
    SPECTRUM_PASS_BAND_HZ,
    LinkedEarRecording,
    calculate_window_spectra,
    cut_epochs,
    cut_time_window,
    find_raw_file,
    split_into_clean_windows,
)

MAIN_RESULTS = json.loads((ANALYSIS_FOLDER / "results.json").read_text())

FILE_DESCRIPTIONS = {
    "exp1_O1_clean_0.5-45Hz.csv": "Exp. 1 continuous O1, linked-ear reference, 50 Hz notch, 0.5-45 Hz; `segment` numbers the pieces between recording pauses",
    "exp1_O1_spectrum_by_condition.csv": "Exp. 1 mean Welch spectrum (2-s windows) for eyes open and eyes closed",
    "exp1_blocks.csv": "Exp. 1 eye-state blocks from the Natus markers and the windows analysed",
    "exp1_alpha_by_block.csv": "Exp. 1 alpha power, relative alpha and peak frequency per block",
    "exp2_Cz_Oz_clean_0.3-20Hz.csv": "Exp. 2 continuous Cz and Oz, linked-ear reference, notch, 0.3-20 Hz",
    "exp2_events_aligned.csv": "Exp. 2 tones and key presses with their aligned EDF time (`edf_time_s`)",
    "exp2_epochs_-200_800ms.csv": "Exp. 2 single epochs, baseline-corrected, one row per tone and channel; `kept` = passed the 100 µV rejection",
    "exp2_erp_averages.csv": "Exp. 2 averaged ERPs (standard, target, difference) at Cz and Oz",
    "exp3_Cz_Oz_clean_0.5-45Hz.csv": "Exp. 3 continuous Cz and Oz, linked-ear reference, notch, 0.5-45 Hz",
    "exp3_events_aligned.csv": "Exp. 3 task log with the aligned EDF time of every event",
    "exp3_analysis_blocks.csv": "Exp. 3 rest, check and math windows analysed (from SYNC and in EDF time)",
    "exp3_Cz_spectrum_by_category.csv": "Exp. 3 mean Welch spectrum at Cz for rest, check and math",
    "exp3_Oz_spectrum_by_category.csv": "Exp. 3 mean Welch spectrum at Oz for rest, check and math",
    "exp3_band_power_by_block.csv": "Exp. 3 delta, theta, alpha, beta power per channel and block",
    "exp3_band_power_summary.csv": "Exp. 3 band power per category with % change from clean rest and Mann-Whitney p",
    "results.json": "All analysis results (alignment, ERP measures, statistics)",
    "noise_results.json": "Signal-quality results (line noise, drift, artefacts, SNR, speech artefact)",
}


def choose_output_folder():
    """Return the folder given on the command line, or the default results folder."""
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    if (PROJECT_FOLDER.parent / "02_raw_data").exists():  # inside the submission folder
        return PROJECT_FOLDER.parent / "03_results" / "processed_data"
    return PROJECT_FOLDER / "final_submission" / "03_results" / "processed_data"


def build_continuous_table(recording, channels, low_hz, high_hz):
    """Return a table with the cleaned signals, one row per sample.

    The column "segment" numbers the pieces between recording pauses.
    """
    signal_columns = {}
    for channel in channels:
        time_s, signal_uv = recording.get_filtered_signal(channel, low_hz, high_hz)
        signal_columns[f"{channel}_uV"] = signal_uv
    # A NaN marks each pause, so counting the NaNs so far gives the segment number.
    segment_numbers = np.cumsum(np.isnan(time_s)) + 1
    table = pd.DataFrame(
        {"time_s": time_s, "segment": segment_numbers, **signal_columns}
    )
    return table.dropna().reset_index(drop=True)


def build_spectrum_table(time_s, signal_uv, spans_by_condition):
    """Return a table with the mean spectrum of every condition, 0.5-45 Hz.

    Parameters
    ----------
    time_s, signal_uv : numpy.ndarray
        Cleaned signal with its time axis.
    spans_by_condition : dict
        Condition -> list of (start, end) in seconds of the recording.
    """
    mean_spectra = {}
    for condition, spans_s in spans_by_condition.items():
        windows = []
        for start_s, end_s in spans_s:
            kept, _ = split_into_clean_windows(
                cut_time_window(time_s, signal_uv, start_s, end_s)
            )
            windows += kept
        frequencies_hz, spectra = calculate_window_spectra(windows)
        mean_spectra[condition] = spectra.mean(0)
    shown = (frequencies_hz >= 0.5) & (frequencies_hz <= 45)
    return pd.DataFrame(
        {
            "freq_Hz": frequencies_hz[shown],
            **{f"{c}_uV2_per_Hz": s[shown] for c, s in mean_spectra.items()},
        }
    )


def export_eyes_experiment(output_folder):
    """Write the files of experiment 1."""
    recording = LinkedEarRecording(find_raw_file("exp1_edf"), ["O1"])
    build_continuous_table(recording, ["O1"], *SPECTRUM_PASS_BAND_HZ).round(3).to_csv(
        output_folder / "exp1_O1_clean_0.5-45Hz.csv", index=False
    )
    blocks = EYE_STATE_BLOCKS_S
    spans_by_condition = {
        "eyes_open": [blocks["Eyes open #1"], blocks["Eyes open #2"]],
        "eyes_closed": [blocks["Eyes closed #1"], blocks["Eyes closed #2"]],
    }
    time_s, signal_uv = recording.get_filtered_signal("O1", *SPECTRUM_PASS_BAND_HZ)
    build_spectrum_table(time_s, signal_uv, spans_by_condition).round(5).to_csv(
        output_folder / "exp1_O1_spectrum_by_condition.csv", index=False
    )
    # Start and end from the marks in the Natus file, then the part that was analysed
    pd.DataFrame(
        [
            (0.0, 31.42, "eyes_open", *blocks["Eyes open #1"]),
            (31.42, 62.13, "eyes_closed", *blocks["Eyes closed #1"]),
            (112.12, 138.33, "eyes_open", *blocks["Eyes open #2"]),
            (138.33, 168.56, "eyes_closed", *blocks["Eyes closed #2"]),
        ],
        columns=["start_s", "end_s", "condition", "analysed_from_s", "analysed_to_s"],
    ).to_csv(output_folder / "exp1_blocks.csv", index=False)
    pd.DataFrame(MAIN_RESULTS["exp1"]["conditions"]).T.rename_axis("block").to_csv(
        output_folder / "exp1_alpha_by_block.csv"
    )


def export_oddball_experiment(output_folder):
    """Write the files of experiment 2: signals, events, single epochs and averages."""
    recording = LinkedEarRecording(find_raw_file("exp2_edf"), ["Cz", "Oz"])
    build_continuous_table(recording, ["Cz", "Oz"], *ERP_PASS_BAND_HZ).round(3).to_csv(
        output_folder / "exp2_Cz_Oz_clean_0.3-20Hz.csv", index=False
    )

    # Events: laptop time plus the run start found by the clock alignment
    events = pd.read_csv(find_raw_file("exp2_events"))
    events = events[events.event_type.isin(["standard", "target", "keypress"])].copy()
    run_start_s = MAIN_RESULTS["exp2"]["T0_edf_s"]
    events.insert(0, "edf_time_s", (events.onset_s + run_start_s).round(4))
    events.to_csv(output_folder / "exp2_events_aligned.csv", index=False)

    tones = events[events.event_type != "keypress"].reset_index(drop=True)
    epoch_rows, averages = [], {}
    for channel in ("Cz", "Oz"):
        time_s, signal_uv = recording.get_filtered_signal(channel, *ERP_PASS_BAND_HZ)
        epochs, is_complete = cut_epochs(time_s, signal_uv, tones.edf_time_s.values)
        tones_with_epoch = tones[is_complete].reset_index(drop=True)
        is_clean = np.ptp(epochs, axis=1) <= MAX_EPOCH_PEAK_TO_PEAK_UV
        for i, epoch in enumerate(epochs):
            epoch_rows.append(
                [
                    channel,
                    int(tones_with_epoch.trial[i]),
                    tones_with_epoch.event_type[i],
                    float(tones_with_epoch.edf_time_s[i]),
                    bool(is_clean[i]),
                    *np.round(epoch, 3),
                ]
            )
        for tone in ("standard", "target"):
            selected = is_clean & (tones_with_epoch.event_type.values == tone)
            averages[f"{channel}_{tone}_uV"] = epochs[selected].mean(0)
        averages[f"{channel}_target_minus_standard_uV"] = (
            averages[f"{channel}_target_uV"] - averages[f"{channel}_standard_uV"]
        )

    sample_columns = [f"{time_ms:.1f}ms" for time_ms in EPOCH_TIMES_MS]
    pd.DataFrame(
        epoch_rows,
        columns=["channel", "trial", "type", "edf_time_s", "kept", *sample_columns],
    ).to_csv(output_folder / "exp2_epochs_-200_800ms.csv", index=False)
    pd.DataFrame(
        {
            "time_ms": EPOCH_TIMES_MS.round(2),
            **{name: np.round(values, 3) for name, values in averages.items()},
        }
    ).to_csv(output_folder / "exp2_erp_averages.csv", index=False)


def export_collatz_experiment(output_folder):
    """Write the files of experiment 3: signals, events, blocks, spectra, band powers."""
    recording = LinkedEarRecording(find_raw_file("exp3_edf"), ["Cz", "Oz"])
    build_continuous_table(recording, ["Cz", "Oz"], *SPECTRUM_PASS_BAND_HZ).round(
        3
    ).to_csv(output_folder / "exp3_Cz_Oz_clean_0.5-45Hz.csv", index=False)

    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]
    task_log = pd.read_csv(find_raw_file("exp3_log"), comment="#")
    task_log.insert(0, "edf_time_s", (task_log.t_from_sync_s + sync_time_s).round(3))
    task_log.to_csv(output_folder / "exp3_events_aligned.csv", index=False)

    blocks = MAIN_RESULTS["exp3"]["blocks_s_from_sync"]
    pd.DataFrame(
        [
            {
                "category": category,
                "block": number,
                "from_sync_s": start_s,
                "to_sync_s": end_s,
                "edf_from_s": round(sync_time_s + start_s, 3),
                "edf_to_s": round(sync_time_s + end_s, 3),
            }
            for category, spans_s in blocks.items()
            for number, (start_s, end_s) in enumerate(spans_s, start=1)
        ]
    ).to_csv(output_folder / "exp3_analysis_blocks.csv", index=False)

    spans_in_recording = {
        category: [(sync_time_s + a, sync_time_s + b) for a, b in spans_s]
        for category, spans_s in blocks.items()
    }
    for channel in ("Cz", "Oz"):
        time_s, signal_uv = recording.get_filtered_signal(
            channel, *SPECTRUM_PASS_BAND_HZ
        )
        build_spectrum_table(time_s, signal_uv, spans_in_recording).round(5).to_csv(
            output_folder / f"exp3_{channel}_spectrum_by_category.csv", index=False
        )

    shutil.copy(
        ANALYSIS_FOLDER / "exp3_block_bandpower.csv",
        output_folder / "exp3_band_power_by_block.csv",
    )
    pd.DataFrame(
        [
            {
                "channel": channel,
                "band": band,
                **{
                    name: round(value, 4)
                    for name, value in MAIN_RESULTS["exp3"][channel][band].items()
                },
            }
            for channel in ("Oz", "Cz")
            for band in FREQUENCY_BANDS_HZ
        ]
    ).to_csv(output_folder / "exp3_band_power_summary.csv", index=False)


def write_readme(output_folder):
    """Write a README.md that describes every exported file."""
    file_names = sorted(
        path.name for path in output_folder.glob("*") if path.name != "README.md"
    )
    lines = [
        "# Processed data",
        "",
        "Produced by `04_source_code/analysis/export_processed.py` from the files in `02_raw_data`.",
        "Times are seconds from the start of each EDF recording (true time, recording pauses included).",
        "Units: µV for signals, µV² for band power, µV²/Hz for spectra.",
        "",
        "| File | Content |",
        "|---|---|",
        *[f"| `{name}` | {FILE_DESCRIPTIONS.get(name, '')} |" for name in file_names],
        "",
    ]
    (output_folder / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    """Export the three experiments and list the files with their size."""
    output_folder = choose_output_folder()
    output_folder.mkdir(parents=True, exist_ok=True)
    export_eyes_experiment(output_folder)
    export_oddball_experiment(output_folder)
    export_collatz_experiment(output_folder)
    for file_name in ("results.json", "noise_results.json"):
        shutil.copy(ANALYSIS_FOLDER / file_name, output_folder / file_name)
    write_readme(output_folder)
    for path in sorted(output_folder.iterdir()):
        print(f"{path.stat().st_size / 1e6:7.2f} MB  {path.name}")


if __name__ == "__main__":
    main()
