"""Compare every band, state and electrode of the three experiments with one method.

    python compare_states.py [OUTPUT_FOLDER]

Run ``eeg_analysis.py`` first. The output folder is 03_results unless another one is given.
Every state goes through the same steps: the 0.5-45 Hz filter, 2-s windows, rejection
above 150 uV, one spectrum per window, and power in four bands. The states can therefore
be compared directly.

Files written
-------------
- tables/1_... to 5_....csv and one Excel workbook with the same tables
- charts/compare_*.png, and a copy of every other result figure
"""

import json
import shutil
import sys
from itertools import pairwise
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import NullFormatter, ScalarFormatter
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eeg_analysis import (
    ANALYSIS_FOLDER,
    BLUE,
    EPOCH_TIMES_MS,
    ERP_PASS_BAND_HZ,
    EYE_STATE_BLOCKS_S,
    FIGURE_FOLDER,
    FREQUENCY_BANDS_HZ,
    INK,
    LIGHT_INK,
    ORANGE,
    PROJECT_FOLDER,
    SPECTRUM_PASS_BAND_HZ,
    LinkedEarRecording,
    calculate_band_powers_per_window,
    calculate_percent_change,
    calculate_window_spectra,
    cut_clean_tone_epochs,
    cut_time_window,
    find_peak_frequency,
    find_raw_file,
    load_tone_events,
    split_into_clean_windows,
)

GREEN = "#00b894"
EAR_PAIR = "A1-A2"  # difference between the two ear electrodes
COLLATZ_STATES = ["Clean rest", "Collatz", "Check rest"]
EYES_OPEN_STATES = {"Eyes open", "Oddball"}

# One panel per electrode in the figures: (electrode, [(experiment, state), ...])
FIGURE_PANELS = [
    ("O1", [(1, "Eyes open"), (1, "Eyes closed")]),
    *[
        (channel, [(2, "Oddball"), *[(3, state) for state in COLLATZ_STATES]])
        for channel in ("Cz", "Oz")
    ],
]
MAIN_RESULTS = json.loads((ANALYSIS_FOLDER / "results.json").read_text())


def choose_output_folder():
    """Return the folder given on the command line, or the default results folder."""
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    if (PROJECT_FOLDER.parent / "02_raw_data").exists():  # inside the submission folder
        return PROJECT_FOLDER.parent / "03_results"
    return PROJECT_FOLDER / "final_submission" / "03_results"


# =================================================================== data
def load_filtered_signals(file_key, scalp_channels):
    """Return channel -> (time, cleaned signal) for the scalp channels and the ear pair.

    A1 measured against linked ears is A1 - (A1 + A2)/2 = (A1 - A2)/2. Twice that signal is
    therefore the difference between the two ears.
    """
    file_path = find_raw_file(file_key)
    recording = LinkedEarRecording(file_path, scalp_channels)
    signals = {
        channel: recording.get_filtered_signal(channel, *SPECTRUM_PASS_BAND_HZ)
        for channel in scalp_channels
    }
    time_s, half_difference_uv = LinkedEarRecording(
        file_path, ["A1"]
    ).get_filtered_signal("A1", *SPECTRUM_PASS_BAND_HZ)
    signals[EAR_PAIR] = (time_s, 2 * half_difference_uv)
    return signals


def list_all_blocks():
    """List every block of the three experiments.

    Each item is (experiment, state, block name, start, end), in seconds of the recording.
    """
    blocks = []
    # Experiment 1: "Eyes open #1" -> state "Eyes open", block "Eyes open 1"
    for name, (start_s, end_s) in EYE_STATE_BLOCKS_S.items():
        state, number = name.split(" #")
        blocks.append((1, state, f"{state} {number}", start_s, end_s))

    # Experiment 2: the oddball run in four quarters, to see changes over time
    run_start_s = MAIN_RESULTS["exp2"]["T0_edf_s"]
    _, tones = load_tone_events()
    quarter_edges_s = np.linspace(run_start_s, run_start_s + tones.onset_s.max() + 1, 5)
    for number, (start_s, end_s) in enumerate(pairwise(quarter_edges_s), start=1):
        blocks.append((2, "Oddball", f"Oddball, quarter {number}", start_s, end_s))

    # Experiment 3: in the order in which the blocks took place
    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]
    state_names = {"rest": "Clean rest", "math": "Collatz", "check": "Check rest"}
    collatz_blocks = [
        (sync_time_s + start_s, sync_time_s + end_s, state_names[category], number)
        for category, spans in MAIN_RESULTS["exp3"]["blocks_s_from_sync"].items()
        for number, (start_s, end_s) in enumerate(spans, start=1)
    ]
    for start_s, end_s, state, number in sorted(collatz_blocks):
        blocks.append((3, state, f"{state} {number}", start_s, end_s))
    return blocks


def cut_windows_between_pauses(time_s, signal_uv, start_s, end_s):
    """Cut a block into clean 2-s windows, none of which spans a recording pause.

    Returns the windows that were kept and the number that were dropped.
    """
    # A NaN marks a pause, so the sample after it starts a new piece. The last NaN ends
    # the recording and has no sample after it.
    pause_positions = np.flatnonzero(np.isnan(time_s))[:-1]
    piece_edges_s = [start_s, *time_s[pause_positions + 1], end_s]
    piece_edges_s = sorted(edge for edge in piece_edges_s if start_s <= edge <= end_s)
    kept, number_dropped = [], 0
    for piece_start_s, piece_end_s in pairwise(piece_edges_s):
        windows, dropped = split_into_clean_windows(
            cut_time_window(time_s, signal_uv, piece_start_s, piece_end_s)
        )
        kept += windows
        number_dropped += dropped
    return kept, number_dropped


def calculate_band_shares(band_powers):
    """Return the mean share (%) of each band in the total 1-30 Hz power.

    The share is computed in every window first and then averaged.
    """
    total_power = sum(band_powers[band] for band in FREQUENCY_BANDS_HZ)
    return {
        band: 100 * (band_powers[band] / total_power).mean()
        for band in FREQUENCY_BANDS_HZ
    }


def measure_all_blocks():
    """Measure the band powers and spectra of every block at every electrode.

    Returns
    -------
    block_table : pandas.DataFrame
        One row per block and electrode.
    windows_by_state : dict
        (experiment, state, electrode) -> {"powers": table with one row per window,
        "spectra": array with one spectrum per window}, all blocks of a state together.
    frequencies_hz : numpy.ndarray
        Frequencies of the spectra.
    """
    signals_by_experiment = {
        1: load_filtered_signals("exp1_edf", ["O1"]),
        2: load_filtered_signals("exp2_edf", ["Cz", "Oz"]),
        3: load_filtered_signals("exp3_edf", ["Cz", "Oz"]),
    }
    rows, pieces_by_state = [], {}
    for experiment, state, block, start_s, end_s in list_all_blocks():
        signals = signals_by_experiment[experiment]
        for channel, (time_s, signal_uv) in signals.items():
            windows, number_dropped = cut_windows_between_pauses(
                time_s, signal_uv, start_s, end_s
            )
            band_powers = calculate_band_powers_per_window(windows)
            band_shares = calculate_band_shares(band_powers)
            frequencies_hz, spectra = calculate_window_spectra(windows)
            rows.append(
                {
                    "experiment": experiment,
                    "state": state,
                    "block": block,
                    "channel": channel,
                    "start_s": round(start_s, 2),
                    "end_s": round(end_s, 2),
                    "windows": len(windows),
                    "dropped": number_dropped,
                    **{f"{b}_uV2": power.mean() for b, power in band_powers.items()},
                    **{f"{b}_share_pct": share for b, share in band_shares.items()},
                    "peak_7_14_Hz": find_peak_frequency(
                        frequencies_hz, spectra.mean(0)
                    ),
                }
            )
            pieces = pieces_by_state.setdefault((experiment, state, channel), [])
            pieces.append((pd.DataFrame(band_powers), spectra))
    windows_by_state = {
        key: {
            "powers": pd.concat([powers for powers, _ in pieces], ignore_index=True),
            "spectra": np.concatenate([spectra for _, spectra in pieces]),
        }
        for key, pieces in pieces_by_state.items()
    }
    return pd.DataFrame(rows), windows_by_state, frequencies_hz


# =================================================================== tables
def summarise_states(windows_by_state):
    """Return mean, standard deviation, median and share of every band per state."""
    rows = []
    for (experiment, state, channel), windows in windows_by_state.items():
        powers = windows["powers"]
        row = {
            "experiment": experiment,
            "state": state,
            "channel": channel,
            "windows": len(powers),
        }
        for band in FREQUENCY_BANDS_HZ:
            row[f"{band}_mean_uV2"] = powers[band].mean()
            row[f"{band}_sd_uV2"] = powers[band].std()  # sample SD, divides by n - 1
            row[f"{band}_median_uV2"] = powers[band].median()
            share = powers[band] / powers.sum(axis=1)
            row[f"{band}_share_pct"] = 100 * share.mean()
        rows.append(row)
    return pd.DataFrame(rows)


def compare_states_at_same_channel(windows_by_state):
    """Compare the band power of two states at the same electrode.

    Gives the ratio, the percent change and a two-sided Mann-Whitney test on the windows.
    """
    state_pairs = [
        ((1, "Eyes closed"), (1, "Eyes open")),
        ((3, "Collatz"), (3, "Clean rest")),
        ((3, "Check rest"), (3, "Clean rest")),
        ((3, "Collatz"), (3, "Check rest")),
        ((3, "Clean rest"), (2, "Oddball")),
    ]
    rows = []
    for state, reference in state_pairs:
        for channel in ("O1", "Cz", "Oz", EAR_PAIR):
            if (*state, channel) not in windows_by_state:
                continue  # this electrode was not recorded in this experiment
            state_powers = windows_by_state[(*state, channel)]["powers"]
            reference_powers = windows_by_state[(*reference, channel)]["powers"]
            for band in FREQUENCY_BANDS_HZ:
                power, reference_power = state_powers[band], reference_powers[band]
                test = stats.mannwhitneyu(power, reference_power)
                rows.append(
                    {
                        "state": state[1],
                        "compared_with": reference[1],
                        "channel": channel,
                        "band": band,
                        "mean_uV2": power.mean(),
                        "compared_mean_uV2": reference_power.mean(),
                        "ratio": power.mean() / reference_power.mean(),
                        "change_pct": calculate_percent_change(
                            power.mean(), reference_power.mean()
                        ),
                        "mann_whitney_p": test.pvalue,
                    }
                )
    return pd.DataFrame(rows)


def compare_oz_with_cz(windows_by_state):
    """Return the ratio of the mean band power at Oz to that at Cz, in every state."""
    rows = []
    for experiment, state in [(2, "Oddball"), *[(3, s) for s in COLLATZ_STATES]]:
        cz_powers = windows_by_state[experiment, state, "Cz"]["powers"]
        oz_powers = windows_by_state[experiment, state, "Oz"]["powers"]
        ratios = {
            f"{band}_Oz_over_Cz": oz_powers[band].mean() / cz_powers[band].mean()
            for band in FREQUENCY_BANDS_HZ
        }
        rows.append({"state": state, **ratios})
    return pd.DataFrame(rows)


def compare_erp_windows():
    """Compare targets with standards in four time windows after the tone.

    Each epoch gives one mean value per window. The groups are compared with Welch's
    t-test, which does not assume equal variances.
    """
    _, tones = load_tone_events()
    recording = LinkedEarRecording(find_raw_file("exp2_edf"), ["Cz", "Oz"])
    rows = []
    for channel in ("Cz", "Oz"):
        time_s, signal_uv = recording.get_filtered_signal(channel, *ERP_PASS_BAND_HZ)
        epochs, _ = cut_clean_tone_epochs(
            time_s, signal_uv, tones, MAIN_RESULTS["exp2"]["T0_edf_s"]
        )
        for start_ms, end_ms in ((70, 150), (150, 260), (300, 500), (500, 700)):
            in_window = (EPOCH_TIMES_MS >= start_ms) & (EPOCH_TIMES_MS <= end_ms)
            standard = epochs["standard"][:, in_window].mean(1)
            target = epochs["target"][:, in_window].mean(1)
            test = stats.ttest_ind(target, standard, equal_var=False)
            rows.append(
                {
                    "channel": channel,
                    "window_ms": f"{start_ms}-{end_ms}",
                    "n_standard": len(standard),
                    "n_target": len(target),
                    "standard_mean_uV": standard.mean(),
                    "standard_se_uV": stats.sem(standard),  # standard error of the mean
                    "target_mean_uV": target.mean(),
                    "target_se_uV": stats.sem(target),
                    "difference_uV": target.mean() - standard.mean(),
                    "welch_p": test.pvalue,
                }
            )
    return pd.DataFrame(rows)


def save_tables(tables, folder):
    """Save every table as CSV and all of them in one Excel workbook."""
    workbook_path = folder / "EEG_results_tables.xlsx"
    with pd.ExcelWriter(workbook_path, engine="openpyxl") as workbook:
        for name, table in tables.items():
            rounded = table.map(round_to_six_digits)
            rounded.to_csv(folder / f"{name}.csv", index=False)
            sheet_name = name[:31]  # Excel allows at most 31 characters
            rounded.to_excel(
                workbook, sheet_name=sheet_name, index=False, freeze_panes=(1, 0)
            )
            sheet = workbook.sheets[sheet_name]
            for column in sheet.columns:
                widest = max(len(str(cell.value)) for cell in column)
                sheet.column_dimensions[column[0].column_letter].width = widest + 2


def round_to_six_digits(value):
    """Round a decimal number to six significant digits; return anything else as it is."""
    return float(f"{value:.6g}") if isinstance(value, float) else value


# =================================================================== figures
def break_state_name(state):
    """Put the words of a state name under each other, to fit below an axis."""
    if state == "Oddball":
        return "Oddball\n(open)"
    return state.replace(" ", "\n")


def get_state_color(state):
    """Return blue for states with the eyes open and orange for eyes closed."""
    return BLUE if state in EYES_OPEN_STATES else ORANGE


def draw_band_powers(windows_by_state, file_path):
    """Draw the mean (dot) and the middle half of the windows (line) for every band."""
    figure, axes = plt.subplots(
        4,
        3,
        figsize=(7.5, 8.6),
        sharey="row",
        gridspec_kw={
            "width_ratios": [len(states) for _, states in FIGURE_PANELS],
            "wspace": 0.06,
            "hspace": 0.28,
        },
    )
    for row, (band, (low_hz, high_hz)) in enumerate(FREQUENCY_BANDS_HZ.items()):
        quartiles = []
        for axis, (channel, states) in zip(axes[row], FIGURE_PANELS, strict=True):
            for position, (experiment, state) in enumerate(states):
                power = windows_by_state[experiment, state, channel]["powers"][band]
                color = get_state_color(state)
                lower, upper = power.quantile(0.25), power.quantile(0.75)
                quartiles += [lower, upper]
                axis.vlines(position, lower, upper, color=color, lw=2.5)
                axis.plot(position, power.mean(), "o", ms=8, color=color)
                axis.annotate(
                    f"{power.mean():.3g}",
                    (position, power.mean()),
                    (7, 0),
                    textcoords="offset points",
                    va="center",
                    fontsize=8,
                    color=INK,
                )
            axis.set_yscale("log")
            axis.yaxis.set_major_formatter(ScalarFormatter())
            axis.yaxis.set_minor_formatter(NullFormatter())
            axis.set_xticks(
                range(len(states)),
                [break_state_name(state) for _, state in states],
                fontsize=8,
            )
            axis.set_xlim(-0.5, len(states) - 0.2)
            axis.tick_params(axis="x", length=0)
            if row == 0:
                axis.set_title(channel, loc="left", fontweight="bold")
        axes[row, 0].set_ylim(min(quartiles) / 1.4, max(quartiles) * 1.4)
        axes[row, 0].set_ylabel(f"{band.capitalize()}, {low_hz}-{high_hz} Hz (µV²)")
    legend_marks = [
        plt.Line2D([], [], marker="o", ms=8, lw=2.5, color=color)
        for color in (BLUE, ORANGE)
    ]
    figure.legend(
        legend_marks,
        ["Eyes open", "Eyes closed"],
        loc="upper right",
        bbox_to_anchor=(0.9, 0.955),
        ncol=2,
        frameon=False,
    )
    figure.savefig(file_path, bbox_inches="tight", dpi=200)
    plt.close(figure)


def draw_mean_spectra(windows_by_state, frequencies_hz, file_path):
    """Draw the mean spectrum of every state, one panel per electrode."""
    line_styles = {
        "Eyes open": (BLUE, "-"),
        "Eyes closed": (ORANGE, "-"),
        "Oddball": (BLUE, "-"),
        "Clean rest": (ORANGE, "-"),
        "Collatz": (GREEN, "-"),
        "Check rest": (LIGHT_INK, "--"),
    }
    figure, axes = plt.subplots(
        1, 3, figsize=(8, 3.5), sharey=True, layout="constrained"
    )
    for axis, (channel, states) in zip(axes, FIGURE_PANELS, strict=True):
        axis.axvspan(8, 13, color="#000000", alpha=0.06, lw=0)
        for experiment, state in states:
            color, line_style = line_styles[state]
            axis.semilogy(
                frequencies_hz,
                windows_by_state[experiment, state, channel]["spectra"].mean(0),
                color=color,
                ls=line_style,
                label="Oddball (eyes open)" if state == "Oddball" else state,
            )
        axis.set_xlim(1, 40)
        axis.set_ylim(0.03, 6000)
        axis.set_xlabel("Frequency (Hz)")
        axis.set_title(channel, loc="left", fontweight="bold")
        axis.legend(frameon=False, fontsize=8, loc="upper right")
    axes[0].set_ylabel("Power density (µV²/Hz)")
    figure.savefig(file_path, dpi=200)
    plt.close(figure)


def draw_alpha_of_every_window(windows_by_state, file_path):
    """Draw the alpha power of every single window; the black line is the median."""
    figure, axes = plt.subplots(
        1,
        3,
        figsize=(8, 3.6),
        sharey=True,
        layout="constrained",
        gridspec_kw={"width_ratios": [len(states) for _, states in FIGURE_PANELS]},
    )
    random = np.random.default_rng(
        0
    )  # spreads the dots sideways so they do not overlap
    for axis, (channel, states) in zip(axes, FIGURE_PANELS, strict=True):
        labels = []
        for position, (experiment, state) in enumerate(states):
            alpha = windows_by_state[experiment, state, channel]["powers"]["alpha"]
            axis.scatter(
                position + random.uniform(-0.2, 0.2, len(alpha)),
                alpha,
                s=14,
                color=get_state_color(state),
                alpha=0.55,
                lw=0,
            )
            axis.hlines(alpha.median(), position - 0.3, position + 0.3, color=INK, lw=2)
            labels.append(f"{break_state_name(state)}\nn = {len(alpha)}")
        axis.set_xticks(range(len(states)), labels, fontsize=8)
        axis.set_xlim(-0.6, len(states) - 0.4)
        axis.set_yscale("log")
        axis.set_title(channel, loc="left", fontweight="bold")
    axes[0].set_ylabel("Alpha power of each 2-s window (µV²)")
    figure.savefig(file_path, dpi=200)
    plt.close(figure)


def draw_collatz_time_course(block_table, file_path):
    """Draw the band power block by block through experiment 3; math blocks are shaded."""
    collatz = block_table[block_table.experiment == 3]
    block_names = list(dict.fromkeys(collatz.block))  # unique names, order kept
    positions = range(len(block_names))
    figure, axes = plt.subplots(2, 2, figsize=(8, 5), sharex=True, layout="constrained")
    for axis, (band, (low_hz, high_hz)) in zip(
        axes.flat, FREQUENCY_BANDS_HZ.items(), strict=True
    ):
        for position, name in enumerate(block_names):
            if name.startswith("Collatz"):
                axis.axvspan(
                    position - 0.5, position + 0.5, color="#000000", alpha=0.07, lw=0
                )
        for channel, color, marker in (("Oz", BLUE, "o"), ("Cz", ORANGE, "s")):
            power = collatz[collatz.channel == channel][f"{band}_uV2"]
            axis.plot(positions, power, color=color, marker=marker, label=channel)
        axis.set_ylim(0)
        axis.set_title(f"{band.capitalize()}, {low_hz}-{high_hz} Hz", loc="left")
        axis.set_ylabel("Power (µV²)")
        axis.set_xticks(
            positions, [name.replace(" ", "\n") for name in block_names], fontsize=8
        )
    axes[0, 0].legend(frameon=False, ncol=2)
    figure.savefig(file_path, dpi=200)
    plt.close(figure)


def main():
    """Measure and compare all states, then save tables and charts."""
    output_folder = choose_output_folder()
    table_folder, chart_folder = output_folder / "tables", output_folder / "charts"
    for folder in (table_folder, chart_folder):
        folder.mkdir(parents=True, exist_ok=True)

    block_table, windows_by_state, frequencies_hz = measure_all_blocks()
    tables = {
        "1_band_power_by_block": block_table,
        "2_band_power_by_state": summarise_states(windows_by_state),
        "3_state_comparisons": compare_states_at_same_channel(windows_by_state),
        "4_channel_comparison": compare_oz_with_cz(windows_by_state),
        "5_erp_by_tone_and_channel": compare_erp_windows(),
    }
    save_tables(tables, table_folder)
    draw_band_powers(windows_by_state, chart_folder / "compare_band_power.png")
    draw_mean_spectra(
        windows_by_state, frequencies_hz, chart_folder / "compare_spectra.png"
    )
    draw_alpha_of_every_window(
        windows_by_state, chart_folder / "compare_alpha_windows.png"
    )
    draw_collatz_time_course(block_table, chart_folder / "compare_exp3_blocks.png")
    for figure_path in FIGURE_FOLDER.glob("*.png"):
        shutil.copy2(figure_path, chart_folder)

    pd.set_option(
        "display.width", 220, "display.max_columns", 40, "display.precision", 3
    )
    for name, table in tables.items():
        print(f"== {name}\n{table.to_string(index=False)}")


if __name__ == "__main__":
    main()
