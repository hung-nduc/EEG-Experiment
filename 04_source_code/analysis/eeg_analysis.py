"""Main analysis of the three EEG experiments (Natus system, 256 Hz, EDF+D files).

    python eeg_analysis.py

The script finds the raw files by itself and must run first: the other scripts read its
result file. The three experiments are:

1. Eyes open and eyes closed      -> electrode O1
2. Auditory oddball (P300)        -> electrodes Cz and Oz
3. Collatz mental arithmetic      -> electrodes Cz and Oz, eyes closed throughout

Every scalp electrode is measured against the mean of the two ear electrodes (A1 and A2,
"linked ears"). All other EEG inputs were not connected and are not used.

How the event times were found
------------------------------
No trigger was recorded, so the laptop clock (beeps) and the Natus clock (EEG) must be
matched afterwards. The script shifts the beep times over the EEG and keeps the shift that
gives the largest N1-P2 complex, the known brain response to a sound. Experiment 3 used the
same laptop on the same morning, so the same clock offset is used there.

Files written next to this script
---------------------------------
- results.json                  every number of the main analysis
- exp3_block_bandpower.csv      band power of every block in experiment 3
- figures/*.png                 the result figures

This file also holds the functions that the other scripts import: reading, filtering,
cutting windows and epochs, and band power.

Words used in the code
----------------------
- segment: a piece of recording without a pause
- block:   a stretch of time with one condition, for example "eyes closed"
- window:  a 2-s piece of a block; one spectrum is computed per window
- epoch:   1 s of signal around one tone
"""

import glob
import json
import sys
from datetime import datetime
from itertools import pairwise
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.signal import butter, filtfilt, iirnotch, sosfiltfilt, spectrogram, welch

ANALYSIS_FOLDER = Path(__file__).resolve().parent
sys.path.insert(0, str(ANALYSIS_FOLDER))
from edfd import read_edfd  # noqa: E402  (needs the folder added above)

PROJECT_FOLDER = ANALYSIS_FOLDER.parent
FIGURE_FOLDER = ANALYSIS_FOLDER / "figures"
FIGURE_FOLDER.mkdir(exist_ok=True)

# ------------------------------------------------------------------ settings
SAMPLING_RATE_HZ = 256.0
MAINS_FREQUENCY_HZ = 50
NOTCH_QUALITY_FACTOR = 30  # width of the notch = 50 / 30 = 1.7 Hz
WINDOW_LENGTH_S = 2  # gives a frequency resolution of 1 / 2 s = 0.5 Hz
MAX_WINDOW_PEAK_TO_PEAK_UV = 150.0  # larger windows are treated as artefacts
MAX_EPOCH_PEAK_TO_PEAK_UV = 100
SPECTRUM_PASS_BAND_HZ = (0.5, 45)
ERP_PASS_BAND_HZ = (0.3, 20)
ALIGNMENT_PASS_BAND_HZ = (1, 20)

FREQUENCY_BANDS_HZ = {
    "delta": (1, 4),
    "theta": (4, 8),
    "alpha": (8, 13),
    "beta": (13, 30),
}

# An epoch runs from 51 samples before the tone to 204 after it: -199 to +797 ms.
SAMPLES_BEFORE_TONE = 51
SAMPLES_AFTER_TONE = 205
EPOCH_TIMES_MS = (
    np.arange(-SAMPLES_BEFORE_TONE, SAMPLES_AFTER_TONE) / SAMPLING_RATE_HZ * 1000
)
P300_WINDOW_MS = (300, 500)

# Experiment 1, times in seconds of the recording. The marks come from the Natus file; the
# analysed blocks start 1 s after each change, to leave out the movement of the eyelids.
EYES_CLOSED_MARKS_S = (31.42, 138.33)
SECOND_EYES_OPEN_MARK_S = 112.12
RECORDING_PAUSE_S = (63.0, 104.8)
EYE_STATE_BLOCKS_S = {
    "Eyes open #1": (1.0, 31.4),
    "Eyes closed #1": (32.4, 62.1),
    "Eyes open #2": (113.1, 138.3),
    "Eyes closed #2": (139.3, 168.5),
}

# Experiment 2: start of the recording on the Natus clock (local time).
ODDBALL_EDF_START = datetime(1985, 1, 1, 10, 44, 1)
LOCAL_TIME_MINUS_UTC_S = 7 * 3600
START_TIMES_TO_TRY_S = np.arange(22, 38, 0.005)
START_WINDOW_ALLOWED_BY_CLOCKS_S = (28.5, 31.3)
NUMBER_OF_SHUFFLES = 10000

# Experiment 3: start of the run (laptop clock) and of the recording (Natus clock).
COLLATZ_LAPTOP_START = datetime(1985, 1, 1, 11, 1, 37, 643000)
COLLATZ_EDF_START = datetime(1985, 1, 1, 10, 52, 49)
SYNC_BEEP_AFTER_RUN_START_S = 7.0

# Blocks of experiment 3 in seconds from the SYNC beep, trimmed 1-2 s after each beep.
# The subject re-checked answers during the rests after trials 2 and 3, and the rest after
# trial 1 has the lowest alpha power of the run. The three rests after a trial therefore
# form their own category, "check", and are not used as the resting baseline.
COLLATZ_BLOCKS_S = {
    "rest": [(14.0, 39.0), (41.0, 60.9)],
    "check": [(85.9, 105.1), (130.1, 149.3), (174.3, 192.3)],
    "math": [(65.9, 79.9), (110.1, 124.1), (154.3, 168.3)],
}
SPEECH_MARGIN_S = 4.0  # muscle bursts appear in the last seconds of the math blocks

# ------------------------------------------------------------------ figure style
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#bdbdbd"
INK, LIGHT_INK = "#191919", "#666666"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": LIGHT_INK,
        "axes.labelcolor": INK,
        "xtick.color": LIGHT_INK,
        "ytick.color": LIGHT_INK,
        "axes.grid": True,
        "axes.grid.axis": "y",
        "axes.axisbelow": True,
        "grid.color": "#eeeeee",
        "lines.linewidth": 1.6,
        "figure.dpi": 130,
    }
)

# ------------------------------------------------------------------ raw files
# Each file is searched in two places: the lab folder, then the submission folder.
RAW_FILE_PATTERNS = {
    "exp1_edf": ["experiment_1.edf", "02_raw_data/exp1_eyes_open_closed/*.edf"],
    "exp2_edf": ["experiment_2/part1.edf", "02_raw_data/exp2_auditory_oddball/*.edf"],
    "exp2_events": [
        "experiment_2/p300_events*.csv",
        "02_raw_data/exp2_auditory_oddball/p300_events*.csv",
    ],
    "exp3_edf": [
        "experiment_2/*3339c2da*.edf",
        "02_raw_data/exp3_collatz_arithmetic/*.edf",
    ],
    "exp3_log": [
        "experiment_2/G_S01*.csv",
        "02_raw_data/exp3_collatz_arithmetic/G_S01*.csv",
    ],
}


def find_raw_file(file_key):
    """Return the path of a raw file, for example ``find_raw_file("exp1_edf")``."""
    lab_pattern, submission_pattern = RAW_FILE_PATTERNS[file_key]
    for folder, pattern in (
        (PROJECT_FOLDER, lab_pattern),
        (PROJECT_FOLDER.parent, submission_pattern),
    ):
        matches = sorted(glob.glob(str(folder / pattern)))
        if matches:
            return Path(matches[0])
    raise FileNotFoundError(f"raw file for {file_key} not found near {PROJECT_FOLDER}")


# =================================================================== signals
def split_at_recording_pauses(record_start_times_s):
    """Find the stretches of records that follow each other without a pause.

    Records are 1 s long, so two neighbours belong together only if their start times
    differ by exactly 1 s.

    Returns a list of (first record, last record + 1).
    """
    is_pause = np.diff(record_start_times_s) != 1.0
    edges = np.r_[0, np.flatnonzero(is_pause) + 1, len(record_start_times_s)]
    return list(pairwise(edges))


def rereference_to_linked_ears(channel_uv, left_ear_uv, right_ear_uv):
    """Subtract the mean of the two ear electrodes from a channel.

    Interference that is the same at the scalp and at the ears cancels.
    """
    return channel_uv - (left_ear_uv + right_ear_uv) / 2


def apply_notch_and_bandpass(signal_uv, low_hz, high_hz):
    """Clean one continuous segment: remove its offset, the 50 Hz hum and other bands.

    Both filters run forward and then backward. This cancels their delay, so peaks keep
    their true time, and it applies the attenuation twice.

    Parameters
    ----------
    signal_uv : numpy.ndarray
        One segment without pauses, in microvolts.
    low_hz, high_hz : float
        Edges of the band to keep.
    """
    centred = signal_uv - np.median(signal_uv)
    notch_b, notch_a = iirnotch(
        MAINS_FREQUENCY_HZ, NOTCH_QUALITY_FACTOR, SAMPLING_RATE_HZ
    )
    without_hum = filtfilt(notch_b, notch_a, centred)
    # "sos" = second-order sections, a numerically stable form of the same filter.
    bandpass = butter(
        4, [low_hz, high_hz], btype="band", fs=SAMPLING_RATE_HZ, output="sos"
    )
    return sosfiltfilt(bandpass, without_hum)


def join_segments(segments):
    """Join (start time, signal) pieces into one time axis and one signal.

    A NaN ("not a number") is placed after each piece. It marks the pause, so later steps
    can see where the recording stopped.
    """
    times, values = [], []
    for start_time_s, signal in segments:
        times += [start_time_s + np.arange(len(signal)) / SAMPLING_RATE_HZ, [np.nan]]
        values += [signal, [np.nan]]
    return np.concatenate(times), np.concatenate(values)


class LinkedEarRecording:
    """One recording, cut at its pauses and measured against linked ears.

    Attributes
    ----------
    segments : list of (float, dict)
        Start time in seconds, and channel name -> signal in microvolts.
    annotations : list of (float, str)
        Marks stored in the file.
    """

    def __init__(self, file_path, scalp_channels):
        record_start_times_s, signals_uv, sampling_rate_hz, self.annotations, _ = (
            read_edfd(str(file_path), [*scalp_channels, "A1", "A2"])
        )
        assert sampling_rate_hz == SAMPLING_RATE_HZ
        self.segments = []
        for first, end in split_at_recording_pauses(record_start_times_s):
            signals = {
                channel: rereference_to_linked_ears(
                    signals_uv[channel][first:end],
                    signals_uv["A1"][first:end],
                    signals_uv["A2"][first:end],
                ).ravel()  # (records, samples) -> one long signal
                for channel in scalp_channels
            }
            self.segments.append((record_start_times_s[first], signals))

    def get_filtered_signal(self, channel, low_hz, high_hz):
        """Return the time axis (s) and the cleaned signal (uV) of one channel.

        Each segment is filtered on its own, so no filter runs across a pause.
        """
        return join_segments(
            [
                (start_s, apply_notch_and_bandpass(signals[channel], low_hz, high_hz))
                for start_s, signals in self.segments
            ]
        )


def cut_time_window(time_s, signal, start_s, end_s):
    """Return the samples from start_s up to (not including) end_s, without NaNs."""
    selected = signal[(time_s >= start_s) & (time_s < end_s)]
    return selected[~np.isnan(selected)]


def smooth_with_moving_average(signal, length_s):
    """Replace every sample by the mean of the samples in a window around it."""
    number_of_samples = int(length_s * SAMPLING_RATE_HZ)
    weights = np.ones(number_of_samples) / number_of_samples
    return np.convolve(signal, weights, mode="same")


# =================================================================== spectra
def split_into_clean_windows(signal_uv, max_peak_to_peak_uv=MAX_WINDOW_PEAK_TO_PEAK_UV):
    """Cut a signal into 2-s windows and drop the ones with a large artefact.

    Returns the list of windows that were kept and the number that were dropped.
    """
    length = int(WINDOW_LENGTH_S * SAMPLING_RATE_HZ)
    windows = [
        signal_uv[start : start + length]
        for start in range(0, len(signal_uv) - length + 1, length)
    ]
    # np.ptp = peak to peak, the largest minus the smallest value
    kept = [window for window in windows if np.ptp(window) <= max_peak_to_peak_uv]
    return kept, len(windows) - len(kept)


def calculate_window_spectra(windows):
    """Return the frequencies and one power spectrum (uV^2/Hz) per window (rows)."""
    return welch(np.stack(windows), SAMPLING_RATE_HZ, nperseg=len(windows[0]), axis=1)


def integrate_band_power(frequencies_hz, power_density, low_hz, high_hz):
    """Return the power (uV^2) between two frequencies: the area under the spectrum.

    The area is summed with the trapezoid rule. The upper edge is not included, so
    neighbouring bands do not share a frequency.
    """
    in_band = (frequencies_hz >= low_hz) & (frequencies_hz < high_hz)
    return np.trapezoid(power_density[in_band], frequencies_hz[in_band])


def calculate_band_powers_per_window(windows):
    """Return band name -> array with the band power (uV^2) of every window."""
    powers = {band: [] for band in FREQUENCY_BANDS_HZ}
    for window in windows:
        frequencies_hz, power_density = welch(
            window, SAMPLING_RATE_HZ, nperseg=len(window)
        )
        for band, (low_hz, high_hz) in FREQUENCY_BANDS_HZ.items():
            powers[band].append(
                integrate_band_power(frequencies_hz, power_density, low_hz, high_hz)
            )
    return {band: np.array(values) for band, values in powers.items()}


def find_peak_frequency(frequencies_hz, power_density, low_hz=7, high_hz=14):
    """Return the frequency with the most power between two limits (both included)."""
    in_range = (frequencies_hz >= low_hz) & (frequencies_hz <= high_hz)
    return frequencies_hz[in_range][np.argmax(power_density[in_range])]


def calculate_percent_change(value, reference):
    """Return how much a value lies above (+) or below (-) a reference, in percent."""
    return 100 * (value / reference - 1)


# =================================================================== epochs
def load_tone_events():
    """Return the log of experiment 2, complete and with the 200 tones only."""
    all_events = pd.read_csv(find_raw_file("exp2_events"))
    is_tone = all_events.event_type.isin(["standard", "target"])
    return all_events, all_events[is_tone].reset_index(drop=True)


def cut_epochs(time_s, signal_uv, event_times_s):
    """Cut 1 s of signal around every event and set its baseline to zero.

    The mean of the 200 ms before the tone is subtracted from each epoch. Epochs that
    touch a pause or the end of the recording are left out.

    Returns
    -------
    epochs : numpy.ndarray
        One row per complete epoch, in microvolts.
    is_complete : numpy.ndarray of bool
        For every event, whether its epoch was complete.
    """
    epochs, is_complete = [], []
    for event_time_s in event_times_s:
        event_index = np.searchsorted(time_s, event_time_s)
        first = event_index - SAMPLES_BEFORE_TONE
        end = event_index + SAMPLES_AFTER_TONE
        inside_recording = first >= 0 and end <= len(time_s)
        # A NaN inside the epoch means that it spans a pause.
        if not inside_recording or np.isnan(signal_uv[first:end]).any():
            is_complete.append(False)
            continue
        epoch = signal_uv[first:end]
        epochs.append(epoch - epoch[:SAMPLES_BEFORE_TONE].mean())
        is_complete.append(True)
    return np.array(epochs), np.array(is_complete)


def cut_clean_tone_epochs(time_s, signal_uv, tones, run_start_s):
    """Cut the epochs of all tones and sort them into standards and targets.

    Epochs above 100 uV peak to peak are rejected as artefacts.

    Returns
    -------
    epochs_by_tone : dict
        "standard" and "target" -> epochs that passed, one per row.
    counts : dict
        How many epochs were kept, lost at a pause, and rejected.
    """
    epochs, is_complete = cut_epochs(
        time_s, signal_uv, tones.onset_s.values + run_start_s
    )
    tone_types = tones.event_type.values[is_complete]
    is_clean = np.ptp(epochs, axis=1) <= MAX_EPOCH_PEAK_TO_PEAK_UV
    epochs_by_tone = {
        tone: epochs[is_clean & (tone_types == tone)] for tone in ("standard", "target")
    }
    counts = {
        "n_target": len(epochs_by_tone["target"]),
        "n_standard": len(epochs_by_tone["standard"]),
        "lost_in_gap_or_edge": int((~is_complete).sum()),
        "rejected_p2p>100uV": int((~is_clean).sum()),
    }
    return epochs_by_tone, counts


def calculate_standard_error(epochs):
    """Return the standard error of the average, sample by sample.

    It is the spread of the epochs divided by the square root of their number.
    """
    return epochs.std(axis=0) / np.sqrt(len(epochs))


# =================================================================== figures
def save_panels(figure, axes, file_names, padding_inches=0.06):
    """Save each panel of a figure as its own PNG, for the report."""
    figure.canvas.draw()  # the size of the labels is known only after drawing
    renderer = figure.canvas.get_renderer()
    pixels_to_inches = figure.dpi_scale_trans.inverted()
    for axis, file_name in zip(axes, file_names, strict=True):
        box = axis.get_tightbbox(renderer).transformed(pixels_to_inches)
        figure.savefig(
            FIGURE_FOLDER / f"{file_name}.png",
            bbox_inches=box.padded(padding_inches),
            dpi=200,
        )


def shade_time_spans(axis, spans_s, color, label=None, alpha=0.18):
    """Shade time spans in a plot; only the first one gets a legend entry."""
    for i, (start_s, end_s) in enumerate(spans_s):
        axis.axvspan(
            start_s,
            end_s,
            color=color,
            alpha=alpha,
            lw=0,
            label=label if i == 0 else None,
        )


def draw_spectrogram(axis, signal_uv, start_time_s):
    """Draw how the spectrum of a signal changes over time, up to 30 Hz.

    It uses 2-s windows (512 samples) that move on by 0.25 s (512 - 448 samples).
    """
    centred = signal_uv - np.median(signal_uv)
    frequencies_hz, times_s, power_density = spectrogram(
        centred, SAMPLING_RATE_HZ, nperseg=512, noverlap=448
    )
    shown = frequencies_hz <= 30
    axis.pcolormesh(
        start_time_s + times_s,
        frequencies_hz[shown],
        10 * np.log10(power_density[shown] + 1e-6),  # 1e-6 avoids the log of zero
        shading="auto",
        cmap="Blues",
        vmin=-15,
        vmax=20,
    )


# ======================================== experiment 1: eyes open, eyes closed
def analyse_eye_state_blocks(time_s, signal_uv):
    """Measure alpha power in the four blocks and compare closed with open eyes.

    Returns
    -------
    results : dict
        Alpha power per block, the closed/open ratio and the p-value.
    spectrum_by_block : dict
        Block name -> (frequencies, mean spectrum), for the figure.
    """
    result_by_block, spectrum_by_block = {}, {}
    alpha_by_state = {"open": [], "closed": []}
    for block, (start_s, end_s) in EYE_STATE_BLOCKS_S.items():
        windows, number_rejected = split_into_clean_windows(
            cut_time_window(time_s, signal_uv, start_s, end_s)
        )
        frequencies_hz, spectra = calculate_window_spectra(windows)
        mean_spectrum = spectra.mean(0)
        band_powers = calculate_band_powers_per_window(windows)
        total_power = sum(band_powers[band] for band in FREQUENCY_BANDS_HZ)
        spectrum_by_block[block] = (frequencies_hz, mean_spectrum)
        result_by_block[block] = {
            "n_windows": len(windows),
            "rejected": number_rejected,
            "alpha_uV2": float(np.mean(band_powers["alpha"])),
            "alpha_rel": float(np.mean(band_powers["alpha"] / total_power)),
            "peak_alpha_Hz": float(find_peak_frequency(frequencies_hz, mean_spectrum)),
        }
        state = "closed" if "closed" in block else "open"
        alpha_by_state[state] += list(band_powers["alpha"])

    # Mann-Whitney test: compares ranks, so it does not need normally distributed values.
    # One-sided, because alpha is expected to rise when the eyes close.
    test = stats.mannwhitneyu(
        alpha_by_state["closed"], alpha_by_state["open"], alternative="greater"
    )
    results = {
        "channel": "O1 - (A1+A2)/2",
        "conditions": result_by_block,
        "alpha_ratio_closed_over_open": float(
            np.mean(alpha_by_state["closed"]) / np.mean(alpha_by_state["open"])
        ),
        "mannwhitney_p": float(test.pvalue),
    }
    return results, spectrum_by_block


def measure_alpha_rise_latencies(recording):
    """Measure how long after each "Eyes Closed" mark the alpha rhythm appears.

    The alpha signal (8-13 Hz) is made positive and smoothed over 0.5 s. Alpha has
    appeared when this curve passes twice its median with the eyes open.

    Returns one time in seconds per mark.
    """
    time_s, alpha_uv = recording.get_filtered_signal("O1", 8, 13)
    amplitude_uv = smooth_with_moving_average(np.abs(np.nan_to_num(alpha_uv)), 0.5)
    open_blocks = (
        EYE_STATE_BLOCKS_S["Eyes open #1"],
        EYE_STATE_BLOCKS_S["Eyes open #2"],
    )
    latencies_s = []
    for mark_s, open_block in zip(EYES_CLOSED_MARKS_S, open_blocks, strict=True):
        amplitude_eyes_open = cut_time_window(time_s, amplitude_uv, *open_block)
        threshold_uv = 2 * np.median(amplitude_eyes_open)
        above = np.flatnonzero((time_s >= mark_s) & (amplitude_uv > threshold_uv))
        latencies_s.append(float(time_s[above[0]] - mark_s) if len(above) else None)
    return latencies_s


def draw_eyes_figure(recording, time_s, signal_uv, results, spectrum_by_block):
    """Draw signal, spectrogram, spectra and alpha power of experiment 1."""
    figure = plt.figure(figsize=(11, 7.5))
    grid = figure.add_gridspec(3, 2, height_ratios=[1, 1.3, 1.3])
    blocks = EYE_STATE_BLOCKS_S

    # Top: the cleaned signal, with the blocks shaded
    signal_axis = figure.add_subplot(grid[0, :])
    signal_axis.plot(time_s, signal_uv, color=INK, lw=0.4)
    signal_axis.set_xlim(0, time_s[~np.isnan(signal_uv)][-1])
    signal_axis.set_ylim(-80, 80)
    closed_blocks = [blocks["Eyes closed #1"], blocks["Eyes closed #2"]]
    open_blocks = [blocks["Eyes open #1"], blocks["Eyes open #2"]]
    shade_time_spans(signal_axis, closed_blocks, ORANGE, "eyes closed")
    shade_time_spans(signal_axis, open_blocks, BLUE, "eyes open")
    shade_time_spans(
        signal_axis, [RECORDING_PAUSE_S], GREY, "not recorded (paused)", alpha=0.5
    )
    signal_axis.set_ylabel("O1 (µV)")
    signal_axis.set_title("Raw O1 (0.5-45 Hz), linked-ear reference", loc="left")
    signal_axis.legend(
        loc="lower left", bbox_to_anchor=(0, 1.12), ncol=3, frameon=False, fontsize=8
    )

    # Middle: spectrogram, with the marks of the Natus file as dashed lines
    spectrogram_axis = figure.add_subplot(grid[1, :], sharex=signal_axis)
    for segment_start_s, signals in recording.segments:
        draw_spectrogram(spectrogram_axis, signals["O1"], segment_start_s)
    for mark_s in EYES_CLOSED_MARKS_S:
        spectrogram_axis.axvline(mark_s, color=ORANGE, lw=1.2, ls="--")
    spectrogram_axis.axvline(SECOND_EYES_OPEN_MARK_S, color=BLUE, lw=1.2, ls="--")
    spectrogram_axis.set_ylabel("Frequency (Hz)")
    spectrogram_axis.set_xlabel("Time in recording (s)")
    spectrogram_axis.set_title(
        "Spectrogram (dB µV²/Hz); dashed = eyes-closed (orange) / eyes-open (blue) markers",
        loc="left",
    )
    spectrogram_axis.grid(False)

    # Bottom left: mean spectrum of every block
    spectrum_axis = figure.add_subplot(grid[2, 0])
    for block, (frequencies_hz, mean_spectrum) in spectrum_by_block.items():
        spectrum_axis.semilogy(
            frequencies_hz,
            mean_spectrum,
            color=ORANGE if "closed" in block else BLUE,
            ls="-" if "#1" in block else "--",
            label=block,
        )
    spectrum_axis.axvspan(8, 13, color=GREY, alpha=0.25, lw=0)
    spectrum_axis.set_xlim(1, 40)
    spectrum_axis.set_ylim(0.05, 1000)
    spectrum_axis.set_xlabel("Frequency (Hz)")
    spectrum_axis.set_ylabel("PSD (µV²/Hz)")
    spectrum_axis.legend(frameon=False, fontsize=8)
    spectrum_axis.set_title("Welch PSD per block (alpha band shaded)", loc="left")

    # Bottom right: alpha power of every block
    bar_axis = figure.add_subplot(grid[2, 1])
    alpha_powers = [results["conditions"][block]["alpha_uV2"] for block in blocks]
    colors = [ORANGE if "closed" in block else BLUE for block in blocks]
    bar_axis.bar(range(4), alpha_powers, color=colors, width=0.6)
    for i, power in enumerate(alpha_powers):
        bar_axis.text(
            i, power, f"{power:.1f}", ha="center", va="bottom", color=INK, fontsize=9
        )
    bar_axis.set_xticks(range(4), [block.replace("Eyes ", "") for block in blocks])
    bar_axis.set_ylabel("Alpha power 8-13 Hz (µV²)")
    ratio = results["alpha_ratio_closed_over_open"]
    bar_axis.set_title(f"Alpha power: closed / open = {ratio:.1f}x", loc="left")
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / "exp1_eyes_open_closed.png")
    plt.close(figure)


def analyse_eyes_open_closed():
    """Run experiment 1 and return its results."""
    recording = LinkedEarRecording(find_raw_file("exp1_edf"), ["O1"])
    time_s, signal_uv = recording.get_filtered_signal("O1", *SPECTRUM_PASS_BAND_HZ)
    results, spectrum_by_block = analyse_eye_state_blocks(time_s, signal_uv)
    results["alpha_rise_latency_s"] = measure_alpha_rise_latencies(recording)
    draw_eyes_figure(recording, time_s, signal_uv, results, spectrum_by_block)
    return results


# ================================================= experiment 2: auditory oddball
def score_n1_p2_complex(average_uv):
    """Return the size of the N1-P2 complex in an average response, in microvolts.

    N1 is a negative wave about 100 ms after a sound, P2 a positive one at about 200 ms.
    Means over time windows are used because they resist noise in single samples.
    """
    in_n1 = (EPOCH_TIMES_MS > 70) & (EPOCH_TIMES_MS < 140)
    in_p2 = (EPOCH_TIMES_MS > 150) & (EPOCH_TIMES_MS < 260)
    return average_uv[in_p2].mean() - average_uv[in_n1].mean()


def scan_run_start_times(recording, tones):
    """Try every possible start of the beep sequence and score the response at Cz.

    Only standard tones are used. The difference between targets and standards (the P300)
    then stays an independent check of the alignment.

    Returns an array with two columns: start time tried (s) and score (uV).
    """
    time_s, cz_uv = recording.get_filtered_signal("Cz", *ALIGNMENT_PASS_BAND_HZ)
    is_standard = tones.event_type.values == "standard"
    scan = []
    for run_start_s in START_TIMES_TO_TRY_S:
        epochs, is_complete = cut_epochs(
            time_s, cz_uv, tones.onset_s.values + run_start_s
        )
        standard_average = epochs[is_standard[is_complete]].mean(0)
        scan.append((run_start_s, score_n1_p2_complex(standard_average)))
    return np.array(scan)


def calculate_clock_offset(run_start_utc_text, run_start_in_edf_s):
    """Return how far the laptop clock is ahead of the Natus clock, in seconds.

    The run start is known on both clocks: from the laptop log, and as the start time of
    the EDF file plus the position found by the scan.
    """
    run_start_utc = datetime.fromisoformat(run_start_utc_text.replace("Z", ""))
    run_start_laptop_s = run_start_utc.timestamp() + LOCAL_TIME_MINUS_UTC_S
    return run_start_laptop_s - ODDBALL_EDF_START.timestamp() - run_start_in_edf_s


def find_component_peak(average_uv, start_ms, end_ms, polarity):
    """Find the largest positive (+1) or negative (-1) value inside a time window.

    Returns the amplitude in microvolts and the time in milliseconds.
    """
    in_window = (start_ms < EPOCH_TIMES_MS) & (end_ms > EPOCH_TIMES_MS)
    # Samples outside the window get -infinity, so they can never win.
    peak_index = np.argmax(np.where(in_window, polarity * average_uv, -np.inf))
    return float(average_uv[peak_index]), float(EPOCH_TIMES_MS[peak_index])


def calculate_permutation_p_value(target_values, standard_values):
    """Test whether targets are larger than standards by shuffling the labels.

    If the tone type did not matter, mixing up the labels would give differences as large
    as the real one quite often. The p-value is the share of shuffles that do. One is
    added to both counts so that p can never be zero.
    """
    random = np.random.default_rng(0)  # fixed seed: the result can be repeated
    all_values = np.r_[target_values, standard_values]
    number_of_targets = len(target_values)
    observed_difference = target_values.mean() - standard_values.mean()
    number_as_large = 0
    for _ in range(NUMBER_OF_SHUFFLES):
        shuffled = random.permutation(all_values)
        difference = (
            shuffled[:number_of_targets].mean() - shuffled[number_of_targets:].mean()
        )
        number_as_large += difference >= observed_difference
    return float((number_as_large + 1) / (NUMBER_OF_SHUFFLES + 1))


def measure_erp(epochs_by_tone):
    """Measure N1, P2 and P300 at one electrode and test the P300.

    An event-related potential (ERP) is the average of many epochs. The P300 is tested on
    the mean of 300-500 ms of every single epoch, targets against standards.
    """
    target_epochs, standard_epochs = (
        epochs_by_tone["target"],
        epochs_by_tone["standard"],
    )
    averages = {"target": target_epochs.mean(0), "standard": standard_epochs.mean(0)}
    measures = {}
    for tone, average in averages.items():
        n1_uv, n1_ms = find_component_peak(average, 70, 150, polarity=-1)
        p2_uv, p2_ms = find_component_peak(average, 150, 260, polarity=+1)
        measures[tone] = {
            "N1_uV": n1_uv,
            "N1_ms": n1_ms,
            "P2_uV": p2_uv,
            "P2_ms": p2_ms,
        }
    difference = averages["target"] - averages["standard"]
    p3_uv, p3_ms = find_component_peak(difference, 250, 600, polarity=+1)
    measures["P3_diff_peak_uV"] = p3_uv
    measures["P3_diff_peak_ms"] = p3_ms

    start_ms, end_ms = P300_WINDOW_MS
    in_window = (start_ms <= EPOCH_TIMES_MS) & (end_ms >= EPOCH_TIMES_MS)
    target_means = target_epochs[:, in_window].mean(1)
    standard_means = standard_epochs[:, in_window].mean(1)
    # Welch's t-test does not assume that both groups have the same variance.
    t_test = stats.ttest_ind(target_means, standard_means, equal_var=False)
    measures["mean_300_500_target_uV"] = float(target_means.mean())
    measures["mean_300_500_standard_uV"] = float(standard_means.mean())
    measures["welch_t"] = float(t_test.statistic)
    measures["welch_p"] = float(t_test.pvalue)
    measures["perm_p_one_sided"] = calculate_permutation_p_value(
        target_means, standard_means
    )
    return measures


def summarise_behaviour(events):
    """Count hits and false alarms and summarise the reaction time."""
    targets = events[events.event_type == "target"]
    standards = events[events.event_type == "standard"]
    return {
        "targets": len(targets),
        "standards": len(standards),
        "hits": int((targets.response == "hit").sum()),
        "false_alarms": int((standards.response == "false_alarm").sum()),
        "RT_mean_ms": float(targets.rt_ms.mean()),
        "RT_sd_ms": float(targets.rt_ms.std()),
        # SOA: time from the start of one tone to the start of the next
        "SOA_ms": [float(events.soa_ms.min()), float(events.soa_ms.max())],
    }


def draw_erp_panel(axis, channel, epochs_by_tone, measures):
    """Draw the average responses at one electrode, with their standard errors."""
    for tone, color, label in (
        ("standard", BLUE, "standard 1 kHz"),
        ("target", ORANGE, "target 2 kHz"),
    ):
        epochs = epochs_by_tone[tone]
        average, error = epochs.mean(0), calculate_standard_error(epochs)
        axis.fill_between(
            EPOCH_TIMES_MS,
            average - error,
            average + error,
            color=color,
            alpha=0.2,
            lw=0,
        )
        axis.plot(
            EPOCH_TIMES_MS, average, color=color, label=f"{label} (n={len(epochs)})"
        )
    axis.plot(
        EPOCH_TIMES_MS,
        epochs_by_tone["target"].mean(0) - epochs_by_tone["standard"].mean(0),
        color=INK,
        lw=1.1,
        ls="--",
        label="target - standard",
    )
    axis.axvline(0, color=LIGHT_INK, lw=0.8)
    axis.axhline(0, color=LIGHT_INK, lw=0.8)
    axis.axvspan(*P300_WINDOW_MS, color=GREY, alpha=0.2, lw=0)
    difference = (
        measures["mean_300_500_target_uV"] - measures["mean_300_500_standard_uV"]
    )
    axis.set_title(
        f"{channel}: 300-500 ms diff = {difference:.1f} µV, "
        f"p = {measures['perm_p_one_sided']:.3f}",
        loc="left",
        fontsize=9.5,
    )
    axis.set_xlabel("Time from tone onset (ms)")
    axis.set_ylabel("µV (positive up)")
    axis.set_xlim(-200, 800)


def draw_oddball_figure(epochs, results, scan, run_start_s):
    """Draw the responses at Cz and Oz and the clock-alignment scan."""
    figure, axes = plt.subplots(
        1, 3, figsize=(13, 4), gridspec_kw={"width_ratios": [1, 1, 0.8]}
    )
    for axis, channel in zip(axes[:2], ("Cz", "Oz"), strict=True):
        draw_erp_panel(axis, channel, epochs[channel], results[channel]["erp"])
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")

    axes[2].plot(scan[:, 0], scan[:, 1], color=INK, lw=0.8)
    axes[2].axvline(run_start_s, color=ORANGE, lw=1.2)
    axes[2].axvspan(
        *START_WINDOW_ALLOWED_BY_CLOCKS_S,
        color=GREY,
        alpha=0.3,
        lw=0,
        label="window allowed by clocks",
    )
    axes[2].set_xlabel("Assumed run start in EDF (s)")
    axes[2].set_ylabel("N1-P2 of standards, window means (µV)")
    axes[2].set_title(
        f"Clock alignment: best = {run_start_s:.2f} s", loc="left", fontsize=9.5
    )
    axes[2].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / "exp2_auditory_oddball_erp.png")
    save_panels(figure, axes, ["exp2_erp_cz", "exp2_erp_oz", "exp2_alignment_scan"])
    plt.close(figure)


def draw_single_trials(epochs_by_tone):
    """Draw every single epoch at Cz as one coloured row: standards, then targets."""
    figure, axis = plt.subplots(figsize=(6, 4))
    all_epochs = np.r_[epochs_by_tone["standard"], epochs_by_tone["target"]]
    image = axis.imshow(
        all_epochs,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-30,
        vmax=30,
        extent=[EPOCH_TIMES_MS[0], EPOCH_TIMES_MS[-1], len(all_epochs), 0],
    )
    axis.axhline(len(epochs_by_tone["standard"]), color=INK, lw=1)
    axis.set_xlabel("Time from tone onset (ms)")
    axis.set_ylabel("Trial (standards above line, targets below)")
    axis.grid(False)
    figure.colorbar(image, label="µV")
    axis.set_title("Single trials at Cz", loc="left")
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / "exp2_single_trials_cz.png")
    plt.close(figure)


def analyse_auditory_oddball():
    """Run experiment 2 and return its results."""
    recording = LinkedEarRecording(find_raw_file("exp2_edf"), ["Cz", "Oz"])
    all_events, tones = load_tone_events()

    # Step 1: match the clocks. The best start is the one with the largest N1-P2 complex.
    scan = scan_run_start_times(recording, tones)
    run_start_s = float(scan[np.argmax(scan[:, 1]), 0])
    results = {
        "T0_edf_s": run_start_s,
        "laptop_minus_natus_s": calculate_clock_offset(
            all_events.utc.iloc[0], run_start_s
        ),
        "scan_peak": float(scan[:, 1].max()),
        "scan_median": float(np.median(scan[:, 1])),
    }

    # Step 2: cut the epochs and measure the averages at both electrodes.
    epochs = {}
    for channel in ("Cz", "Oz"):
        time_s, signal_uv = recording.get_filtered_signal(channel, *ERP_PASS_BAND_HZ)
        epochs[channel], results[channel] = cut_clean_tone_epochs(
            time_s, signal_uv, tones, run_start_s
        )
        results[channel]["erp"] = measure_erp(epochs[channel])

    results["behaviour"] = summarise_behaviour(all_events)
    draw_oddball_figure(epochs, results, scan, run_start_s)
    draw_single_trials(epochs["Cz"])
    return results


# ================================== experiment 3: Collatz mental arithmetic
def measure_collatz_blocks(recording, sync_time_s):
    """Compute the band powers of every block at Oz and Cz.

    Returns
    -------
    block_table : pandas.DataFrame
        One row per channel and block, with the mean power of each band.
    window_powers : dict
        (channel, category) -> band -> list with the power of every 2-s window.
    """
    rows, window_powers = [], {}
    for channel in ("Oz", "Cz"):
        time_s, signal_uv = recording.get_filtered_signal(
            channel, *SPECTRUM_PASS_BAND_HZ
        )
        for category, blocks in COLLATZ_BLOCKS_S.items():
            powers_of_category = {band: [] for band in FREQUENCY_BANDS_HZ}
            for block_number, (start_s, end_s) in enumerate(blocks, start=1):
                windows, number_rejected = split_into_clean_windows(
                    cut_time_window(
                        time_s, signal_uv, sync_time_s + start_s, sync_time_s + end_s
                    )
                )
                powers = calculate_band_powers_per_window(windows)
                rows.append(
                    {
                        "ch": channel,
                        "kind": category,
                        "block": block_number,
                        "start_s": start_s,
                        "end_s": end_s,
                        "n_win": len(windows),
                        "rejected": number_rejected,
                        **{f"{b}_uV2": float(np.mean(v)) for b, v in powers.items()},
                    }
                )
                for band in FREQUENCY_BANDS_HZ:
                    powers_of_category[band] += list(powers[band])
            window_powers[channel, category] = powers_of_category
    return pd.DataFrame(rows), window_powers


def compare_conditions_with_rest(window_powers, channel, band):
    """Compare math and check blocks with clean rest, for one channel and band.

    The Mann-Whitney test is two-sided here: power may go up or down.
    """
    rest = np.array(window_powers[channel, "rest"][band])
    comparison = {"rest_mean": float(rest.mean()), "n_rest": len(rest)}
    for category in ("math", "check"):
        powers = np.array(window_powers[channel, category][band])
        comparison[f"{category}_mean"] = float(powers.mean())
        comparison[f"{category}_change_pct"] = float(
            calculate_percent_change(powers.mean(), rest.mean())
        )
        comparison[f"{category}_mw_p"] = float(stats.mannwhitneyu(powers, rest).pvalue)
        comparison[f"n_{category}"] = len(powers)
    return comparison


def calculate_alpha_change_by_trial(block_table):
    """Return the alpha change of each math trial.

    Trial 1 is compared with the rest just before it. Trials 2 and 3 follow a "check" rest,
    which is not a clean baseline, so they are compared with the mean of the clean rests.
    """
    changes = []
    for trial in (1, 2, 3):
        for channel in ("Oz", "Cz"):
            blocks = block_table[block_table.ch == channel]
            is_trial = (blocks.kind == "math") & (blocks.block == trial)
            alpha_math = blocks[is_trial].alpha_uV2.item()
            rests = blocks[blocks.kind == "rest"]
            if trial == 1:
                alpha_baseline = rests[rests.block == 2].alpha_uV2.item()
                baseline_name = "rest just before"
            else:
                alpha_baseline = rests.alpha_uV2.mean()
                baseline_name = "mean of clean rests"
            changes.append(
                {
                    "ch": channel,
                    "trial": trial,
                    "alpha_math": alpha_math,
                    "alpha_baseline": alpha_baseline,
                    "baseline": baseline_name,
                    "alpha_change_pct": calculate_percent_change(
                        alpha_math, alpha_baseline
                    ),
                }
            )
    return changes


def repeat_without_end_of_math_blocks(recording, sync_time_s, window_powers):
    """Repeat the comparison of math with rest without the last 4 s of each math block.

    The subject starts to move the mouth there. If the result stays the same, it was not
    caused by muscle activity.
    """
    results = {}
    for channel in ("Oz", "Cz"):
        time_s, signal_uv = recording.get_filtered_signal(
            channel, *SPECTRUM_PASS_BAND_HZ
        )
        math_powers = {band: [] for band in FREQUENCY_BANDS_HZ}
        for start_s, end_s in COLLATZ_BLOCKS_S["math"]:
            windows, _ = split_into_clean_windows(
                cut_time_window(
                    time_s,
                    signal_uv,
                    sync_time_s + start_s,
                    sync_time_s + end_s - SPEECH_MARGIN_S,
                )
            )
            for band, powers in calculate_band_powers_per_window(windows).items():
                math_powers[band] += list(powers)
        results[channel] = {}
        for band in FREQUENCY_BANDS_HZ:
            math = np.array(math_powers[band])
            rest = np.array(window_powers[channel, "rest"][band])
            results[channel][band] = {
                "math_trim4s_change_pct": float(
                    calculate_percent_change(math.mean(), rest.mean())
                ),
                "mw_p": float(stats.mannwhitneyu(math, rest).pvalue),
                "n_math": len(math),
            }
    return results


def draw_band_change_panel(axis, channel, comparison_by_band):
    """Draw the change of every band against clean rest as bars (* means p < 0.05)."""
    bands = list(FREQUENCY_BANDS_HZ)
    positions = np.arange(len(bands))
    bar_width = 0.36
    for shift, category, color, label in (
        (-bar_width / 2, "check", GREY, "rest, re-checking"),
        (bar_width / 2, "math", ORANGE, "Collatz"),
    ):
        changes = [comparison_by_band[b][f"{category}_change_pct"] for b in bands]
        axis.bar(positions + shift, changes, bar_width * 0.92, color=color, label=label)
        for i, (band, change) in enumerate(zip(bands, changes, strict=True)):
            is_significant = comparison_by_band[band][f"{category}_mw_p"] < 0.05
            axis.text(
                i + shift,
                change + (2 if change >= 0 else -2),
                f"{change:+.0f}%" + ("*" if is_significant else ""),
                ha="center",
                va="bottom" if change >= 0 else "top",
                fontsize=7.5,
                color=INK,
            )
    axis.axhline(0, color=LIGHT_INK, lw=0.8)
    axis.set_ylim(-75, 75)
    axis.set_xticks(positions, bands)
    axis.set_ylabel("Change vs clean rest (%)")
    axis.set_title(f"{channel}: band power vs clean rest (* p < 0.05)", loc="left")


def draw_collatz_figure(recording, sync_time_s, results):
    """Draw spectrogram, alpha power over time and band changes of experiment 3."""
    math, rest, check = (COLLATZ_BLOCKS_S[name] for name in ("math", "rest", "check"))
    figure = plt.figure(figsize=(11, 8))
    grid = figure.add_gridspec(3, 2, height_ratios=[1.3, 1, 1.2])

    # Top: spectrogram at Oz, with bars above the math and check blocks
    spectrogram_axis = figure.add_subplot(grid[0, :])
    segment_start_s, signals = recording.segments[0]
    draw_spectrogram(spectrogram_axis, signals["Oz"], segment_start_s - sync_time_s)
    for start_s, end_s in math:
        spectrogram_axis.axvspan(
            start_s - 1, end_s, ymin=0.96, ymax=1, color=ORANGE, lw=0
        )
    for start_s, end_s in check:
        spectrogram_axis.axvspan(
            start_s, end_s, ymin=0.96, ymax=1, color=LIGHT_INK, lw=0
        )
    spectrogram_axis.set_xlim(-5, 196)
    spectrogram_axis.set_ylabel("Frequency (Hz)")
    spectrogram_axis.set_title(
        "Oz spectrogram (dB); orange bars = Collatz, grey = rest while re-checking (eyes closed throughout)",
        loc="left",
    )
    spectrogram_axis.grid(False)

    # Middle: alpha power over time (alpha signal squared, then smoothed over 2 s)
    alpha_axis = figure.add_subplot(grid[1, :], sharex=spectrogram_axis)
    for channel, color, line_style in (("Oz", INK, "-"), ("Cz", LIGHT_INK, "--")):
        time_s, alpha_uv = recording.get_filtered_signal(channel, 8, 13)
        alpha_axis.plot(
            time_s - sync_time_s,
            smooth_with_moving_average(np.nan_to_num(alpha_uv) ** 2, 2),
            color=color,
            lw=1,
            label=f"{channel} alpha power (2 s smoothing)",
            ls=line_style,
        )
    shade_time_spans(alpha_axis, math, ORANGE, "math")
    shade_time_spans(alpha_axis, rest, BLUE, "clean rest", alpha=0.12)
    shade_time_spans(alpha_axis, check, GREY, "rest, re-checking answer", alpha=0.35)
    alpha_axis.set_ylabel("µV²")
    alpha_axis.set_xlabel("Time from SYNC beep (s)")
    alpha_axis.legend(
        frameon=False, fontsize=8, ncol=5, loc="lower left", bbox_to_anchor=(0, 1.0)
    )

    # Bottom: change of each band against clean rest
    for column, channel in enumerate(("Oz", "Cz")):
        axis = figure.add_subplot(grid[2, column])
        draw_band_change_panel(axis, channel, results[channel])
        if column == 0:
            axis.legend(frameon=False, fontsize=8, loc="upper left")
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / "exp3_collatz_mental_arithmetic.png")
    plt.close(figure)


def analyse_collatz(laptop_minus_natus_s):
    """Run experiment 3 and return its results.

    Parameters
    ----------
    laptop_minus_natus_s : float
        Clock offset found in experiment 2.
    """
    recording = LinkedEarRecording(find_raw_file("exp3_edf"), ["Cz", "Oz"])
    # Time of the SYNC beep in the recording: laptop time, corrected to the Natus clock.
    sync_time_s = (
        COLLATZ_LAPTOP_START.timestamp()
        - laptop_minus_natus_s
        - COLLATZ_EDF_START.timestamp()
        + SYNC_BEEP_AFTER_RUN_START_S
    )
    results = {"sync_edf_s": float(sync_time_s), "blocks_s_from_sync": COLLATZ_BLOCKS_S}

    block_table, window_powers = measure_collatz_blocks(recording, sync_time_s)
    block_table.to_csv(ANALYSIS_FOLDER / "exp3_block_bandpower.csv", index=False)
    for channel in ("Oz", "Cz"):
        results[channel] = {
            band: compare_conditions_with_rest(window_powers, channel, band)
            for band in FREQUENCY_BANDS_HZ
        }
    results["alpha_change_by_trial"] = calculate_alpha_change_by_trial(block_table)
    results["sensitivity_math_without_last_4s"] = repeat_without_end_of_math_blocks(
        recording, sync_time_s, window_powers
    )
    task_log = pd.read_csv(find_raw_file("exp3_log"), comment="#")
    results["answers"] = task_log[task_log.event == "answer entered"].details.tolist()
    draw_collatz_figure(recording, sync_time_s, results)
    return results


def main():
    """Analyse the three experiments and save all numbers in results.json."""
    results = {
        "exp1": analyse_eyes_open_closed(),
        "exp2": analyse_auditory_oddball(),
    }
    results["exp3"] = analyse_collatz(results["exp2"]["laptop_minus_natus_s"])
    results_text = json.dumps(results, indent=2, default=float)
    (ANALYSIS_FOLDER / "results.json").write_text(results_text)
    print(results_text)


if __name__ == "__main__":
    main()
