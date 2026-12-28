"""Signal processing exercises on the three EEG recordings (report chapter 8).

    python signal_exercises.py [TABLE_FOLDER]

Run ``eeg_analysis.py`` first. This script needs PyWavelets and scikit-learn on top of the
packages of the other scripts. It follows the course sheet "Laboratory Exercises and
Projects on Biomedical Signal Analysis":

1. signals as vectors, peaks and convolution, detection of blinks
2. epochs and synchronized averaging
3. features (mean, variance, RMS, ...)
4. power spectral density in decibels
5. removal of the 50 Hz mains hum
6. independent component analysis (ICA)
7. wavelets, and a comparison of FFT, STFT and wavelet transform

Files written
-------------
- figures/ex_*.png, with a copy in 03_results/charts
- exercise_results.json
- tables 6 to 12 in 03_results/tables, as CSV and as one Excel workbook
"""

import json
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pywt
from scipy import signal
from sklearn.decomposition import FastICA

sys.path.insert(0, str(Path(__file__).resolve().parent))
from edfd import read_edfd
from eeg_analysis import (
    ANALYSIS_FOLDER,
    BLUE,
    EPOCH_TIMES_MS,
    ERP_PASS_BAND_HZ,
    FIGURE_FOLDER,
    FREQUENCY_BANDS_HZ,
    GREY,
    INK,
    LIGHT_INK,
    MAINS_FREQUENCY_HZ,
    NOTCH_QUALITY_FACTOR,
    ORANGE,
    PROJECT_FOLDER,
    SAMPLING_RATE_HZ,
    SPECTRUM_PASS_BAND_HZ,
    LinkedEarRecording,
    cut_clean_tone_epochs,
    cut_time_window,
    find_raw_file,
    integrate_band_power,
    load_tone_events,
)

GREEN = "#00b894"
MAIN_RESULTS = json.loads((ANALYSIS_FOLDER / "results.json").read_text())
SYNC_TIME_S = MAIN_RESULTS["exp3"]["sync_edf_s"]
ODDBALL_START_S = MAIN_RESULTS["exp2"]["T0_edf_s"]

# The eight 10-s windows of the exercises: (state, experiment, electrode, start time)
EXERCISE_WINDOW_S = 10
EXERCISE_SAMPLES = int(EXERCISE_WINDOW_S * SAMPLING_RATE_HZ)
EXERCISE_WINDOWS = [
    ("Eyes open", 1, "O1", 10.0),
    ("Eyes closed", 1, "O1", 40.0),
    ("Oddball (eyes open)", 2, "Cz", 40.0),
    ("Clean rest", 3, "Cz", SYNC_TIME_S + 45),
    ("Collatz", 3, "Cz", SYNC_TIME_S + 68),
    ("Oddball (eyes open)", 2, "Oz", 40.0),
    ("Clean rest", 3, "Oz", SYNC_TIME_S + 45),
    ("Collatz", 3, "Oz", SYNC_TIME_S + 68),
]
EYES_CLOSED_BLOCK_S = (32.4, 62.1)
EYES_CLOSED_MARK_S = 31.42


# =================================================================== common steps
def choose_table_folder():
    """Return the folder given on the command line, or the default table folder."""
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    if (PROJECT_FOLDER.parent / "02_raw_data").exists():  # inside the submission folder
        return PROJECT_FOLDER.parent / "03_results" / "tables"
    return PROJECT_FOLDER / "final_submission" / "03_results" / "tables"


def save_figure(figure, name):
    """Save a figure as figures/ex_<name>.png and close it."""
    figure.savefig(FIGURE_FOLDER / f"ex_{name}.png", dpi=200)
    plt.close(figure)


def calculate_rms(values):
    """Return the root mean square: square, average, take the square root."""
    return float(np.sqrt(np.mean(np.square(values))))


def load_cleaned_signals():
    """Return (experiment, electrode) -> (time, cleaned signal), 0.5-45 Hz."""
    signals = {}
    for experiment, file_key, channels in (
        (1, "exp1_edf", ["O1"]),
        (2, "exp2_edf", ["Cz", "Oz"]),
        (3, "exp3_edf", ["Cz", "Oz"]),
    ):
        recording = LinkedEarRecording(find_raw_file(file_key), channels)
        for channel in channels:
            signals[experiment, channel] = recording.get_filtered_signal(
                channel, *SPECTRUM_PASS_BAND_HZ
            )
    return signals


def cut_exercise_windows(signals):
    """Return (state, electrode) -> the 10-s window used in the exercises."""
    windows = {}
    for state, experiment, channel, start_s in EXERCISE_WINDOWS:
        time_s, signal_uv = signals[experiment, channel]
        window = cut_time_window(
            time_s, signal_uv, start_s, start_s + EXERCISE_WINDOW_S
        )[:EXERCISE_SAMPLES]
        assert len(window) == EXERCISE_SAMPLES, (state, channel, len(window))
        windows[state, channel] = window
    return windows


def load_tone_epochs_at_cz():
    """Return the clean standard and target epochs at Cz, one epoch per row."""
    _, tones = load_tone_events()
    recording = LinkedEarRecording(find_raw_file("exp2_edf"), ["Cz"])
    time_s, signal_uv = recording.get_filtered_signal("Cz", *ERP_PASS_BAND_HZ)
    epochs, _ = cut_clean_tone_epochs(time_s, signal_uv, tones, ODDBALL_START_S)
    return epochs["standard"], epochs["target"]


# ====================================== 1. signals, peaks, convolution, blinks
def draw_two_windows(windows):
    """Draw eyes open and eyes closed in separate panels, then in one panel."""
    time_s = np.arange(EXERCISE_SAMPLES) / SAMPLING_RATE_HZ
    eyes_open, eyes_closed = windows["Eyes open", "O1"], windows["Eyes closed", "O1"]
    figure, axes = plt.subplots(
        3, 1, figsize=(8, 5.4), sharex=True, sharey=True, layout="constrained"
    )
    axes[0].plot(time_s, eyes_open, color=BLUE, lw=0.8)
    axes[1].plot(time_s, eyes_closed, color=ORANGE, lw=0.8)
    axes[2].plot(time_s, eyes_closed, color=ORANGE, lw=0.8, label="Eyes closed")
    axes[2].plot(time_s, eyes_open, color=BLUE, lw=0.8, ls="--", label="Eyes open")
    titles = ("Eyes open", "Eyes closed", "Both in one figure")
    for axis, title in zip(axes, titles, strict=True):
        axis.set_title(title, loc="left")
        axis.set_ylabel("O1 (µV)")
    axes[2].legend(frameon=False, ncol=2, loc="upper right", fontsize=8)
    axes[2].set_xlabel("Time in window (s)")
    axes[2].set_xlim(0, 10)
    save_figure(figure, "windows")


def smooth_by_convolution(values, length=7):
    """Smooth a signal: convolve it with a kernel of equal weights (a moving average)."""
    kernel = np.ones(length) / length
    return np.convolve(values, kernel, mode="same")


def detect_peaks(smoothed_uv):
    """Return the positions of the alpha peaks in a smoothed signal.

    A peak counts if it stands at least 15 uV above its surroundings and lies at least
    0.06 s after the previous one, because an alpha cycle lasts about 0.1 s.
    """
    positions, _ = signal.find_peaks(
        smoothed_uv, prominence=15, distance=int(0.06 * SAMPLING_RATE_HZ)
    )
    return positions


def analyse_peaks(windows):
    """Count the alpha peaks with the eyes open and closed, and draw them."""
    time_s = np.arange(EXERCISE_SAMPLES) / SAMPLING_RATE_HZ
    figure, axes = plt.subplots(
        2, 1, figsize=(8, 4.2), sharex=True, sharey=True, layout="constrained"
    )
    results = {}
    for axis, state, color in zip(
        axes, ("Eyes open", "Eyes closed"), (BLUE, ORANGE), strict=True
    ):
        original = windows[state, "O1"]
        smoothed = smooth_by_convolution(original)
        peaks = detect_peaks(smoothed)
        intervals_s = np.diff(peaks) / SAMPLING_RATE_HZ
        results[state] = {
            "n": len(peaks),
            # rate = 1 / time between peaks; the median ignores single long gaps
            "median_rate_Hz": float(1 / np.median(intervals_s))
            if len(intervals_s)
            else None,
            "mean_height_uV": float(smoothed[peaks].mean()) if len(peaks) else None,
            "rms_raw": calculate_rms(original),
            "rms_smooth": calculate_rms(smoothed),
        }
        axis.plot(time_s, original, color=GREY, lw=0.7, label="Signal")
        axis.plot(time_s, smoothed, color=color, lw=1.1, label="After convolution")
        axis.plot(
            time_s[peaks], smoothed[peaks], "v", color=INK, ms=4, label="Detected peak"
        )
        axis.set_title(f"{state}: {len(peaks)} peaks", loc="left")
        axis.set_ylabel("O1 (µV)")
        axis.legend(frameon=False, ncol=3, fontsize=8, loc="upper right")
    axes[1].set_xlabel("Time in window (s)")
    axes[1].set_xlim(0, 10)
    axes[1].set_ylim(-60, 80)
    save_figure(figure, "peaks")
    return results


def differentiate_signal(values):
    """Return the slope of a signal (per second) from the samples on either side."""
    slope_kernel = np.array([1, 0, -1]) * SAMPLING_RATE_HZ / 2
    return np.convolve(values, slope_kernel, mode="same")


def integrate_moving_window(values, length_s=0.4):
    """Return the mean of a signal in a moving window."""
    number_of_samples = int(length_s * SAMPLING_RATE_HZ)
    kernel = np.ones(number_of_samples) / number_of_samples
    return np.convolve(values, kernel, mode="same")


def detect_blinks(signals):
    """Find the three SYNC blinks with a chain of four simple operations.

    1. band-pass 1-8 Hz: keeps the slow, large blink
    2. differentiator:   makes steep slopes large
    3. squaring:         makes all values positive and large ones dominate
    4. moving window:    joins the pieces of one blink into a single bump

    A blink is where the last curve passes 30 % of its maximum. The same chain is used to
    find heart beats in the ECG.
    """
    time_s, cz_uv = signals[3, "Cz"]
    # Work on 3 s more than needed on each side, so the filter edges can be cut off.
    nearby = (time_s >= SYNC_TIME_S - 9) & (time_s <= SYNC_TIME_S + 15)
    time_s, cz_uv = time_s[nearby] - SYNC_TIME_S, cz_uv[nearby]

    bandpass = signal.butter(2, [1, 8], "band", fs=SAMPLING_RATE_HZ, output="sos")
    slow_uv = signal.sosfiltfilt(bandpass, cz_uv)
    slope = differentiate_signal(slow_uv)
    energy = slope**2
    detector = integrate_moving_window(energy)

    shown = (time_s >= -6) & (time_s <= 12)
    time_s, cz_uv, slow_uv, slope, energy, detector = (
        values[shown] for values in (time_s, cz_uv, slow_uv, slope, energy, detector)
    )

    threshold = 0.3 * detector.max()
    # +1 where the curve rises above the threshold, -1 where it falls below it
    crossings = np.flatnonzero(np.diff(np.r_[0, detector > threshold, 0]))
    events_s = [
        (float(time_s[first]), float(time_s[end - 1]))
        for first, end in crossings.reshape(-1, 2)
    ]
    is_quiet = (time_s < events_s[0][0] - 0.5) | (time_s > events_s[-1][1] + 0.5)
    results = {
        "events_from_sync_s": events_s,
        "peak_over_quiet_median": float(detector.max() / np.median(detector[is_quiet])),
        "largest_quiet_over_peak": float(detector[is_quiet].max() / detector.max()),
    }

    figure, axes = plt.subplots(
        5, 1, figsize=(8, 6.6), sharex=True, layout="constrained"
    )
    steps = [
        (cz_uv, "Cz, 0.5-45 Hz (µV)"),
        (slow_uv, "1. Band-pass 1-8 Hz (µV)"),
        (slope, "2. Differentiator (µV/s)"),
        (energy, "3. Squaring (µV²/s²)"),
        (detector, "4. Moving-window integrator, 0.4 s (µV²/s²)"),
    ]
    for axis, (values, title) in zip(axes, steps, strict=True):
        axis.plot(time_s, values, color=BLUE, lw=1)
        axis.set_title(title, loc="left", fontsize=9)
    axes[4].axhline(threshold, color=LIGHT_INK, ls="--", lw=1)
    for start_s, end_s in events_s:
        axes[4].axvspan(start_s, end_s, color=ORANGE, alpha=0.25, lw=0)
    axes[4].set_xlabel("Time from the SYNC beep (s)")
    axes[4].set_xlim(-6, 12)
    save_figure(figure, "blink_detector")
    return results


# ============================================= 2. epochs and synchronized averaging
def draw_all_epochs(epochs, color, columns, name, figure_size, title):
    """Draw every epoch in its own small panel; the last panel holds the average."""
    rows = int(np.ceil((len(epochs) + 1) / columns))
    figure, axes = plt.subplots(
        rows, columns, figsize=figure_size, sharex=True, sharey=True
    )
    figure.subplots_adjust(
        left=0.08, right=0.99, top=0.94, bottom=0.07, wspace=0.08, hspace=0.12
    )
    panels = axes.ravel()
    for i, axis in enumerate(panels):
        axis.grid(False)
        axis.tick_params(labelsize=8)
        if i > len(epochs):  # empty panel after the average
            axis.axis("off")
            continue
        is_average = i == len(epochs)
        axis.axhline(0, color=GREY, lw=0.5)
        axis.axvline(0, color=GREY, lw=0.5)
        axis.plot(
            EPOCH_TIMES_MS,
            epochs.mean(0) if is_average else epochs[i],
            color=INK if is_average else color,
            lw=1.6 if is_average else 0.7,
        )
        axis.text(
            0.04,
            0.84,
            "Mean" if is_average else str(i + 1),
            transform=axis.transAxes,
            fontsize=8,
            fontweight="bold" if is_average else None,
        )
    panels[0].set_ylim(-60, 60)
    panels[0].set_xticks([0, 500])
    figure.supxlabel("Time from tone onset (ms)", fontsize=9)
    figure.supylabel("Cz (µV)", fontsize=9)
    figure.suptitle(title, fontsize=10)
    save_figure(figure, name)


def measure_averaging_quality(epochs):
    """Measure signal-to-noise ratio and distance for a group of M epochs.

    The spread of the epochs around their average gives the noise power of one trial.
    Averaging divides it by M. The power of the average holds the signal plus this rest of
    the noise, so subtracting the rest gives the signal power.
    """
    number_of_epochs, number_of_samples = epochs.shape
    average = epochs.mean(0)
    noise_power = np.sum((epochs - average) ** 2) / (
        number_of_samples * (number_of_epochs - 1)
    )
    power_of_average = np.mean(average**2)
    signal_power = power_of_average - noise_power / number_of_epochs
    # Euclidean distance: length of the difference between an epoch and the average
    distances_uv = np.sqrt(np.sum((epochs - average) ** 2, axis=1))
    return {
        "M": number_of_epochs,
        "avg_rms_uV": float(np.sqrt(power_of_average)),
        "noise_rms_uV": float(np.sqrt(noise_power)),
        "residual_noise_uV": float(np.sqrt(noise_power / number_of_epochs)),
        "signal_power_uV2": float(signal_power),
        "snr_trial": float(signal_power / noise_power),
        "snr_average": float(signal_power / (noise_power / number_of_epochs)),
        "distance_uV": float(np.mean(distances_uv)),
    }


# Groups of 6, 8, 12 and 24 trials taken from the first 24: (first trial, last trial + 1)
AVERAGING_GROUPS = [
    (first, first + size) for size in (6, 8, 12, 24) for first in range(0, 24, size)
]


def draw_average_of_six_targets(target_epochs):
    """Draw target trials 1 to 6, their average, and the average of 24 trials."""
    figure, axes = plt.subplots(
        4, 2, figsize=(8, 7), sharex=True, sharey=True, layout="constrained"
    )
    panels = axes.ravel()
    for i in range(6):
        panels[i].plot(EPOCH_TIMES_MS, target_epochs[i], color=ORANGE, lw=0.9)
        panels[i].set_title(f"Target trial {i + 1}", loc="left", fontsize=9)
    for axis, count, title in (
        (panels[6], 6, "Average of trials 1-6"),
        (panels[7], 24, "Average of trials 1-24, for comparison"),
    ):
        axis.plot(EPOCH_TIMES_MS, target_epochs[:count].mean(0), color=INK, lw=1.6)
        axis.set_title(title, loc="left", fontsize=9)
    for axis in panels:
        axis.axvline(0, color=LIGHT_INK, lw=0.7)
        axis.set_ylabel("Cz (µV)", fontsize=8)
    for axis in axes[-1]:
        axis.set_xlabel("Time from tone onset (ms)")
    save_figure(figure, "average_1_6")


def draw_averages_of_groups(target_epochs):
    """Draw the averages of groups of 6, 8, 12 and 24 target trials."""
    figure, axes = plt.subplots(
        1, 4, figsize=(8.4, 3), sharey=True, layout="constrained"
    )
    line_styles = ((BLUE, "-"), (ORANGE, "-"), (GREEN, "-"), (LIGHT_INK, "--"))
    for axis, size in zip(axes, (6, 8, 12, 24), strict=True):
        groups = [(a, b) for a, b in AVERAGING_GROUPS if b - a == size]
        for (first, end), (color, line_style) in zip(groups, line_styles, strict=False):
            axis.plot(
                EPOCH_TIMES_MS,
                target_epochs[first:end].mean(0),
                color=color,
                ls=line_style,
                lw=1.1,
                label=f"{first + 1}-{end}",
            )
        axis.set_title(f"M = {size}", loc="left")
        axis.legend(
            frameon=False,
            fontsize=7,
            loc="lower left",
            ncol=2 if size == 6 else 1,
            handlelength=1.2,
            columnspacing=0.8,
        )
        axis.axvline(0, color=LIGHT_INK, lw=0.7)
        axis.set_xlabel("Time (ms)")
    axes[0].set_ylim(-20, 23)
    axes[0].set_ylabel("Cz, average of M targets (µV)")
    save_figure(figure, "average_groups")


def analyse_averaging(standard_epochs, target_epochs):
    """Measure how the average improves with the number of trials."""
    after_tone = EPOCH_TIMES_MS >= 0  # the baseline before the tone is left out
    rows = []
    for tone, epochs in (("Target", target_epochs), ("Standard", standard_epochs)):
        average_of_24 = epochs[:24].mean(0)
        for first, end in [*AVERAGING_GROUPS, (0, len(epochs))]:
            group = epochs[first:end]
            difference = group.mean(0) - average_of_24
            rows.append(
                {
                    "tone": tone,
                    "trials": f"{first + 1}-{end}",
                    **measure_averaging_quality(group[:, after_tone]),
                    "rms_from_1_24_uV": calculate_rms(difference[after_tone]),
                }
            )
    draw_average_of_six_targets(target_epochs)
    draw_averages_of_groups(target_epochs)
    return pd.DataFrame(rows)


# =================================================================== 3. features
def calculate_features(windows):
    """Return mean, variance, SD, mean square, RMS and range of every 10-s window."""
    rows = []
    for state, _, channel, _ in EXERCISE_WINDOWS:
        values = windows[state, channel]
        mean_square = np.mean(values**2)
        rows.append(
            {
                "state": state,
                "channel": channel,
                "mean_uV": values.mean(),
                "variance_uV2": values.var(),  # divides by N, not N - 1
                "sd_uV": values.std(),
                "ms_uV2": mean_square,
                "rms_uV": np.sqrt(mean_square),
                "min_uV": values.min(),
                "max_uV": values.max(),
            }
        )
    return pd.DataFrame(rows)


# ================================================== 4. power spectral density in dB
def calculate_spectrum_in_decibels(values, window_s=2):
    """Return frequencies and Welch spectrum in dB relative to 1 uV^2/Hz."""
    frequencies_hz, power_density = signal.welch(
        values,
        SAMPLING_RATE_HZ,
        nperseg=min(len(values), int(window_s * SAMPLING_RATE_HZ)),
    )
    return frequencies_hz, 10 * np.log10(power_density)


def find_dominant_rhythms(windows):
    """Draw signal and spectrum of every 10-s window and name its strongest band."""
    time_s = np.arange(EXERCISE_SAMPLES) / SAMPLING_RATE_HZ
    figure, axes = plt.subplots(
        len(EXERCISE_WINDOWS),
        2,
        figsize=(8, 11),
        sharex="col",
        sharey="col",
        layout="constrained",
        gridspec_kw={"width_ratios": [2, 1]},
    )
    rows = []
    for (signal_axis, spectrum_axis), (state, _, channel, _) in zip(
        axes, EXERCISE_WINDOWS, strict=True
    ):
        values = windows[state, channel]
        frequencies_hz, spectrum_db = calculate_spectrum_in_decibels(values)
        power_density = 10 ** (spectrum_db / 10)  # back from dB to uV^2/Hz
        band_powers = {
            band: integrate_band_power(frequencies_hz, power_density, low_hz, high_hz)
            for band, (low_hz, high_hz) in FREQUENCY_BANDS_HZ.items()
        }
        total_power = sum(band_powers.values())
        searched = (frequencies_hz >= 4) & (frequencies_hz <= 30)
        peak_hz = frequencies_hz[searched][np.argmax(power_density[searched])]
        rows.append(
            {
                "state": state,
                "channel": channel,
                **{f"{b}_pct": 100 * p / total_power for b, p in band_powers.items()},
                "largest_band": max(band_powers, key=band_powers.get),
                "peak_4_30_Hz": peak_hz,
                "peak_dB": spectrum_db[frequencies_hz == peak_hz][0],
            }
        )
        color = BLUE if "open" in state else ORANGE
        signal_axis.plot(time_s, values, color=color, lw=0.7)
        signal_axis.set_title(f"{channel}, {state}", loc="left", fontsize=9)
        signal_axis.set_ylabel("µV", fontsize=8)
        spectrum_axis.axvspan(8, 13, color="#000000", alpha=0.06, lw=0)
        spectrum_axis.plot(frequencies_hz, spectrum_db, color=color, lw=1.2)
        spectrum_axis.set_ylabel("dB", fontsize=8)
    # Axes are shared within a column, so setting the last row sets them all.
    signal_axis.set_xlim(0, 10)
    signal_axis.set_ylim(-70, 70)
    signal_axis.set_xlabel("Time in window (s)")
    spectrum_axis.set_xlim(0, 45)
    spectrum_axis.set_ylim(-20, 28)
    spectrum_axis.set_xlabel("Frequency (Hz)")
    save_figure(figure, "segments_psd")
    return pd.DataFrame(rows)


def compare_trial_spectrum_with_average(standard_epochs):
    """Compare the spectrum of single trials with the spectrum of their average.

    Averaging N trials divides the power of random noise by N, which is 10 log10(N) dB.
    """

    def calculate_periodogram(epoch):
        return signal.periodogram(epoch, SAMPLING_RATE_HZ, window="hann")

    trial_spectra = np.array(
        [calculate_periodogram(epoch)[1] for epoch in standard_epochs]
    )
    frequencies_hz, spectrum_of_average = calculate_periodogram(standard_epochs.mean(0))
    mean_trial_spectrum = trial_spectra.mean(0)

    shown = (frequencies_hz >= 1) & (frequencies_hz <= 20)
    figure, axis = plt.subplots(figsize=(6, 3.6), layout="constrained")
    for spectrum, color, label in (
        (trial_spectra[0], GREY, "One trial (first standard)"),
        (mean_trial_spectrum, ORANGE, "Mean PSD of the 157 single trials"),
        (spectrum_of_average, BLUE, "PSD of the average of 157 trials"),
    ):
        axis.plot(
            frequencies_hz[shown],
            10 * np.log10(spectrum[shown]),
            color=color,
            label=label,
        )
    axis.set_xlabel("Frequency (Hz)")
    axis.set_ylabel("PSD (dB re 1 µV²/Hz)")
    axis.legend(frameon=False, fontsize=8)
    save_figure(figure, "trial_psd")

    reduction_db = 10 * np.log10(mean_trial_spectrum / spectrum_of_average)
    results = {}
    for low_hz, high_hz in ((1, 8), (8, 13), (13, 20)):
        in_band = (frequencies_hz >= low_hz) & (frequencies_hz <= high_hz)
        results[f"{low_hz}-{high_hz} Hz"] = float(reduction_db[in_band].mean())
    results["expected_for_noise_dB"] = float(10 * np.log10(len(standard_epochs)))
    return results


# ================================================== 5. removal of the 50 Hz hum
def apply_fir_filter(coefficients, values):
    """Filter a signal with a symmetric FIR filter, without a delay.

    FIR = finite impulse response: each output is a weighted sum of nearby inputs. The
    signal is mirrored at both ends so that the output has the same length.
    """
    half_length = len(coefficients) // 2
    padded = np.pad(values, half_length, mode="reflect")
    return np.convolve(padded, coefficients, mode="valid")


def subtract_fitted_sine(values, window_s=1.0):
    """Remove the hum by fitting a 50 Hz sine in every window and subtracting it.

    A sine of any phase is a sum of a sine and a cosine, so two weights describe it. An
    offset and a slope are fitted as well, so slow EEG does not disturb the fit. Windows
    overlap by half; their Hann weights add up to one.
    """
    length = int(window_s * SAMPLING_RATE_HZ)
    padded = np.pad(values, length, mode="reflect")
    time_s = np.arange(length) / SAMPLING_RATE_HZ
    angle = 2 * np.pi * MAINS_FREQUENCY_HZ * time_s
    # Columns: sine, cosine, offset, slope
    model = np.c_[np.sin(angle), np.cos(angle), np.ones(length), time_s]
    weights = signal.windows.hann(length, sym=False)
    estimated_hum = np.zeros(len(padded))
    for start in range(0, len(padded) - length + 1, length // 2):
        window = slice(start, start + length)
        coefficients, *_ = np.linalg.lstsq(
            model * weights[:, None], padded[window] * weights, rcond=None
        )
        hum_in_window = model[:, :2] @ coefficients[:2]  # sine and cosine part only
        estimated_hum[window] += weights * hum_in_window
    return (padded - estimated_hum)[length:-length]


def calculate_line_amplitude(values, line_hz, upper_margin_hz=1.01):
    """Return the RMS amplitude (uV) within 1 Hz of a mains frequency.

    The upper margin is slightly above 1 Hz so that the last frequency is included.
    """
    frequencies_hz, power_density = signal.welch(
        values, SAMPLING_RATE_HZ, nperseg=int(4 * SAMPLING_RATE_HZ)
    )
    line_power = integrate_band_power(
        frequencies_hz, power_density, line_hz - 1, line_hz + upper_margin_hz
    )
    return float(np.sqrt(line_power))


def calculate_alpha_power(values):
    """Return the alpha power (uV^2) of a signal, from a Welch spectrum with 2-s windows."""
    frequencies_hz, power_density = signal.welch(
        values, SAMPLING_RATE_HZ, nperseg=int(2 * SAMPLING_RATE_HZ)
    )
    return float(integrate_band_power(frequencies_hz, power_density, 8, 13))


def design_line_filters():
    """Design the three frequency filters that are compared: notch, band-stop, FIR."""
    notch = signal.iirnotch(MAINS_FREQUENCY_HZ, NOTCH_QUALITY_FACTOR, SAMPLING_RATE_HZ)
    band_stop = signal.butter(
        2, [48, 52], "bandstop", fs=SAMPLING_RATE_HZ, output="sos"
    )
    fir_low_pass = signal.firwin(129, 40, fs=SAMPLING_RATE_HZ)
    return notch, band_stop, fir_low_pass


def compare_line_filters():
    """Compare four ways of removing the 50 Hz hum on O1 with the eyes closed.

    The error needs a known truth. We build one: a cleaned EEG signal (the truth) plus the
    hum taken from the raw signal. A method is good if it gives the truth back.
    """
    notch, band_stop, fir_low_pass = design_line_filters()
    methods = {
        "IIR notch, Q = 30": lambda x: signal.filtfilt(*notch, x),
        "Butterworth band-stop 48-52 Hz": lambda x: signal.sosfiltfilt(band_stop, x),
        "FIR low-pass 40 Hz, 129 taps": lambda x: apply_fir_filter(fir_low_pass, x),
        "Sine subtraction, 1-s windows": subtract_fitted_sine,
    }

    recording = LinkedEarRecording(find_raw_file("exp1_edf"), ["O1"])
    segment_start_s, signals = recording.segments[0]
    raw_uv = signals["O1"] - np.median(signals["O1"])
    first, end = (
        int((edge_s - segment_start_s) * SAMPLING_RATE_HZ)
        for edge_s in EYES_CLOSED_BLOCK_S
    )
    block = slice(first, end)  # filters run on the whole segment, measures on the block

    eeg_band = signal.butter(4, [0.5, 45], "band", fs=SAMPLING_RATE_HZ, output="sos")
    hum_band = signal.butter(2, [49, 51], "band", fs=SAMPLING_RATE_HZ, output="sos")
    truth_uv = signal.sosfiltfilt(eeg_band, methods["IIR notch, Q = 30"](raw_uv))
    test_signal_uv = truth_uv + signal.sosfiltfilt(hum_band, raw_uv)

    rows, filtered_by_method = [], {}
    for name, remove_hum in {"No filter": lambda x: x, **methods}.items():
        filtered_uv = filtered_by_method[name] = remove_hum(raw_uv)
        error_uv = remove_hum(test_signal_uv) - truth_uv
        rows.append(
            {
                "method": name,
                "hum_50_uV": calculate_line_amplitude(filtered_uv[block], 50),
                "hum_100_uV": calculate_line_amplitude(filtered_uv[block], 100),
                "alpha_uV2": calculate_alpha_power(filtered_uv[block]),
                "error_uV": calculate_rms(error_uv[block]),
            }
        )
    notch_b, notch_a = notch
    results = {
        "notch": {
            "b": notch_b.tolist(),
            "a": notch_a.tolist(),
            "bandwidth_Hz": MAINS_FREQUENCY_HZ / NOTCH_QUALITY_FACTOR,
            # distance of the poles from the origin; below 1 the filter is stable
            "pole_radius": float(np.sqrt(notch_a[2])),
        },
        "filter_truth_rms_uV": calculate_rms(truth_uv[block]),
    }
    draw_filter_responses(notch, band_stop, fir_low_pass)

    one_second = slice(
        int((45 - segment_start_s) * SAMPLING_RATE_HZ),
        int((46 - segment_start_s) * SAMPLING_RATE_HZ),
    )
    after_notch_uv = filtered_by_method["IIR notch, Q = 30"]
    draw_filter_steps(
        raw_uv[one_second],
        after_notch_uv[one_second],
        signal.sosfiltfilt(eeg_band, after_notch_uv)[one_second],
    )
    return pd.DataFrame(rows), results


def draw_filter_responses(notch, band_stop, fir_low_pass):
    """Draw the gain of the three filters against frequency."""
    frequencies_hz = np.sort(
        np.r_[np.linspace(0.1, 128, 8000), np.linspace(45, 55, 4000)]
    )

    def convert_to_decibels(response):
        return 20 * np.log10(np.abs(response) + 1e-9)  # 1e-9 avoids the log of zero

    # The first two run forward and backward, so their gain in dB counts twice.
    notch_gain = 2 * convert_to_decibels(
        signal.freqz(*notch, frequencies_hz, fs=SAMPLING_RATE_HZ)[1]
    )
    band_stop_gain = 2 * convert_to_decibels(
        signal.freqz_sos(band_stop, frequencies_hz, fs=SAMPLING_RATE_HZ)[1]
    )
    fir_gain = convert_to_decibels(
        signal.freqz(fir_low_pass, 1, frequencies_hz, fs=SAMPLING_RATE_HZ)[1]
    )
    figure, axes = plt.subplots(1, 2, figsize=(8, 3.3), layout="constrained")
    for axis, limits_hz in zip(axes, ((0, 128), (45, 55)), strict=True):
        for gain_db, color, line_style, label in (
            (notch_gain, BLUE, "-", "IIR notch"),
            (band_stop_gain, ORANGE, "-", "Band-stop"),
            (fir_gain, GREEN, "--", "FIR low-pass"),
        ):
            axis.plot(
                frequencies_hz, gain_db, color=color, ls=line_style, lw=1.3, label=label
            )
        axis.set_xlim(*limits_hz)
        axis.set_ylim(-80, 5)
        axis.set_xlabel("Frequency (Hz)")
    axes[0].set_ylabel("Gain (dB)")
    axes[0].set_title("Whole range", loc="left")
    axes[1].set_title("Around 50 Hz", loc="left")
    figure.legend(
        *axes[0].get_legend_handles_labels(),
        frameon=False,
        fontsize=9,
        loc="outside upper right",
        ncol=3,
    )
    save_figure(figure, "filter_response")


def draw_filter_steps(before_uv, after_notch_uv, after_bandpass_uv):
    """Draw 1 s of O1 before the filters, after the notch and after the band-pass."""
    time_s = np.arange(len(before_uv)) / SAMPLING_RATE_HZ
    figure, axes = plt.subplots(
        3, 1, figsize=(8, 5.4), sharex=True, layout="constrained"
    )
    for axis, values, color, width, title in zip(
        axes,
        (before_uv, after_notch_uv, after_bandpass_uv),
        (GREY, BLUE, ORANGE),
        (1, 1, 1.2),
        (
            "Before: O1 against linked ears",
            "After the 50 Hz notch",
            "After the notch and the 0.5-45 Hz band-pass",
        ),
        strict=True,
    ):
        axis.plot(time_s, values, color=color, lw=width)
        axis.set_title(title, loc="left")
        axis.set_ylabel("µV")
    axes[2].set_xlabel("Time (s)")
    axes[2].set_xlim(0, 1)
    save_figure(figure, "filter_time")


# ========================================== 6. independent component analysis (ICA)
ICA_CHANNELS = ["Cz", "Oz", "A1", "A2"]


def load_ica_channels():
    """Return 66 s of the four raw channels around the start of experiment 3 (rows)."""
    record_start_times_s, raw_signals, _, _, _ = read_edfd(
        str(find_raw_file("exp3_edf")), ICA_CHANNELS
    )
    used_records = (record_start_times_s >= SYNC_TIME_S - 6) & (
        record_start_times_s < SYNC_TIME_S + 60
    )
    channels_uv = np.stack(
        [raw_signals[channel][used_records].ravel() for channel in ICA_CHANNELS]
    )
    centred = channels_uv - np.median(channels_uv, axis=1, keepdims=True)
    highpass = signal.butter(2, 0.5, "high", fs=SAMPLING_RATE_HZ, output="sos")
    return signal.sosfiltfilt(highpass, centred)


def separate_independent_components(channels_uv):
    """Split the channels into as many independent components as there are channels.

    ICA assumes that each channel is a weighted sum of sources that do not depend on each
    other, and finds the weights that make its outputs as independent as possible.

    Returns the fitted model and the components (one per row).
    """
    model = FastICA(
        n_components=len(channels_uv),
        whiten="unit-variance",
        random_state=0,  # fixed start: the result can be repeated
        max_iter=5000,
        tol=1e-6,
    )
    components = model.fit_transform(channels_uv.T).T  # sklearn wants samples as rows
    return model, components


def describe_components(model, components):
    """Return the share of 50 Hz, alpha and delta power and the weights per component."""
    frequencies_hz, spectra = signal.welch(
        components, SAMPLING_RATE_HZ, nperseg=int(2 * SAMPLING_RATE_HZ), axis=1
    )
    rows = []
    for i, spectrum in enumerate(spectra):
        total_power = integrate_band_power(frequencies_hz, spectrum, 0, 128)
        shares = {
            f"{name}_pct": 100
            * integrate_band_power(frequencies_hz, spectrum, low_hz, high_hz)
            / total_power
            for name, low_hz, high_hz in (
                ("50Hz", 48, 52.1),
                ("alpha", 8, 13),
                ("delta", 1, 4),
            )
        }
        weights = {
            f"weight_{channel}": model.mixing_[j, i]
            for j, channel in enumerate(ICA_CHANNELS)
        }
        rows.append({"component": f"IC{i + 1}", **shares, **weights})
    return pd.DataFrame(rows)


def remove_line_components(model, components, line_shares_pct):
    """Set the components that are mostly 50 Hz hum to zero and rebuild the channels.

    Returns the rebuilt channels and the numbers of the removed components.
    """
    removed = np.flatnonzero(np.asarray(line_shares_pct) > 50)
    kept_components = components.copy()
    kept_components[removed] = 0
    return model.inverse_transform(kept_components.T).T, removed


def analyse_ica():
    """Try to remove the hum with ICA and compare it with the linked-ear reference."""
    channels_uv = load_ica_channels()
    model, components = separate_independent_components(channels_uv)
    table = describe_components(model, components)
    rebuilt_uv, removed = remove_line_components(model, components, table["50Hz_pct"])

    def calculate_hum(values):
        return calculate_line_amplitude(values, 50)

    ears_uv = (channels_uv[2] + channels_uv[3]) / 2
    results = {
        "removed": [f"IC{i + 1}" for i in removed],
        "converged_iterations": int(model.n_iter_),
    }
    for i, channel in enumerate(("Cz", "Oz")):
        versions = {
            "raw": channels_uv[i],
            "linked_ears": channels_uv[i] - ears_uv,
            "ica": rebuilt_uv[i],
        }
        results[channel] = {
            **{f"hum_{name}": calculate_hum(x) for name, x in versions.items()},
            **{
                f"alpha_{name}": calculate_alpha_power(x)
                for name, x in versions.items()
            },
        }
    table = table.sort_values("50Hz_pct", ascending=False).reset_index(drop=True)
    return table, results


# =================================================================== 7. wavelets
def denoise_with_wavelets(values, wavelet="sym5", levels=6):
    """Remove noise with wavelets and soft thresholds (Donoho's method).

    The signal is split into detail coefficients from fine to coarse. Coefficients below
    a threshold are taken as noise and set to zero; the others are reduced by it.
    """
    approximation, *details = pywt.wavedec(
        values, wavelet, mode="periodization", level=levels
    )
    denoised = [approximation]
    for detail in details:
        # Robust noise estimate: for normal noise, median(|d|) = 0.6745 x its SD
        noise_sd = np.median(np.abs(detail)) / 0.6745
        threshold = noise_sd * np.sqrt(2 * np.log(len(values)))
        denoised.append(pywt.threshold(detail, threshold, mode="soft"))
    return pywt.waverec(denoised, wavelet, mode="periodization")[: len(values)]


def clean_trial_with_every_method(trial_uv):
    """Return method name -> one trial after that method."""
    number_of_samples = len(trial_uv)
    # The wavelet transform needs a length that can be halved six times, such as 256.
    padded = np.pad(trial_uv, (0, 256 - number_of_samples), mode="edge")
    low_pass = signal.butter(4, 8, "low", fs=SAMPLING_RATE_HZ, output="sos")
    return {
        "No processing": trial_uv,
        "Wavelet, soft threshold": denoise_with_wavelets(padded)[:number_of_samples],
        "Output set to zero": np.zeros(number_of_samples),
        "Low-pass filter, 8 Hz": signal.sosfiltfilt(low_pass, trial_uv),
    }


def test_wavelet_denoising(standard_epochs):
    """Test the denoising of single trials on data with a known answer.

    The average response is taken as the truth. What each trial adds to it is the noise.
    The test is repeated with white noise of the same size, the case for which the
    threshold was designed.
    """
    random = np.random.default_rng(1)  # fixed seed: the result can be repeated
    truth_uv = standard_epochs.mean(0)
    real_noise_uv = standard_epochs - truth_uv
    noise_sd_uv = real_noise_uv.std()
    noise_types = {
        "Real EEG background": real_noise_uv,
        "White noise": random.normal(0, noise_sd_uv, real_noise_uv.shape),
    }
    rows = []
    for noise_name, noise_trials in noise_types.items():
        errors_by_method = {}
        for noise in noise_trials:
            cleaned = clean_trial_with_every_method(truth_uv + noise)
            for method, result_uv in cleaned.items():
                errors_by_method.setdefault(method, []).append(
                    calculate_rms(result_uv - truth_uv)
                )
        rows += [
            {
                "noise": noise_name,
                "method": method,
                "error_uV": np.mean(errors),
                "error_sd_uV": np.std(errors),
            }
            for method, errors in errors_by_method.items()
        ]

    figure, axes = plt.subplots(
        1, 2, figsize=(8, 3.2), sharey=True, layout="constrained"
    )
    examples = {
        "Real EEG background": real_noise_uv[0],
        "White noise": random.normal(0, noise_sd_uv, len(truth_uv)),
    }
    for axis, (noise_name, noise) in zip(axes, examples.items(), strict=True):
        cleaned = clean_trial_with_every_method(truth_uv + noise)
        axis.plot(
            EPOCH_TIMES_MS,
            cleaned["No processing"],
            color=GREY,
            lw=0.8,
            label="One trial",
        )
        axis.plot(
            EPOCH_TIMES_MS,
            cleaned["Wavelet, soft threshold"],
            color=ORANGE,
            label="Wavelet denoised",
        )
        axis.plot(
            EPOCH_TIMES_MS, truth_uv, color=INK, lw=1.4, ls="--", label="True response"
        )
        axis.set_title(noise_name, loc="left")
        axis.set_xlabel("Time from tone onset (ms)")
    axes[0].set_ylabel("Cz (µV)")
    axes[0].legend(frameon=False, fontsize=8)
    save_figure(figure, "wavelet_denoising")
    return pd.DataFrame(rows)


def calculate_morlet_power(values, frequencies_hz, cycles=7):
    """Return the power (uV^2) at every frequency and time with Morlet wavelets.

    A Morlet wavelet is a short wave packet: a complex sine under a bell curve. Its length
    is seven cycles, so it is long for slow rhythms and short for fast ones.

    Returns an array with one row per frequency.
    """
    power = np.empty((len(frequencies_hz), len(values)))
    for i, frequency_hz in enumerate(frequencies_hz):
        width_s = cycles / (2 * np.pi * frequency_hz)  # SD of the bell curve
        half_length = int(4 * width_s * SAMPLING_RATE_HZ)
        time_s = np.arange(-half_length, half_length + 1) / SAMPLING_RATE_HZ
        wavelet = np.exp(
            2j * np.pi * frequency_hz * time_s - time_s**2 / (2 * width_s**2)
        )
        wavelet /= np.sum(np.abs(wavelet)) / 2  # a sine of amplitude A then gives A
        amplitude = np.abs(signal.fftconvolve(values, wavelet, mode="same"))
        power[i] = amplitude**2 / 2  # mean power of a sine with this amplitude
    return power


def measure_width_at_half_maximum(positions, values):
    """Return the width of the main peak, between the points where it falls to half."""
    peak = left = right = int(np.argmax(values))
    while left > 0 and values[left] > values[peak] / 2:
        left -= 1
    while right < len(values) - 1 and values[right] > values[peak] / 2:
        right += 1
    return float(positions[right] - positions[left])


STFT_WINDOW_SAMPLES = 512  # 2 s


def draw_time_frequency_methods(signals):
    """Draw 10 s around an eye closure with the FFT, the STFT and the wavelet transform."""
    start_s, end_s = 26.4, 36.4
    values = cut_time_window(*signals[1, "O1"], start_s, end_s)
    time_s = start_s + np.arange(len(values)) / SAMPLING_RATE_HZ
    fft_hz, fft_power = signal.periodogram(values, SAMPLING_RATE_HZ, window="hann")
    stft_hz, stft_time_s, stft_power = signal.spectrogram(
        values,
        SAMPLING_RATE_HZ,
        nperseg=STFT_WINDOW_SAMPLES,
        noverlap=STFT_WINDOW_SAMPLES - 8,  # the window moves on by 8 samples (31 ms)
        window="hann",
    )
    wavelet_hz = np.arange(2, 30.01, 0.25)
    wavelet_power = calculate_morlet_power(values, wavelet_hz)

    figure, axes = plt.subplots(3, 1, figsize=(8, 7.4), layout="constrained")
    shown = (fft_hz >= 2) & (fft_hz <= 30)
    axes[0].plot(fft_hz[shown], 10 * np.log10(fft_power[shown]), color=BLUE, lw=1)
    axes[0].set_title("FFT of the whole 10 s: which frequencies, not when", loc="left")
    axes[0].set_ylabel("PSD (dB)")
    axes[0].set_xlabel("Frequency (Hz)")
    axes[0].set_xlim(2, 30)
    shown = (stft_hz >= 2) & (stft_hz <= 30)
    for axis, times, frequencies, power, title in (
        (
            axes[1],
            stft_time_s + start_s,
            stft_hz[shown],
            stft_power[shown],
            "STFT, 2-s Hann window",
        ),
        (
            axes[2],
            time_s,
            wavelet_hz,
            wavelet_power,
            "Wavelet transform, 7-cycle Morlet",
        ),
    ):
        power_db = 10 * np.log10(power)
        axis.pcolormesh(
            times,
            frequencies,
            power_db,
            cmap="Blues",
            vmin=np.percentile(power_db, 25),
            vmax=power_db.max(),
            shading="nearest",
            rasterized=True,
        )
        axis.axvline(EYES_CLOSED_MARK_S, color=ORANGE, ls="--", lw=1.4)
        axis.grid(False)
        axis.set_xlim(start_s, end_s)
        axis.set_title(title, loc="left")
        axis.set_ylabel("Frequency (Hz)")
    axes[2].set_xlabel("Time in recording (s); dashed: Eyes Closed marker")
    save_figure(figure, "fft_stft_wavelet")


def measure_time_frequency_resolution():
    """Measure how sharp the STFT and the wavelet transform are in time and frequency.

    Two test signals are used: a very short burst shows the blur in time, and a long sine
    shows the blur in frequency. The width of the blur at half its height is reported.
    """
    time_s = np.arange(EXERCISE_SAMPLES) / SAMPLING_RATE_HZ
    centre = EXERCISE_SAMPLES // 2
    half_window = STFT_WINDOW_SAMPLES // 2
    window = signal.windows.hann(STFT_WINDOW_SAMPLES, sym=False)
    window_time_s = np.arange(-half_window, half_window) / SAMPLING_RATE_HZ
    test_frequencies_hz = np.arange(1, 40, 0.05)
    rows = []
    for frequency_hz in (5, 10, 20):
        bell_curve = np.exp(-((time_s - 5) ** 2) / (2 * 0.02**2))
        burst = bell_curve * np.cos(2 * np.pi * frequency_hz * (time_s - 5))
        sine = np.sin(2 * np.pi * frequency_hz * time_s)

        # STFT in time: slide the window over the burst, at one frequency
        stft_kernel = window * np.exp(2j * np.pi * frequency_hz * window_time_s)
        stft_over_time = np.abs(signal.fftconvolve(burst, stft_kernel, "same")) ** 2
        # STFT in frequency: Fourier transform of the sine in one window
        windowed_sine = sine[centre - half_window : centre + half_window] * window
        fourier_matrix = np.exp(
            -2j
            * np.pi
            * np.outer(test_frequencies_hz, np.arange(STFT_WINDOW_SAMPLES))
            / SAMPLING_RATE_HZ
        )
        stft_over_frequency = np.abs(fourier_matrix @ windowed_sine) ** 2

        wavelet_over_time = calculate_morlet_power(burst, [frequency_hz])[0]
        wavelet_over_frequency = calculate_morlet_power(sine, test_frequencies_hz)[
            :, centre
        ]
        rows.append(
            {
                "frequency_Hz": frequency_hz,
                "stft_time_s": measure_width_at_half_maximum(time_s, stft_over_time),
                "stft_freq_Hz": measure_width_at_half_maximum(
                    test_frequencies_hz, stft_over_frequency
                ),
                "wavelet_time_s": measure_width_at_half_maximum(
                    time_s, wavelet_over_time
                ),
                "wavelet_freq_Hz": measure_width_at_half_maximum(
                    test_frequencies_hz, wavelet_over_frequency
                ),
            }
        )
    return pd.DataFrame(rows)


# =================================================================== run everything
def round_to_six_digits(value):
    """Round a decimal number to six significant digits; return anything else as it is."""
    return float(f"{value:.6g}") if isinstance(value, float) else value


def save_tables(tables, folder):
    """Save every table as CSV and all of them in one Excel workbook."""
    workbook_path = folder / "Exercise_tables.xlsx"
    with pd.ExcelWriter(workbook_path, engine="openpyxl") as workbook:
        for name, table in tables.items():
            rounded = table.map(round_to_six_digits)
            rounded.to_csv(folder / f"{name}.csv", index=False)
            rounded.to_excel(
                workbook,
                sheet_name=name[:31],  # Excel allows at most 31 characters
                index=False,
                freeze_panes=(1, 0),
            )


def main():
    """Run all exercises and save the figures, tables and numbers."""
    table_folder = choose_table_folder()
    table_folder.mkdir(parents=True, exist_ok=True)
    signals = load_cleaned_signals()
    windows = cut_exercise_windows(signals)
    standard_epochs, target_epochs = load_tone_epochs_at_cz()

    draw_two_windows(windows)
    draw_all_epochs(
        target_epochs,
        ORANGE,
        columns=6,
        name="epochs_targets",
        figure_size=(8, 7),
        title="33 target epochs and their average",
    )
    draw_all_epochs(
        standard_epochs,
        BLUE,
        columns=12,
        name="epochs_standards",
        figure_size=(13, 13),
        title="157 standard epochs and their average",
    )
    draw_time_frequency_methods(signals)

    filter_table, filter_results = compare_line_filters()
    ica_table, ica_results = analyse_ica()
    tables = {
        "6_features_10s_windows": calculate_features(windows),
        "7_synchronized_averaging": analyse_averaging(standard_epochs, target_epochs),
        "8_dominant_rhythm": find_dominant_rhythms(windows),
        "9_filter_comparison_50Hz": filter_table,
        "10_ica_components": ica_table,
        "11_wavelet_denoising": test_wavelet_denoising(standard_epochs),
        "12_time_frequency_resolution": measure_time_frequency_resolution(),
    }
    results = {
        "peaks": analyse_peaks(windows),
        "blinks": detect_blinks(signals),
        "trial_psd": compare_trial_spectrum_with_average(standard_epochs),
        **filter_results,
        "ica": ica_results,
    }
    save_tables(tables, table_folder)
    chart_folder = table_folder.parent / "charts"
    chart_folder.mkdir(exist_ok=True)
    for figure_path in FIGURE_FOLDER.glob("ex_*.png"):
        shutil.copy2(figure_path, chart_folder)
    results_text = json.dumps(results, indent=1)
    (ANALYSIS_FOLDER / "exercise_results.json").write_text(
        results_text, encoding="utf-8"
    )

    pd.set_option(
        "display.width", 230, "display.max_columns", 40, "display.precision", 3
    )
    for name, table in tables.items():
        print(f"== {name}\n{table.to_string(index=False)}")
    print(results_text)


if __name__ == "__main__":
    main()
