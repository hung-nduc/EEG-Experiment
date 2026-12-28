"""Signal quality: how much noise is in the recordings, and where it comes from.

    python noise_analysis.py

Run ``eeg_analysis.py`` first, because this script reads the event times it found.

Questions answered here
-----------------------
1. How strong is the 50 Hz mains hum, before and after each cleaning step?
2. Which parts of the recordings contain artefacts (blinks, movement)?
3. How far does the alpha rhythm stand out of the background spectrum?
4. How much noise is left in the averaged response to the tones?
5. Does speaking the answer in experiment 3 disturb the math blocks?

Files written next to this script
---------------------------------
- noise_results.json            all numbers
- figures/noise_exp*.png        one figure per experiment and its single panels
- figures/speech_artefact_exp3.png
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, iirnotch, sosfiltfilt, welch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from edfd import read_edfd
from eeg_analysis import (
    ANALYSIS_FOLDER,
    BLUE,
    EPOCH_TIMES_MS,
    ERP_PASS_BAND_HZ,
    EYE_STATE_BLOCKS_S,
    FIGURE_FOLDER,
    GREY,
    INK,
    LIGHT_INK,
    MAINS_FREQUENCY_HZ,
    MAX_WINDOW_PEAK_TO_PEAK_UV,
    NOTCH_QUALITY_FACTOR,
    ORANGE,
    SAMPLING_RATE_HZ,
    SPECTRUM_PASS_BAND_HZ,
    SPEECH_MARGIN_S,
    WINDOW_LENGTH_S,
    LinkedEarRecording,
    apply_notch_and_bandpass,
    cut_clean_tone_epochs,
    cut_time_window,
    find_raw_file,
    integrate_band_power,
    join_segments,
    load_tone_events,
    rereference_to_linked_ears,
    save_panels,
    shade_time_spans,
    smooth_with_moving_average,
    split_at_recording_pauses,
)

MAIN_RESULTS = json.loads((ANALYSIS_FOLDER / "results.json").read_text())

ODDBALL_RUN_DURATION_S = 230.7
COLLATZ_RUN_FROM_SYNC_S = (-7, 196.3)
ANSWER_WINDOWS_S = [(79.9, 83.9), (124.1, 128.1), (168.3, 172.3)]  # from the SYNC beep

# Bands in which speaking can disturb the EEG. The tongue carries a slow voltage
# (glossokinetic potential); muscles give fast activity (EMG).
SPEECH_BANDS_HZ = {
    "glossokinetic 1-4 Hz": (1, 4),
    "EMG 30-45 Hz": (30, 45),
    "EMG 60-95 Hz": (60, 95),
}
TRIAL_COLORS = (BLUE, ORANGE, "#00b894")


# =================================================================== measures
def calculate_band_rms(frequencies_hz, power_density, low_hz, high_hz):
    """Return the RMS amplitude (uV) in a band: the square root of the band power."""
    return float(
        np.sqrt(integrate_band_power(frequencies_hz, power_density, low_hz, high_hz))
    )


def average_spectrum_weighted_by_length(signals_uv, window_s=4):
    """Return one spectrum for several pieces of signal of different length.

    Each piece gets a Welch spectrum. Longer pieces count more in the average, in
    proportion to their number of samples. Pieces shorter than one window are skipped.
    """
    window_samples = int(window_s * SAMPLING_RATE_HZ)
    spectra, lengths = [], []
    for signal_uv in signals_uv:
        if len(signal_uv) < window_samples:
            continue
        frequencies_hz, power_density = welch(
            signal_uv - signal_uv.mean(), SAMPLING_RATE_HZ, nperseg=window_samples
        )
        spectra.append(power_density)
        lengths.append(len(signal_uv))
    return frequencies_hz, np.average(spectra, axis=0, weights=lengths)


def calculate_drift_rate(signal_uv):
    """Return how fast a signal drifts (uV/s): the slope of its best straight line."""
    time_s = np.arange(len(signal_uv)) / SAMPLING_RATE_HZ
    slope, _ = np.polyfit(time_s, signal_uv, 1)  # least-squares fit of a line
    return abs(slope)


def measure_peak_to_peak_per_window(recording, channel):
    """Measure the peak-to-peak size of every 2-s window of the cleaned signal.

    Returns an array with two columns: window start (s) and peak-to-peak size (uV).
    """
    time_s, signal_uv = recording.get_filtered_signal(channel, *SPECTRUM_PASS_BAND_HZ)
    length = int(WINDOW_LENGTH_S * SAMPLING_RATE_HZ)
    measured, start = [], 0
    while start + length <= len(signal_uv):
        window = signal_uv[start : start + length]
        pause_positions = np.flatnonzero(np.isnan(window))
        if len(pause_positions) == 0:
            measured.append((time_s[start], float(np.ptp(window))))
            start += length
        else:  # the window touches a pause: start again just after it
            start += int(pause_positions[0]) + 1
    return np.array(measured)


def fit_one_over_f_background(frequencies_hz, power_density):
    """Fit the background of an EEG spectrum, which falls as 1 / f^exponent.

    On logarithmic axes this is a straight line. Alpha (around 10 Hz) and its harmonic
    (around 20 Hz) are left out of the fit, because they stand above the background.

    Returns the background at every frequency, and the exponent.
    """
    in_fit = (
        (frequencies_hz >= 2)
        & (frequencies_hz <= 40)
        & ~((frequencies_hz >= 6.5) & (frequencies_hz <= 14.5))
        & ~((frequencies_hz >= 17) & (frequencies_hz <= 23))
    )
    slope, intercept = np.polyfit(
        np.log10(frequencies_hz[in_fit]), np.log10(power_density[in_fit]), 1
    )
    with np.errstate(divide="ignore"):  # log10(0) at 0 Hz; that point is not used
        background = 10 ** np.polyval([slope, intercept], np.log10(frequencies_hz))
    return background, -slope


def measure_alpha_peak_above_background(signal_uv):
    """Measure how far the alpha peak stands above the 1/f background.

    Returns
    -------
    measures : dict
        Peak frequency (Hz), height (dB) and exponent of the background.
    spectrum : tuple
        Frequencies, spectrum and fitted background, for the figure.
    """
    frequencies_hz, power_density = welch(
        signal_uv, SAMPLING_RATE_HZ, nperseg=int(4 * SAMPLING_RATE_HZ)
    )
    background, exponent = fit_one_over_f_background(frequencies_hz, power_density)
    near_alpha = (frequencies_hz >= 7) & (frequencies_hz <= 14)
    ratio = power_density[near_alpha] / background[near_alpha]
    peak_index = np.argmax(ratio)
    measures = {
        "peak_Hz": float(frequencies_hz[near_alpha][peak_index]),
        "peak_over_1f_dB": float(10 * np.log10(ratio[peak_index])),
        "aperiodic_exponent": float(exponent),
    }
    return measures, (frequencies_hz, power_density, background)


def calculate_alternating_sign_noise(epochs):
    """Estimate the noise that is left in an average (uV RMS).

    Every second epoch is turned upside down before averaging. The brain response is the
    same in all epochs, so it cancels. The noise is random and does not care about the
    sign, so what remains has the size of the noise in the normal average.
    """
    signs = np.where(np.arange(len(epochs)) % 2 == 0, 1, -1)[:, None]
    noise_average = (epochs * signs).mean(0)
    return np.sqrt(np.mean(noise_average**2))


def measure_noise_against_trial_count(epochs):
    """Measure the noise left after averaging n epochs, for 12 values of n.

    For each n, 200 random groups of epochs are drawn and their noise is averaged.

    Returns an array with two columns: n and noise (uV RMS).
    """
    random = np.random.default_rng(1)  # fixed seed: the result can be repeated
    trial_counts = np.unique(np.geomspace(4, len(epochs), 12).astype(int))
    curve = []
    for count in trial_counts:
        noise_values = [
            calculate_alternating_sign_noise(
                epochs[random.choice(len(epochs), count, replace=False)]
            )
            for _ in range(200)
        ]
        curve.append((int(count), float(np.mean(noise_values))))
    return np.array(curve)


def calculate_response_to_baseline_ratio(average_uv):
    """Compare the average response (0-600 ms) with its baseline before the tone.

    The baseline holds only noise, so this ratio of RMS values is a simple
    signal-to-noise ratio.
    """
    response = average_uv[(EPOCH_TIMES_MS >= 0) & (EPOCH_TIMES_MS <= 600)]
    baseline = average_uv[EPOCH_TIMES_MS < 0]
    return float(np.sqrt(np.mean(response**2)) / np.sqrt(np.mean(baseline**2)))


def calculate_moving_rms(signal_uv, window_s=0.5):
    """Return the RMS amplitude in a window that moves along the signal."""
    return np.sqrt(smooth_with_moving_average(np.nan_to_num(signal_uv) ** 2, window_s))


def convert_ratio_to_decibels(amplitude, reference_amplitude):
    """Express the ratio of two amplitudes in decibels (dB); 6 dB is a factor of 2."""
    return 20 * np.log10(amplitude / reference_amplitude)


# =================================================================== signals
def read_raw_segments(file_path, scalp_channels):
    """Return the unprocessed channels (Natus reference) of every segment.

    Each item holds the start time (s) and channel name -> signal (uV).
    """
    record_start_times_s, signals_uv, _, _, _ = read_edfd(
        str(file_path), [*scalp_channels, "A1", "A2"]
    )
    return [
        (
            record_start_times_s[first],
            {name: values[first:end].ravel() for name, values in signals_uv.items()},
        )
        for first, end in split_at_recording_pauses(record_start_times_s)
    ]


def get_channel_against_ears(signals, channel):
    """Return one channel against linked ears, from the raw channels of a segment."""
    return rereference_to_linked_ears(signals[channel], signals["A1"], signals["A2"])


def apply_highpass_and_notch(signal_uv):
    """Remove slow drift (below 0.5 Hz) and the 50 Hz hum, and keep all other bands."""
    highpass = butter(2, 0.5, btype="high", fs=SAMPLING_RATE_HZ, output="sos")
    notch_b, notch_a = iirnotch(
        MAINS_FREQUENCY_HZ, NOTCH_QUALITY_FACTOR, SAMPLING_RATE_HZ
    )
    without_drift = sosfiltfilt(highpass, signal_uv - np.median(signal_uv))
    return filtfilt(notch_b, notch_a, without_drift)


def describe_channel_noise(raw_segments, scalp_channels):
    """Measure hum, muscle band, offset and drift of every channel.

    Returns
    -------
    table : dict
        Channel -> measures. "A1-A2" is the difference between the ear electrodes; hum in
        it shows that the ears do not pick up the mains equally.
    spectra : dict
        Channel -> (frequencies, raw, re-referenced and cleaned spectrum), for the figure.
    """
    table, spectra = {}, {}
    for channel in scalp_channels:
        raw = [signals[channel] for _, signals in raw_segments]
        rereferenced = [
            get_channel_against_ears(signals, channel) for _, signals in raw_segments
        ]
        notched = [apply_highpass_and_notch(signal) for signal in rereferenced]
        cleaned = [
            apply_notch_and_bandpass(signal, *SPECTRUM_PASS_BAND_HZ)
            for signal in rereferenced
        ]
        frequencies_hz, raw_spectrum = average_spectrum_weighted_by_length(raw)
        _, rereferenced_spectrum = average_spectrum_weighted_by_length(rereferenced)
        _, notched_spectrum = average_spectrum_weighted_by_length(notched)
        _, cleaned_spectrum = average_spectrum_weighted_by_length(cleaned)

        def rms(spectrum, low_hz, high_hz, frequencies_hz=frequencies_hz):
            return calculate_band_rms(frequencies_hz, spectrum, low_hz, high_hz)

        table[channel] = {
            "dc_offset_raw_uV": [float(np.median(signal)) for signal in raw],
            "line50_raw_uVrms": rms(raw_spectrum, 49, 51),
            "line50_reref_uVrms": rms(rereferenced_spectrum, 49, 51),
            "line100_reref_uVrms": rms(rereferenced_spectrum, 99, 101),
            "line50_after_notch_uVrms": rms(notched_spectrum, 49, 51),
            "eeg_1_30_uVrms": rms(cleaned_spectrum, 1, 30),
            "hf_30_45_uVrms": rms(cleaned_spectrum, 30, 45),
            "drift_max_uV_per_s": float(
                max(calculate_drift_rate(signal) for signal in rereferenced)
            ),
        }
        spectra[channel] = (
            frequencies_hz,
            raw_spectrum,
            rereferenced_spectrum,
            cleaned_spectrum,
        )

    ear_difference = [signals["A1"] - signals["A2"] for _, signals in raw_segments]
    frequencies_hz, raw_spectrum = average_spectrum_weighted_by_length(ear_difference)
    _, cleaned_spectrum = average_spectrum_weighted_by_length(
        [
            apply_notch_and_bandpass(signal, *SPECTRUM_PASS_BAND_HZ)
            for signal in ear_difference
        ]
    )
    table["A1-A2"] = {
        "line50_uVrms": calculate_band_rms(frequencies_hz, raw_spectrum, 49, 51),
        "eeg_1_30_uVrms": calculate_band_rms(frequencies_hz, cleaned_spectrum, 1, 30),
        "hf_30_45_uVrms": calculate_band_rms(frequencies_hz, cleaned_spectrum, 30, 45),
    }
    return table, spectra


def count_large_windows(window_sizes, analysed_spans_s):
    """Count windows above 150 uV inside and outside the analysed time spans."""
    is_large = window_sizes[:, 1] > MAX_WINDOW_PEAK_TO_PEAK_UV
    is_inside = np.array(
        [
            any(
                start_s <= window_start_s < end_s for start_s, end_s in analysed_spans_s
            )
            for window_start_s in window_sizes[:, 0]
        ]
    )
    return int((is_large & is_inside).sum()), int((is_large & ~is_inside).sum())


# =================================================================== figures
def draw_cleaning_steps(axis, spectra, channel):
    """Draw the spectrum of a channel before and after each cleaning step."""
    frequencies_hz, raw, rereferenced, cleaned = spectra[channel]
    for spectrum, color, label in (
        (raw, GREY, f"{channel} raw (Natus ref)"),
        (rereferenced, BLUE, f"{channel} - linked ears"),
        (cleaned, ORANGE, "+ 50 Hz notch, 0.5-45 Hz"),
    ):
        axis.semilogy(frequencies_hz, spectrum, color=color, lw=1.2, label=label)
    axis.set_xlim(0, 128)
    axis.set_ylim(1e-3, 1e6)
    axis.set_xlabel("Frequency (Hz)")
    axis.set_ylabel("PSD (µV²/Hz)")
    axis.legend(frameon=False, fontsize=8)
    axis.set_title(
        f"{channel}: what each cleaning step removes", loc="left", fontsize=9.5
    )


def draw_artefact_screen(axis, window_sizes, analysed_spans_s, spans_label):
    """Draw the peak-to-peak size of every window with the two rejection limits."""
    axis.plot(
        window_sizes[:, 0],
        window_sizes[:, 1],
        "o",
        ms=3.5,
        color=INK,
        mec="white",
        mew=0.5,
    )
    for limit_uv, line_style in ((100, "--"), (150, "-")):
        axis.axhline(limit_uv, color=ORANGE, lw=1, ls=line_style)
    shade_time_spans(axis, analysed_spans_s, BLUE, spans_label, alpha=0.12)
    axis.set_yscale("log")
    axis.set_ylabel("2-s window peak-to-peak (µV)")
    axis.set_title(
        "Artefact screen: dashed 100 µV, solid 150 µV", loc="left", fontsize=9.5
    )
    axis.set_xlabel("Time in recording (s)")
    axis.legend(frameon=False, fontsize=8, loc="upper center")


def save_noise_figure(figure, axes, name, panel_names):
    """Save a three-panel figure as a whole and panel by panel."""
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / f"{name}.png")
    save_panels(figure, axes, [f"{name}_{panel}" for panel in panel_names])
    plt.close(figure)


# =================================================== experiment 1: eyes open, closed
def analyse_noise_of_eyes_experiment():
    """Measure the signal quality of experiment 1 and return the numbers."""
    file_path = find_raw_file("exp1_edf")
    channel_table, spectra = describe_channel_noise(
        read_raw_segments(file_path, ["O1"]), ["O1"]
    )
    recording = LinkedEarRecording(file_path, ["O1"])
    window_sizes = measure_peak_to_peak_per_window(recording, "O1")
    time_s, signal_uv = recording.get_filtered_signal("O1", *SPECTRUM_PASS_BAND_HZ)

    alpha_measures = {}
    for state in ("closed", "open"):
        both_blocks = np.concatenate(
            [
                cut_time_window(time_s, signal_uv, *span)
                for block, span in EYE_STATE_BLOCKS_S.items()
                if state in block
            ]
        )
        alpha_measures[state] = measure_alpha_peak_above_background(both_blocks)

    analysed_spans_s = list(EYE_STATE_BLOCKS_S.values())
    large_inside, large_outside = count_large_windows(window_sizes, analysed_spans_s)
    largest_first = window_sizes[np.argsort(window_sizes[:, 1])[::-1]]
    results = {
        "channels": channel_table,
        "windows_total": len(window_sizes),
        "windows_gt150_in_blocks": large_inside,
        "windows_gt150_outside_blocks": large_outside,
        "worst_windows": [
            (round(start_s, 1), round(size_uv))
            for start_s, size_uv in largest_first[:3]
        ],
        "alpha_snr_eyes_closed": alpha_measures["closed"][0],
        "alpha_snr_eyes_open": alpha_measures["open"][0],
    }

    figure, axes = plt.subplots(1, 3, figsize=(14, 4))
    draw_cleaning_steps(axes[0], spectra, "O1")
    draw_artefact_screen(axes[1], window_sizes, analysed_spans_s, "analysed blocks")
    closed_measures, (frequencies_hz, spectrum, background) = alpha_measures["closed"]
    axes[2].loglog(frequencies_hz, spectrum, color=ORANGE, label="eyes closed")
    axes[2].loglog(
        frequencies_hz, background, color=LIGHT_INK, ls="--", label="1/f fit"
    )
    axes[2].set_xlim(1, 45)
    axes[2].set_ylim(1e-2, 1e3)
    axes[2].set_xlabel("Frequency (Hz)")
    axes[2].set_ylabel("PSD (µV²/Hz)")
    axes[2].set_title(
        f"Alpha peak {closed_measures['peak_over_1f_dB']:.1f} dB above 1/f",
        loc="left",
        fontsize=9.5,
    )
    axes[2].legend(frameon=False, fontsize=8)
    save_noise_figure(figure, axes, "noise_exp1", ["spectrum", "artefacts", "alpha_1f"])
    return results


# ======================================================= experiment 2: oddball
def draw_noise_against_trial_count(axis, curve, number_of_targets):
    """Draw the noise left in an average against the number of trials."""
    trial_counts, noise_uv = curve[:, 0], curve[:, 1]
    single_trial_noise_uv = noise_uv[0] * np.sqrt(trial_counts[0])
    axis.loglog(
        trial_counts, noise_uv, "o-", color=BLUE, ms=4, label="measured (± average)"
    )
    axis.loglog(
        trial_counts,
        single_trial_noise_uv / np.sqrt(trial_counts),
        color=LIGHT_INK,
        ls="--",
        label="1/√n",
    )
    axis.axhline(
        MAIN_RESULTS["exp2"]["Cz"]["erp"]["P3_diff_peak_uV"],
        color=ORANGE,
        lw=1,
        label="P3 difference peak",
    )
    axis.axvline(
        number_of_targets,
        color=ORANGE,
        lw=1,
        ls=":",
        label=f"n targets = {number_of_targets}",
    )
    axis.set_xlabel("Number of averaged trials")
    axis.set_ylabel("Residual noise in the average (µV rms)")
    axis.set_title("Cz: averaging noise vs trial count", loc="left", fontsize=9.5)
    axis.legend(frameon=False, fontsize=8)


def analyse_noise_of_oddball_experiment():
    """Measure the signal quality of experiment 2 and return the numbers."""
    file_path, channels = find_raw_file("exp2_edf"), ["Cz", "Oz"]
    channel_table, spectra = describe_channel_noise(
        read_raw_segments(file_path, channels), channels
    )
    recording = LinkedEarRecording(file_path, channels)
    window_sizes = measure_peak_to_peak_per_window(recording, "Cz")

    run_start_s = MAIN_RESULTS["exp2"]["T0_edf_s"]
    _, tones = load_tone_events()
    time_s, signal_uv = recording.get_filtered_signal("Cz", *ERP_PASS_BAND_HZ)
    epochs, counts = cut_clean_tone_epochs(time_s, signal_uv, tones, run_start_s)
    curve = measure_noise_against_trial_count(epochs["standard"])

    run_span_s = [(run_start_s, run_start_s + ODDBALL_RUN_DURATION_S)]
    large_inside, large_outside = count_large_windows(window_sizes, run_span_s)
    results = {
        "channels": channel_table,
        "windows_total": len(window_sizes),
        "windows_gt150_in_run": large_inside,
        "windows_gt150_outside_run": large_outside,
        "epochs_rejected_cz": counts["rejected_p2p>100uV"],
        "erp_rms_post_over_baseline_std": calculate_response_to_baseline_ratio(
            epochs["standard"].mean(0)
        ),
        "residual_noise_std_avg_uV": float(curve[-1, 1]),
        "residual_noise_tgt_avg_uV": float(
            calculate_alternating_sign_noise(epochs["target"])
        ),
        # Noise falls as 1/sqrt(n), so noise x sqrt(n) gives the noise of one trial.
        "single_trial_noise_uV": float(curve[0, 1] * np.sqrt(curve[0, 0])),
        "noise_vs_n": curve.tolist(),
    }

    figure, axes = plt.subplots(1, 3, figsize=(14, 4))
    draw_cleaning_steps(axes[0], spectra, "Cz")
    draw_artefact_screen(axes[1], window_sizes, run_span_s, "oddball run")
    draw_noise_against_trial_count(axes[2], curve, len(epochs["target"]))
    save_noise_figure(
        figure, axes, "noise_exp2", ["spectrum", "artefacts", "averaging"]
    )
    return results


# ======================================================= experiment 3: Collatz
def get_collatz_spans(category):
    """Return the blocks of one category in seconds of the recording."""
    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]
    return [
        (sync_time_s + start_s, sync_time_s + end_s)
        for start_s, end_s in MAIN_RESULTS["exp3"]["blocks_s_from_sync"][category]
    ]


def measure_muscle_band_per_block(time_s, signal_uv, spans_s):
    """Return the RMS amplitude at 30-45 Hz (muscle activity) in every time span."""
    amplitudes_uv = []
    for start_s, end_s in spans_s:
        block = cut_time_window(time_s, signal_uv, start_s, end_s)
        frequencies_hz, power_density = welch(
            block,
            SAMPLING_RATE_HZ,
            nperseg=int(min(len(block), WINDOW_LENGTH_S * SAMPLING_RATE_HZ)),
        )
        amplitudes_uv.append(calculate_band_rms(frequencies_hz, power_density, 30, 45))
    return amplitudes_uv


def draw_sync_blinks(axis, recording, sync_time_s):
    """Draw the slow signal at Cz around the SYNC beep, where the subject blinked."""
    time_s, slow_uv = recording.get_filtered_signal("Cz", 0.5, 5)
    shown = (time_s >= sync_time_s - 3) & (time_s <= sync_time_s + 8)
    axis.plot(time_s[shown] - sync_time_s, slow_uv[shown], color=INK, lw=1)
    axis.axvline(0, color=ORANGE, lw=1, label="SYNC beep (subject blinks 3x)")
    axis.axvline(4, color=BLUE, lw=1, ls="--", label="close-eyes prompt")
    axis.set_xlabel("Time from SYNC beep (s)")
    axis.set_ylabel("Cz 0.5-5 Hz (µV)")
    axis.set_title("Sync blinks seen at Cz?", loc="left", fontsize=9.5)
    axis.legend(frameon=False, fontsize=8)


def analyse_noise_of_collatz_experiment():
    """Measure the signal quality of experiment 3 and return the numbers."""
    file_path, channels = find_raw_file("exp3_edf"), ["Cz", "Oz"]
    channel_table, spectra = describe_channel_noise(
        read_raw_segments(file_path, channels), channels
    )
    recording = LinkedEarRecording(file_path, channels)
    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]
    window_sizes = measure_peak_to_peak_per_window(recording, "Cz")

    spans_by_category = {
        category: get_collatz_spans(category)
        for category in MAIN_RESULTS["exp3"]["blocks_s_from_sync"]
    }
    spans_by_category["answer"] = [
        (sync_time_s + start_s, sync_time_s + end_s)
        for start_s, end_s in ANSWER_WINDOWS_S
    ]
    muscle_band = {}
    for channel in channels:
        time_s, signal_uv = recording.get_filtered_signal(
            channel, *SPECTRUM_PASS_BAND_HZ
        )
        muscle_band[channel] = {
            category: measure_muscle_band_per_block(time_s, signal_uv, spans_s)
            for category, spans_s in spans_by_category.items()
        }

    time_s, oz_uv = recording.get_filtered_signal("Oz", *SPECTRUM_PASS_BAND_HZ)
    clean_rest = np.concatenate(
        [cut_time_window(time_s, oz_uv, *span) for span in spans_by_category["rest"]]
    )
    alpha_measures, _ = measure_alpha_peak_above_background(clean_rest)
    run_start_s, run_end_s = (sync_time_s + edge for edge in COLLATZ_RUN_FROM_SYNC_S)
    large_inside, large_outside = count_large_windows(
        window_sizes, [(run_start_s, run_end_s)]
    )
    results = {
        "channels": channel_table,
        "windows_total": len(window_sizes),
        "windows_gt150_in_run": large_inside,
        "windows_gt150_outside_run": large_outside,
        "hf_30_45_uVrms_by_block": muscle_band,
        "alpha_snr_clean_rest_Oz": alpha_measures,
    }

    figure, axes = plt.subplots(1, 3, figsize=(14, 4))
    draw_cleaning_steps(axes[0], spectra, "Oz")
    draw_artefact_screen(
        axes[1], window_sizes, spans_by_category["math"], "Collatz blocks"
    )
    draw_sync_blinks(axes[2], recording, sync_time_s)
    save_noise_figure(
        figure, axes, "noise_exp3", ["spectrum", "artefacts", "sync_blinks"]
    )
    return results


# ============================================ experiment 3: does speaking disturb?
SPEECH_SIGNALS = {
    "A1-A2 (jaw side)": lambda signals: signals["A1"] - signals["A2"],
    "Cz": lambda signals: get_channel_against_ears(signals, "Cz"),
    "Oz": lambda signals: get_channel_against_ears(signals, "Oz"),
}


def find_answer_and_quiet_spans():
    """Return the time spans with spoken answers and the quiet ones to compare with.

    Muscle bursts begin up to about 2.5 s before the STOP beep, because the subject
    prepares to speak. The answer span therefore starts 4 s before the beep and ends when
    the answer was typed in, and the last 4 s of a math block do not count as quiet.

    All times are in seconds from the SYNC beep.
    """
    task_log = pd.read_csv(find_raw_file("exp3_log"), comment="#")
    stop_beeps_s = task_log[
        task_log.event == "STOP beep, answer window"
    ].t_from_sync_s.to_numpy()
    answers_typed_s = task_log[
        task_log.event == "answer entered"
    ].t_from_sync_s.to_numpy()
    answer_spans_s = [
        (stop_s - SPEECH_MARGIN_S, typed_s)
        for stop_s, typed_s in zip(stop_beeps_s, answers_typed_s, strict=True)
    ]
    blocks = MAIN_RESULTS["exp3"]["blocks_s_from_sync"]
    quiet_spans_s = [span for name in ("rest", "check") for span in blocks[name]]
    quiet_spans_s += [
        (start_s, end_s - SPEECH_MARGIN_S) for start_s, end_s in blocks["math"]
    ]
    return stop_beeps_s, answers_typed_s, answer_spans_s, quiet_spans_s


def measure_answer_bursts(
    time_s, signal_uv, moving_rms_uv, answer_spans_s, stop_beeps_s, quiet
):
    """Measure the activity around each spoken answer against the quiet blocks.

    Parameters
    ----------
    time_s : numpy.ndarray
        Time from the SYNC beep.
    signal_uv, moving_rms_uv : numpy.ndarray
        Signal in one band, and its moving RMS.
    answer_spans_s, stop_beeps_s : list
        Time span and STOP beep of each trial.
    quiet : dict
        "median" and "p99" of the moving RMS and the overall "rms" in the quiet blocks.
    """
    bursts = {
        "peak_over_quiet_median_dB": [],
        "time_above_quiet_p99_s": [],
        "peak_latency_from_STOP_s": [],
        "event_rms_over_quiet_rms_dB": [],
    }
    for (start_s, end_s), stop_s in zip(answer_spans_s, stop_beeps_s, strict=True):
        in_answer = (time_s >= start_s) & (time_s < end_s)
        answer_rms = moving_rms_uv[in_answer]
        peak_index = int(np.argmax(answer_rms))
        overall_rms = np.sqrt(np.mean(signal_uv[in_answer] ** 2))
        bursts["peak_over_quiet_median_dB"].append(
            float(convert_ratio_to_decibels(answer_rms[peak_index], quiet["median"]))
        )
        bursts["time_above_quiet_p99_s"].append(
            float((answer_rms > quiet["p99"]).sum() / SAMPLING_RATE_HZ)
        )
        bursts["peak_latency_from_STOP_s"].append(
            float(time_s[in_answer][peak_index] - stop_s)
        )
        bursts["event_rms_over_quiet_rms_dB"].append(
            float(convert_ratio_to_decibels(overall_rms, quiet["rms"]))
        )
    return bursts


def measure_quiet_peaks(quiet_pieces, window_samples, quiet_median_uv):
    """Measure how high the peak gets by chance, when nobody speaks.

    A window as long as an answer slides over the quiet blocks in steps of 1 s, and the
    same "peak over median" is taken each time. An answer is unusual only if its peak is
    above 95 % of these values.
    """
    step = int(SAMPLING_RATE_HZ)
    return [
        convert_ratio_to_decibels(
            piece[start : start + window_samples].max(), quiet_median_uv
        )
        for piece in quiet_pieces
        for start in range(0, len(piece) - window_samples + 1, step)
    ]


def draw_muscle_activity(axis, name, envelope, stop_beeps_s, answers_typed_s):
    """Draw the 60-95 Hz activity around the STOP beep of every trial."""
    time_s, moving_rms_uv, quiet = envelope
    axis.axhline(quiet["median"], color=LIGHT_INK, lw=0.8, label="quiet median")
    axis.axhline(
        quiet["p99"], color=LIGHT_INK, lw=0.8, ls="--", label="quiet 99th percentile"
    )
    axis.axvspan(-4, 0, color=GREY, alpha=0.25, lw=0, label="end of math block")
    for trial, (stop_s, typed_s, color) in enumerate(
        zip(stop_beeps_s, answers_typed_s, TRIAL_COLORS, strict=True), start=1
    ):
        shown = (time_s >= stop_s - 5) & (time_s <= stop_s + 10)
        axis.plot(
            time_s[shown] - stop_s,
            moving_rms_uv[shown],
            color=color,
            lw=1.3,
            label=f"trial {trial}",
        )
        axis.axvline(typed_s - stop_s, color=color, lw=1, ls=":")
    axis.axvline(0, color=INK, lw=1)
    axis.set_xlabel("Time from STOP beep (s); dotted = answer typed in")
    axis.set_ylabel("60-95 Hz RMS, 0.5 s window (µV)")
    axis.set_title(
        f"{name}: muscle activity around the spoken answer", loc="left", fontsize=9.5
    )
    axis.legend(frameon=False, fontsize=8, loc="upper right")


def draw_speech_spectra(axis, raw_segments, answer_spans_s, quiet_spans_s):
    """Draw the spectrum during the answers against the quiet blocks."""
    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]

    def cut_unfiltered_pieces(get_signal, spans_s):
        pieces = []
        for segment_start_s, signals in raw_segments:
            signal_uv = get_signal(signals)
            time_s = segment_start_s + np.arange(len(signal_uv)) / SAMPLING_RATE_HZ
            for start_s, end_s in spans_s:
                pieces.append(
                    signal_uv[
                        (time_s >= sync_time_s + start_s)
                        & (time_s < sync_time_s + end_s)
                    ]
                )
        return pieces

    for name, line_style in (("A1-A2 (jaw side)", "-"), ("Cz", "--")):
        for spans_s, color, label in (
            (answer_spans_s, ORANGE, "answer period"),
            (quiet_spans_s, BLUE, "quiet blocks"),
        ):
            frequencies_hz, spectrum = average_spectrum_weighted_by_length(
                cut_unfiltered_pieces(SPEECH_SIGNALS[name], spans_s), window_s=1
            )
            axis.semilogy(
                frequencies_hz,
                spectrum,
                color=color,
                ls=line_style,
                lw=1.2,
                label=f"{name}, {label}",
            )
    axis.set_xlim(1, 120)
    axis.set_ylim(1e-3, 1e3)
    axis.set_xlabel("Frequency (Hz)")
    axis.set_ylabel("PSD (µV²/Hz), unfiltered")
    axis.set_title("Spectrum, STOP - 4 s to answer vs quiet", loc="left", fontsize=9.5)
    axis.legend(frameon=False, fontsize=7.5, ncol=2)


def draw_burst_sizes(axis, results):
    """Draw the size of the bursts per band and signal: mean and range of 3 trials."""
    positions, bar_width = np.arange(len(SPEECH_BANDS_HZ)), 0.26
    for i, (name, color) in enumerate(zip(SPEECH_SIGNALS, TRIAL_COLORS, strict=True)):
        peaks_db = np.array(
            [
                results[name][band]["peak_over_quiet_median_dB"]
                for band in SPEECH_BANDS_HZ
            ]
        )
        means = peaks_db.mean(axis=1)
        bar_positions = positions + (i - 1) * bar_width
        axis.bar(bar_positions, means, bar_width * 0.92, color=color, label=name)
        axis.errorbar(
            bar_positions,
            means,
            yerr=[means - peaks_db.min(axis=1), peaks_db.max(axis=1) - means],
            fmt="none",
            ecolor=INK,
            lw=0.8,
            capsize=2,
        )
    axis.axhline(0, color=LIGHT_INK, lw=0.8)
    axis.set_xticks(positions, list(SPEECH_BANDS_HZ))
    axis.set_ylabel("Peak 0.5-s RMS vs quiet median (dB)")
    axis.set_title(
        "Peak burst size, STOP - 4 s to answer (bars: mean, whiskers: range of 3 trials)",
        loc="left",
        fontsize=9.5,
    )
    axis.legend(frameon=False, fontsize=8)


def analyse_speech_artefact():
    """Test whether speaking the answers disturbed the EEG and return the numbers."""
    raw_segments = read_raw_segments(find_raw_file("exp3_edf"), ["Cz", "Oz"])
    sync_time_s = MAIN_RESULTS["exp3"]["sync_edf_s"]
    stop_beeps_s, answers_typed_s, answer_spans_s, quiet_spans_s = (
        find_answer_and_quiet_spans()
    )
    mean_answer_samples = int(
        np.mean([end_s - start_s for start_s, end_s in answer_spans_s])
        * SAMPLING_RATE_HZ
    )
    results = {
        "event_windows_s_from_sync": [
            [round(start_s, 2), round(end_s, 2)] for start_s, end_s in answer_spans_s
        ]
    }
    envelopes = {}
    for name, get_signal in SPEECH_SIGNALS.items():
        results[name] = {}
        for band, (low_hz, high_hz) in SPEECH_BANDS_HZ.items():
            time_in_file_s, signal_uv = join_segments(
                [
                    (start_s, apply_notch_and_bandpass(get_signal(s), low_hz, high_hz))
                    for start_s, s in raw_segments
                ]
            )
            moving_rms_uv = calculate_moving_rms(signal_uv)

            def cut_quiet(values, time_in_file_s=time_in_file_s):
                return [
                    cut_time_window(
                        time_in_file_s,
                        values,
                        sync_time_s + start_s,
                        sync_time_s + end_s,
                    )
                    for start_s, end_s in quiet_spans_s
                ]

            quiet_rms_pieces = cut_quiet(moving_rms_uv)
            all_quiet_rms = np.concatenate(quiet_rms_pieces)
            all_quiet_signal = np.concatenate(cut_quiet(signal_uv))
            quiet = {
                "median": float(np.median(all_quiet_rms)),
                "p99": float(np.percentile(all_quiet_rms, 99)),
                "rms": float(np.sqrt(np.mean(all_quiet_signal**2))),
            }
            chance_peaks_db = measure_quiet_peaks(
                quiet_rms_pieces, mean_answer_samples, quiet["median"]
            )
            results[name][band] = {
                "null_peak_dB_p95": float(np.percentile(chance_peaks_db, 95)),
                "null_n": len(chance_peaks_db),
                "quiet_env_median_uV": quiet["median"],
                "quiet_env_p99_uV": quiet["p99"],
                **measure_answer_bursts(
                    time_in_file_s - sync_time_s,
                    signal_uv,
                    moving_rms_uv,
                    answer_spans_s,
                    stop_beeps_s,
                    quiet,
                ),
            }
            if band == "EMG 60-95 Hz":
                envelopes[name] = (time_in_file_s - sync_time_s, moving_rms_uv, quiet)

    figure, axes = plt.subplots(2, 2, figsize=(12, 7.5))
    for axis, name in zip(axes[0], ("A1-A2 (jaw side)", "Cz"), strict=True):
        draw_muscle_activity(axis, name, envelopes[name], stop_beeps_s, answers_typed_s)
    draw_speech_spectra(axes[1, 0], raw_segments, answer_spans_s, quiet_spans_s)
    draw_burst_sizes(axes[1, 1], results)
    figure.tight_layout()
    figure.savefig(FIGURE_FOLDER / "speech_artefact_exp3.png")
    plt.close(figure)
    return results


def main():
    """Run the noise analysis of all experiments and save noise_results.json."""
    results = {
        "exp1": analyse_noise_of_eyes_experiment(),
        "exp2": analyse_noise_of_oddball_experiment(),
        "exp3": analyse_noise_of_collatz_experiment(),
        "exp3_speech": analyse_speech_artefact(),
    }
    (ANALYSIS_FOLDER / "noise_results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
