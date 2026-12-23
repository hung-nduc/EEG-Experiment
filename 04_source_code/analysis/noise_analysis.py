"""Noise and signal-quality analysis for the three recordings.

Run after eeg_analysis.py (it reads results.json for the fitted event times):
    uv run --project C:/Users/DELL/envs/ds python analysis/noise_analysis.py

Writes noise_results.json and figures/noise_exp{1,2,3}.png.
"""

import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, iirnotch, sosfiltfilt, welch

from edfd import read_edfd
from eeg_analysis import (
    BLUE,
    FIG,
    FS,
    GREY,
    HERE,
    INK,
    INK2,
    LAT,
    ORANGE,
    Rec,
    epoch,
    raw,
    save_panels,
    shade,
    window,
)

RES = json.loads((HERE / "results.json").read_text())
N = {}  # noise results

FILES = {
    "exp1": (raw("exp1_edf"), ["O1"]),
    "exp2": (raw("exp2_edf"), ["Cz", "Oz"]),
    "exp3": (
        raw("exp3_edf"),
        ["Cz", "Oz"],
    ),
}


def rms_band(f, p, lo, hi):
    k = (f >= lo) & (f < hi)
    return float(np.sqrt(np.trapezoid(p[k], f[k])))


def segments(path, chans):
    """Raw (Natus-referenced) data per continuous segment."""
    on, out, _, _, _ = read_edfd(str(path), [*chans, "A1", "A2"])
    brk = np.r_[0, np.flatnonzero(np.diff(on) != 1.0) + 1, len(on)]
    segs = []
    for a, b in itertools.pairwise(brk):
        segs.append((on[a], {c: out[c][a:b].ravel() for c in out}))
    return segs


def psd_concat(xs):
    """Length-weighted mean Welch PSD over several segments (4 s windows)."""
    ps, ws = [], []
    for x in xs:
        if len(x) < 4 * FS:
            continue
        f, p = welch(x - x.mean(), FS, nperseg=int(4 * FS))
        ps.append(p)
        ws.append(len(x))
    return f, np.average(ps, axis=0, weights=ws)


def clean(x):
    bn, an = iirnotch(50, 30, FS)
    sos = butter(4, [0.5, 45], btype="band", fs=FS, output="sos")
    return sosfiltfilt(sos, filtfilt(bn, an, x - np.median(x)))


def notch_only(x):
    bn, an = iirnotch(50, 30, FS)
    sos = butter(2, 0.5, btype="high", fs=FS, output="sos")
    return filtfilt(bn, an, sosfiltfilt(sos, x - np.median(x)))


def channel_table(segs, chans):
    tab = {}
    for ch in chans:
        raw = [d[ch] for _, d in segs]
        ref = [d[ch] - (d["A1"] + d["A2"]) / 2 for _, d in segs]
        f, p_raw = psd_concat(raw)
        _, p_ref = psd_concat(ref)
        _, p_notch = psd_concat([notch_only(x) for x in ref])
        _, p_clean = psd_concat([clean(x) for x in ref])
        drift = []
        for x in ref:
            tt = np.arange(len(x)) / FS
            drift.append(abs(np.polyfit(tt, x, 1)[0]))
        tab[ch] = {
            "dc_offset_raw_uV": [float(np.median(x)) for x in raw],
            "line50_raw_uVrms": rms_band(f, p_raw, 49, 51),
            "line50_reref_uVrms": rms_band(f, p_ref, 49, 51),
            "line100_reref_uVrms": rms_band(f, p_ref, 99, 101),
            "line50_after_notch_uVrms": rms_band(f, p_notch, 49, 51),
            "eeg_1_30_uVrms": rms_band(f, p_clean, 1, 30),
            "hf_30_45_uVrms": rms_band(f, p_clean, 30, 45),
            "drift_max_uV_per_s": float(max(drift)),
            "_psd": (f, p_raw, p_ref, p_clean),
        }
    a12 = [d["A1"] - d["A2"] for _, d in segs]
    f, p = psd_concat(a12)
    _, pc = psd_concat([clean(x) for x in a12])
    tab["A1-A2"] = {
        "line50_uVrms": rms_band(f, p, 49, 51),
        "eeg_1_30_uVrms": rms_band(f, pc, 1, 30),
        "hf_30_45_uVrms": rms_band(f, pc, 30, 45),
    }
    return tab


def window_p2p(rec, ch):
    """Peak-to-peak of each 2-s window of the cleaned signal."""
    t, x = rec.filtered(ch, 0.5, 45)
    n = int(2 * FS)
    out = []
    k = 0
    while k + n <= len(x):
        s = x[k : k + n]
        if not np.isnan(s).any():
            out.append((t[k], float(np.ptp(s))))
            k += n
        else:
            k += int(np.flatnonzero(np.isnan(s))[0]) + 1
    return np.array(out)


def alpha_snr(x):
    """Alpha peak height above a 1/f fit (log-log, 2-40 Hz, alpha excluded)."""
    f, p = welch(x, FS, nperseg=int(4 * FS))
    k = (f >= 2) & (f <= 40) & ~((f >= 6.5) & (f <= 14.5)) & ~((f >= 17) & (f <= 23))
    b = np.polyfit(np.log10(f[k]), np.log10(p[k]), 1)
    fit = 10 ** np.polyval(b, np.log10(f))
    a = (f >= 7) & (f <= 14)
    i = np.argmax(p[a] / fit[a])
    return {
        "peak_Hz": float(f[a][i]),
        "peak_over_1f_dB": float(10 * np.log10(p[a][i] / fit[a][i])),
        "aperiodic_exponent": float(-b[0]),
    }, (f, p, fit)


def strip_plot(ax, w, spans_task, label_task, thresholds=(100, 150)):
    ax.plot(w[:, 0], w[:, 1], "o", ms=3.5, color=INK, mec="white", mew=0.5)
    for v, ls in zip(thresholds, ("--", "-"), strict=True):
        ax.axhline(v, color=ORANGE, lw=1, ls=ls)
    shade(ax, spans_task, BLUE, label_task, alpha=0.12)
    ax.set_yscale("log")
    ax.set_ylabel("2-s window peak-to-peak (µV)")
    ax.set_title(
        "Artefact screen: dashed 100 µV, solid 150 µV", loc="left", fontsize=9.5
    )


def psd_plot(ax, tab, ch):
    f, p_raw, p_ref, p_clean = tab[ch]["_psd"]
    ax.semilogy(f, p_raw, color=GREY, lw=1.2, label=f"{ch} raw (Natus ref)")
    ax.semilogy(f, p_ref, color=BLUE, lw=1.2, label=f"{ch} - linked ears")
    ax.semilogy(f, p_clean, color=ORANGE, lw=1.2, label="+ 50 Hz notch, 0.5-45 Hz")
    ax.set_xlim(0, 128)
    ax.set_ylim(1e-3, 1e6)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (µV²/Hz)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title(f"{ch}: what each cleaning step removes", loc="left", fontsize=9.5)


def strip_psd(tab):
    return {ch: {k: v for k, v in d.items() if k != "_psd"} for ch, d in tab.items()}


# ------------------------------------------------------------------ exp1
def noise1():
    path, chans = FILES["exp1"]
    tab = channel_table(segments(path, chans), chans)
    rec = Rec(path, ["O1"])
    w = window_p2p(rec, "O1")
    t, x = rec.filtered("O1", 0.5, 45)
    ec = np.r_[window(t, x, 32.4, 62.1), window(t, x, 139.3, 168.5)]
    eo = np.r_[window(t, x, 1.0, 31.4), window(t, x, 113.1, 138.3)]
    snr_ec, (f, p, fit) = alpha_snr(ec)
    snr_eo, _ = alpha_snr(eo)
    tasks = [(1.0, 31.4), (32.4, 62.1), (113.1, 138.3), (139.3, 168.5)]
    inside = np.array([any(a <= t0 < b for a, b in tasks) for t0 in w[:, 0]])
    N["exp1"] = {
        "channels": strip_psd(tab),
        "windows_total": len(w),
        "windows_gt150_in_blocks": int(((w[:, 1] > 150) & inside).sum()),
        "windows_gt150_outside_blocks": int(((w[:, 1] > 150) & ~inside).sum()),
        "worst_windows": [
            (round(a, 1), round(b)) for a, b in w[np.argsort(w[:, 1])[::-1][:3]]
        ],
        "alpha_snr_eyes_closed": snr_ec,
        "alpha_snr_eyes_open": snr_eo,
    }
    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    psd_plot(axs[0], tab, "O1")
    strip_plot(axs[1], w, tasks, "analysed blocks")
    axs[1].set_xlabel("Time in recording (s)")
    axs[1].legend(frameon=False, fontsize=8, loc="upper center")
    axs[2].loglog(f, p, color=ORANGE, label="eyes closed")
    axs[2].loglog(f, fit, color=INK2, ls="--", label="1/f fit")
    axs[2].set_xlim(1, 45)
    axs[2].set_ylim(1e-2, 1e3)
    axs[2].set_xlabel("Frequency (Hz)")
    axs[2].set_ylabel("PSD (µV²/Hz)")
    axs[2].set_title(
        f"Alpha peak {snr_ec['peak_over_1f_dB']:.1f} dB above 1/f",
        loc="left",
        fontsize=9.5,
    )
    axs[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "noise_exp1.png")
    save_panels(
        fig, axs, ["noise_exp1_spectrum", "noise_exp1_artefacts", "noise_exp1_alpha_1f"]
    )
    plt.close(fig)


# ------------------------------------------------------------------ exp2
def noise2():
    path, chans = FILES["exp2"]
    tab = channel_table(segments(path, chans), chans)
    rec = Rec(path, chans)
    w = window_p2p(rec, "Cz")
    T0 = RES["exp2"]["T0_edf_s"]
    ev = pd.read_csv(raw("exp2_events"))
    tones = ev[ev.event_type.isin(["standard", "target"])].reset_index(drop=True)
    t, x = rec.filtered("Cz", 0.3, 20)
    ep, keep = epoch(t, x, tones.onset_s.values + T0)
    typ = tones.event_type.values[keep]
    ok = np.ptp(ep, axis=1) <= 100
    S = ep[ok & (typ == "standard")]
    T = ep[ok & (typ == "target")]
    # residual noise by the +/- (alternating-sign) average, vs number of trials
    rng = np.random.default_rng(1)
    ns = np.unique(np.r_[np.geomspace(4, len(S), 12).astype(int)])
    curve = []
    for n in ns:
        vals = []
        for _ in range(200):
            sel = S[rng.choice(len(S), n, replace=False)]
            sgn = np.where(np.arange(n) % 2 == 0, 1, -1)[:, None]
            vals.append(np.sqrt(np.mean((sel * sgn).mean(0) ** 2)))
        curve.append((int(n), float(np.mean(vals))))
    curve = np.array(curve)
    post = (LAT >= 0) & (LAT <= 600)
    base = LAT < 0
    ms = S.mean(0)
    sgnT = np.where(np.arange(len(T)) % 2 == 0, 1, -1)[:, None]
    run = [(T0, T0 + 230.7)]
    inside = np.array([T0 <= t0 < T0 + 230.7 for t0 in w[:, 0]])
    N["exp2"] = {
        "channels": strip_psd(tab),
        "windows_total": len(w),
        "windows_gt150_in_run": int(((w[:, 1] > 150) & inside).sum()),
        "windows_gt150_outside_run": int(((w[:, 1] > 150) & ~inside).sum()),
        "epochs_rejected_cz": int((~ok).sum()),
        "erp_rms_post_over_baseline_std": float(
            np.sqrt(np.mean(ms[post] ** 2)) / np.sqrt(np.mean(ms[base] ** 2))
        ),
        "residual_noise_std_avg_uV": float(curve[-1, 1]),
        "residual_noise_tgt_avg_uV": float(np.sqrt(np.mean((T * sgnT).mean(0) ** 2))),
        "single_trial_noise_uV": float(curve[0, 1] * np.sqrt(curve[0, 0])),
        "noise_vs_n": curve.tolist(),
    }
    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    psd_plot(axs[0], tab, "Cz")
    strip_plot(axs[1], w, run, "oddball run")
    axs[1].set_xlabel("Time in recording (s)")
    axs[1].legend(frameon=False, fontsize=8, loc="upper center")
    axs[2].loglog(
        curve[:, 0], curve[:, 1], "o-", color=BLUE, ms=4, label="measured (± average)"
    )
    k0 = curve[0, 1] * np.sqrt(curve[0, 0])
    axs[2].loglog(
        curve[:, 0], k0 / np.sqrt(curve[:, 0]), color=INK2, ls="--", label="1/√n"
    )
    axs[2].axhline(
        RES["exp2"]["Cz"]["erp"]["P3_diff_peak_uV"],
        color=ORANGE,
        lw=1,
        label="P3 difference peak",
    )
    axs[2].axvline(len(T), color=ORANGE, lw=1, ls=":", label=f"n targets = {len(T)}")
    axs[2].set_xlabel("Number of averaged trials")
    axs[2].set_ylabel("Residual noise in the average (µV rms)")
    axs[2].set_title("Cz: averaging noise vs trial count", loc="left", fontsize=9.5)
    axs[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "noise_exp2.png")
    save_panels(
        fig,
        axs,
        ["noise_exp2_spectrum", "noise_exp2_artefacts", "noise_exp2_averaging"],
    )
    plt.close(fig)


# ------------------------------------------------------------------ exp3
def noise3():
    path, chans = FILES["exp3"]
    tab = channel_table(segments(path, chans), chans)
    rec = Rec(path, chans)
    sync = RES["exp3"]["sync_edf_s"]
    w = window_p2p(rec, "Cz")
    blocks = RES["exp3"]["blocks_s_from_sync"]
    answers = [(79.9, 83.9), (124.1, 128.1), (168.3, 172.3)]
    t, x = rec.filtered("Cz", 0.5, 45)
    t2, xo = rec.filtered("Oz", 0.5, 45)

    def hf(kind_spans, sig, tt):
        v = []
        for a, b in kind_spans:
            s = window(tt, sig, sync + a, sync + b)
            f, p = welch(s, FS, nperseg=int(min(len(s), 2 * FS)))
            v.append(rms_band(f, p, 30, 45))
        return v

    emg = {
        ch: {k: hf(sp, sig, tt) for k, sp in [*blocks.items(), ("answer", answers)]}
        for ch, sig, tt in (("Cz", x, t), ("Oz", xo, t2))
    }
    tl, xl = rec.filtered("Cz", 0.5, 5)
    seg_sync = (tl >= sync - 3) & (tl <= sync + 8)
    snr, _ = alpha_snr(
        np.concatenate([window(t2, xo, sync + a, sync + b) for a, b in blocks["rest"]])
    )
    task = [(sync + a, sync + b) for a, b in blocks["math"]]
    inside = np.array([sync - 7 <= t0 < sync + 196.3 for t0 in w[:, 0]])
    N["exp3"] = {
        "channels": strip_psd(tab),
        "windows_total": len(w),
        "windows_gt150_in_run": int(((w[:, 1] > 150) & inside).sum()),
        "windows_gt150_outside_run": int(((w[:, 1] > 150) & ~inside).sum()),
        "hf_30_45_uVrms_by_block": emg,
        "alpha_snr_clean_rest_Oz": snr,
    }
    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    psd_plot(axs[0], tab, "Oz")
    strip_plot(axs[1], w, task, "Collatz blocks")
    axs[1].set_xlabel("Time in recording (s)")
    axs[1].legend(frameon=False, fontsize=8, loc="upper center")
    axs[2].plot(tl[seg_sync] - sync, xl[seg_sync], color=INK, lw=1)
    axs[2].axvline(0, color=ORANGE, lw=1, label="SYNC beep (subject blinks 3x)")
    axs[2].axvline(4, color=BLUE, lw=1, ls="--", label="close-eyes prompt")
    axs[2].set_xlabel("Time from SYNC beep (s)")
    axs[2].set_ylabel("Cz 0.5-5 Hz (µV)")
    axs[2].set_title("Sync blinks seen at Cz?", loc="left", fontsize=9.5)
    axs[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "noise_exp3.png")
    save_panels(
        fig,
        axs,
        ["noise_exp3_spectrum", "noise_exp3_artefacts", "noise_exp3_sync_blinks"],
    )
    plt.close(fig)


# ------------------------------------------------- exp3: speech (answer) artefact
SPEECH_BANDS = {
    "glossokinetic 1-4 Hz": (1, 4),
    "EMG 30-45 Hz": (30, 45),
    "EMG 60-95 Hz": (60, 95),
}
TRIAL_C = (BLUE, ORANGE, "#00b894")


def filt_segments(segs, fn, lo, hi):
    """Band-pass a derived signal per segment; returns (t, x) with NaN breaks."""
    sos = butter(4, [lo, hi], btype="band", fs=FS, output="sos")
    bn, an = iirnotch(50, 30, FS)
    ts, xs = [], []
    for t0, d in segs:
        x = fn(d)
        x = sosfiltfilt(sos, filtfilt(bn, an, x - np.median(x)))
        ts += [t0 + np.arange(len(x)) / FS, [np.nan]]
        xs += [x, [np.nan]]
    return np.concatenate(ts), np.concatenate(xs)


def speech():
    path, _ = FILES["exp3"]
    segs = segments(path, ["Cz", "Oz"])
    sync = RES["exp3"]["sync_edf_s"]
    blocks = RES["exp3"]["blocks_s_from_sync"]
    log = pd.read_csv(raw("exp3_log"), comment="#")
    stop = log[log.event == "STOP beep, answer window"].t_from_sync_s.to_numpy()
    entered = log[log.event == "answer entered"].t_from_sync_s.to_numpy()
    # Muscle bursts start up to ~2.5 s BEFORE the STOP beep (mouthing, swallowing,
    # preparing to speak), so the event window runs from STOP - 4 s to the moment
    # the answer was typed in, and the last 4 s of each math block are not "quiet".
    event = [(a - 4.0, b) for a, b in zip(stop, entered, strict=True)]
    quiet = [w for k in ("rest", "check") for w in blocks[k]]
    quiet += [(a, b - 4.0) for a, b in blocks["math"]]
    sigs = {
        "A1-A2 (jaw side)": lambda d: d["A1"] - d["A2"],
        "Cz": lambda d: d["Cz"] - (d["A1"] + d["A2"]) / 2,
        "Oz": lambda d: d["Oz"] - (d["A1"] + d["A2"]) / 2,
    }
    out = {"event_windows_s_from_sync": [[round(a, 2), round(b, 2)] for a, b in event]}
    env = {}
    k = int(0.5 * FS)
    for name, fn in sigs.items():
        out[name] = {}
        for band, (lo, hi) in SPEECH_BANDS.items():
            t, x = filt_segments(segs, fn, lo, hi)
            e = np.sqrt(np.convolve(np.nan_to_num(x) ** 2, np.ones(k) / k, mode="same"))
            qe = np.concatenate([window(t, e, sync + a, sync + b) for a, b in quiet])
            qx = np.concatenate([window(t, x, sync + a, sync + b) for a, b in quiet])
            med, p99 = float(np.median(qe)), float(np.percentile(qe, 99))
            q_rms = float(np.sqrt(np.mean(qx**2)))
            peak_db, above_s, lat, rms_db = [], [], [], []
            for (a, b), s0 in zip(event, stop, strict=True):
                ke = (t >= sync + a) & (t < sync + b)
                ee = e[ke]
                i = int(np.argmax(ee))
                peak_db.append(float(20 * np.log10(ee[i] / med)))
                above_s.append(float((ee > p99).sum() / FS))
                lat.append(float(t[ke][i] - sync - s0))
                rms_db.append(
                    float(20 * np.log10(np.sqrt(np.mean(x[ke] ** 2)) / q_rms))
                )
            # null: the same "peak over median" taken over quiet stretches of the
            # mean event length, sliding in 1-s steps
            L = int(np.mean([b - a for a, b in event]) * FS)
            null = []
            for a, b in quiet:
                ww = window(t, e, sync + a, sync + b)
                null += [
                    20 * np.log10(ww[i : i + L].max() / med)
                    for i in range(0, len(ww) - L + 1, int(FS))
                ]
            out[name][band] = {
                "null_peak_dB_p95": float(np.percentile(null, 95)),
                "null_n": len(null),
                "quiet_env_median_uV": med,
                "quiet_env_p99_uV": p99,
                "peak_over_quiet_median_dB": peak_db,
                "time_above_quiet_p99_s": above_s,
                "peak_latency_from_STOP_s": lat,
                "event_rms_over_quiet_rms_dB": rms_db,
            }
            if band == "EMG 60-95 Hz":
                env[name] = (t, e, med, p99)
    N["exp3_speech"] = out

    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5))
    for ax, name in zip(axs[0], ("A1-A2 (jaw side)", "Cz"), strict=True):
        t, e, m, p99 = env[name]
        ax.axhline(m, color=INK2, lw=0.8, label="quiet median")
        ax.axhline(p99, color=INK2, lw=0.8, ls="--", label="quiet 99th percentile")
        ax.axvspan(-4, 0, color=GREY, alpha=0.25, lw=0, label="end of math block")
        for i, (s0, c) in enumerate(zip(stop, TRIAL_C, strict=True)):
            k = (t >= sync + s0 - 5) & (t <= sync + s0 + 10)
            ax.plot(t[k] - sync - s0, e[k], color=c, lw=1.3, label=f"trial {i + 1}")
            ax.axvline(entered[i] - s0, color=c, lw=1, ls=":")
        ax.axvline(0, color=INK, lw=1)
        ax.set_xlabel("Time from STOP beep (s); dotted = answer typed in")
        ax.set_ylabel("60-95 Hz RMS, 0.5 s window (µV)")
        ax.set_title(
            f"{name}: muscle activity around the spoken answer",
            loc="left",
            fontsize=9.5,
        )
        ax.legend(frameon=False, fontsize=8, loc="upper right")
    # spectrum: speech vs quiet at A1-A2 and Cz
    ax = axs[1, 0]
    for name, ls in (("A1-A2 (jaw side)", "-"), ("Cz", "--")):
        fn = sigs[name]
        sp, qu = [], []
        for t0, d in segs:
            x = fn(d)
            tt = t0 + np.arange(len(x)) / FS
            for a, b in event:
                k = (tt >= sync + a) & (tt < sync + b)
                if k.sum() > FS:
                    sp.append(x[k])
            for a, b in quiet:
                k = (tt >= sync + a) & (tt < sync + b)
                if k.sum() > FS:
                    qu.append(x[k])
        f, ps = welch_list(sp)
        _, pq = welch_list(qu)
        ax.semilogy(f, ps, color=ORANGE, ls=ls, lw=1.2, label=f"{name}, answer period")
        ax.semilogy(f, pq, color=BLUE, ls=ls, lw=1.2, label=f"{name}, quiet blocks")
    ax.set_xlim(1, 120)
    ax.set_ylim(1e-3, 1e3)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (µV²/Hz), unfiltered")
    ax.set_title("Spectrum, STOP - 4 s to answer vs quiet", loc="left", fontsize=9.5)
    ax.legend(frameon=False, fontsize=7.5, ncol=2)
    ax = axs[1, 1]
    names = list(sigs)
    xb = np.arange(len(SPEECH_BANDS))
    w = 0.26
    for j, (name, c) in enumerate(zip(names, TRIAL_C, strict=True)):
        key = "peak_over_quiet_median_dB"
        v = [np.mean(out[name][b][key]) for b in SPEECH_BANDS]
        lo = [np.min(out[name][b][key]) for b in SPEECH_BANDS]
        hi = [np.max(out[name][b][key]) for b in SPEECH_BANDS]
        pos = xb + (j - 1) * w
        ax.bar(pos, v, w * 0.92, color=c, label=name)
        ax.errorbar(
            pos,
            v,
            yerr=[np.subtract(v, lo), np.subtract(hi, v)],
            fmt="none",
            ecolor=INK,
            lw=0.8,
            capsize=2,
        )
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(xb, list(SPEECH_BANDS))
    ax.set_ylabel("Peak 0.5-s RMS vs quiet median (dB)")
    ax.set_title(
        "Peak burst size, STOP - 4 s to answer (bars: mean, whiskers: range of 3 trials)",
        loc="left",
        fontsize=9.5,
    )
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "speech_artefact_exp3.png")
    plt.close(fig)


def welch_list(xs):
    ps, ws = [], []
    for x in xs:
        f, p = welch(x - x.mean(), FS, nperseg=int(FS))
        ps.append(p)
        ws.append(len(x))
    return f, np.average(ps, axis=0, weights=ws)


if __name__ == "__main__":
    noise1()
    noise2()
    noise3()
    speech()
    (HERE / "noise_results.json").write_text(json.dumps(N, indent=2))
    print(json.dumps(N, indent=1))
