"""Analysis of the three EEG experiments (Natus, 256 Hz, EDF+D).

Run from the experiments folder:
    uv run --project C:/Users/DELL/envs/ds python analysis/eeg_analysis.py

1. Eyes open / eyes closed (experiment_1.edf)      -> O1 vs linked ears
2. Auditory oddball (experiment_2/part1.edf)        -> Cz, Oz vs linked ears
3. Collatz mental arithmetic, eyes closed (3339...) -> Cz, Oz vs linked ears

Only O1/A1/A2 (exp 1) and Cz/Oz/A1/A2 (exp 2-3) were connected; every other
EEG channel sits at the amplifier rail. The files are EDF+D (paused/resumed),
so true record onsets are read from the annotation channel (edfd.py).
No hardware trigger was recorded: the laptop-to-Natus clock offset is fitted
from the auditory N1-P2 response to all oddball tones, then reused for the
Collatz run (same morning, same laptop).
"""

import glob
import itertools
import json
import sys
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.signal import butter, filtfilt, iirnotch, sosfiltfilt, spectrogram, welch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from edfd import read_edfd

ROOT = HERE.parent
FIG = HERE / "figures"

# Raw files, in the lab folder layout (experiment_1.edf, experiment_2/...) or in the
# submission layout (../../02_raw_data/exp*/...), whichever exists.
_LAYOUTS = {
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


def raw(key):
    """Path of a raw input file, found in either folder layout."""
    for base, pat in ((ROOT, _LAYOUTS[key][0]), (ROOT.parent, _LAYOUTS[key][1])):
        hits = sorted(glob.glob(str(base / pat)))
        if hits:
            return Path(hits[0])
    raise FileNotFoundError(f"raw file for {key} not found near {ROOT}")


FIG.mkdir(exist_ok=True)
FS = 256.0
BLUE, ORANGE, GREY, INK, INK2 = "#257de0", "#f47230", "#bdbdbd", "#191919", "#666666"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": INK2,
        "axes.labelcolor": INK,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "axes.grid": True,
        "axes.grid.axis": "y",
        "axes.axisbelow": True,
        "grid.color": "#eeeeee",
        "lines.linewidth": 1.6,
        "figure.dpi": 130,
    }
)
BANDS = {"delta": (1, 4), "theta": (4, 8), "alpha": (8, 13), "beta": (13, 30)}
R = {}  # results


# ---------------------------------------------------------------- helpers
class Rec:
    """Continuous segments of an EDF+D file with their true times."""

    def __init__(self, path, chans):
        on, out, fs, ann, _ = read_edfd(str(path), [*list(chans), "A1", "A2"])
        assert fs == FS
        self.ann = ann
        n = int(FS)
        brk = np.r_[0, np.flatnonzero(np.diff(on) != 1.0) + 1, len(on)]
        m = (out["A1"] + out["A2"]) / 2
        self.segs = []  # list of (t0, {ch: data})
        for a, b in itertools.pairwise(brk):
            d = {c: (out[c][a:b] - m[a:b]).ravel() for c in chans}
            self.segs.append((on[a], d))
        self.n = n

    def filtered(self, ch, lo, hi):
        """Return (t, x) with x band-passed and 50 Hz notched per segment."""
        ts, xs = [], []
        sos = butter(4, [lo, hi], btype="band", fs=FS, output="sos")
        bn, an = iirnotch(50, 30, FS)
        for t0, d in self.segs:
            x = d[ch] - np.median(d[ch])
            x = sosfiltfilt(sos, filtfilt(bn, an, x))
            ts.append(t0 + np.arange(len(x)) / FS)
            xs.append(x)
            ts.append([np.nan])
            xs.append([np.nan])  # break marker between segments
        return np.concatenate(ts), np.concatenate(xs)


def window(t, x, a, b):
    k = (t >= a) & (t < b)
    y = x[k]
    return y[~np.isnan(y)]


def bandpow(f, p, lo, hi):
    k = (f >= lo) & (f < hi)
    return np.trapezoid(p[k], f[k])


def epochs2s(x, p2p_max=150.0):
    """Split into 2 s windows, drop windows with peak-to-peak > p2p_max uV."""
    n = int(2 * FS)
    w = [x[i : i + n] for i in range(0, len(x) - n + 1, n)]
    keep = [s for s in w if np.ptp(s) <= p2p_max]
    return keep, len(w) - len(keep)


def win_bandpowers(segs):
    out = {b: [] for b in BANDS}
    for s in segs:
        f, p = welch(s, FS, nperseg=len(s))
        for b, (lo, hi) in BANDS.items():
            out[b].append(bandpow(f, p, lo, hi))
    return {b: np.array(v) for b, v in out.items()}


def save_panels(fig, axs, names, pad=0.06):
    """Save each axes of a multi-panel figure as its own PNG (for reports)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.dpi_scale_trans.inverted()
    for ax, name in zip(axs, names, strict=True):
        bb = ax.get_tightbbox(r).transformed(inv).padded(pad)
        fig.savefig(FIG / f"{name}.png", bbox_inches=bb, dpi=200)


def shade(ax, spans, color, label=None, alpha=0.18):
    for i, (a, b) in enumerate(spans):
        ax.axvspan(
            a, b, color=color, alpha=alpha, lw=0, label=label if i == 0 else None
        )


# ======================================================== 1. eyes open/closed
def exp1():
    rec = Rec(raw("exp1_edf"), ["O1"])
    t, x = rec.filtered("O1", 0.5, 45)
    # annotations: EO from start, EC 31.42, stop 62.13 | restart 104.87, EO 112.12, EC 138.33, stop 168.56
    cond = {
        "Eyes open #1": (1.0, 31.4),
        "Eyes closed #1": (32.4, 62.1),
        "Eyes open #2": (113.1, 138.3),
        "Eyes closed #2": (139.3, 168.5),
    }
    res, psd = {}, {}
    pooled = {"open": [], "closed": []}
    for name, (a, b) in cond.items():
        segs, nrej = epochs2s(window(t, x, a, b))
        f, P = welch(np.stack(segs), FS, nperseg=int(2 * FS), axis=1)
        p = P.mean(0)
        psd[name] = (f, p)
        bp = win_bandpowers(segs)
        k = (f >= 7) & (f <= 14)
        res[name] = {
            "n_windows": len(segs),
            "rejected": nrej,
            "alpha_uV2": float(np.mean(bp["alpha"])),
            "alpha_rel": float(np.mean(bp["alpha"] / sum(bp[b] for b in BANDS))),
            "peak_alpha_Hz": float(f[k][np.argmax(p[k])]),
        }
        pooled["closed" if "closed" in name else "open"] += list(bp["alpha"])
    u = stats.mannwhitneyu(pooled["closed"], pooled["open"], alternative="greater")
    R["exp1"] = {
        "channel": "O1 - (A1+A2)/2",
        "conditions": res,
        "alpha_ratio_closed_over_open": float(
            np.mean(pooled["closed"]) / np.mean(pooled["open"])
        ),
        "mannwhitney_p": float(u.pvalue),
    }

    # alpha envelope onset latency after "Eyes Closed" markers
    _, xa = rec.filtered("O1", 8, 13)
    env = np.abs(np.nan_to_num(xa))
    sm = np.convolve(env, np.ones(int(FS / 2)) / (FS / 2), mode="same")
    lat = []
    for ec, eo_win in [(31.42, (1, 31.4)), (138.33, (113.1, 138.3))]:
        base = window(t, sm, *eo_win)
        threshold = np.median(base) * 2
        k = np.flatnonzero((t >= ec) & (sm > threshold))
        lat.append(float(t[k[0]] - ec) if len(k) else None)
    R["exp1"]["alpha_rise_latency_s"] = lat

    # ---- figure
    fig = plt.figure(figsize=(11, 7.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1.3, 1.3])
    ax0 = fig.add_subplot(gs[0, :])
    tt = t[~np.isnan(x)]
    ax0.plot(t, x, color=INK, lw=0.4)
    ax0.set_xlim(0, tt[-1])
    ax0.set_ylim(-80, 80)
    shade(ax0, [cond["Eyes closed #1"], cond["Eyes closed #2"]], ORANGE, "eyes closed")
    shade(ax0, [cond["Eyes open #1"], cond["Eyes open #2"]], BLUE, "eyes open")
    ax0.axvspan(63.0, 104.8, color=GREY, alpha=0.5, lw=0, label="not recorded (paused)")
    ax0.set_ylabel("O1 (µV)")
    ax0.set_title("Raw O1 (0.5-45 Hz), linked-ear reference", loc="left")
    ax0.legend(
        loc="lower left", bbox_to_anchor=(0, 1.12), ncol=3, frameon=False, fontsize=8
    )

    ax1 = fig.add_subplot(gs[1, :], sharex=ax0)
    for t0, d in rec.segs:
        xs = d["O1"] - np.median(d["O1"])
        f, ts, S = spectrogram(xs, FS, nperseg=512, noverlap=448)
        k = f <= 30
        ax1.pcolormesh(
            t0 + ts,
            f[k],
            10 * np.log10(S[k] + 1e-6),
            shading="auto",
            cmap="Blues",
            vmin=-15,
            vmax=20,
        )
    for m in (31.42, 138.33):
        ax1.axvline(m, color=ORANGE, lw=1.2, ls="--")
    for m in (112.12,):
        ax1.axvline(m, color=BLUE, lw=1.2, ls="--")
    ax1.set_ylabel("Frequency (Hz)")
    ax1.set_xlabel("Time in recording (s)")
    ax1.set_title(
        "Spectrogram (dB µV²/Hz); dashed = eyes-closed (orange) / eyes-open (blue) markers",
        loc="left",
    )
    ax1.grid(False)

    ax2 = fig.add_subplot(gs[2, 0])
    for name, (f, p) in psd.items():
        c = ORANGE if "closed" in name else BLUE
        ls = "-" if "#1" in name else "--"
        ax2.semilogy(f, p, color=c, ls=ls, label=name)
    ax2.axvspan(8, 13, color=GREY, alpha=0.25, lw=0)
    ax2.set_xlim(1, 40)
    ax2.set_ylim(0.05, 1000)
    ax2.set_xlabel("Frequency (Hz)")
    ax2.set_ylabel("PSD (µV²/Hz)")
    ax2.legend(frameon=False, fontsize=8)
    ax2.set_title("Welch PSD per block (alpha band shaded)", loc="left")

    ax3 = fig.add_subplot(gs[2, 1])
    names = list(res)
    vals = [res[n]["alpha_uV2"] for n in names]
    cols = [ORANGE if "closed" in n else BLUE for n in names]
    ax3.bar(range(4), vals, color=cols, width=0.6)
    for i, v in enumerate(vals):
        ax3.text(i, v, f"{v:.1f}", ha="center", va="bottom", color=INK, fontsize=9)
    ax3.set_xticks(range(4), [n.replace("Eyes ", "") for n in names])
    ax3.set_ylabel("Alpha power 8-13 Hz (µV²)")
    ax3.set_title(
        f"Alpha power: closed / open = {R['exp1']['alpha_ratio_closed_over_open']:.1f}x",
        loc="left",
    )
    fig.tight_layout()
    fig.savefig(FIG / "exp1_eyes_open_closed.png")
    plt.close(fig)


# ============================================================ 2. oddball
PRE, POST = 51, 205  # samples: -199 .. +797 ms
LAT = np.arange(-PRE, POST) / FS * 1000


def epoch(t, x, onsets):
    ep, keep = [], []
    for o in onsets:
        i = np.searchsorted(t, o)
        if i - PRE < 0 or i + POST > len(t):
            keep.append(False)
            continue
        s = x[i - PRE : i + POST]
        if np.isnan(s).any():
            keep.append(False)
            continue
        ep.append(s - s[:PRE].mean())
        keep.append(True)
    return np.array(ep), np.array(keep)


def exp2():
    rec = Rec(raw("exp2_edf"), ["Cz", "Oz"])
    ev = pd.read_csv(raw("exp2_events"))
    tones = ev[ev.event_type.isin(["standard", "target"])].reset_index(drop=True)

    # --- clock offset: maximise the N1-P2 of the STANDARD-tone average at Cz (1-20 Hz),
    # using window means (70-140 ms vs 150-260 ms), which resist single-sample noise.
    # Targets are not used, so the target-standard (P3) difference stays an independent check.
    is_std = tones.event_type.values == "standard"
    t, cz = rec.filtered("Cz", 1, 20)
    scan = []
    for T0 in np.arange(22, 38, 0.005):
        ep, keep = epoch(t, cz, tones.onset_s.values + T0)
        m = ep[is_std[keep]].mean(0)
        n1 = m[(LAT > 70) & (LAT < 140)].mean()
        p2 = m[(LAT > 150) & (LAT < 260)].mean()
        scan.append((T0, p2 - n1))
    scan = np.array(scan)
    T0 = float(scan[np.argmax(scan[:, 1]), 0])
    # independent bound from clocks: laptop run start 10:53:17.262, EDF start 10:44:01
    laptop_start = (
        datetime.fromisoformat(ev.utc.iloc[0].replace("Z", "")).timestamp() + 7 * 3600
    )
    edf_start = datetime(1985, 1, 1, 10, 44, 1).timestamp()
    offset = laptop_start - edf_start - T0  # laptop clock minus Natus clock (s)

    # --- ERPs, 0.3-20 Hz
    out = {
        "T0_edf_s": T0,
        "laptop_minus_natus_s": offset,
        "scan_peak": float(scan[:, 1].max()),
        "scan_median": float(np.median(scan[:, 1])),
    }
    erps = {}
    for ch in ("Cz", "Oz"):
        t, x = rec.filtered(ch, 0.3, 20)
        ep, keep = epoch(t, x, tones.onset_s.values + T0)
        typ = tones.event_type.values[keep]
        ok = np.ptp(ep, axis=1) <= 100
        erps[ch] = {
            "tgt": ep[ok & (typ == "target")],
            "std": ep[ok & (typ == "standard")],
        }
        out[ch] = {
            "n_target": int((ok & (typ == "target")).sum()),
            "n_standard": int((ok & (typ == "standard")).sum()),
            "lost_in_gap_or_edge": int((~keep).sum()),
            "rejected_p2p>100uV": int((~ok).sum()),
        }
    for ch in ("Cz", "Oz"):
        T, S = erps[ch]["tgt"], erps[ch]["std"]
        mt, ms = T.mean(0), S.mean(0)
        d = {}
        k1 = (LAT > 70) & (LAT < 150)
        k2 = (LAT > 150) & (LAT < 260)
        k3 = (LAT > 250) & (LAT < 600)
        for nm, m in (("target", mt), ("standard", ms)):
            i1 = np.argmin(np.where(k1, m, np.inf))
            i2 = np.argmax(np.where(k2, m, -np.inf))
            d[nm] = {
                "N1_uV": float(m[i1]),
                "N1_ms": float(LAT[i1]),
                "P2_uV": float(m[i2]),
                "P2_ms": float(LAT[i2]),
            }
        i3 = np.argmax(np.where(k3, mt - ms, -np.inf))
        d["P3_diff_peak_uV"] = float((mt - ms)[i3])
        d["P3_diff_peak_ms"] = float(LAT[i3])
        kw = (LAT >= 300) & (LAT <= 500)
        a, b = T[:, kw].mean(1), S[:, kw].mean(1)
        tt = stats.ttest_ind(a, b, equal_var=False)
        rng = np.random.default_rng(0)
        allv = np.r_[a, b]
        obs = a.mean() - b.mean()
        perm = []
        for _ in range(10000):
            z = rng.permutation(allv)
            perm.append(z[: len(a)].mean() - z[len(a) :].mean())
        d["mean_300_500_target_uV"] = float(a.mean())
        d["mean_300_500_standard_uV"] = float(b.mean())
        d["welch_t"] = float(tt.statistic)
        d["welch_p"] = float(tt.pvalue)
        d["perm_p_one_sided"] = float(
            (np.sum(np.array(perm) >= obs) + 1) / (len(perm) + 1)
        )
        out[ch]["erp"] = d

    # behaviour
    tg = ev[ev.event_type == "target"]
    sd = ev[ev.event_type == "standard"]
    out["behaviour"] = {
        "targets": len(tg),
        "standards": len(sd),
        "hits": int((tg.response == "hit").sum()),
        "false_alarms": int((sd.response == "false_alarm").sum()),
        "RT_mean_ms": float(tg.rt_ms.mean()),
        "RT_sd_ms": float(tg.rt_ms.std()),
        "SOA_ms": [float(ev.soa_ms.min()), float(ev.soa_ms.max())],
    }
    R["exp2"] = out

    # ---- figures
    fig, axs = plt.subplots(
        1, 3, figsize=(13, 4), gridspec_kw={"width_ratios": [1, 1, 0.8]}
    )
    for ax, ch in zip(axs[:2], ("Cz", "Oz"), strict=True):
        for key, c, lab in (
            ("std", BLUE, "standard 1 kHz"),
            ("tgt", ORANGE, "target 2 kHz"),
        ):
            E = erps[ch][key]
            m, se = E.mean(0), E.std(0) / np.sqrt(len(E))
            ax.fill_between(LAT, m - se, m + se, color=c, alpha=0.2, lw=0)
            ax.plot(LAT, m, color=c, label=f"{lab} (n={len(E)})")
        ax.plot(
            LAT,
            erps[ch]["tgt"].mean(0) - erps[ch]["std"].mean(0),
            color=INK,
            lw=1.1,
            ls="--",
            label="target - standard",
        )
        ax.axvline(0, color=INK2, lw=0.8)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.axvspan(300, 500, color=GREY, alpha=0.2, lw=0)
        e = out[ch]["erp"]
        ax.set_title(
            f"{ch}: 300-500 ms diff = {e['mean_300_500_target_uV'] - e['mean_300_500_standard_uV']:.1f} µV, "
            f"p = {e['perm_p_one_sided']:.3f}",
            loc="left",
            fontsize=9.5,
        )
        ax.set_xlabel("Time from tone onset (ms)")
        ax.set_ylabel("µV (positive up)")
        ax.set_xlim(-200, 800)
    axs[0].legend(frameon=False, fontsize=8, loc="upper left")
    axs[2].plot(scan[:, 0], scan[:, 1], color=INK, lw=0.8)
    axs[2].axvline(T0, color=ORANGE, lw=1.2)
    axs[2].axvspan(
        28.5, 31.3, color=GREY, alpha=0.3, lw=0, label="window allowed by clocks"
    )
    axs[2].set_xlabel("Assumed run start in EDF (s)")
    axs[2].set_ylabel("N1-P2 of standards, window means (µV)")
    axs[2].set_title(f"Clock alignment: best = {T0:.2f} s", loc="left", fontsize=9.5)
    axs[2].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "exp2_auditory_oddball_erp.png")
    save_panels(fig, axs, ["exp2_erp_cz", "exp2_erp_oz", "exp2_alignment_scan"])
    plt.close(fig)

    # single-trial image at Cz
    fig, ax = plt.subplots(figsize=(6, 4))
    E = np.r_[erps["Cz"]["std"], erps["Cz"]["tgt"]]
    im = ax.imshow(
        E,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-30,
        vmax=30,
        extent=[LAT[0], LAT[-1], len(E), 0],
    )
    ax.axhline(len(erps["Cz"]["std"]), color=INK, lw=1)
    ax.set_xlabel("Time from tone onset (ms)")
    ax.set_ylabel("Trial (standards above line, targets below)")
    ax.grid(False)
    fig.colorbar(im, label="µV")
    ax.set_title("Single trials at Cz", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "exp2_single_trials_cz.png")
    plt.close(fig)
    return offset


# ============================================================ 3. Collatz
def exp3(offset):
    path = raw("exp3_edf")
    rec = Rec(path, ["Cz", "Oz"])
    laptop_run_start = datetime(1985, 1, 1, 11, 1, 37, 643000).timestamp()
    edf_start = datetime(1985, 1, 1, 10, 52, 49).timestamp()
    sync = laptop_run_start - offset - edf_start + 7.0  # EDF time of the SYNC beep
    # block windows (s from sync), trimmed 1-2 s after each beep.
    # The subject re-checked answers during the rests after trials 2 and 3, and the
    # rest after trial 1 (before trial 2) shows the lowest alpha of the run, so all
    # three post-trial rests form a separate "check" category, not baseline.
    blocks = {
        "rest": [(14.0, 39.0), (41.0, 60.9)],
        "check": [(85.9, 105.1), (130.1, 149.3), (174.3, 192.3)],
        "math": [(65.9, 79.9), (110.1, 124.1), (154.3, 168.3)],
    }
    math, rest, check = blocks["math"], blocks["rest"], blocks["check"]
    out = {"sync_edf_s": float(sync), "blocks_s_from_sync": blocks}
    per = {(ch, k): {b: [] for b in BANDS} for ch in ("Oz", "Cz") for k in blocks}
    rows = []
    for ch in ("Oz", "Cz"):
        t, x = rec.filtered(ch, 0.5, 45)
        for kind, spans in blocks.items():
            for i, (a, b) in enumerate(spans):
                segs, nrej = epochs2s(window(t, x, sync + a, sync + b))
                bp = win_bandpowers(segs)
                rows.append(
                    {
                        "ch": ch,
                        "kind": kind,
                        "block": i + 1,
                        "start_s": a,
                        "end_s": b,
                        "n_win": len(segs),
                        "rejected": nrej,
                        **{f"{k}_uV2": float(np.mean(v)) for k, v in bp.items()},
                    }
                )
                for k in BANDS:
                    per[ch, kind][k] += list(bp[k])
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "exp3_block_bandpower.csv", index=False)
    for ch in ("Oz", "Cz"):
        out[ch] = {}
        for b in BANDS:
            r = np.array(per[ch, "rest"][b])
            d = {"rest_mean": float(r.mean()), "n_rest": len(r)}
            for kind in ("math", "check"):
                m = np.array(per[ch, kind][b])
                d[f"{kind}_mean"] = float(m.mean())
                d[f"{kind}_change_pct"] = float(100 * (m.mean() / r.mean() - 1))
                d[f"{kind}_mw_p"] = float(stats.mannwhitneyu(m, r).pvalue)
                d[f"n_{kind}"] = len(m)
            out[ch][b] = d
    # per-trial alpha change: trial 1 vs the rest just before, trials 2-3 vs mean clean rest
    pair = []
    for i in range(3):
        for ch in ("Oz", "Cz"):
            s = df[df.ch == ch]
            mval = s[(s.kind == "math") & (s.block == i + 1)].alpha_uV2.item()
            rs = s[s.kind == "rest"]
            rval = rs[rs.block == 2].alpha_uV2.item() if i == 0 else rs.alpha_uV2.mean()
            pair.append(
                {
                    "ch": ch,
                    "trial": i + 1,
                    "alpha_math": mval,
                    "alpha_baseline": rval,
                    "baseline": "rest just before" if i == 0 else "mean of clean rests",
                    "alpha_change_pct": 100 * (mval / rval - 1),
                }
            )
    out["alpha_change_by_trial"] = pair
    # sensitivity: muscle bursts appear in the last seconds of math blocks
    # (noise_analysis.speech), so repeat the math-vs-rest contrast without them
    sens = {}
    for ch in ("Oz", "Cz"):
        t, x = rec.filtered(ch, 0.5, 45)
        bp_m = {b: [] for b in BANDS}
        for a, b in math:
            segs, _ = epochs2s(window(t, x, sync + a, sync + b - 4.0))
            for k, v in win_bandpowers(segs).items():
                bp_m[k] += list(v)
        sens[ch] = {}
        for k in BANDS:
            m, r = np.array(bp_m[k]), np.array(per[ch, "rest"][k])
            sens[ch][k] = {
                "math_trim4s_change_pct": float(100 * (m.mean() / r.mean() - 1)),
                "mw_p": float(stats.mannwhitneyu(m, r).pvalue),
                "n_math": len(m),
            }
    out["sensitivity_math_without_last_4s"] = sens
    log = pd.read_csv(raw("exp3_log"), comment="#")
    out["answers"] = log[log.event == "answer entered"].details.tolist()
    R["exp3"] = out

    # ---- figure
    fig = plt.figure(figsize=(11, 8))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.3, 1, 1.2])
    ax1 = fig.add_subplot(gs[0, :])
    t0, d = rec.segs[0]
    xs = d["Oz"] - np.median(d["Oz"])
    f, ts, S = spectrogram(xs, FS, nperseg=512, noverlap=448)
    k = f <= 30
    ax1.pcolormesh(
        t0 + ts - sync,
        f[k],
        10 * np.log10(S[k] + 1e-6),
        shading="auto",
        cmap="Blues",
        vmin=-15,
        vmax=20,
    )
    for a, b in math:
        ax1.axvspan(a - 1, b, ymin=0.96, ymax=1, color=ORANGE, lw=0)
    for a, b in check:
        ax1.axvspan(a, b, ymin=0.96, ymax=1, color=INK2, lw=0)
    ax1.set_xlim(-5, 196)
    ax1.set_ylabel("Frequency (Hz)")
    ax1.set_title(
        "Oz spectrogram (dB); orange bars = Collatz, grey = rest while re-checking (eyes closed throughout)",
        loc="left",
    )
    ax1.grid(False)

    ax2 = fig.add_subplot(gs[1, :], sharex=ax1)
    for ch, c in (("Oz", INK), ("Cz", INK2)):
        _, xa = rec.filtered(ch, 8, 13)
        tt, _ = rec.filtered(ch, 8, 13)
        env = np.abs(np.nan_to_num(xa)) ** 2
        sm = np.convolve(env, np.ones(int(2 * FS)) / (2 * FS), mode="same")
        ax2.plot(
            tt - sync,
            sm,
            color=c,
            lw=1,
            label=f"{ch} alpha power (2 s smoothing)",
            ls="-" if ch == "Oz" else "--",
        )
    shade(ax2, math, ORANGE, "math")
    shade(ax2, rest, BLUE, "clean rest", alpha=0.12)
    shade(ax2, check, GREY, "rest, re-checking answer", alpha=0.35)
    ax2.set_ylabel("µV²")
    ax2.set_xlabel("Time from SYNC beep (s)")
    ax2.legend(
        frameon=False, fontsize=8, ncol=5, loc="lower left", bbox_to_anchor=(0, 1.0)
    )

    for j, ch in enumerate(("Oz", "Cz")):
        ax = fig.add_subplot(gs[2, j])
        bands = list(BANDS)
        xb = np.arange(len(bands))
        w = 0.36
        for off, kind, c, lab in (
            (-w / 2, "check", GREY, "rest, re-checking"),
            (w / 2, "math", ORANGE, "Collatz"),
        ):
            v = [out[ch][b][f"{kind}_change_pct"] for b in bands]
            ax.bar(xb + off, v, w * 0.92, color=c, label=lab)
            for i, b in enumerate(bands):
                pv = out[ch][b][f"{kind}_mw_p"]
                ax.text(
                    i + off,
                    v[i] + (2 if v[i] >= 0 else -2),
                    f"{v[i]:+.0f}%" + ("*" if pv < 0.05 else ""),
                    ha="center",
                    va="bottom" if v[i] >= 0 else "top",
                    fontsize=7.5,
                    color=INK,
                )
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_ylim(-75, 75)
        ax.set_xticks(xb, bands)
        ax.set_ylabel("Change vs clean rest (%)")
        ax.set_title(f"{ch}: band power vs clean rest (* p < 0.05)", loc="left")
        if j == 0:
            ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "exp3_collatz_mental_arithmetic.png")
    plt.close(fig)


if __name__ == "__main__":
    exp1()
    off = exp2()
    exp3(off)
    (HERE / "results.json").write_text(json.dumps(R, indent=2, default=float))
    print(json.dumps(R, indent=2, default=float))
