"""Export the processed EEG data of the three experiments as CSV files.

Run after eeg_analysis.py and noise_analysis.py, from the experiments folder:
    uv run --project C:/Users/DELL/envs/ds python analysis/export_processed.py [OUT_DIR]

OUT_DIR defaults to final_submission/03_processed_data. Every time column is the
true time in the EDF recording (seconds from the file start, pauses included).
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scipy.signal import welch

from eeg_analysis import BANDS, FS, HERE, LAT, ROOT, Rec, epoch, raw, window

OUT = (
    Path(sys.argv[1])
    if len(sys.argv) > 1
    else (
        ROOT.parent / "03_processed_data"
        if (ROOT.parent / "02_raw_data").exists()
        else ROOT / "final_submission" / "03_processed_data"
    )
)
RES = json.loads((HERE / "results.json").read_text())
EXP3_EDF = raw("exp3_edf")


def continuous(rec, chans, lo, hi):
    """Cleaned continuous signal: linked-ear reference, 50 Hz notch, band-pass."""
    cols = {}
    for ch in chans:
        t, x = rec.filtered(ch, lo, hi)
        cols[f"{ch}_uV"] = x
    seg = np.cumsum(np.isnan(t)) + 1
    df = pd.DataFrame({"time_s": t, "segment": seg, **cols})
    return df.dropna().reset_index(drop=True)


def psd_table(blocks, t, x):
    rows = {}
    for name, spans in blocks.items():
        segs = []
        for a, b in spans:
            y = window(t, x, a, b)
            n = int(2 * FS)
            segs += [
                y[i : i + n]
                for i in range(0, len(y) - n + 1, n)
                if np.ptp(y[i : i + n]) <= 150
            ]
        f, p = welch(np.stack(segs), FS, nperseg=int(2 * FS), axis=1)
        rows[name] = p.mean(0)
    k = (f >= 0.5) & (f <= 45)
    return pd.DataFrame(
        {"freq_Hz": f[k], **{f"{n}_uV2_per_Hz": v[k] for n, v in rows.items()}}
    )


def exp1(out):
    rec = Rec(raw("exp1_edf"), ["O1"])
    continuous(rec, ["O1"], 0.5, 45).round(3).to_csv(
        out / "exp1_O1_clean_0.5-45Hz.csv", index=False
    )
    blocks = {
        "eyes_open": [(1.0, 31.4), (113.1, 138.3)],
        "eyes_closed": [(32.4, 62.1), (139.3, 168.5)],
    }
    t, x = rec.filtered("O1", 0.5, 45)
    psd_table(blocks, t, x).round(5).to_csv(
        out / "exp1_O1_spectrum_by_condition.csv", index=False
    )
    ev = pd.DataFrame(
        [
            (0.0, 31.42, "eyes_open", 1.0, 31.4),
            (31.42, 62.13, "eyes_closed", 32.4, 62.1),
            (112.12, 138.33, "eyes_open", 113.1, 138.3),
            (138.33, 168.56, "eyes_closed", 139.3, 168.5),
        ],
        columns=["start_s", "end_s", "condition", "analysed_from_s", "analysed_to_s"],
    )
    ev.to_csv(out / "exp1_blocks.csv", index=False)
    pd.DataFrame(RES["exp1"]["conditions"]).T.rename_axis("block").to_csv(
        out / "exp1_alpha_by_block.csv"
    )


def exp2(out):
    rec = Rec(raw("exp2_edf"), ["Cz", "Oz"])
    continuous(rec, ["Cz", "Oz"], 0.3, 20).round(3).to_csv(
        out / "exp2_Cz_Oz_clean_0.3-20Hz.csv", index=False
    )
    T0 = RES["exp2"]["T0_edf_s"]
    ev = pd.read_csv(raw("exp2_events"))
    ev = ev[ev.event_type.isin(["standard", "target", "keypress"])].copy()
    ev.insert(0, "edf_time_s", (ev.onset_s + T0).round(4))
    tones = ev[ev.event_type != "keypress"].reset_index(drop=True)
    rows, avg = [], {}
    for ch in ("Cz", "Oz"):
        t, x = rec.filtered(ch, 0.3, 20)
        ep, keep = epoch(t, x, tones.edf_time_s.values)
        tt = tones[keep].reset_index(drop=True)
        ok = np.ptp(ep, axis=1) <= 100
        for i in range(len(ep)):
            rows.append(
                [
                    ch,
                    int(tt.trial[i]),
                    tt.event_type[i],
                    float(tt.edf_time_s[i]),
                    bool(ok[i]),
                    *np.round(ep[i], 3),
                ]
            )
        for typ in ("standard", "target"):
            sel = ok & (tt.event_type.values == typ)
            avg[f"{ch}_{typ}_uV"] = ep[sel].mean(0)
        avg[f"{ch}_target_minus_standard_uV"] = (
            avg[f"{ch}_target_uV"] - avg[f"{ch}_standard_uV"]
        )
    cols = ["channel", "trial", "type", "edf_time_s", "kept"] + [
        f"{v:.1f}ms" for v in LAT
    ]
    pd.DataFrame(rows, columns=cols).to_csv(
        out / "exp2_epochs_-200_800ms.csv", index=False
    )
    pd.DataFrame(
        {"time_ms": LAT.round(2), **{k: np.round(v, 3) for k, v in avg.items()}}
    ).to_csv(out / "exp2_erp_averages.csv", index=False)
    ev.to_csv(out / "exp2_events_aligned.csv", index=False)


def exp3(out):
    rec = Rec(EXP3_EDF, ["Cz", "Oz"])
    continuous(rec, ["Cz", "Oz"], 0.5, 45).round(3).to_csv(
        out / "exp3_Cz_Oz_clean_0.5-45Hz.csv", index=False
    )
    sync = RES["exp3"]["sync_edf_s"]
    log = pd.read_csv(raw("exp3_log"), comment="#")
    log.insert(0, "edf_time_s", (log.t_from_sync_s + sync).round(3))
    log.to_csv(out / "exp3_events_aligned.csv", index=False)
    blocks = RES["exp3"]["blocks_s_from_sync"]
    rows = []
    for kind, spans in blocks.items():
        for i, (a, b) in enumerate(spans):
            rows.append((kind, i + 1, a, b, round(sync + a, 3), round(sync + b, 3)))
    pd.DataFrame(
        rows,
        columns=[
            "category",
            "block",
            "from_sync_s",
            "to_sync_s",
            "edf_from_s",
            "edf_to_s",
        ],
    ).to_csv(out / "exp3_analysis_blocks.csv", index=False)
    for ch in ("Cz", "Oz"):
        t, x = rec.filtered(ch, 0.5, 45)
        b = {k: [(sync + a, sync + c) for a, c in v] for k, v in blocks.items()}
        psd_table(b, t, x).round(5).to_csv(
            out / f"exp3_{ch}_spectrum_by_category.csv", index=False
        )
    shutil.copy(HERE / "exp3_block_bandpower.csv", out / "exp3_band_power_by_block.csv")
    summ = []
    for ch in ("Oz", "Cz"):
        for band in BANDS:
            d = RES["exp3"][ch][band]
            summ.append(
                {"channel": ch, "band": band, **{k: round(v, 4) for k, v in d.items()}}
            )
    pd.DataFrame(summ).to_csv(out / "exp3_band_power_summary.csv", index=False)


def readme(out):
    files = sorted(p.name for p in out.glob("*") if p.name != "README.md")
    desc = {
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
    lines = [
        "# Processed data",
        "",
        "Produced by `04_source_code/export_processed.py` from the files in `02_raw_data`.",
        "Times are seconds from the start of each EDF recording (true time, recording pauses included).",
        "Units: µV for signals, µV² for band power, µV²/Hz for spectra.",
        "",
        "| File | Content |",
        "|---|---|",
        *[f"| `{f}` | {desc.get(f, '')} |" for f in files],
        "",
    ]
    (out / "README.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    exp1(OUT)
    exp2(OUT)
    exp3(OUT)
    shutil.copy(HERE / "results.json", OUT / "results.json")
    shutil.copy(HERE / "noise_results.json", OUT / "noise_results.json")
    readme(OUT)
    for p in sorted(OUT.iterdir()):
        print(f"{p.stat().st_size / 1e6:7.2f} MB  {p.name}")
