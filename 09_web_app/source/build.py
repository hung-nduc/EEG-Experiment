"""Build EEG_Explorer.html: one offline page with the code, the figures and the S01 data.

The folder 09_web_app stands beside 02_raw_data, 03_results and
04_source_code, or beside the folder final_submission that holds them:
    python source/build.py

Needs NumPy, SciPy, pandas, Matplotlib, PyWavelets, openpyxl and scikit-learn.
It takes about one minute, because the report's programs run again to give the
figures. The page is checked against 03_results/processed_data/results.json.
"""

import base64
import csv
import json
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(
    folder
    for folder in (HERE.parents[1], HERE.parents[1] / "final_submission")
    if (folder / "02_raw_data").is_dir()
)
sys.path.insert(0, str(ROOT / "04_source_code" / "analysis"))
from edfd import read_edfd
from report_build import generate

RAW = ROOT / "02_raw_data"
PYTHON = json.loads(
    (ROOT / "03_results" / "processed_data" / "results.json").read_text("utf-8")
)


def recording(folder, chans):
    """Original 16-bit samples of the connected channels, with the true segment times."""
    path = next((RAW / folder).glob("*.edf"))
    head = path.read_bytes()
    ns = int(head[252:256])
    names = [head[256 + 16 * i : 272 + 16 * i].decode().strip() for i in range(ns)]

    def number(name, offset):
        at = 256 + ns * offset + 8 * names.index(name)
        return float(head[at : at + 8])

    onsets, data, fs, _, _ = read_edfd(str(path), chans)
    assert fs == 256
    breaks = np.r_[0, np.flatnonzero(np.diff(onsets) != 1.0) + 1, len(onsets)]
    channels = {}
    for ch in chans:
        pmin, pmax, dmin, dmax = (number(ch, o) for o in (104, 112, 120, 128))
        gain = (pmax - pmin) / (dmax - dmin)
        ints = np.rint((data[ch].ravel() - pmin) / gain + dmin).astype("<i2")
        assert np.array_equal((ints - dmin) * gain + pmin, data[ch].ravel())
        channels[ch] = {
            "gain": gain,
            "pmin": pmin,
            "dmin": dmin,
            "samples": base64.b64encode(ints.tobytes()).decode(),
        }
    segments = [
        [float(onsets[a]), int((b - a) * fs)]
        for a, b in pairwise(breaks)
    ]
    return {"segments": segments, "channels": channels}


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def exp1():
    blocks = [
        ("Eyes open #1", 1.0, 31.4),
        ("Eyes closed #1", 32.4, 62.1),
        ("Eyes open #2", 113.1, 138.3),
        ("Eyes closed #2", 139.3, 168.5),
    ]
    return {
        "recording": recording("exp1_eyes_open_closed", ["O1", "A1", "A2"]),
        "blocks": [{"name": n, "from": a, "to": b} for n, a, b in blocks],
    }


def exp2():
    folder = "exp2_auditory_oddball"
    log = rows(next((RAW / folder).glob("p300_events*.csv")))
    tones = [r for r in log if r["event_type"] in ("standard", "target")]
    return {
        "recording": recording(folder, ["Cz", "Oz", "A1", "A2"]),
        "start": PYTHON["exp2"]["T0_edf_s"],
        "tones": [
            [float(r["onset_s"]), int(r["event_type"] == "target")] for r in tones
        ],
        "behaviour": PYTHON["exp2"]["behaviour"],
    }


def exp3():
    return {
        "recording": recording("exp3_collatz_arithmetic", ["Cz", "Oz", "A1", "A2"]),
        "sync": PYTHON["exp3"]["sync_edf_s"],
        "blocks": PYTHON["exp3"]["blocks_s_from_sync"],
        "trials": [
            {"start": 313, "answer": 940, "correct": True},
            {"start": 171, "answer": 514, "correct": True},
            {"start": 243, "answer": 722, "correct": False},
        ],
    }


def main():
    data = {"exp1": exp1(), "exp2": exp2(), "exp3": exp3(), "python": PYTHON}
    page = (HERE / "template.html").read_text("utf-8")
    parts = {
        "/*STYLE*/": (HERE / "style.css").read_text("utf-8"),
        "/*VIETNAMESE*/": "const VIETNAMESE = "
        + (HERE / "vi.json").read_text("utf-8").replace("<", "\\u003c")
        + ";",
        "/*DATA*/": f"const DATA = {json.dumps(data, separators=(',', ':'))};",
        "/*REPORT_DATA*/": json.dumps(
            generate(ROOT), ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).replace("<", "\\u003c"),
    }
    for name in (
        "i18n",
        "dsp",
        "analysis",
        "files",
        "report_plot",
        "report_live",
        "report",
        "app",
    ):
        parts[f"/*{name.upper()}*/"] = (HERE / f"{name}.js").read_text("utf-8")
    for mark, text in parts.items():
        assert page.count(mark) == 1, mark
        page = page.replace(mark, text)
    out = HERE.parent / "EEG_Explorer.html"
    out.write_text(page, encoding="utf-8", newline="\n")
    print(f"{out.name}: {out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
