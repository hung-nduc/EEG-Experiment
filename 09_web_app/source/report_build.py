"""Collect the 33 report figures (7.1-7.21 and 8.1-8.12) for the figure tab.

The figures come from the report's own programs in 04_source_code/analysis.
The programs run in a temporary copy, so no result file of the project changes.
Each time a program saves a figure, this module reads the numbers behind the
lines, bars and colour maps, and the page draws its own interactive plots.
"""

import base64
import importlib
import io
import re
import shutil
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import (
    FillBetweenPolyCollection,
    LineCollection,
    PathCollection,
    QuadMesh,
)
from matplotlib.colors import to_hex
from matplotlib.figure import Figure
from matplotlib.ticker import FixedLocator

# File name used by the report's programs -> figure number in the report.
FIGURE_NUMBERS = {
    "exp2_alignment_scan": "7.2",
    "noise_exp3_sync_blinks": "7.3",
    "noise_exp1_spectrum": "7.4",
    "noise_exp2_spectrum": "7.5",
    "noise_exp3_spectrum": "7.6",
    "noise_exp1_artefacts": "7.7",
    "noise_exp2_artefacts": "7.8",
    "noise_exp3_artefacts": "7.9",
    "speech_artefact_exp3": "7.10",
    "noise_exp1_alpha_1f": "7.11",
    "noise_exp2_averaging": "7.12",
    "exp1_eyes_open_closed": "7.13",
    "exp2_erp_cz": "7.14",
    "exp2_erp_oz": "7.15",
    "exp2_single_trials_cz": "7.16",
    "exp3_collatz_mental_arithmetic": "7.17",
    "compare_spectra": "7.18",
    "compare_band_power": "7.19",
    "compare_alpha_windows": "7.20",
    "compare_exp3_blocks": "7.21",
    "ex_windows": "8.1",
    "ex_peaks": "8.2",
    "ex_blink_detector": "8.3",
    "ex_epochs_targets": "8.4",
    "ex_average_1_6": "8.5",
    "ex_average_groups": "8.6",
    "ex_segments_psd": "8.7",
    "ex_trial_psd": "8.8",
    "ex_filter_time": "8.9",
    "ex_filter_response": "8.10",
    "ex_wavelet_denoising": "8.11",
    "ex_fft_stft_wavelet": "8.12",
}
# Figure 7.1 is a diagram without data: the page shows its steps as buttons.
PROGRAMS = ("eeg_analysis", "noise_analysis", "compare_states", "signal_exercises")


def packed(values):
    """Store numbers as little-endian 32-bit floats in base64 text."""
    data = np.asarray(
        np.ma.filled(np.ma.asarray(values, dtype=float), np.nan), dtype="<f4"
    )
    return base64.b64encode(data.tobytes()).decode("ascii")


def color(value):
    """Turn a Matplotlib colour into a hex text with opacity."""
    return to_hex(value, keep_alpha=True)


def label_of(artist, default):
    """Return the legend label of a drawn item, or the default if it has none."""
    value = artist.get_label()
    return value if value and not value.startswith("_") else default


def shared_text(ax, axis_name):
    """Return the axis label, looking at plots that share the axis if it is empty."""
    if axis_name == "x":
        plots = [ax, *ax.get_shared_x_axes().get_siblings(ax)]
        texts = [plot.get_xlabel() for plot in plots]
    else:
        plots = [ax, *ax.get_shared_y_axes().get_siblings(ax)]
        texts = [plot.get_ylabel() for plot in plots]
    return next((text for text in texts if text), "")


def name_from_tick(ax, x):
    """Return the category text under a group of points, or None on a number axis."""
    ticks = read_category_ticks(ax)
    if not ticks or len(x) == 0:
        return None
    position, text = min(ticks, key=lambda tick: abs(tick[0] - float(np.mean(x))))
    return text if text and abs(position - float(np.mean(x))) < 0.3 else None


def read_scatter(ax):
    """Return one series of points per scatter group."""
    series = []
    for group in ax.collections:
        if isinstance(group, PathCollection) and len(group.get_offsets()):
            x, y = np.asarray(group.get_offsets()).T
            series.append(
                {
                    "label": label_of(group, name_from_tick(ax, x) or "Points"),
                    "kind": "points",
                    "x": packed(x),
                    "y": packed(y),
                    "color": color(group.get_facecolor()[0]),
                }
            )
    return series


def read_lines(ax):
    """Split the lines of a plot into data series and straight guide lines."""
    series, guides = [], []
    for line in ax.lines:
        x = np.atleast_1d(line.get_xdata(orig=False))
        y = np.atleast_1d(line.get_ydata(orig=False))
        for transform, name in (
            (ax.get_xaxis_transform(), "vertical"),
            (ax.get_yaxis_transform(), "horizontal"),
        ):
            if line.get_transform() == transform:
                guides.append(
                    {
                        "kind": name,
                        "x": [float(v) for v in x],
                        "y": [float(v) for v in y],
                        "color": color(line.get_color()),
                        "label": label_of(line, ""),
                        "dash": line.get_linestyle() != "-",
                    }
                )
                break
        if line.get_transform() != ax.transData or len(x) < 1:
            continue
        series.append(
            {
                "label": label_of(
                    line,
                    (len(x) == 1 and name_from_tick(ax, x))
                    or shared_text(ax, "y")
                    or ax.get_title(loc="left")
                    or "Signal",
                ),
                "kind": "points"
                if line.get_linestyle() in ("None", "", " ")
                else "line",
                "x": packed(x),
                "y": packed(y),
                "color": color(line.get_color()),
                "dash": line.get_linestyle() in ("--", "-.", ":"),
                "marker": line.get_marker() in ("o", "^", "s", "D"),
            }
        )
    return series, guides


def read_bars(ax):
    """Return one series per bar, named after its legend entry and category."""
    series = []
    for bars in ax.containers:
        if not hasattr(bars, "patches"):
            continue
        for bar in bars.patches:
            center = bar.get_x() + bar.get_width() / 2
            tick_labels = ax.get_xticklabels()
            index = int(np.argmin(abs(np.array(ax.get_xticks()) - center)))
            category = (
                tick_labels[index].get_text().replace("\n", " ")
                if index < len(tick_labels)
                else str(center)
            )
            name = label_of(bars, "")
            series.append(
                {
                    "label": f"{name} · {category}" if name else category,
                    "kind": "bar",
                    "x": packed([center]),
                    "y": packed([bar.get_height()]),
                    "width": bar.get_width(),
                    "color": color(bar.get_facecolor()),
                }
            )
    return series


def read_heatmaps(ax):
    """Return the colour maps of a plot with their edges, values and palette."""

    def style(artist):
        return {
            "scale": [float(v) for v in artist.get_clim()],
            "palette": [color(c) for c in artist.get_cmap()(np.linspace(0, 1, 48))],
        }

    maps = []
    for mesh in ax.collections:
        if not isinstance(mesh, QuadMesh):
            continue
        mesh.set_rasterized(True)
        corners = mesh.get_coordinates()
        maps.append(
            {
                "x": packed(corners[0, :, 0]),
                "y": packed(corners[:, 0, 1]),
                "z": packed(mesh.get_array()),
                "label": mesh.colorbar.ax.get_ylabel()
                if mesh.colorbar
                else "PSD (dB re 1 µV²/Hz)",
                **style(mesh),
            }
        )
    for image in ax.images:
        x0, x1, y0, y1 = image.get_extent()
        data = image.get_array()
        rows, columns = data.shape
        first, last = (y1, y0) if image.origin == "upper" else (y0, y1)
        maps.append(
            {
                "x": packed(np.linspace(x0, x1, columns + 1)),
                "y": packed(np.linspace(first, last, rows + 1)),
                "z": packed(data),
                "label": image.colorbar.ax.get_ylabel() if image.colorbar else "Value",
                **style(image),
            }
        )
    return maps


def read_areas(ax, series):
    """Return shaded time spans, error bands and short interval bars."""
    spans, envelopes, intervals = [], [], []
    for shape in ax.patches:
        if shape.get_data_transform() == ax.get_xaxis_transform():
            points = shape.get_patch_transform().transform(shape.get_path().vertices)
            spans.append(
                {
                    "x": [float(points[:, 0].min()), float(points[:, 0].max())],
                    "y": [float(points[:, 1].min()), float(points[:, 1].max())],
                    "color": color(shape.get_facecolor()),
                    "label": label_of(shape, ""),
                }
            )
    for item in ax.collections:
        if isinstance(item, FillBetweenPolyCollection):
            face = color(item.get_facecolor()[0])
            owners = [i for i, s in enumerate(series) if s["color"][:7] == face[:7]]
            for path in item.get_paths():
                envelopes.append(
                    {
                        "x": packed(path.vertices[:, 0]),
                        "y": packed(path.vertices[:, 1]),
                        "color": face,
                        "owner": owners[0] if owners else None,
                    }
                )
        elif isinstance(item, LineCollection) and item.get_transform() == ax.transData:
            colors = item.get_colors()
            for i, segment in enumerate(item.get_segments()):
                if len(segment) == 2:
                    intervals.append(
                        {
                            "label": "Range in the plot",
                            "x": [float(v) for v in segment[:, 0]],
                            "y": [float(v) for v in segment[:, 1]],
                            "color": color(colors[i % len(colors)]),
                        }
                    )
    return spans, envelopes, intervals


def read_category_ticks(ax):
    """Return [position, text] for ticks the program placed by hand, else []."""
    if not isinstance(ax.xaxis.get_major_locator(), FixedLocator):
        return []
    # Plots that share an x axis carry the tick texts only on the lowest plot.
    for plot in [ax, *ax.get_shared_x_axes().get_siblings(ax)]:
        texts = [t.get_text().replace("\n", " ") for t in plot.get_xticklabels()]
        if any(texts) and len(texts) == len(ax.get_xticks()):
            return [[float(v), t] for v, t in zip(ax.get_xticks(), texts, strict=True)]
    return [[float(v), f"{v:g}"] for v in ax.get_xticks()]


def read_panel(ax, crop, renderer):
    """Read everything the page needs to redraw one plot, or None if it is empty."""
    factor = 72 / renderer.dpi

    def box(area):
        return [
            (area.x0 - crop.x0) * factor,
            (crop.y1 - area.y1) * factor,
            area.width * factor,
            area.height * factor,
        ]

    series, guides = read_lines(ax)
    series += read_scatter(ax) + read_bars(ax)
    heatmaps = read_heatmaps(ax)
    spans, envelopes, intervals = read_areas(ax, series)
    if ax.get_label() == "<colorbar>" or not (series or heatmaps or intervals):
        return None
    ticks = read_category_ticks(ax)
    return {
        "box": box(ax.get_window_extent(renderer)),
        "frame": box(ax.get_tightbbox(renderer)),
        "xlim": [float(v) for v in ax.get_xlim()],
        "ylim": [float(v) for v in ax.get_ylim()],
        "xlog": ax.get_xscale() == "log",
        "ylog": ax.get_yscale() == "log",
        "xlabel": shared_text(ax, "x"),
        "ylabel": shared_text(ax, "y"),
        "title": (ax.get_title() or ax.get_title(loc="left")).replace("\n", " "),
        "series": series,
        "heatmaps": heatmaps,
        "intervals": intervals,
        "spans": spans,
        "guides": guides,
        "envelopes": envelopes,
        "xticks": ticks,
    }


def complete_titles(number, panels):
    """Add the texts that the report prints beside the plots instead of on them."""
    if number == "7.19":
        for i, panel in enumerate(panels):
            band = panel["ylabel"].removesuffix(" (µV²)")
            panel["title"] = f"{('O1', 'Cz', 'Oz')[i % 3]} · {band}"
    elif number == "8.4":
        for i, panel in enumerate(panels):
            last = i == len(panels) - 1
            panel["title"] = (
                f"Average of {i} trials" if last else f"Target trial {i + 1}"
            )
            panel["series"][0]["label"] = panel["title"]
            panel["xlabel"] = "Time from tone onset (ms)"
            panel["ylabel"] = "Cz (µV)"
    elif number == "8.7":
        for signal_panel, spectrum in zip(panels[::2], panels[1::2], strict=True):
            spectrum["title"] = f"{signal_panel['title']} · PSD"
            signal_panel["xlabel"] = "Time in window (s)"
            spectrum["xlabel"] = "Frequency (Hz)"
            spectrum["ylabel"] = "PSD (dB re 1 µV²/Hz)"
    return panels


def generate(root):
    """Run the report's programs and return {figure number: {svg, panels}}."""
    figures = {}
    original_save = Figure.savefig

    def collect(figure, number, crop=None, axes=None):
        figure.canvas.draw()
        renderer = figure.canvas.get_renderer()
        if crop is None:
            crop = figure.bbox_inches
        pixels = crop.transformed(figure.dpi_scale_trans)
        panels = [read_panel(ax, pixels, renderer) for ax in axes or figure.axes]
        buffer = io.BytesIO()
        original_save(
            figure,
            buffer,
            format="svg",
            bbox_inches=crop,
            dpi=150,
            metadata={"Date": None},
        )
        svg = buffer.getvalue().decode("utf-8")
        svg = re.sub(r"<!--.*?-->", "", svg[svg.index("<svg") :], flags=re.DOTALL)
        figures[number] = {
            "svg": svg,
            "panels": complete_titles(number, [p for p in panels if p]),
        }

    def save_figure(figure, path, **_options):
        number = FIGURE_NUMBERS.get(Path(path).stem)
        if number:
            collect(figure, number)

    def save_panels(figure, axes, file_names, padding_inches=0.06):
        figure.canvas.draw()
        renderer = figure.canvas.get_renderer()
        for ax, name in zip(axes, file_names, strict=True):
            if name in FIGURE_NUMBERS:
                area = ax.get_tightbbox(renderer)
                crop = area.transformed(figure.dpi_scale_trans.inverted())
                collect(figure, FIGURE_NUMBERS[name], crop.padded(padding_inches), [ax])

    with tempfile.TemporaryDirectory() as folder:
        copy = Path(folder)
        for part in ("02_raw_data", "03_results", "04_source_code"):
            shutil.copytree(root / part, copy / part)
        style = {"svg.fonttype": "path", "svg.hashsalt": "eeg-report"}
        with (
            patch.object(
                sys, "path", [str(copy / "04_source_code/analysis"), *sys.path]
            ),
            patch.object(sys, "argv", ["build"]),
            patch.object(Figure, "savefig", save_figure),
            matplotlib.rc_context(style),
        ):
            for name in (*PROGRAMS, "edfd"):
                sys.modules.pop(name, None)
            importlib.import_module("eeg_analysis").save_panels = save_panels
            for name in PROGRAMS:
                importlib.import_module(name).main()
                plt.close("all")

    missing = set(FIGURE_NUMBERS.values()) - figures.keys()
    if missing:
        raise ValueError(f"Missing figures: {sorted(missing)}")
    figures["7.1"] = {"svg": "", "panels": []}
    return figures
