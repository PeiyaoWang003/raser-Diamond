#!/usr/bin/env python3
"""Plot saved RASER current ROOT/CSV files for several incidence angles.

The current ROOT files written by ``CalCurrent.draw_currents`` contain a
``TCanvas`` with one or more histograms.  Older files are also accompanied by
``No_1electrode_basic_infor_plot.csv``.  This utility reads either format and
creates an overlaid current plot with a zoomed inset, together with CSV data
that can be reused in Origin, Excel, or ROOT.

Examples (run from the repository root)::

    python -m raser.apps.signal.plot_current_scan \
      --root work/MIM-Diamond/signal \
      --out work/MIM-Diamond/current_scan

    python -m raser.apps.signal.plot_current_scan \
      --root work/MIM-Diamond/signal \
      --out work/MIM-Diamond/current_scan \
      --unit A --zoom -2 20

The saved histogram values are in ampere.  The default display unit is
``fC/ns``; numerically, ``1 A = 1e6 fC/ns``.

Smoothing is an optional display-only operation.  The raw current CSV and
the ROOT files are never changed, so it does not alter charge amplification,
charge integration, or multi-particle resolution.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys
from pathlib import Path


ANGLE_RE = re.compile(r"(?:_|-)(\d+(?:\.\d+)?)deg(?:_|-|$)", re.I)
UNIT_FACTORS = {
    "A": 1.0,
    "mA": 1.0e3,
    "uA": 1.0e6,
    "nA": 1.0e9,
    "pA": 1.0e12,
    "fA": 1.0e15,
    "fC/ns": 1.0e6,
}


def infer_angle(path: Path) -> float | None:
    match = ANGLE_RE.search(path.name)
    if match:
        return float(match.group(1))
    # Also accept folders such as ``...-80`` used by older scans.
    match = re.search(r"-(\d+(?:\.\d+)?)$", path.name)
    return float(match.group(1)) if match else None


def finite(value: str | float) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def read_csv_current(path: Path, component: str = "total") -> tuple[list[float], list[float]]:
    # ``root_to_csv`` writes every histogram in the canvas one after another.
    # The total current is called ``charge1`` in the files produced by the
    # signal app; selecting it avoids concatenating electron, hole, and total
    # samples into one broken curve.
    rows = []
    object_names = []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            name = str(row.get("object", ""))
            if name not in object_names:
                object_names.append(name)
            rows.append(row)
    wanted = component.lower()
    if wanted in ("total", "sum"):
        preferred = ("charge1", "total", "sum", "charge")
    elif wanted in ("electron", "negative"):
        preferred = ("charge-1", "electron", "negative")
    elif wanted in ("hole", "positive"):
        preferred = ("charge+1", "hole", "positive")
    else:
        preferred = (component,)
    chosen = next((candidate for candidate in preferred if candidate in object_names), None)
    if chosen is None and object_names:
        chosen = object_names[0]
    times: list[float] = []
    values: list[float] = []
    for row in rows:
        if chosen is not None and row.get("object", "") != chosen:
            continue
        time_s = finite(row.get("x", ""))
        value_a = finite(row.get("value", ""))
        if time_s is None or value_a is None:
            continue
        times.append(time_s)
        values.append(value_a)
    if not times:
        raise RuntimeError(f"no numeric current samples found in {path}")
    order = sorted(range(len(times)), key=times.__getitem__)
    return [times[i] for i in order], [values[i] for i in order]


def _histogram_candidates(obj):
    """Yield histograms recursively from a ROOT file/canvas."""
    if obj is None:
        return
    try:
        if obj.InheritsFrom("TH1"):
            yield obj
            return
    except Exception:
        pass
    try:
        primitives = obj.GetListOfPrimitives()
    except Exception:
        primitives = None
    if primitives:
        for child in primitives:
            yield from _histogram_candidates(child)


def read_root_current(path: Path, component: str = "total"):
    try:
        import ROOT
    except ImportError as exc:
        raise RuntimeError(
            f"{path} has no CSV companion and PyROOT is unavailable"
        ) from exc
    ROOT.gROOT.SetBatch(True)
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open ROOT file {path}")
    histograms = []
    for key in root_file.GetListOfKeys() or []:
        histograms.extend(_histogram_candidates(key.ReadObj()))
    if not histograms:
        root_file.Close()
        raise RuntimeError(f"no TH1 found inside ROOT canvas {path}")

    def score(hist):
        text = f"{hist.GetName()} {hist.GetTitle()}".lower()
        wanted = component.lower()
        score_value = 0
        if wanted and wanted in text:
            score_value += 100
        if "total" in text or "sum" in text:
            score_value += 40
        if "charge1" in text:
            score_value += 20
        return score_value

    hist = max(histograms, key=score)
    times = [float(hist.GetBinCenter(i)) for i in range(1, hist.GetNbinsX() + 1)]
    values = [float(hist.GetBinContent(i)) for i in range(1, hist.GetNbinsX() + 1)]
    root_file.Close()
    return times, values


def locate_runs(root: Path):
    runs = []
    for directory in sorted(p for p in root.iterdir() if p.is_dir()):
        angle = infer_angle(directory)
        if angle is None:
            continue
        csv_path = directory / "No_1electrode_basic_infor_plot.csv"
        root_path = directory / "No_1electrode_basic_infor.root"
        if csv_path.exists() or root_path.exists():
            runs.append((angle, directory, csv_path if csv_path.exists() else root_path))
    # Support passing a single angle directory as --root.
    angle = infer_angle(root)
    if angle is not None and not runs:
        csv_path = root / "No_1electrode_basic_infor_plot.csv"
        root_path = root / "No_1electrode_basic_infor.root"
        if csv_path.exists() or root_path.exists():
            runs.append((angle, root, csv_path if csv_path.exists() else root_path))
    if not runs:
        raise RuntimeError(f"no angle directories found below {root}")
    return sorted(runs, key=lambda item: item[0])


def write_data_csv(path: Path, curves, factor: float):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["angle_deg", "time_s", "time_ns", "current_A", "current_display"])
        for angle, times, values in curves:
            for time_s, value_a in zip(times, values):
                writer.writerow([angle, time_s, time_s * 1.0e9, value_a, value_a * factor])


def write_summary_csv(path: Path, curves, factor: float):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["angle_deg", "samples", "peak_time_ns", "peak_current_A", "peak_current_display", "integral_C"])
        for angle, times, values in curves:
            peak = max(range(len(values)), key=lambda i: abs(values[i]))
            integral = sum(
                0.5 * (values[i - 1] + values[i]) * (times[i] - times[i - 1])
                for i in range(1, len(times))
            )
            writer.writerow([angle, len(values), times[peak] * 1.0e9,
                             values[peak], values[peak] * factor, integral])


def smooth_values(values, window: int):
    """Return a Gaussian-smoothed copy without changing the source samples.

    ``window`` is the number of time bins in the kernel.  Endpoint values are
    held constant, which avoids adding artificial spikes at the beginning and
    end of a waveform.  This function is intentionally independent of ROOT
    and NumPy so that the plotting utility remains portable.
    """
    if window <= 1 or len(values) < 3:
        return list(values)
    window = max(3, int(window))
    if window % 2 == 0:
        window += 1
    half = window // 2
    sigma = max(window / 3.0, 1.0)
    weights = [math.exp(-0.5 * (index / sigma) ** 2)
               for index in range(-half, half + 1)]
    normal = sum(weights)
    weights = [weight / normal for weight in weights]
    result = []
    for center in range(len(values)):
        total = 0.0
        for offset, weight in zip(range(-half, half + 1), weights):
            index = min(len(values) - 1, max(0, center + offset))
            total += values[index] * weight
        result.append(total)
    return result


def _svg_escape(value):
    return (str(value).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def write_svg(path: Path, curves, unit: str, zoom: tuple[float, float], title: str):
    width, height = 1200, 760
    left, top, right, bottom = 92, 55, 40, 82
    px0, px1 = left, width - right
    py0, py1 = top, height - bottom
    factor = UNIT_FACTORS[unit]
    all_x = [t * 1.0e9 for _, ts, _ in curves for t in ts]
    all_y = [v * factor for _, _, vs in curves for v in vs]
    xmin, xmax = min(all_x), max(all_x)
    ymin, ymax = min(all_y), max(all_y)
    span = max(abs(ymin), abs(ymax), 1.0e-15)
    ymin, ymax = -1.08 * span, 1.08 * span
    z0, z1 = zoom
    colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e",
              "#17becf", "#8c564b", "#e377c2", "#7f7f7f"]

    def xmap(x): return px0 + (x - xmin) / (xmax - xmin or 1) * (px1 - px0)
    def ymap(y): return py1 - (y - ymin) / (ymax - ymin or 1) * (py1 - py0)

    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<style>text{font-family:Arial,sans-serif;fill:#222}.axis{stroke:#333;stroke-width:1}.grid{stroke:#ddd;stroke-width:1}.legend{font-size:14px}</style>',
             f'<text x="{width/2:.1f}" y="28" text-anchor="middle" font-size="20">{_svg_escape(title)}</text>']
    for frac in (0, .25, .5, .75, 1):
        y = py0 + frac * (py1 - py0)
        val = ymax - frac * (ymax - ymin)
        parts.append(f'<line class="grid" x1="{px0}" y1="{y:.1f}" x2="{px1}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{px0-10}" y="{y+5:.1f}" text-anchor="end" font-size="12">{val:.3g}</text>')
    for frac in (0, .25, .5, .75, 1):
        x = px0 + frac * (px1 - px0)
        val = xmin + frac * (xmax - xmin)
        parts.append(f'<line class="axis" x1="{x:.1f}" y1="{py1}" x2="{x:.1f}" y2="{py1+6}"/>')
        parts.append(f'<text x="{x:.1f}" y="{py1+25}" text-anchor="middle" font-size="12">{val:.3g}</text>')
    parts.append(f'<line class="axis" x1="{px0}" y1="{py0}" x2="{px0}" y2="{py1}"/><line class="axis" x1="{px0}" y1="{py1}" x2="{px1}" y2="{py1}"/>')
    for idx, (angle, times, values) in enumerate(curves):
        points = " ".join(f"{xmap(t*1e9):.1f},{ymap(v*factor):.1f}" for t, v in zip(times, values))
        color = colors[idx % len(colors)]
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.4" points="{points}"/>')
    parts.append(f'<text x="{(px0+px1)/2:.1f}" y="{height-24}" text-anchor="middle" font-size="16">Time (ns)</text>')
    parts.append(f'<text x="20" y="{(py0+py1)/2:.1f}" transform="rotate(-90 20 {(py0+py1)/2:.1f})" text-anchor="middle" font-size="16">Current ({_svg_escape(unit)})</text>')
    legend_x, legend_y = px1 - 150, py0 + 22
    for idx, (angle, _, _) in enumerate(curves):
        color = colors[idx % len(colors)]
        y = legend_y + idx * 20
        parts.append(f'<line x1="{legend_x}" y1="{y-5}" x2="{legend_x+22}" y2="{y-5}" stroke="{color}" stroke-width="2"/><text class="legend" x="{legend_x+28}" y="{y}">{angle:g} deg</text>')
    # Inset: simple line plot in the lower-right corner.
    ix0, iy0, iw, ih = 760, 410, 360, 220
    ix1, iy1 = ix0 + iw, iy0 + ih
    zcurves = [(a, [t for t in ts if z0 <= t*1e9 <= z1], [v for t, v in zip(ts, vs) if z0 <= t*1e9 <= z1]) for a, ts, vs in curves]
    zys = [v*factor for _, _, vs in zcurves for v in vs] or [0]
    zy = max(abs(min(zys)), abs(max(zys)), 1e-15) * 1.1
    def zxm(x): return ix0 + (x-z0)/(z1-z0 or 1)*(ix1-ix0)
    def zym(y): return iy1 - (y+zy)/(2*zy)*(iy1-iy0)
    parts.append(f'<rect x="{ix0}" y="{iy0}" width="{iw}" height="{ih}" fill="white" stroke="#333"/>')
    for idx, (angle, ts, vs) in enumerate(zcurves):
        if not ts: continue
        color = colors[idx % len(colors)]
        points = " ".join(f"{zxm(t*1e9):.1f},{zym(v*factor):.1f}" for t,v in zip(ts,vs))
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.1" points="{points}"/>')
    parts.append(f'<text x="{ix0+8}" y="{iy0+17}" font-size="12">zoom: {z0:g}–{z1:g} ns</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts), encoding="utf-8")


def write_matplotlib(path: Path, curves, unit: str, zoom: tuple[float, float], title: str):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    factor = UNIT_FACTORS[unit]
    fig, ax = plt.subplots(figsize=(11, 6.8), dpi=180)
    colors = plt.cm.viridis([i / max(1, len(curves)-1) for i in range(len(curves))])
    for color, (angle, times, values) in zip(colors, curves):
        ax.plot([t*1e9 for t in times], [v*factor for v in values], lw=1.25, color=color, label=f"{angle:g}°")
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(f"Current ({unit})")
    ax.set_title(title)
    ax.grid(True, alpha=.22)
    ax.legend(frameon=False, ncol=3, fontsize=8)
    axins = ax.inset_axes([.62, .12, .33, .34])
    z0, z1 = zoom
    for color, (_, times, values) in zip(colors, curves):
        xs = [t*1e9 for t in times if z0 <= t*1e9 <= z1]
        ys = [v*factor for t,v in zip(times, values) if z0 <= t*1e9 <= z1]
        if xs: axins.plot(xs, ys, lw=.9, color=color)
    axins.set_xlim(z0, z1)
    axins.grid(True, alpha=.2)
    axins.set_title(f"zoom {z0:g}–{z1:g} ns", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", required=True, type=Path, help="angle-run parent or one angle directory")
    parser.add_argument("--out", required=True, type=Path, help="output directory")
    parser.add_argument("--unit", choices=tuple(UNIT_FACTORS), default="fC/ns", help="display current unit")
    parser.add_argument("--component", default="total", help="ROOT histogram component to prefer")
    parser.add_argument("--zoom", nargs=2, type=float, metavar=("TMIN_NS", "TMAX_NS"), default=None)
    parser.add_argument(
        "--smooth-window", type=int, default=0, metavar="BINS",
        help="Gaussian display smoothing window in time bins; 0 keeps raw curves (recommended for measurements)",
    )
    args = parser.parse_args(argv)
    root = args.root.expanduser().resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    curves = []
    for angle, directory, source in locate_runs(root):
        try:
            if source.suffix.lower() == ".csv":
                times, values = read_csv_current(source, args.component)
            else:
                times, values = read_root_current(source, args.component)
            curves.append((angle, times, values))
            print(f"read {angle:g} deg: {len(times)} samples from {source}")
        except Exception as exc:
            print(f"WARNING: skip {source}: {exc}", file=sys.stderr)
    if not curves:
        raise SystemExit("no current curves could be read")
    curves.sort(key=lambda item: item[0])
    all_x = [t*1e9 for _, ts, _ in curves for t in ts]
    if args.zoom is None:
        z0, z1 = max(min(all_x), -5.0), min(max(all_x), 50.0)
        if z1 <= z0: z0, z1 = min(all_x), max(all_x)
    else:
        z0, z1 = args.zoom
    title = "Multi-angle induced current"
    write_data_csv(args.out / "current_by_angle.csv", curves, UNIT_FACTORS[args.unit])
    write_summary_csv(args.out / "current_peak_summary.csv", curves, UNIT_FACTORS[args.unit])
    write_svg(args.out / "current_by_angle.svg", curves, args.unit, (z0, z1), title)
    write_matplotlib(args.out / "current_by_angle.png", curves, args.unit, (z0, z1), title)
    if args.smooth_window > 1:
        smoothed_curves = [
            (angle, times, smooth_values(values, args.smooth_window))
            for angle, times, values in curves
        ]
        smooth_title = (
            f"Multi-angle induced current (display smoothing, "
            f"window={args.smooth_window} bins)"
        )
        write_data_csv(
            args.out / "current_by_angle_smoothed.csv",
            smoothed_curves,
            UNIT_FACTORS[args.unit],
        )
        write_svg(
            args.out / "current_by_angle_smoothed.svg",
            smoothed_curves,
            args.unit,
            (z0, z1),
            smooth_title,
        )
        write_matplotlib(
            args.out / "current_by_angle_smoothed.png",
            smoothed_curves,
            args.unit,
            (z0, z1),
            smooth_title,
        )
        print(
            f"smoothed display (window={args.smooth_window} bins): "
            f"{args.out / 'current_by_angle_smoothed.svg'}"
        )
    print(f"plot: {args.out / 'current_by_angle.svg'}")
    print(f"data: {args.out / 'current_by_angle.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
