#!/usr/bin/env python3
"""Plot RASER transport paths, capture locations, and defect-model spectra.

The path CSVs produced by signal runs are read without ROOT.  For event-level
energy or amplified-charge spectra, pass one or more CSV files or ROOT run
directories containing a numeric observable column.  Capture heatmaps use
``capture_positions*.csv``; older runs can still produce path plots, but cannot
reconstruct capture coordinates because those coordinates were not persisted.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
from collections import defaultdict
from pathlib import Path


def number(value, default=None):
    try:
        value = float(value)
        return value if math.isfinite(value) else default
    except (TypeError, ValueError):
        return default


def csv_rows(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        yield from csv.DictReader(stream)


def path_groups(path):
    """Read carrier paths as separate X-Z depth trajectories."""
    groups = defaultdict(list)
    for row in csv_rows(path):
        x = number(row.get("x", row.get("x_um")))
        z = number(row.get("z", row.get("z_um")))
        if x is None or z is None:
            # Legacy path files may only have x/y; retain a readable fallback.
            z = number(row.get("y", row.get("y_um")))
        if x is None or z is None:
            continue
        object_name = row.get("object") or row.get("carrier_type") or "path"
        carrier_index = row.get("carrier_index", "")
        # Keep each carrier as an independent polyline.  Joining every hole
        # into one line creates artificial jumps between unrelated carriers.
        label = f"{object_name} {carrier_index}" if carrier_index != "" else object_name
        groups[label].append((x, z))
    return groups


def infer_xy_units(points):
    values = [abs(value) for points_i in points.values() for pair in points_i for value in pair]
    # Existing planar_drift_path CSVs are in micrometres.  Allow users to
    # override this with --length-scale for other files.
    return max(values or [0.0]) > 100.0


def root_particle_track(path):
    """Read the black primary track from the saved ROOT canvas.

    ``draw_drift_path`` stores the X-Z multigraph in pad 2 of
    ``planar_drift_path.root``.  Reusing that graph avoids inventing a track
    from the nominal source direction, which can differ after Geant4 transport
    and the detector coordinate transform.
    """
    root_path = Path(path).with_name("planar_drift_path.root")
    if not root_path.exists():
        return None
    try:
        import ROOT
        ROOT.gROOT.SetBatch(True)
        root_file = ROOT.TFile.Open(str(root_path), "READ")
        if not root_file or root_file.IsZombie():
            return None
        canvas = root_file.Get("c")
        pad = canvas.GetPad(2) if canvas is not None else None
        if pad is None and canvas is not None:
            # Some ROOT versions do not expose GetPad() for a saved canvas;
            # find the second sub-pad through the canvas primitive list.
            for primitive in canvas.GetListOfPrimitives() or ():
                if primitive.InheritsFrom("TPad") and int(primitive.GetNumber()) == 2:
                    pad = primitive
                    break
        multigraph = None
        if pad is not None:
            multigraph = pad.GetPrimitive("mg")
            if multigraph is None:
                multigraph = pad.FindObject("mg")
        if multigraph is None:
            root_file.Close()
            return None
        candidates = []
        graphs = multigraph.GetListOfGraphs()
        for graph in graphs or ():
            if int(graph.GetLineColor()) != 1 or int(graph.GetLineWidth()) < 3:
                continue
            points = []
            n_points = int(graph.GetN())
            # Reading the backing X/Y arrays avoids a PyROOT version-dependent
            # GetPoint overload that can return a temporary proxy instead of
            # the actual coordinate.  Fall back to GetPoint for old ROOT.
            x_array = graph.GetX() if hasattr(graph, "GetX") else None
            z_array = graph.GetY() if hasattr(graph, "GetY") else None
            for index in range(n_points):
                try:
                    x_value = x_array[index]
                    z_value = z_array[index]
                except Exception:
                    if hasattr(graph, "GetPointX") and hasattr(graph, "GetPointY"):
                        x_value = graph.GetPointX(index)
                        z_value = graph.GetPointY(index)
                    else:
                        x_value = ROOT.Double(0.0)
                        z_value = ROOT.Double(0.0)
                        graph.GetPoint(index, x_value, z_value)
                points.append((float(x_value), float(z_value)))
            if len(points) >= 2:
                candidates.append(points)
        root_file.Close()
        return max(candidates, key=len) if candidates else None
    except Exception:
        return None


def add_particle_track(path, groups):
    """Add the primary track only when it can be read from ROOT exactly."""
    track = root_particle_track(path)
    if track:
        # Prefer the graph saved by draw_drift_path over a legacy CSV particle
        # row.  The ROOT graph is already in the plotted detector coordinates.
        for name in list(groups):
            if "particle" in name.lower() or "alpha" in name.lower():
                del groups[name]
        groups["Particle Track"] = track


def svg_path_plot(path, out, title, max_paths=200, length_scale=1.0):
    groups = path_groups(path)
    if not groups:
        raise RuntimeError(f"no x/z path samples found in {path}")
    add_particle_track(path, groups)
    # Keep the primary track even when a large event contains more carrier
    # trajectories than --max-paths.
    particle_items = [(name, points) for name, points in groups.items()
                      if "particle" in name.lower() or "alpha" in name.lower()]
    carrier_items = [(name, points) for name, points in groups.items()
                     if name not in {item[0] for item in particle_items}]
    groups = dict(carrier_items[:max_paths] + particle_items)
    all_points = [pair for points in groups.values() for pair in points]
    xmin = min(pair[0] for pair in all_points) * length_scale
    xmax = max(pair[0] for pair in all_points) * length_scale
    ymin = min(pair[1] for pair in all_points) * length_scale
    ymax = max(pair[1] for pair in all_points) * length_scale
    dx = max(xmax - xmin, 1.0)
    dy = max(ymax - ymin, 1.0)
    pad_x, pad_y = .06 * dx, .06 * dy
    xmin, xmax, ymin, ymax = xmin-pad_x, xmax+pad_x, ymin-pad_y, ymax+pad_y
    width, height = 900, 760
    left, top, right, bottom = 82, 45, 35, 70
    colors = {
        "electron": "#1246d8",
        "hole": "#ef1d1d",
        "particle": "#111111",
        "alpha": "#111111",
    }
    def xm(x): return left + (x-xmin)/(xmax-xmin)*(width-left-right)
    def ym(y): return height-bottom - (y-ymin)/(ymax-ymin)*(height-top-bottom)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<style>text{font-family:Arial,sans-serif;fill:#222}.axis{stroke:#333}.grid{stroke:#ddd}</style>',
             f'<text x="{width/2}" y="28" text-anchor="middle" font-size="20">{title}</text>']
    for fraction in (0,.25,.5,.75,1):
        x = left + fraction*(width-left-right)
        y = top + fraction*(height-top-bottom)
        xv = xmin + fraction*(xmax-xmin)
        yv = ymax - fraction*(ymax-ymin)
        parts.append(f'<line class="grid" x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{height-bottom}"/>')
        parts.append(f'<text x="{x:.1f}" y="{height-bottom+23}" text-anchor="middle" font-size="12">{xv:.4g}</text>')
        parts.append(f'<line class="grid" x1="{left}" y1="{y:.1f}" x2="{width-right}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{left-10}" y="{y+4:.1f}" text-anchor="end" font-size="12">{yv:.4g}</text>')
    parts.append(f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}"/><line class="axis" x1="{left}" y1="{height-bottom}" x2="{width-right}" y2="{height-bottom}"/>')
    seen = set()
    for name, points in groups.items():
        color = next((value for key, value in colors.items()
                      if key in name.lower()), "#777")
        coord = " ".join(f"{xm(x*length_scale):.1f},{ym(y*length_scale):.1f}" for x,y in points)
        is_particle = "particle" in name.lower() or "alpha" in name.lower()
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="{1.8 if is_particle else 1.0}" opacity="{.85 if is_particle else .55}" points="{coord}"/>')
        base = re.sub(r"\s+[-+]?\d+(?:\.\d+)?$", "", name)
        if base not in seen:
            seen.add(base)
            parts.append(f'<text x="{width-right-140}" y="{top+20*len(seen)}" font-size="13" fill="{color}">{base}</text>')
    parts += [f'<text x="{(left+width-right)/2}" y="{height-20}" text-anchor="middle" font-size="15">x (um)</text>',
              f'<text x="20" y="{(top+height-bottom)/2}" transform="rotate(-90 20 {(top+height-bottom)/2})" text-anchor="middle" font-size="15">z (um) — detector depth</text>', '</svg>']
    Path(out).write_text("\n".join(parts), encoding="utf-8")


def write_capture_csv(system_rows, out):
    fields = ["carrier_type", "carrier_index", "step", "x_um", "y_um", "z_um", "weight", "mode"]
    with Path(out).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(system_rows)


def capture_heatmap(rows, out, bins=80, interface_depth_um=5.0):
    bins = int(bins)
    if bins < 1:
        raise ValueError("bins must be at least 1")
    points = [(number(row.get("x_um")), number(row.get("z_um")), number(row.get("weight"), 1.0)) for row in rows]
    points = [(x,y,w) for x,y,w in points if x is not None and y is not None and w is not None]
    if not points:
        raise RuntimeError("capture CSV has no x_um/z_um/weight rows")
    xmin, xmax = min(p[0] for p in points), max(p[0] for p in points)
    ymin, ymax = min(p[1] for p in points), max(p[1] for p in points)
    dx, dy = max(xmax-xmin, 1.0), max(ymax-ymin, 1.0)
    xmin, xmax = xmin-.03*dx, xmax+.03*dx
    ymin, ymax = ymin-.03*dy, ymax+.03*dy
    grid = [[0.0]*bins for _ in range(bins)]
    for x,y,w in points:
        ix = min(bins-1, max(0, int((x-xmin)/(xmax-xmin)*bins)))
        iy = min(bins-1, max(0, int((y-ymin)/(ymax-ymin)*bins)))
        grid[iy][ix] += w
    maximum = max(max(row) for row in grid) or 1.0
    width, height = 1040, 760
    left, top, right, bottom = 90, 55, 180, 80
    pw, ph = width-left-right, height-top-bottom
    def color(value):
        t = min(1.0, value/maximum)
        # blue-green-yellow ramp, suitable for density maps in print.
        r = int(30 + 225*t); g = int(80 + 150*t); b = int(180 - 155*t)
        return f"rgb({r},{g},{b})"
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">', '<rect width="100%" height="100%" fill="white"/>', '<style>text{font-family:Arial,sans-serif;fill:#222}.axis{stroke:#333}.grid{stroke:#ddd}.interface{stroke:#d62728;stroke-width:2;stroke-dasharray:7 5}</style>', '<text x="450" y="28" text-anchor="middle" font-size="20">Carrier capture density in detector depth</text>']
    for iy in range(bins):
        for ix in range(bins):
            if grid[iy][ix] <= 0: continue
            x = left + ix/bins*pw
            y = top + (bins-1-iy)/bins*ph
            parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{pw/bins+0.4:.2f}" height="{ph/bins+0.4:.2f}" fill="{color(grid[iy][ix])}"/>')
    z_top = max(p[1] for p in points)
    interface_z = z_top - float(interface_depth_um)
    if ymin <= interface_z <= ymax:
        y_interface = top + (ymax-interface_z)/(ymax-ymin)*ph
        parts.append(f'<line class="interface" x1="{left}" y1="{y_interface:.2f}" x2="{left+pw}" y2="{y_interface:.2f}"/>')
        parts.append(f'<text x="{left+pw+8}" y="{y_interface+4:.1f}" font-size="12" fill="#d62728">interface: {interface_depth_um:g} um</text>')
    bar_x, bar_y, bar_w, bar_h = left + pw + 35, top, 22, ph
    for index in range(100):
        value = maximum * (1.0-index/99.0)
        parts.append(f'<rect x="{bar_x}" y="{bar_y+index*bar_h/100:.2f}" width="{bar_w}" height="{bar_h/100+0.5:.2f}" fill="{color(value)}"/>')
    parts.append(f'<rect x="{bar_x}" y="{bar_y}" width="{bar_w}" height="{bar_h}" fill="none" class="axis"/>')
    parts.append(f'<text x="{bar_x+bar_w/2}" y="{bar_y-12}" text-anchor="middle" font-size="12">capture weight</text>')
    for fraction in (0, .25, .5, .75, 1):
        yy = bar_y + (1-fraction)*bar_h
        vv = maximum*fraction
        parts.append(f'<line class="axis" x1="{bar_x+bar_w}" y1="{yy:.1f}" x2="{bar_x+bar_w+5}" y2="{yy:.1f}"/>')
        parts.append(f'<text x="{bar_x+bar_w+9}" y="{yy+4:.1f}" font-size="12">{vv:.4g}</text>')
    parts += [f'<rect x="{left}" y="{top}" width="{pw}" height="{ph}" fill="none" class="axis"/>', f'<text x="{left+pw/2}" y="{height-20}" text-anchor="middle" font-size="15">x (um)</text>', f'<text x="20" y="{top+ph/2}" transform="rotate(-90 20 {top+ph/2})" text-anchor="middle" font-size="15">z (um) — detector depth</text>', '</svg>']
    Path(out).write_text("\n".join(parts), encoding="utf-8")


def _root_observable_values(path, tree_name, column):
    """Read one scalar branch from a ROOT tree without importing ROOT eagerly."""
    try:
        import ROOT
    except ImportError as exc:
        raise RuntimeError("ROOT input requires PyROOT") from exc

    root_paths = [Path(path)] if Path(path).is_file() else sorted(
        Path(path).rglob("*.root")
    )
    values = []
    for root_path in root_paths:
        root_file = ROOT.TFile.Open(str(root_path), "READ")
        if root_file is None or root_file.IsZombie():
            continue
        try:
            tree = root_file.Get(tree_name)
            if tree is None:
                tree = root_file.Get("events") or root_file.Get("tree")
            if tree is None or tree.GetBranch(column) is None:
                continue
            for index in range(int(tree.GetEntries())):
                tree.GetEntry(index)
                value = number(getattr(tree, column, None))
                if value is not None:
                    values.append(value)
        finally:
            root_file.Close()
    return values


def _observable_values(path, column, tree_name):
    path = Path(path)
    if path.is_file() and path.suffix.lower() == ".csv":
        values = []
        for row in csv_rows(path):
            value = number(row.get(column))
            if value is not None:
                values.append(value)
        return values
    return _root_observable_values(path, tree_name, column)


def _spectrum_stats(values, bins, tail_fwhm):
    values = [float(value) for value in values if math.isfinite(float(value))]
    values = [value for value in values if value > 0.0]
    if not values:
        raise ValueError("spectrum has no positive finite values")
    bins = int(bins)
    if bins < 2:
        raise ValueError("bins must be at least 2")
    low, high = min(values), max(values)
    if low == high:
        low -= 0.5
        high += 0.5
    width = (high - low) / bins
    counts = [0] * bins
    for value in values:
        index = min(bins - 1, max(0, int((value - low) / width)))
        counts[index] += 1
    peak_bin = max(range(bins), key=counts.__getitem__)
    peak = low + (peak_bin + 0.5) * width
    half_max = counts[peak_bin] * 0.5
    left = peak_bin
    while left > 0 and counts[left - 1] >= half_max:
        left -= 1
    right = peak_bin
    while right + 1 < bins and counts[right + 1] >= half_max:
        right += 1
    fwhm = max(width, (right - left + 1) * width)
    tail_cut = peak - float(tail_fwhm) * fwhm
    if tail_cut <= low:
        tail_cut = peak * 0.9
    tail_count = sum(value < tail_cut for value in values)
    mean = sum(values) / len(values)
    variance = sum((value - mean) ** 2 for value in values) / len(values)
    return {
        "events": len(values),
        "mean": mean,
        "median": sorted(values)[len(values) // 2],
        "sigma": math.sqrt(variance),
        "peak_position": peak,
        "fwhm": fwhm,
        "relative_fwhm": fwhm / abs(peak) if peak else float("nan"),
        "tail_cut": tail_cut,
        "low_energy_tail_fraction": tail_count / len(values),
        "min": low,
        "max": high,
        "bin_low": low,
        "bin_width": width,
        "counts": counts,
    }


def defect_spectra(inputs, output, column="amplified_charge", tree="events",
                   bins=100, tail_fwhm=1.5):
    """Compare charge/energy spectra from uniform, random and interface runs."""
    if not inputs:
        raise ValueError("at least one label=CSV-or-ROOT input is required")
    if bins < 2:
        raise ValueError("bins must be at least 2")
    models = []
    for label, path in inputs:
        values = _observable_values(path, column, tree)
        if not values:
            raise RuntimeError(f"no values found for {label}: {path}")
        models.append((label, path, values, _spectrum_stats(values, bins, tail_fwhm)))

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    summary_fields = [
        "model", "input", "events", "mean", "median", "sigma",
        "peak_position", "fwhm", "relative_fwhm", "tail_cut",
        "low_energy_tail_fraction", "min", "max",
    ]
    with (output / "defect_spectrum_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=summary_fields)
        writer.writeheader()
        for label, path, _values, stats in models:
            writer.writerow({field: stats.get(field, label if field == "model" else path)
                             for field in summary_fields})

    with (output / "defect_spectrum_histograms.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(["model", "bin_low", "bin_high", "events"])
        for label, _path, _values, stats in models:
            for index, count in enumerate(stats["counts"]):
                low = stats["bin_low"] + index * stats["bin_width"]
                writer.writerow([label, low, low + stats["bin_width"], count])

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Matplotlib is unavailable; CSV spectrum statistics were written.")
        return models

    fig, axis = plt.subplots(figsize=(9, 5.5), dpi=160)
    for label, _path, values, stats in models:
        edges = [stats["bin_low"] + i * stats["bin_width"]
                 for i in range(len(stats["counts"]) + 1)]
        axis.stairs(stats["counts"], edges, label=(
            f"{label}: peak={stats['peak_position']:.4g}, "
            f"FWHM={stats['fwhm']:.4g}, tail={stats['low_energy_tail_fraction']:.1%}"
        ))
        axis.axvline(stats["peak_position"], linestyle="--", linewidth=0.8)
    axis.set_xlabel(column)
    axis.set_ylabel("Events / bin")
    axis.set_title("Defect-model spectrum comparison")
    axis.grid(alpha=0.25)
    axis.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(output / "defect_spectra.png")
    fig.savefig(output / "defect_spectra.pdf")
    plt.close(fig)
    return models


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    paths = sub.add_parser("paths")
    paths.add_argument("--input", required=True, type=Path)
    paths.add_argument("--output", required=True, type=Path)
    paths.add_argument("--max-paths", type=int, default=200)
    heat = sub.add_parser("capture-heatmap")
    heat.add_argument("--input", required=True, type=Path)
    heat.add_argument("--output", required=True, type=Path)
    heat.add_argument("--bins", type=int, default=80)
    heat.add_argument("--interface-depth-um", type=float, default=5.0,
                      help="interface depth from the top electrode in um")
    spectra = sub.add_parser("defect-spectra")
    spectra.add_argument(
        "--input", action="append", required=True, metavar="LABEL=PATH",
        help="uniform=..., random=..., or interface=... CSV/ROOT input",
    )
    spectra.add_argument("--output", required=True, type=Path)
    spectra.add_argument("--column", default="amplified_charge")
    spectra.add_argument("--tree", default="events")
    spectra.add_argument("--bins", type=int, default=100)
    spectra.add_argument("--tail-fwhm", type=float, default=1.5)
    args = parser.parse_args(argv)
    if args.command == "defect-spectra":
        args.output.mkdir(parents=True, exist_ok=True)
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.command == "capture-heatmap" and args.bins < 1:
        raise SystemExit("--bins must be at least 1")
    if args.command == "paths":
        svg_path_plot(args.input, args.output, "Carrier drift paths", args.max_paths)
    elif args.command == "capture-heatmap":
        capture_heatmap(list(csv_rows(args.input)), args.output, args.bins,
                        args.interface_depth_um)
    else:
        inputs = []
        for item in args.input:
            if "=" not in item:
                raise SystemExit(f"--input must use LABEL=PATH: {item}")
            label, path = item.split("=", 1)
            if not label or not path:
                raise SystemExit(f"--input must use LABEL=PATH: {item}")
            inputs.append((label, path))
        defect_spectra(
            inputs,
            args.output,
            column=args.column,
            tree=args.tree,
            bins=args.bins,
            tail_fwhm=args.tail_fwhm,
        )
    print(args.output)


if __name__ == "__main__":
    raise SystemExit(main())


def run(kwargs):
    """CLI adapter used by ``raser transport``."""
    action = kwargs["transport_action"]
    argv = [action]
    if action == "paths":
        argv.extend([
            "--input", str(kwargs["input"]),
            "--output", str(kwargs["output"]),
            "--max-paths", str(kwargs.get("max_paths", 200)),
        ])
    elif action == "capture-heatmap":
        argv.extend([
            "--input", str(kwargs["input"]),
            "--output", str(kwargs["output"]),
            "--bins", str(kwargs.get("bins", 80)),
            "--interface-depth-um", str(kwargs.get("interface_depth_um", 5.0)),
        ])
    else:
        for value in kwargs.get("input", []):
            argv.extend(["--input", str(value)])
        argv.extend([
            "--output", str(kwargs["output"]),
            "--column", str(kwargs.get("column", "amplified_charge")),
            "--tree", str(kwargs.get("tree", "events")),
            "--bins", str(kwargs.get("bins", 100)),
            "--tail-fwhm", str(kwargs.get("tail_fwhm", 1.5)),
        ])
    return main(argv)

