#!/usr/bin/env python3
"""Export and plot Geant4 energy-deposition data from signal ROOT files.

The current signal ROOT format contains an event-level ``e_dep`` branch.  A
step-resolved ``edep_steps`` tree is written by the corresponding update to
``gen_signal_scan.py``.  This script supports both formats:

* old files: export total deposited energy and endpoint information;
* new files: additionally export every Geant4 step and make track/depth/
  electron-hole-pair plots.

Run in the RASER environment, for example::

    python3 apps/signal/analyze_edep.py \
      --root work/MIM-Diamond/signal/new \
      --out work/MIM-Diamond/edep_analysis

ROOT coordinates written by RASER are in micrometres and energy is in MeV.
The pair count uses the same 13.1 eV/pair value as ``carrier_list.py``.
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import re
import statistics
from collections import defaultdict

import ROOT

ROOT.gROOT.SetBatch(True)


COLORS = [ROOT.kBlue + 1, ROOT.kRed + 1, ROOT.kGreen + 2, ROOT.kMagenta + 1,
          ROOT.kOrange + 7, ROOT.kCyan + 1, ROOT.kViolet + 1, ROOT.kGray + 2,
          ROOT.kBlack]


def branch_names(tree):
    return {b.GetName() for b in tree.GetListOfBranches()}


def scalar(value, default=float("nan")):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def vector3(obj):
    try:
        values = [float(obj[i]) for i in range(3)]
        return values
    except Exception:
        try:
            values = [float(v) for v in obj]
            return values[:3] if len(values) >= 3 else None
        except Exception:
            return None


def endpoint(event, names, prefix):
    branch = prefix
    if branch in names:
        return vector3(getattr(event, branch))
    scalar_names = [f"{prefix}_{axis}" for axis in ("x", "y", "z")]
    if all(name in names for name in scalar_names):
        return [scalar(getattr(event, name)) for name in scalar_names]
    return None


def infer_angle(path):
    """Infer an angle from run folders such as 2026_1030_...-40."""
    # Signal files normally live below ``<timestamp>-<angle>/batch/*.root``;
    # therefore the immediate parent is ``batch`` rather than the angle run.
    # Search path components ending in ``-<angle>`` and take the nearest one.
    components = re.split(r"[\\/]", os.path.normpath(path))
    for component in reversed(components):
        match = re.search(r"-(\d+(?:\.\d+)?)$", component)
        if match:
            return float(match.group(1))
    match = re.search(r"(?:angle|deg)[_=-]?(\d+(?:\.\d+)?)", path,
                      flags=re.IGNORECASE)
    return float(match.group(1)) if match else float("nan")


def finite_angle_from_tree(tree):
    names = branch_names(tree)
    name = "source_incidence_angle_deg"
    if name not in names:
        return float("nan")
    values = []
    for entry in tree:
        value = scalar(getattr(entry, name))
        if math.isfinite(value):
            values.append(value)
    return statistics.mean(values) if values else float("nan")


def open_event_tree(root_file):
    tree = root_file.Get("tree")
    if tree and tree.InheritsFrom("TTree"):
        return tree
    tree = root_file.Get("events")
    return tree if tree and tree.InheritsFrom("TTree") else None


def read_event_rows(path, pair_energy_ev):
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {path}")
    tree = open_event_tree(root_file)
    if tree is None:
        root_file.Close()
        return []
    names = branch_names(tree)
    angle = finite_angle_from_tree(tree)
    if not math.isfinite(angle):
        angle = infer_angle(path)
    rows = []
    for index in range(tree.GetEntries()):
        tree.GetEntry(index)
        event_id = int(getattr(tree, "event", index)) if "event" in names else index
        edep = scalar(getattr(tree, "e_dep")) if "e_dep" in names else float("nan")
        pin = endpoint(tree, names, "par_in")
        pout = endpoint(tree, names, "par_out")
        length = float("nan")
        if pin and pout:
            length = math.sqrt(sum((pout[i] - pin[i]) ** 2 for i in range(3)))
        rows.append({
            "root_file": path,
            "run": os.path.basename(os.path.dirname(path)),
            "event": event_id,
            "angle_deg": angle,
            "e_dep_MeV": edep,
            "particle_count": int(getattr(tree, "particle_count", 0))
            if "particle_count" in names else 0,
            "particle_sum_e_dep_MeV": scalar(
                getattr(tree, "particle_sum_e_dep", float("nan"))
            ) if "particle_sum_e_dep" in names else float("nan"),
            "particle_closure_error_MeV": scalar(
                getattr(tree, "particle_closure_error", float("nan"))
            ) if "particle_closure_error" in names else float("nan"),
            "generated_pairs_from_e_dep": edep * 1.0e6 / pair_energy_ev
            if math.isfinite(edep) else float("nan"),
            "x_in_um": pin[0] if pin else float("nan"),
            "y_in_um": pin[1] if pin else float("nan"),
            "z_in_um": pin[2] if pin else float("nan"),
            "x_out_um": pout[0] if pout else float("nan"),
            "y_out_um": pout[1] if pout else float("nan"),
            "z_out_um": pout[2] if pout else float("nan"),
            "endpoint_track_length_um": length,
        })
    root_file.Close()
    return rows


def read_step_rows(path, pair_energy_ev, entry_side):
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {path}")
    tree = root_file.Get("edep_steps")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        return []
    names = branch_names(tree)
    fallback_angle = infer_angle(path)
    grouped = defaultdict(list)
    for index in range(tree.GetEntries()):
        tree.GetEntry(index)
        event_id = int(getattr(tree, "event", index)) if "event" in names else index
        track_id = int(getattr(tree, "track_id", 0)) if "track_id" in names else 0
        x = scalar(getattr(tree, "x_um"))
        y = scalar(getattr(tree, "y_um"))
        z = scalar(getattr(tree, "z_um"))
        edep = scalar(getattr(tree, "e_dep_step_MeV"))
        angle = scalar(getattr(tree, "source_incidence_angle_deg", fallback_angle), fallback_angle)
        if "eh_pairs" in names:
            eh_pairs = scalar(getattr(tree, "eh_pairs"), 0.0)
        else:
            eh_pairs = edep * 1.0e6 / pair_energy_ev if math.isfinite(edep) else 0.0
        grouped[(event_id, track_id)].append({
            "root_file": path,
            "run": os.path.basename(os.path.dirname(path)),
            "event": event_id,
            "track_id": track_id,
            "parent_id": int(getattr(tree, "parent_id", 0))
            if "parent_id" in names else 0,
            "angle_deg": angle if math.isfinite(angle) else fallback_angle,
            "step": int(getattr(tree, "step", len(grouped[(event_id, track_id)])))
            if "step" in names else len(grouped[(event_id, track_id)]),
            "x_um": x,
            "y_um": y,
            "z_um": z,
            "e_dep_step_MeV": edep,
            "eh_pairs": eh_pairs,
        })
    root_file.Close()

    rows = []
    for _track_key, event_rows in grouped.items():
        event_rows.sort(key=lambda row: row["step"])
        z0 = event_rows[0]["z_um"]
        path_accum = 0.0
        for i, row in enumerate(event_rows):
            if i:
                previous = event_rows[i - 1]
                path_accum += math.sqrt(
                    (row["x_um"] - previous["x_um"]) ** 2
                    + (row["y_um"] - previous["y_um"]) ** 2
                    + (row["z_um"] - previous["z_um"]) ** 2
                )
            row["path_um"] = path_accum
            row["normal_depth_um"] = (
                z0 - row["z_um"] if entry_side == "top"
                else row["z_um"] - z0
            )
            rows.append(row)
    return rows


def read_particle_rows(path, pair_energy_ev):
    """Read per-track deposition rows from a multi-particle signal file."""
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {path}")
    tree = root_file.Get("particle_edep")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        return []
    fallback_angle = infer_angle(path)
    rows = []
    for index in range(tree.GetEntries()):
        tree.GetEntry(index)
        edep = scalar(getattr(tree, "e_dep_MeV"))
        angle = scalar(
            getattr(tree, "source_incidence_angle_deg", fallback_angle),
            fallback_angle,
        )
        if not math.isfinite(angle):
            angle = fallback_angle
        rows.append({
            "root_file": path,
            "run": os.path.basename(os.path.dirname(path)),
            "event": int(getattr(tree, "event", index)),
            "track_id": int(getattr(tree, "track_id", 0)),
            "parent_id": int(getattr(tree, "parent_id", 0)),
            "steps": int(getattr(tree, "steps", 0)),
            "angle_deg": angle,
            "e_dep_MeV": edep,
            "eh_pairs": scalar(
                getattr(tree, "eh_pairs", edep * 1.0e6 / pair_energy_ev),
                edep * 1.0e6 / pair_energy_ev,
            ),
        })
    root_file.Close()
    return rows


def make_particle_event_summary(particle_rows, event_rows):
    """Aggregate track rows and compare their sum with event-level e_dep."""
    grouped = defaultdict(list)
    for row in particle_rows:
        grouped[(row["root_file"], row["event"])].append(row)
    event_lookup = {
        (row["root_file"], row["event"]): row for row in event_rows
    }
    summary = []
    keys = set(grouped) | set(event_lookup)
    for key in sorted(keys, key=lambda item: (str(item[0]), item[1])):
        rows = grouped.get(key, [])
        event_row = event_lookup.get(key, {})
        event_total = event_row.get("e_dep_MeV", float("nan"))
        track_total = sum(row["e_dep_MeV"] for row in rows)
        template = rows[0] if rows else event_row
        summary.append({
            "root_file": template.get("root_file", key[0]),
            "run": template.get("run", os.path.basename(os.path.dirname(key[0]))),
            "event": key[1],
            "angle_deg": template.get("angle_deg", float("nan")),
            "particles": len(rows),
            "steps": sum(row["steps"] for row in rows),
            "sum_particle_e_dep_MeV": track_total,
            "event_e_dep_MeV": event_total,
            "closure_error_MeV": (
                track_total - event_total
                if math.isfinite(event_total) else float("nan")
            ),
            "sum_eh_pairs": sum(row["eh_pairs"] for row in rows),
        })
    return summary


def write_csv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def group_by_angle(rows):
    groups = defaultdict(list)
    for row in rows:
        angle = row.get("angle_deg", float("nan"))
        key = round(angle, 6) if math.isfinite(angle) else float("nan")
        groups[key].append(row)
    return dict(sorted(groups.items(), key=lambda item: (math.isnan(item[0]), item[0])))


def make_event_summary(rows):
    summary = []
    for angle, angle_rows in group_by_angle(rows).items():
        values = [row["e_dep_MeV"] for row in angle_rows
                  if math.isfinite(row["e_dep_MeV"])]
        if not values:
            continue
        mean = statistics.mean(values)
        std = statistics.stdev(values) if len(values) > 1 else 0.0
        ordered = sorted(values)

        def percentile(fraction):
            if len(ordered) == 1:
                return ordered[0]
            position = fraction * (len(ordered) - 1)
            lower = int(math.floor(position))
            upper = int(math.ceil(position))
            if lower == upper:
                return ordered[lower]
            weight = position - lower
            return ordered[lower] * (1.0 - weight) + ordered[upper] * weight

        summary.append({
            "angle_deg": angle,
            "events": len(values),
            "total_e_dep_MeV": sum(values),
            "mean_e_dep_MeV": mean,
            "median_e_dep_MeV": statistics.median(values),
            "std_e_dep_MeV": std,
            "rms_e_dep_MeV": math.sqrt(statistics.mean(value * value for value in values)),
            "relative_std": std / abs(mean) if mean else float("nan"),
            "p05_e_dep_MeV": percentile(0.05),
            "p95_e_dep_MeV": percentile(0.95),
            "min_e_dep_MeV": min(values),
            "max_e_dep_MeV": max(values),
            "total_eh_pairs": sum(values) * 1.0e6 / 13.1,
            "mean_eh_pairs": mean * 1.0e6 / 13.1,
        })
    return summary


def make_step_event_summary(step_rows, event_rows, pair_energy_ev):
    """Close the event-level energy balance using the step tree."""
    event_lookup = {
        (row["root_file"], row["event"]): row for row in event_rows
    }
    grouped = defaultdict(list)
    for row in step_rows:
        grouped[(row["root_file"], row["event"])].append(row)
    summary = []
    for key, rows in grouped.items():
        root_file, event_id = key
        total_steps = sum(row["e_dep_step_MeV"] for row in rows)
        event_row = event_lookup.get(key, {})
        event_total = event_row.get("e_dep_MeV", float("nan"))
        closure_error = (
            total_steps - event_total
            if math.isfinite(event_total) else float("nan")
        )
        summary.append({
            "root_file": root_file,
            "run": rows[0]["run"],
            "event": event_id,
            "angle_deg": rows[0]["angle_deg"],
            "steps": len(rows),
            "sum_step_e_dep_MeV": total_steps,
            "event_e_dep_MeV": event_total,
            "closure_error_MeV": closure_error,
            "sum_step_eh_pairs": sum(row["eh_pairs"] for row in rows),
            "path_length_um": max(row.get("path_um", 0.0) for row in rows),
        })
    return summary


def _svg_escape(value):
    return (str(value).replace("&", "&amp;")
            .replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def draw_event_plots_svg(event_rows, out_dir):
    """Create dependency-free SVG event spectra when Matplotlib is absent."""
    groups = {
        angle: sorted(row["e_dep_MeV"] for row in angle_rows
                      if math.isfinite(row["e_dep_MeV"]))
        for angle, angle_rows in group_by_angle(event_rows).items()
        if math.isfinite(angle)
    }
    groups = {angle: values for angle, values in groups.items() if values}
    if not groups:
        return
    angles = sorted(groups)
    all_values = sorted(value for values in groups.values() for value in values)
    lower_index = max(0, int(0.001 * (len(all_values) - 1)))
    upper_index = min(len(all_values) - 1,
                      int(0.999 * (len(all_values) - 1)))
    lo, hi = all_values[lower_index], all_values[upper_index]
    if lo >= hi:
        lo, hi = min(all_values), max(all_values)
    if lo == hi:
        lo -= 0.5
        hi += 0.5

    width, height = 1100, 700
    left, top, right, bottom = 90, 55, 35, 85
    plot_width = width - left - right
    plot_height = height - top - bottom
    bin_count = 120
    bin_width = (hi - lo) / bin_count
    colors = ["#440154", "#482878", "#3e4989", "#31688e", "#26828e",
              "#1f9e89", "#35b779", "#6ece58", "#b5de2b"]
    histograms = {}
    max_count = 1
    for angle in angles:
        counts = [0] * bin_count
        for value in groups[angle]:
            index = int((value - lo) / bin_width) if bin_width else 0
            index = min(bin_count - 1, max(0, index))
            counts[index] += 1
        histograms[angle] = counts
        max_count = max(max_count, max(counts))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,sans-serif;fill:#222} '
        '.axis{stroke:#333;stroke-width:1}.grid{stroke:#ddd;stroke-width:1} '
        '.legend{font-size:14px}</style>',
        f'<text x="{width / 2:.1f}" y="28" text-anchor="middle" '
        'font-size="20">Event energy-deposition spectra by incidence angle</text>',
    ]
    for tick in range(6):
        fraction = tick / 5
        y = top + plot_height * (1 - fraction)
        value = max_count * fraction
        parts.append(f'<line class="grid" x1="{left}" y1="{y:.1f}" '
                     f'x2="{left + plot_width}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{left - 10}" y="{y + 5:.1f}" '
                     f'text-anchor="end" font-size="13">{value:.0f}</text>')
    for tick in range(6):
        fraction = tick / 5
        x = left + plot_width * fraction
        value = lo + (hi - lo) * fraction
        parts.append(f'<line class="axis" x1="{x:.1f}" y1="{top + plot_height}" '
                     f'x2="{x:.1f}" y2="{top + plot_height + 6}"/>')
        parts.append(f'<text x="{x:.1f}" y="{top + plot_height + 25}" '
                     f'text-anchor="middle" font-size="13">{value:.4f}</text>')
    parts.append(f'<line class="axis" x1="{left}" y1="{top}" '
                 f'x2="{left}" y2="{top + plot_height}"/>')
    parts.append(f'<line class="axis" x1="{left}" y1="{top + plot_height}" '
                 f'x2="{left + plot_width}" y2="{top + plot_height}"/>')
    for color, angle in zip(colors, angles):
        points = []
        for index, count in enumerate(histograms[angle]):
            x = left + plot_width * index / (bin_count - 1)
            y = top + plot_height * (1 - count / max_count)
            points.append(f"{x:.1f},{y:.1f}")
        parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.6" '
                     f'points="{" ".join(points)}"/>')
    parts.extend([
        f'<text x="{left + plot_width / 2:.1f}" y="{height - 25}" '
        'text-anchor="middle" font-size="16">Deposited energy Edep (MeV)</text>',
        f'<text x="20" y="{top + plot_height / 2:.1f}" '
        f'transform="rotate(-90 20 {top + plot_height / 2:.1f})" '
        'text-anchor="middle" font-size="16">Events / bin</text>',
    ])
    legend_x, legend_y = left + plot_width - 180, top + 20
    for index, (color, angle) in enumerate(zip(colors, angles)):
        y = legend_y + index * 21
        parts.append(f'<line x1="{legend_x}" y1="{y - 5}" x2="{legend_x + 25}" '
                     f'y2="{y - 5}" stroke="{color}" stroke-width="2"/>')
        parts.append(f'<text class="legend" x="{legend_x + 32}" y="{y}">{_svg_escape(angle)} deg '
                     f'(N={len(groups[angle])})</text>')
    parts.append('</svg>')
    with open(os.path.join(out_dir, "edep_spectra_by_angle.svg"),
              "w", encoding="utf-8") as stream:
        stream.write("\n".join(parts))

    with open(os.path.join(out_dir, "edep_spectrum_histograms.csv"),
              "w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["angle_deg", "bin_low_MeV", "bin_high_MeV", "events"])
        for angle in angles:
            for index, count in enumerate(histograms[angle]):
                writer.writerow([angle, lo + index * bin_width,
                                 lo + (index + 1) * bin_width, count])


def draw_event_plots(event_rows, out_dir):
    """Write event-level energy plots without ROOT canvas ownership issues.

    ROOT is still used to read the input files and to draw step plots when a
    step tree is present.  Event spectra use Matplotlib because repeatedly
    creating ROOT canvases can terminate the process after the PNG is saved.
    """
    groups = {
        angle: [row for row in angle_rows if math.isfinite(row["e_dep_MeV"])]
        for angle, angle_rows in group_by_angle(event_rows).items()
        if math.isfinite(angle)
    }
    groups = {angle: rows for angle, rows in groups.items() if rows}
    if not groups:
        return

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        from matplotlib.colors import to_hex
    except ImportError as exc:
        print(f"WARNING: Matplotlib is unavailable; writing SVG event plot: {exc}")
        draw_event_plots_svg(event_rows, out_dir)
        return

    angles = sorted(groups)
    all_values = np.concatenate([
        np.asarray([row["e_dep_MeV"] for row in groups[angle]], dtype=float)
        for angle in angles
    ])
    lo, hi = np.percentile(all_values, [0.1, 99.9])
    if not math.isfinite(lo) or not math.isfinite(hi) or lo >= hi:
        lo, hi = float(all_values.min()), float(all_values.max())
    if lo == hi:
        lo -= 0.5
        hi += 0.5
    bins = np.linspace(lo, hi, 121)
    colors = plt.cm.viridis(np.linspace(0.05, 0.95, len(angles)))

    summary = make_event_summary(event_rows)
    summary = [row for row in summary if math.isfinite(row["angle_deg"])]
    fig, ax = plt.subplots(figsize=(10, 6), dpi=160)
    if summary:
        x_values = [row["angle_deg"] for row in summary]
        y_values = [row["mean_e_dep_MeV"] for row in summary]
        y_errors = [row["std_e_dep_MeV"] for row in summary]
        ax.errorbar(x_values, y_values, yerr=y_errors, fmt="ko", capsize=3)
    ax.set_xlabel("Incidence angle (deg)")
    ax.set_ylabel("Mean deposited energy (MeV)")
    ax.set_title("Total Geant4 energy deposition")
    ax.grid(True, alpha=0.2)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "edep_mean_vs_angle.png"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 6), dpi=160)
    for color, angle in zip(colors, angles):
        values = [row["e_dep_MeV"] for row in groups[angle]]
        ax.hist(values, bins=bins, histtype="step", linewidth=1.5,
                color=to_hex(color), label=f"{angle:g} deg (N={len(values)})")
    ax.set_xlabel("Deposited energy $E_{dep}$ (MeV)")
    ax.set_ylabel("Events / bin")
    ax.set_title("Event energy-deposition spectra by incidence angle")
    ax.grid(True, alpha=0.2)
    ax.legend(ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "edep_spectra_by_angle.png"))
    plt.close(fig)

    columns = 3
    rows_count = math.ceil(len(angles) / columns)
    fig, axes = plt.subplots(rows_count, columns,
                             figsize=(12, 3.1 * rows_count), dpi=160,
                             squeeze=False)
    for index, angle in enumerate(angles):
        ax = axes[index // columns][index % columns]
        values = [row["e_dep_MeV"] for row in groups[angle]]
        color = to_hex(colors[index])
        ax.hist(values, bins=bins, color=color, edgecolor=color,
                histtype="stepfilled", alpha=0.55, linewidth=0.8)
        ax.axvline(statistics.mean(values), color="black", linewidth=1.0,
                   linestyle="--", label=f"mean={statistics.mean(values):.4f}")
        ax.set_title(f"{angle:g} deg (N={len(values)})")
        ax.set_xlabel("$E_{dep}$ (MeV)")
        ax.set_ylabel("Events / bin")
        ax.grid(True, alpha=0.2)
        ax.legend(fontsize=8, frameon=False)
    for index in range(len(angles), rows_count * columns):
        axes[index // columns][index % columns].axis("off")
    fig.suptitle("Event energy-deposition spectra by incidence angle")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "edep_spectra_panels.png"),
                bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 6), dpi=160)
    for color, angle in zip(colors, angles):
        values = np.sort([row["e_dep_MeV"] for row in groups[angle]])
        ax.plot(values, np.arange(1, len(values) + 1) / len(values),
                color=to_hex(color), linewidth=1.5, label=f"{angle:g} deg")
    ax.set_xlabel("Deposited energy $E_{dep}$ (MeV)")
    ax.set_ylabel("Cumulative fraction")
    ax.set_title("Energy-deposition cumulative distributions")
    ax.grid(True, alpha=0.2)
    ax.legend(ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "edep_cdf_by_angle.png"))
    plt.close(fig)

    with open(os.path.join(out_dir, "edep_spectrum_histograms.csv"),
              "w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["angle_deg", "bin_low_MeV", "bin_high_MeV", "events"])
        for angle in angles:
            counts, edges = np.histogram(
                [row["e_dep_MeV"] for row in groups[angle]], bins=bins
            )
            for low, high, count in zip(edges[:-1], edges[1:], counts):
                writer.writerow([angle, low, high, int(count)])


def draw_step_plots(step_rows, out_dir, max_track_events):
    groups = group_by_angle(step_rows)
    finite_rows = [row for row in step_rows if math.isfinite(row["normal_depth_um"])]
    if not finite_rows:
        return
    max_depth = max(row["normal_depth_um"] for row in finite_rows)
    min_depth = min(0.0, min(row["normal_depth_um"] for row in finite_rows))
    if max_depth <= min_depth:
        max_depth = min_depth + 1.0

    canvas = ROOT.TCanvas("c_depth", "Energy deposition depth", 1000, 700)
    legend = ROOT.TLegend(0.63, 0.68, 0.89, 0.89)
    first = True
    keep = []
    for index, (angle, angle_rows) in enumerate(groups.items()):
        if not math.isfinite(angle):
            continue
        hist = ROOT.TH1D(f"h_depth_{index}", ";Depth from entry (um);Deposited energy (MeV)",
                         100, min_depth, max_depth)
        for row in angle_rows:
            hist.Fill(row["normal_depth_um"], row["e_dep_step_MeV"])
        hist.SetLineColor(COLORS[index % len(COLORS)])
        hist.SetLineWidth(2)
        hist.SetStats(False)
        hist.Draw("HIST" if first else "HIST SAME")
        legend.AddEntry(hist, f"{angle:g} deg", "l")
        keep.append(hist)
        first = False
    legend.Draw()
    canvas.SaveAs(os.path.join(out_dir, "deposition_depth_by_angle.png"))

    canvas = ROOT.TCanvas("c_pairs_depth", "Electron hole pairs", 1000, 700)
    legend = ROOT.TLegend(0.63, 0.68, 0.89, 0.89)
    first = True
    for index, (angle, angle_rows) in enumerate(groups.items()):
        if not math.isfinite(angle):
            continue
        hist = ROOT.TH1D(f"h_pairs_depth_{index}", ";Depth from entry (um);Generated e-h pairs per bin", 100,
                         min_depth, max_depth)
        for row in angle_rows:
            hist.Fill(row["normal_depth_um"], row["eh_pairs"])
        hist.SetLineColor(COLORS[index % len(COLORS)])
        hist.SetLineWidth(2)
        hist.SetStats(False)
        hist.Draw("HIST" if first else "HIST SAME")
        legend.AddEntry(hist, f"{angle:g} deg", "l")
        keep.append(hist)
        first = False
    legend.Draw()
    canvas.SaveAs(os.path.join(out_dir, "eh_pairs_depth_by_angle.png"))

    # Track panels: one panel per angle, with a limited number of events to
    # keep the figure readable.  Every point is a Geant4 step position.
    canvas = ROOT.TCanvas("c_tracks", "Geant4 deposition tracks", 1200, 850)
    n_angles = len([angle for angle in groups if math.isfinite(angle)])
    columns = min(3, max(1, n_angles))
    rows_count = max(1, (n_angles + columns - 1) // columns)
    canvas.Divide(columns, rows_count)
    graph_keep = []
    pad_index = 0
    for angle, angle_rows in groups.items():
        if not math.isfinite(angle):
            continue
        pad_index += 1
        canvas.cd(pad_index)
        # Event numbers restart at zero in every batch ROOT file, so include
        # the source file in the key when combining several jobs.
        by_event = defaultdict(list)
        for row in angle_rows:
            by_event[(row["root_file"], row["event"], row.get("track_id", 0))].append(row)
        multigraph = ROOT.TMultiGraph()
        event_ids = list(by_event)[:max_track_events]
        for event_index, event_id in enumerate(event_ids):
            rows = sorted(by_event[event_id], key=lambda row: row["step"])
            graph = ROOT.TGraph(len(rows))
            for point_index, row in enumerate(rows):
                graph.SetPoint(point_index, row["x_um"], row["z_um"])
            graph.SetLineColor(COLORS[event_index % len(COLORS)])
            graph.SetLineWidth(1)
            multigraph.Add(graph, "L")
            graph_keep.append(graph)
        multigraph.SetTitle(f"{angle:g} deg;X (um);Z (um)")
        multigraph.Draw("A")
        graph_keep.append(multigraph)
    canvas.SaveAs(os.path.join(out_dir, "geant4_tracks_xz_by_angle.png"))

    # Energy-weighted track map.  This makes the distinction between a bare
    # geometrical path and an energy-deposition track explicit: every Geant4
    # step contributes its deposited energy to the (x,z) bin.
    canvas = ROOT.TCanvas("c_track_edep", "Energy-weighted deposition tracks", 1200, 850)
    canvas.Divide(columns, rows_count)
    heat_keep = []
    pad_index = 0
    x_values = [row["x_um"] for row in finite_rows if math.isfinite(row["x_um"])]
    z_values = [row["z_um"] for row in finite_rows if math.isfinite(row["z_um"])]
    x_min, x_max = min(x_values), max(x_values)
    z_min, z_max = min(z_values), max(z_values)
    if x_min == x_max:
        x_min -= 1.0
        x_max += 1.0
    if z_min == z_max:
        z_min -= 1.0
        z_max += 1.0
    for angle, angle_rows in groups.items():
        if not math.isfinite(angle):
            continue
        pad_index += 1
        canvas.cd(pad_index)
        heat = ROOT.TH2D(
            f"h_track_edep_{pad_index}",
            f"{angle:g} deg;X (um);Z (um)",
            100, x_min, x_max, 100, z_min, z_max,
        )
        for row in angle_rows:
            heat.Fill(row["x_um"], row["z_um"], row["e_dep_step_MeV"])
        heat.SetStats(False)
        heat.Draw("COLZ")
        heat_keep.append(heat)
    canvas.SaveAs(os.path.join(out_dir, "energy_deposition_tracks_xz_by_angle.png"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, help="Signal directory to scan recursively")
    parser.add_argument("--out", required=True, help="Output directory")
    parser.add_argument("--pair-energy-ev", type=float, default=13.1,
                        help="Diamond e-h pair creation energy (default: 13.1 eV)")
    parser.add_argument("--entry-side", choices=("top", "bottom"), default="top",
                        help="Normal depth direction; top means z_entry-z")
    parser.add_argument("--max-track-events", type=int, default=30,
                        help="Maximum tracks per angle in the panel plot")
    args = parser.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)

    paths = sorted(glob.glob(os.path.join(os.path.abspath(args.root), "**", "*.root"),
                             recursive=True))
    if not paths:
        raise FileNotFoundError(f"No ROOT files found under {args.root}")

    event_rows = []
    step_rows = []
    particle_rows = []
    files_with_steps = 0
    files_with_particles = 0
    for path in paths:
        rows = read_event_rows(path, args.pair_energy_ev)
        event_rows.extend(rows)
        current_steps = read_step_rows(path, args.pair_energy_ev, args.entry_side)
        current_particles = read_particle_rows(path, args.pair_energy_ev)
        if current_steps:
            files_with_steps += 1
            step_rows.extend(current_steps)
        if current_particles:
            files_with_particles += 1
            particle_rows.extend(current_particles)
        print(
            f"read {len(rows):5d} events, {len(current_steps):5d} steps, "
            f"{len(current_particles):5d} particle rows: {path}"
        )

    event_fields = ["root_file", "run", "event", "angle_deg", "e_dep_MeV",
                    "particle_count", "particle_sum_e_dep_MeV",
                    "particle_closure_error_MeV",
                    "generated_pairs_from_e_dep", "x_in_um", "y_in_um", "z_in_um",
                    "x_out_um", "y_out_um", "z_out_um", "endpoint_track_length_um"]
    write_csv(os.path.join(args.out, "events.csv"), event_rows, event_fields)
    write_csv(os.path.join(args.out, "angle_summary.csv"), make_event_summary(event_rows),
              ["angle_deg", "events", "total_e_dep_MeV", "mean_e_dep_MeV",
               "median_e_dep_MeV", "std_e_dep_MeV", "rms_e_dep_MeV", "relative_std",
               "p05_e_dep_MeV", "p95_e_dep_MeV", "min_e_dep_MeV", "max_e_dep_MeV",
               "total_eh_pairs", "mean_eh_pairs"])
    draw_event_plots(event_rows, args.out)

    if particle_rows:
        particle_fields = [
            "root_file", "run", "event", "track_id", "parent_id", "steps",
            "angle_deg", "e_dep_MeV", "eh_pairs",
        ]
        write_csv(os.path.join(args.out, "particle_summary.csv"),
                  particle_rows, particle_fields)
        particle_event_summary = make_particle_event_summary(
            particle_rows, event_rows
        )
        write_csv(
            os.path.join(args.out, "particle_event_summary.csv"),
            particle_event_summary,
            [
                "root_file", "run", "event", "angle_deg", "particles", "steps",
                "sum_particle_e_dep_MeV", "event_e_dep_MeV", "closure_error_MeV",
                "sum_eh_pairs",
            ],
        )
        print(f"particle CSV: {os.path.join(args.out, 'particle_summary.csv')}")
        print(
            f"particle event CSV: "
            f"{os.path.join(args.out, 'particle_event_summary.csv')}"
        )

    if step_rows:
        step_fields = ["root_file", "run", "event", "track_id", "parent_id", "angle_deg", "step", "x_um", "y_um", "z_um",
                       "e_dep_step_MeV", "eh_pairs", "path_um", "normal_depth_um"]
        write_csv(os.path.join(args.out, "steps.csv"), step_rows, step_fields)
        event_step_summary = make_step_event_summary(
            step_rows, event_rows, args.pair_energy_ev
        )
        write_csv(
            os.path.join(args.out, "event_step_summary.csv"),
            event_step_summary,
            ["root_file", "run", "event", "angle_deg", "steps",
             "sum_step_e_dep_MeV", "event_e_dep_MeV", "closure_error_MeV",
             "sum_step_eh_pairs", "path_length_um"],
        )
        draw_step_plots(step_rows, args.out, args.max_track_events)
        print(f"step-resolved output written: {len(step_rows)} rows")
    else:
        print("WARNING: no edep_steps tree found. Existing files contain only total e_dep; "
              "tracks/depth/e-h profiles require rerunning signal after the step-tree update.")
    print(f"event CSV: {os.path.join(args.out, 'events.csv')}")
    print(f"angle summary: {os.path.join(args.out, 'angle_summary.csv')}")
    print(f"files with step tree: {files_with_steps}/{len(paths)}")
    print(f"files with particle tree: {files_with_particles}/{len(paths)}")


if __name__ == "__main__":
    main()


def run(kwargs):
    """CLI adapter used by ``raser edep``."""
    argv = ["--root", kwargs["root"], "--out", kwargs["out"]]
    if kwargs.get("pair_energy_ev") is not None:
        argv.extend(["--pair-energy-ev", str(kwargs["pair_energy_ev"])])
    if kwargs.get("entry_side") is not None:
        argv.extend(["--entry-side", kwargs["entry_side"]])
    if kwargs.get("max_track_events") is not None:
        argv.extend(["--max-track-events", str(kwargs["max_track_events"])])
    return main(argv)
