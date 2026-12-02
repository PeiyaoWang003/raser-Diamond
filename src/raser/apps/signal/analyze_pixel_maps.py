"""Create 3x3 pixel maps and boundary-dependent position statistics.

The input is the event-level CSV written by ``analyze_pixel.py``.  This
analysis is deliberately offline: ROOT files and simulation inputs remain
untouched.  Pixel order is x-fast, ``index = iy * nx + ix``.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _float(row: dict[str, str], name: str) -> float:
    value = float(row[name])
    if not math.isfinite(value):
        raise ValueError(f"Non-finite value in {name}")
    return value


def _matrix(values: np.ndarray, nx: int, ny: int) -> np.ndarray:
    return values.reshape(ny, nx)


def _save_heatmap(
    values: np.ndarray,
    path: Path,
    *,
    title: str,
    colorbar_label: str,
    nx: int,
    ny: int,
    pitch_x: float,
    pitch_y: float,
    fmt: str = ".3g",
) -> None:
    figure, axis = plt.subplots(figsize=(6.0, 5.2), dpi=170)
    image = axis.imshow(
        values,
        origin="lower",
        interpolation="nearest",
        extent=(0, nx * pitch_x, 0, ny * pitch_y),
        aspect="equal",
    )
    axis.set_xticks([(index + 0.5) * pitch_x for index in range(nx)])
    axis.set_yticks([(index + 0.5) * pitch_y for index in range(ny)])
    axis.set_xticklabels([str(index) for index in range(nx)])
    axis.set_yticklabels([str(index) for index in range(ny)])
    axis.set_xlabel("pixel x index")
    axis.set_ylabel("pixel y index")
    axis.set_title(title)
    for iy in range(ny):
        for ix in range(nx):
            value = values[iy, ix]
            label = "n/a" if not math.isfinite(float(value)) else format(value, fmt)
            axis.text(
                (ix + 0.5) * pitch_x,
                (iy + 0.5) * pitch_y,
                label,
                ha="center",
                va="center",
                color="white" if math.isfinite(float(value)) else "black",
                fontsize=9,
            )
    colorbar = figure.colorbar(image, ax=axis)
    colorbar.set_label(colorbar_label)
    figure.tight_layout()
    figure.savefig(path)
    plt.close(figure)


def _boundary_distance(
    x: float, y: float, pitch_x: float, pitch_y: float, nx: int, ny: int
) -> float:
    distances = [abs(x - index * pitch_x) for index in range(1, nx)] + [
        abs(y - index * pitch_y) for index in range(1, ny)
    ]
    return min(distances) if distances else float("nan")


def _describe(values: list[float]) -> dict[str, Any]:
    if not values:
        return {"events": 0, "mean_um": None, "sigma_um": None, "rms_um": None}
    array = np.asarray(values, dtype=float)
    return {
        "events": int(array.size),
        "mean_um": float(np.mean(array)),
        "sigma_um": float(np.std(array, ddof=1)) if array.size > 1 else None,
        "rms_um": float(np.sqrt(np.mean(np.square(array)))),
    }


def _write_boundary_table(
    rows: list[dict[str, str]],
    output: Path,
    pitch_x: float,
    pitch_y: float,
    nx: int,
    ny: int,
    threshold_mv: float,
) -> None:
    boundaries = (0.0, 50.0, 100.0, 200.0, 400.0, 600.0, 800.0, 1200.0, float("inf"))
    records = []
    for lower, upper in zip(boundaries, boundaries[1:]):
        dx, dy, triggered = [], [], []
        for row in rows:
            x = _float(row, "true_x_um")
            y = _float(row, "true_y_um")
            distance = _boundary_distance(x, y, pitch_x, pitch_y, nx, ny)
            if not lower <= distance < upper:
                continue
            triggered.append(int(row["triggered"]))
            if row.get("thresholded_dx_um") not in (None, "", "None"):
                dx.append(float(row["thresholded_dx_um"]))
                dy.append(float(row["thresholded_dy_um"]))
        x_stats = _describe(dx)
        y_stats = _describe(dy)
        records.append(
            {
                "boundary_distance_low_um": lower,
                "boundary_distance_high_um": upper if math.isfinite(upper) else "inf",
                "events": len(triggered),
                "trigger_efficiency": float(np.mean(triggered)) if triggered else None,
                "x_events": x_stats["events"],
                "x_mean_um": x_stats["mean_um"],
                "x_sigma_um": x_stats["sigma_um"],
                "x_rms_um": x_stats["rms_um"],
                "y_events": y_stats["events"],
                "y_mean_um": y_stats["mean_um"],
                "y_sigma_um": y_stats["sigma_um"],
                "y_rms_um": y_stats["rms_um"],
            }
        )
    with (output / "boundary_resolution.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

    centers = [
        (
            float(row["boundary_distance_low_um"])
            + (
                float(row["boundary_distance_high_um"])
                if row["boundary_distance_high_um"] != "inf"
                else 1500.0
            )
        )
        / 2
        for row in records
    ]
    figure, axis = plt.subplots(figsize=(7.0, 4.6), dpi=170)
    x_sigma = [row["x_sigma_um"] for row in records]
    y_sigma = [row["y_sigma_um"] for row in records]
    axis.plot(centers, x_sigma, "o-", label="x residual sigma")
    axis.plot(centers, y_sigma, "s-", label="y residual sigma")
    axis.set_xlabel("distance to nearest internal pixel boundary (um)")
    axis.set_ylabel("sample sigma (um)")
    axis.set_title(
        f"Boundary-dependent spatial resolution; threshold {threshold_mv:g} mV"
    )
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(output / "boundary_resolution.png")
    plt.close(figure)


def analyze(
    csv_path: Path,
    output: Path,
    *,
    nx: int,
    ny: int,
    pitch_x: float,
    pitch_y: float,
    threshold_mv: float,
) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=True)
    with csv_path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"No event rows found in {csv_path}")
    channels = nx * ny
    expected = {f"net_charge_{index}_e" for index in range(channels)} | {
        f"amplitude_{index}_mv" for index in range(channels)
    }
    missing = expected - set(rows[0])
    if missing:
        raise ValueError(f"event_metrics.csv is missing columns: {sorted(missing)}")

    charges = np.asarray(
        [
            [float(row[f"net_charge_{index}_e"]) for index in range(channels)]
            for row in rows
        ]
    )
    peaks = np.asarray(
        [
            [float(row[f"amplitude_{index}_mv"]) for index in range(channels)]
            for row in rows
        ]
    )
    seed = np.argmax(np.abs(charges), axis=1)
    active = peaks > threshold_mv
    seed_count = np.bincount(seed, minlength=channels)
    hit_count = np.sum(active, axis=0)
    mean_abs_charge = np.mean(np.abs(charges), axis=0)
    mean_seed_charge = np.asarray(
        [
            np.mean(np.abs(charges[seed == index, index]))
            if np.any(seed == index)
            else float("nan")
            for index in range(channels)
        ]
    )
    mean_peak = np.mean(peaks, axis=0)
    hit_efficiency = hit_count / len(rows)

    _save_heatmap(
        _matrix(seed_count.astype(float), nx, ny),
        output / "pixel_seed_occupancy.png",
        title="Seed pixel occupancy",
        colorbar_label="events",
        nx=nx,
        ny=ny,
        pitch_x=pitch_x,
        pitch_y=pitch_y,
        fmt=".0f",
    )
    _save_heatmap(
        _matrix(hit_efficiency, nx, ny),
        output / "pixel_hit_efficiency.png",
        title=f"Pixel hit efficiency; threshold {threshold_mv:g} mV",
        colorbar_label="fraction of events",
        nx=nx,
        ny=ny,
        pitch_x=pitch_x,
        pitch_y=pitch_y,
    )
    _save_heatmap(
        _matrix(mean_abs_charge, nx, ny),
        output / "pixel_mean_abs_charge.png",
        title="Mean absolute net charge",
        colorbar_label="electrons",
        nx=nx,
        ny=ny,
        pitch_x=pitch_x,
        pitch_y=pitch_y,
    )
    _save_heatmap(
        _matrix(mean_seed_charge, nx, ny),
        output / "pixel_mean_seed_charge.png",
        title="Mean charge when pixel is seed",
        colorbar_label="electrons",
        nx=nx,
        ny=ny,
        pitch_x=pitch_x,
        pitch_y=pitch_y,
    )
    _save_heatmap(
        _matrix(mean_peak, nx, ny),
        output / "pixel_mean_peak.png",
        title="Mean amplified peak",
        colorbar_label="mV",
        nx=nx,
        ny=ny,
        pitch_x=pitch_x,
        pitch_y=pitch_y,
    )

    x = np.asarray([_float(row, "true_x_um") for row in rows])
    y = np.asarray([_float(row, "true_y_um") for row in rows])
    triggered = np.asarray([int(row["triggered"]) for row in rows])
    figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.8), dpi=170)
    axes[0].hist2d(
        x,
        y,
        bins=(nx * 10, ny * 10),
        range=((0, nx * pitch_x), (0, ny * pitch_y)),
        cmap="viridis",
    )
    axes[0].set_title("True x-y entry occupancy")
    axes[1].hist2d(
        x,
        y,
        bins=(nx * 10, ny * 10),
        weights=triggered,
        range=((0, nx * pitch_x), (0, ny * pitch_y)),
        cmap="magma",
        vmin=0,
        vmax=1,
    )
    axes[1].set_title("True x-y trigger-weighted occupancy")
    for axis in axes:
        axis.set_xlabel("x (um)")
        axis.set_ylabel("y (um)")
        for index in range(1, nx):
            axis.axvline(index * pitch_x, color="white", alpha=0.5, linewidth=0.8)
        for index in range(1, ny):
            axis.axhline(index * pitch_y, color="white", alpha=0.5, linewidth=0.8)
    figure.tight_layout()
    figure.savefig(output / "true_xy_heatmaps.png")
    plt.close(figure)

    _write_boundary_table(rows, output, pitch_x, pitch_y, nx, ny, threshold_mv)
    report = {
        "events": len(rows),
        "triggered": int(np.sum(triggered)),
        "trigger_efficiency": float(np.mean(triggered)),
        "threshold_mv": threshold_mv,
        "pixel_grid": [nx, ny],
        "pixel_pitch_um": [pitch_x, pitch_y],
        "seed_occupancy": _matrix(seed_count.astype(float), nx, ny).tolist(),
        "hit_efficiency": _matrix(hit_efficiency, nx, ny).tolist(),
        "mean_abs_charge_e": _matrix(mean_abs_charge, nx, ny).tolist(),
        "mean_seed_charge_e": _matrix(mean_seed_charge, nx, ny).tolist(),
        "mean_peak_mv": _matrix(mean_peak, nx, ny).tolist(),
        "boundary_table": "boundary_resolution.csv",
        "notes": [
            "Seed occupancy uses the largest absolute integrated channel charge.",
            "Mean absolute charge is a magnitude map; bipolar neighbor transients are not collected charge.",
            "Boundary distance uses internal boundaries at x/y = 1500 and 3000 um.",
        ],
    }
    (output / "pixel_maps_summary.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv", type=Path, required=True, help="event_metrics.csv from analyze_pixel"
    )
    parser.add_argument(
        "--out", type=Path, required=True, help="map and boundary output directory"
    )
    parser.add_argument("--nx", type=int, default=3)
    parser.add_argument("--ny", type=int, default=3)
    parser.add_argument("--pitch-x-um", type=float, default=1500.0)
    parser.add_argument("--pitch-y-um", type=float, default=1500.0)
    parser.add_argument("--threshold-mv", type=float, default=15.0)
    args = parser.parse_args()
    report = analyze(
        args.csv,
        args.out,
        nx=args.nx,
        ny=args.ny,
        pitch_x=args.pitch_x_um,
        pitch_y=args.pitch_y_um,
        threshold_mv=args.threshold_mv,
    )
    print(
        json.dumps(
            {
                key: report[key]
                for key in (
                    "events",
                    "triggered",
                    "trigger_efficiency",
                    "boundary_table",
                )
            },
            indent=2,
        )
    )
    print(f"Output: {args.out}")


if __name__ == "__main__":
    main()
