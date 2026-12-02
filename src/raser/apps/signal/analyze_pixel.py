"""Offline spatial residuals and CFD50 timing diagnostics for toy-MIP pixels.

Reads existing batch ROOT trees; never alters simulation inputs or waveforms.
Spatial truth is the straight track at the chosen detector z plane (um).
Current integrals retain their sign. CFD50 times are relative to toy-MIP
creation time t0 = 0 s; a noiseless spread is not a measured time resolution.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Any, Iterator

import numpy as np

from raser.core.metrics.waveform import measure_waveform

ELECTRON_CHARGE_C = 1.602176634e-19


@dataclass(frozen=True)
class PixelLayout:
    nx: int
    ny: int
    pitch_x_um: float
    pitch_y_um: float

    @property
    def centers(self) -> np.ndarray:
        return np.array(
            [
                ((ix + 0.5) * self.pitch_x_um, (iy + 0.5) * self.pitch_y_um)
                for iy in range(self.ny)
                for ix in range(self.nx)
            ],
            dtype=float,
        )


@dataclass
class PixelEvent:
    event: int
    pin: np.ndarray
    pout: np.ndarray
    times_s: np.ndarray
    currents_a: np.ndarray
    waveforms_mv: np.ndarray
    root_file: str = ""


def truth_at_z(pin: np.ndarray, pout: np.ndarray, z_um: float) -> np.ndarray:
    dz = float(pout[2] - pin[2])
    if dz == 0 or not min(pin[2], pout[2]) <= z_um <= max(pin[2], pout[2]):
        raise ValueError("Reference z must lie inside a through-going straight track")
    return pin[:2] + (z_um - pin[2]) / dz * (pout[:2] - pin[:2])


def reconstruct(
    charges_e: np.ndarray, centers: np.ndarray, active: np.ndarray
) -> tuple[np.ndarray, np.ndarray] | None:
    """Return charge centroid and digital position, using same-polarity net charge."""
    if not np.any(active):
        return None
    indices = np.flatnonzero(active)
    seed = indices[int(np.argmax(np.abs(charges_e[indices])))]
    polarity = float(np.sign(charges_e[seed]))
    weights = np.where(active, np.maximum(polarity * charges_e, 0.0), 0.0)
    total = float(np.sum(weights))
    if total <= 0:
        return None
    centroid = np.sum(weights[:, None] * centers, axis=0) / total
    return centroid, centers[seed]


def analyze_event(
    event: PixelEvent, layout: PixelLayout, threshold_mv: float, z_ref_um: float
) -> dict[str, Any]:
    centers = layout.centers
    if (
        event.currents_a.shape != event.waveforms_mv.shape
        or event.currents_a.shape != (len(centers), len(event.times_s))
        or len(event.times_s) < 2
    ):
        raise ValueError("Waveforms must have shape channels x time samples")
    if not all(
        np.all(np.isfinite(values))
        for values in (
            event.pin,
            event.pout,
            event.times_s,
            event.currents_a,
            event.waveforms_mv,
        )
    ):
        raise ValueError("Track and waveform values must be finite")
    spacings = np.diff(event.times_s)
    if np.any(spacings <= 0) or not np.allclose(
        spacings, spacings[0], rtol=1e-9, atol=1e-20
    ):
        raise ValueError("Histogram time samples must be uniformly spaced")
    dt = float(spacings[0])
    truth = truth_at_z(event.pin, event.pout, z_ref_um)
    # ROOT histogram samples are bin contents, so integration is sum(I * bin width).
    charges = np.sum(event.currents_a, axis=1) * dt / ELECTRON_CHARGE_C
    peaks = np.max(np.abs(event.waveforms_mv), axis=1)
    active = peaks > threshold_mv
    raw = reconstruct(charges, centers, np.ones(len(centers), dtype=bool))
    selected = reconstruct(charges, centers, active)
    row: dict[str, Any] = {
        "root_file": event.root_file,
        "event": event.event,
        "true_x_um": float(truth[0]),
        "true_y_um": float(truth[1]),
        "z_ref_um": z_ref_um,
        "peak_mv": float(np.max(peaks)),
        "triggered": int(np.any(active)),
        "pixels_above_threshold": int(np.count_nonzero(active)),
        "stored_waveforms_all_zero": int(np.all(peaks == 0)),
        "timing_channel_1based": None,
        "cfd50_ns": None,
        "cfd50_minus_t0_ps": None,
        "rejection_reason": ""
        if selected is not None
        else "no_pixel_above_threshold_or_no_net_charge",
    }
    for label, result in (("ideal_raw", raw), ("thresholded", selected)):
        for name in (
            "x_um",
            "y_um",
            "dx_um",
            "dy_um",
            "digital_dx_um",
            "digital_dy_um",
        ):
            row[f"{label}_{name}"] = None
        if result is not None:
            centroid, digital = result
            row.update(
                {
                    f"{label}_x_um": float(centroid[0]),
                    f"{label}_y_um": float(centroid[1]),
                    f"{label}_dx_um": float(centroid[0] - truth[0]),
                    f"{label}_dy_um": float(centroid[1] - truth[1]),
                    f"{label}_digital_dx_um": float(digital[0] - truth[0]),
                    f"{label}_digital_dy_um": float(digital[1] - truth[1]),
                }
            )
    if selected is not None:
        channel = int(np.argmax(peaks))
        measured = measure_waveform(
            event.times_s.tolist(),
            event.waveforms_mv[channel].tolist(),
            threshold=threshold_mv,
            constant_fraction=0.5,
        )
        row["timing_channel_1based"] = channel + 1
        if measured.constant_fraction_time is not None:
            row["cfd50_ns"] = measured.constant_fraction_time * 1e9
            row["cfd50_minus_t0_ps"] = measured.constant_fraction_time * 1e12
        else:
            row["rejection_reason"] = "missing_CFD50_leading_crossing"
    for index, (charge, peak) in enumerate(zip(charges, peaks)):
        row[f"net_charge_{index}_e"] = float(charge)
        row[f"amplitude_{index}_mv"] = float(peak)
    return row


def describe(values: list[float]) -> dict[str, Any]:
    if not values:
        return {"count": 0, "mean": None, "sigma_sample": None, "rms": None}
    data = np.array(values, dtype=float)
    return {
        "count": len(data),
        "mean": float(np.mean(data)),
        "sigma_sample": float(np.std(data, ddof=1)) if len(data) > 1 else None,
        "rms": float(np.sqrt(np.mean(data**2))),
    }


def summarize(rows: list[dict[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {
        "events": len(rows),
        "triggered": sum(row["triggered"] for row in rows),
        "stored_waveforms_all_zero": sum(
            row["stored_waveforms_all_zero"] for row in rows
        ),
        "trigger_efficiency": sum(row["triggered"] for row in rows) / len(rows),
    }
    for label in ("ideal_raw", "thresholded"):
        result[label] = {
            name: describe(
                [
                    row[f"{label}_{name}"]
                    for row in rows
                    if row[f"{label}_{name}"] is not None
                ]
            )
            for name in ("dx_um", "dy_um", "digital_dx_um", "digital_dy_um")
        }
    result["cfd50_minus_t0_ps"] = describe(
        [
            row["cfd50_minus_t0_ps"]
            for row in rows
            if row["cfd50_minus_t0_ps"] is not None
        ]
    )
    return result


def read_events(run: Path, channels: int) -> Iterator[PixelEvent]:
    # ROOT is an optional compiled dependency, needed only for reading real outputs.
    import ROOT

    ROOT.gROOT.SetBatch(True)
    paths = sorted((run / "batch").glob("*.root"))
    if not paths:
        raise FileNotFoundError(f"No batch ROOT files in {run / 'batch'}")
    for path in paths:
        handle = ROOT.TFile.Open(str(path), "READ")
        if not handle or handle.IsZombie():
            raise OSError(f"Cannot open {path}")
        try:
            tree = handle.Get("tree")
            if not tree:
                raise ValueError(f"Missing waveform tree in {path}")
            required = {"event", "par_in", "par_out"} | {
                f"{kind}_{i}"
                for i in range(channels)
                for kind in ("current", "amplified_waveform")
            }
            missing = required - {
                branch.GetName() for branch in tree.GetListOfBranches()
            }
            if missing:
                raise ValueError(f"Missing branches in {path}: {sorted(missing)}")
            for entry in tree:
                histograms = [getattr(entry, f"current_{i}") for i in range(channels)]
                waveforms = [
                    getattr(entry, f"amplified_waveform_{i}") for i in range(channels)
                ]
                count = histograms[0].GetNbinsX()
                axis = np.array(
                    [histograms[0].GetBinCenter(i) for i in range(1, count + 1)]
                )
                for hist in histograms + waveforms:
                    if hist.GetNbinsX() != count:
                        raise ValueError("Channel histogram lengths do not match")
                    if hist.GetBinCenter(1) != histograms[0].GetBinCenter(
                        1
                    ) or hist.GetBinWidth(1) != histograms[0].GetBinWidth(1):
                        raise ValueError("Channel histogram time axes do not match")
                yield PixelEvent(
                    int(entry.event),
                    np.array(list(entry.par_in), dtype=float),
                    np.array(list(entry.par_out), dtype=float),
                    axis,
                    np.array(
                        [
                            [h.GetBinContent(i) for i in range(1, count + 1)]
                            for h in histograms
                        ]
                    ),
                    np.array(
                        [
                            [h.GetBinContent(i) for i in range(1, count + 1)]
                            for h in waveforms
                        ]
                    ),
                    root_file=path.name,
                )
        finally:
            handle.Close()


def draw_diagnostics(rows: list[dict[str, Any]], output: Path) -> None:
    # Plotting is optional; numerical analysis does not require matplotlib.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for axis, coordinate in zip(axes, ("x", "y")):
        for label in ("ideal_raw", "thresholded"):
            residuals = [
                row[f"{label}_d{coordinate}_um"]
                for row in rows
                if row[f"{label}_d{coordinate}_um"] is not None
            ]
            if residuals:
                axis.hist(
                    residuals,
                    bins=min(20, max(4, len(residuals))),
                    histtype="step",
                    label=f"{label} (N={len(residuals)})",
                )
        axis.set(xlabel=f"{coordinate} reconstructed - true (um)", ylabel="Events")
        axis.legend(fontsize=8)
    fig.suptitle(f"Pixel position diagnostic: {len(rows)} events; no Gaussian fit")
    fig.tight_layout()
    fig.savefig(output / "spatial_residuals.png", dpi=160)
    plt.close(fig)
    timing = [row["cfd50_ns"] for row in rows if row["cfd50_ns"] is not None]
    fig, axis = plt.subplots(figsize=(6, 4))
    if timing:
        axis.hist(timing, bins=min(20, max(4, len(timing))), histtype="step")
    axis.set(
        xlabel="CFD50 - toy-MIP t0 (ns)",
        ylabel="Events",
        title=f"Simulated time spread: N={len(timing)}; t0 = 0",
    )
    fig.tight_layout()
    fig.savefig(output / "timing_cfd50.png", dpi=160)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run", type=Path, required=True, help="Completed Signal run directory"
    )
    parser.add_argument("--out", type=Path, help="Defaults to <run>/analysis/pixel")
    parser.add_argument(
        "--threshold-mv",
        type=float,
        help="Offline threshold, at least the saved simulation threshold",
    )
    parser.add_argument(
        "--z-ref-um",
        type=float,
        default=250.0,
        help="Truth plane in um (default: 250 for the 500 um Diamond-Pixel sensor)",
    )
    parser.add_argument("--nx", type=int, default=3, help="Pixel count along x")
    parser.add_argument("--ny", type=int, default=3, help="Pixel count along y")
    parser.add_argument("--pitch-x-um", type=float, default=1500.0)
    parser.add_argument("--pitch-y-um", type=float, default=1500.0)
    parser.add_argument(
        "--plots",
        action="store_true",
        help="Write PNG diagnostic plots; needs matplotlib",
    )
    args = parser.parse_args()
    run = args.run.resolve()
    record = json.loads((run / "run.json").read_text(encoding="utf-8"))
    source = next(
        item["values"] for item in record["components"] if item["kind"] == "Source"
    )
    afe = next(item["values"] for item in record["components"] if item["kind"] == "AFE")
    if source["kind"] != "toy_mip":
        raise ValueError(
            "This diagnostic requires straight toy_mip tracks with creation t0 = 0 s"
        )
    # Offline analysis intentionally does not load the current device JSON.
    # Geometry is supplied explicitly so later defect/trapping edits cannot
    # invalidate completed ROOT waveform runs.
    layout = PixelLayout(args.nx, args.ny, args.pitch_x_um, args.pitch_y_um)
    if layout.nx <= 0 or layout.ny <= 0:
        raise ValueError("Pixel counts must be positive")
    if layout.pitch_x_um <= 0 or layout.pitch_y_um <= 0:
        raise ValueError("Pixel pitches must be positive")
    simulation_threshold = float(afe["threshold"])
    threshold = (
        args.threshold_mv if args.threshold_mv is not None else simulation_threshold
    )
    if not math.isfinite(threshold) or threshold < max(0.0, simulation_threshold):
        raise ValueError(
            "Offline threshold cannot restore pre-cut waveforms; use a threshold at least as high as simulation"
        )
    z_ref = float(args.z_ref_um)
    if not math.isfinite(z_ref):
        raise ValueError("Reference z must be finite")
    rows = [
        analyze_event(event, layout, threshold, z_ref)
        for event in read_events(run, layout.nx * layout.ny)
    ]
    if not rows:
        raise ValueError("No waveform events to analyze")
    event_keys = {(row["root_file"], row["event"]) for row in rows}
    if len(event_keys) != len(rows):
        raise ValueError("Duplicate event IDs within a ROOT file")
    report = summarize(rows)
    notices = [
        "Ideal raw spatial reconstruction uses signed integrated sensor current without readout noise.",
        "Thresholded spatial reconstruction uses only pixels whose saved amplified peak exceeds threshold.",
        "Neighbor bipolar transients are not converted to positive collected charge by absolute-value integration.",
        "Truth is the straight track at z_ref, not a particle packet midpoint.",
        "CFD50 is relative to toy-MIP creation t0=0; results depend on this simulated frontend.",
        "Residual RMS includes bias; sigma_sample is centered sample standard deviation. No Gaussian fit is used.",
        "Sampling step is not itself timing accuracy; any precision claim requires a time-step convergence study.",
    ]
    if len(rows) < 1000:
        notices.append(
            "Low event count: diagnostic only; do not quote a final detector resolution."
        )
    if afe.get("noise_rms", 0) == 0 and not afe.get("noise_spectrum"):
        notices.append(
            "Frontend noise is disabled: timing spread excludes electronics jitter."
        )
    if report["stored_waveforms_all_zero"]:
        notices.append(
            "Some stored amplified waveforms are all zero; offline analysis cannot recover signals cut during simulation."
        )
    report.update(
        {
            "run": str(run),
            "source": source,
            "frontend": afe,
            "threshold_mv": threshold,
            "z_ref_um": z_ref,
            "pixel_grid": [layout.nx, layout.ny],
            "pixel_pitch_um": [layout.pitch_x_um, layout.pitch_y_um],
            "device_json_used_for_analysis": False,
            "ideal_binary_uniform_full_pixel_reference_um": [
                layout.pitch_x_um / math.sqrt(12),
                layout.pitch_y_um / math.sqrt(12),
            ],
            "notices": notices,
        }
    )
    output = args.out.resolve() if args.out is not None else run / "analysis" / "pixel"
    output.mkdir(parents=True, exist_ok=True)
    with (output / "event_metrics.csv").open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (output / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    if args.plots:
        draw_diagnostics(rows, output)
    print(json.dumps(report, indent=2, allow_nan=False))
    print(f"Output: {output}")


if __name__ == "__main__":
    main()
