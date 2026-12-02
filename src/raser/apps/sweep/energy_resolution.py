"""Energy-resolution analysis for signal ROOT runs.

Signal jobs are stored as::

    work/<detector>/signal/<timestamp>-<angle>/batch/*.root

The reader keeps the historical waveform-peak estimator, but also records a
robust central-core estimate and event diagnostics.  This makes a long tail
at one angle visible instead of hiding it in a single number.
"""

from __future__ import annotations

import json
import math
import os
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import ROOT
from scipy import stats

ROOT.gROOT.SetBatch(True)

_ANGLE_RE = re.compile(r"-(?P<angle>[+-]?\d+(?:\.\d+)?)$")
_ANGLE_PAIR_RE = re.compile(
    r"^(?P<angle>[+-]?\d+(?:\.\d+)?)-\d+$"
)
_ANGLE_ONLY_RE = re.compile(
    r"^(?P<angle>[+-]?\d+(?:\.\d+)?)(?:deg|degree|°)?$",
    re.IGNORECASE,
)


def _root_files(path: str | Path) -> list[Path]:
    """Return ROOT files for a run, batch directory, or single ROOT file."""
    candidate = Path(path).expanduser()
    if candidate.is_file():
        return [candidate] if candidate.suffix.lower() == ".root" else []

    if candidate.name == "batch":
        batch = candidate
    elif (candidate / "batch").is_dir():
        batch = candidate / "batch"
    else:
        batch = candidate

    if not batch.is_dir():
        # Some copied datasets omit the historical ``batch`` directory.
        # Fall back to ROOT files anywhere below the run directory.
        if not candidate.is_dir():
            return []
        return sorted(
            item
            for item in candidate.rglob("*")
            if item.is_file() and item.suffix.lower() == ".root"
        )
    return sorted(item for item in batch.rglob("*") if item.is_file() and item.suffix.lower() == ".root")


def _histogram_values(hist) -> np.ndarray:
    """Copy a ROOT TH1 into NumPy before the ROOT file is closed."""
    bins = int(hist.GetNbinsX())
    if bins <= 0:
        return np.empty(0, dtype=np.float64)
    return np.fromiter(
        (float(hist.GetBinContent(index)) for index in range(1, bins + 1)),
        dtype=np.float64,
        count=bins,
    )


def _vector_branch(tree, name: str, entries: int) -> np.ndarray:
    values = np.full((entries, 3), np.nan, dtype=np.float64)
    if tree.GetBranch(name) is None:
        return values
    for index in range(entries):
        tree.GetEntry(index)
        vector = getattr(tree, name, None)
        if vector is None:
            continue
        try:
            values[index] = [float(vector[item]) for item in range(3)]
        except (IndexError, TypeError, ValueError):
            continue
    return values


def _read_root_file(
    file_path: str | Path,
    electrode_index: int = 0,
) -> dict[str, np.ndarray] | None:
    """Read one signal ROOT file and return waveform plus event metadata."""
    file_path = Path(file_path)
    root_file = ROOT.TFile.Open(str(file_path))
    if root_file is None or root_file.IsZombie():
        print(f"Warning: could not open {file_path}")
        return None

    try:
        tree = root_file.Get("tree")
        if tree is None:
            print(f"Warning: tree not found in {file_path}")
            return None

        branch_name = f"amplified_waveform_{int(electrode_index)}"
        if tree.GetBranch(branch_name) is None:
            print(f"Warning: branch {branch_name} not found in {file_path}")
            return None

        entries = int(tree.GetEntries())
        if entries <= 0:
            print(f"Warning: no events in {file_path}")
            return None

        tree.GetEntry(0)
        first_hist = getattr(tree, branch_name, None)
        if first_hist is None:
            print(f"Warning: invalid histogram {branch_name} in {file_path}")
            return None
        bins = int(first_hist.GetNbinsX())
        if bins <= 0:
            print(f"Warning: histogram {branch_name} has no bins in {file_path}")
            return None

        print(f"Reading {entries} events from {file_path}")
        waveforms = np.empty((entries, bins), dtype=np.float64)
        e_dep = np.full(entries, np.nan, dtype=np.float64)

        has_e_dep = tree.GetBranch("e_dep") is not None
        for index in range(entries):
            tree.GetEntry(index)
            hist = getattr(tree, branch_name, None)
            if hist is None:
                waveforms[index] = np.nan
            else:
                values = _histogram_values(hist)
                waveforms[index] = values if values.size == bins else np.nan
            if has_e_dep:
                try:
                    e_dep[index] = float(getattr(tree, "e_dep"))
                except (TypeError, ValueError):
                    pass

        return {
            "waveforms": waveforms,
            "e_dep": e_dep,
            "par_in": _vector_branch(tree, "par_in", entries),
            "par_out": _vector_branch(tree, "par_out", entries),
        }
    finally:
        root_file.Close()


def read_run_events(
    event_folder_path: str | Path,
    electrode_index: int = 0,
) -> dict[str, np.ndarray]:
    """Read all ROOT files in one signal run and concatenate their events."""
    files = _root_files(event_folder_path)
    if not files:
        raise FileNotFoundError(f"No ROOT files found under {event_folder_path}")

    chunks: list[dict[str, np.ndarray]] = []
    for file_path in files:
        chunk = _read_root_file(file_path, electrode_index)
        if chunk is not None:
            chunks.append(chunk)
            print(
                f"Read {len(chunk['waveforms'])} events from {file_path.name}, "
                f"waveform length: {chunk['waveforms'].shape[1]}"
            )

    if not chunks:
        raise ValueError(f"No readable ROOT events found under {event_folder_path}")

    lengths = {chunk["waveforms"].shape[1] for chunk in chunks}
    if len(lengths) != 1:
        raise ValueError(f"Inconsistent waveform lengths: {sorted(lengths)}")

    result = {
        key: np.concatenate([chunk[key] for chunk in chunks], axis=0)
        for key in ("waveforms", "e_dep", "par_in", "par_out")
    }
    print(
        f"Total events read: {len(result['waveforms'])}, "
        f"waveform length: {result['waveforms'].shape[1]}"
    )
    return result


def read_events(event_folder_path: str | Path, electrode_index: int = 0) -> np.ndarray:
    """Backward-compatible waveform-only reader."""
    return read_run_events(event_folder_path, electrode_index)["waveforms"]


def _parse_angle(path: Path) -> float | None:
    # The persisted run record is authoritative.  A directory name can have
    # additional numeric suffixes (for example ``60-1``), in which case a
    # simple ``-<number>`` match would report the job number as the angle.
    run_record = path / "run.json"
    if run_record.is_file():
        try:
            value = json.loads(run_record.read_text(encoding="utf-8")).get("angle_deg")
            return None if value is None else float(value)
        except (OSError, TypeError, ValueError, json.JSONDecodeError):
            pass
    # Support compact folders such as ``60-1`` (angle 60, run 1),
    # ``60deg`` and ``60`` when no run.json is available.
    match = _ANGLE_PAIR_RE.fullmatch(path.name)
    if match:
        return float(match.group("angle"))
    match = _ANGLE_ONLY_RE.fullmatch(path.name)
    if match:
        return float(match.group("angle"))
    match = _ANGLE_RE.search(path.name)
    if match:
        return float(match.group("angle"))
    return None


def discover_signal_runs(signal_root: str | Path) -> list[tuple[float, Path]]:
    root = Path(signal_root).expanduser()

    if not root.is_dir():
        raise FileNotFoundError(f"Signal directory not found: {root}")

    runs = []

    for run_dir in sorted(root.iterdir()):
        if not run_dir.is_dir():
            continue

        batch_dir = run_dir / "batch"
        if not batch_dir.is_dir():
            continue

        root_files = sorted(
            file for file in batch_dir.iterdir()
            if file.is_file() and file.suffix.lower() == ".root"
        )

        if not root_files:
            continue

        match = re.search(
            r"-(?P<angle>[+-]?\d+(?:\.\d+)?)$",
            run_dir.name
        )

        if match is None:
            print(f"Warning: cannot parse angle from {run_dir.name}")
            continue

        angle = float(match.group("angle"))
        runs.append((angle, run_dir))

    runs.sort(key=lambda item: item[0])

    if not runs:
        raise FileNotFoundError(
            f"No timestamp-angle signal runs found under {root}"
        )

    print(f"Signal analysis root: {root}")
    print(f"Signal runs discovered: {len(runs)}")

    for angle, path in runs:
        print(f"  angle={angle:g} deg: {path}")

    return runs

def _baseline_correct(waveforms: np.ndarray) -> np.ndarray:
    waveforms = np.asarray(waveforms, dtype=np.float64)
    if waveforms.ndim != 2 or waveforms.shape[1] == 0:
        raise ValueError(f"Expected a 2-D waveform array, got {waveforms.shape}")
    baseline_bins = max(1, min(waveforms.shape[1] // 10, 200))
    baseline = np.nanmedian(waveforms[:, :baseline_bins], axis=1, keepdims=True)
    return waveforms - baseline


def waveform_peaks(waveforms: np.ndarray) -> np.ndarray:
    """Return baseline-corrected positive waveform peaks."""
    return np.nanmax(_baseline_correct(waveforms), axis=1)


def _resolution(values: np.ndarray) -> tuple[float, float, float]:
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size < 2:
        return math.nan, math.nan, math.nan
    mean = float(np.mean(values))
    sigma = float(np.std(values))
    if mean == 0.0:
        return mean, sigma, math.nan
    return mean, sigma, float(2.0 * np.sqrt(2.0 * np.log(2.0)) * sigma / abs(mean))


def energy_resolution_stats(
    peaks: np.ndarray,
    *,
    peak_window_fraction: float = 0.05,
) -> dict[str, Any]:
    """Calculate raw, MAD-core and central +/- percentage resolutions."""
    values = np.asarray(peaks, dtype=np.float64)
    values = values[np.isfinite(values) & (values > 0.0)]
    if values.size < 2:
        raise ValueError("At least two positive finite waveform peaks are required")
    if not 0.0 < float(peak_window_fraction) < 1.0:
        raise ValueError("peak_window_fraction must be between 0 and 1")

    raw_mean, raw_sigma, raw_resolution = _resolution(values)
    median = float(np.median(values))
    mad_sigma = float(1.4826 * np.median(np.abs(values - median)))
    if mad_sigma > 0.0 and math.isfinite(mad_sigma):
        core_mask = np.abs(values - median) <= 5.0 * mad_sigma
    else:
        core_mask = np.ones(values.size, dtype=bool)
    core = values[core_mask]
    core_mean, core_sigma, core_resolution = _resolution(core)

    window_center = median
    window_lower = window_center * (1.0 - float(peak_window_fraction))
    window_upper = window_center * (1.0 + float(peak_window_fraction))
    window_mask = (values >= window_lower) & (values <= window_upper)
    window = values[window_mask]
    window_mean, window_sigma, window_resolution = _resolution(window)

    return {
        "events_total": int(values.size),
        "events_core": int(core.size),
        "core_fraction": float(core.size / values.size),
        "raw_mean": raw_mean,
        "raw_sigma": raw_sigma,
        "raw_resolution": raw_resolution,
        "core_mean": core_mean,
        "core_sigma": core_sigma,
        "core_resolution": core_resolution,
        "events_window": int(window.size),
        "window_fraction": float(window.size / values.size),
        "window_center": window_center,
        "window_lower": float(window_lower),
        "window_upper": float(window_upper),
        "window_percent": 100.0 * float(peak_window_fraction),
        "window_mean": window_mean,
        "window_sigma": window_sigma,
        "window_resolution": window_resolution,
        "median": median,
        "mad_sigma": mad_sigma,
        "min": float(np.min(values)),
        "max": float(np.max(values)),
    }


def compute_energy_resolution(
    waveforms: np.ndarray,
    my_d=None,
    fit_output_path: str | Path | None = None,
    *,
    return_details: bool = False,
):
    """Compute raw FWHM/mean and optionally write diagnostic output."""
    print("Computing energy resolution...")
    peaks = waveform_peaks(waveforms)
    details = energy_resolution_stats(peaks)
    print(f"{waveforms.shape}")
    print(
        "Raw: N=%d, mean=%.6g, sigma=%.6g, resolution=%.4f%%; "
        "MAD core: N=%d, sigma=%.6g, resolution=%.4f%%; "
        "±%.1f%% window: N=%d, sigma=%.6g, resolution=%.4f%%"
        % (
            details["events_total"],
            details["raw_mean"],
            details["raw_sigma"],
            100.0 * details["raw_resolution"],
            details["events_core"],
            details["core_sigma"],
            100.0 * details["core_resolution"],
            details["window_percent"],
            details["events_window"],
            details["window_sigma"],
            100.0 * details["window_resolution"],
        )
    )

    if fit_output_path is None and my_d is not None and not getattr(my_d, "sweep", None):
        work_path = os.environ.get("RASER_WORK_PATH")
        if work_path:
            fit_output_path = (
                Path(work_path)
                / getattr(my_d, "det_name", "detector")
                / time.strftime("%Y_%m%d_%H%M%S")
            )

    if fit_output_path is not None:
        output_path = Path(fit_output_path)
        output_path.mkdir(parents=True, exist_ok=True)
        draw_fit_curve(peaks, output_path, details)
        (output_path / "energy_resolution.json").write_text(
            json.dumps(details, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        (output_path / "energy_resolution.txt").write_text(
            f"Raw energy resolution: {details['raw_resolution']:.8%}\n"
            f"Core energy resolution: {details['core_resolution']:.8%}\n"
            f"±{details['window_percent']:.1f}% window energy resolution: "
            f"{details['window_resolution']:.8%}\n"
            f"Events: {details['events_total']}\n"
            f"Core events: {details['events_core']}\n",
            encoding="utf-8",
        )

    return details if return_details else float(details["raw_resolution"])


def draw_fit_curve(
    peaks: np.ndarray,
    path: str | Path,
    details: dict[str, Any] | None = None,
    bins: int = 80,
) -> None:
    """Draw comparable raw/core histograms with a data-derived x range."""
    values = np.asarray(peaks, dtype=np.float64)
    values = values[np.isfinite(values) & (values > 0.0)]
    if details is None:
        details = energy_resolution_stats(values)

    lo, hi = np.quantile(values, [0.001, 0.999])
    span = max(float(hi - lo), 10.0 * np.finfo(float).eps)
    margin = max(0.05 * span, 3.0 * details["raw_sigma"])
    x_min = float(lo - margin)
    x_max = float(hi + margin)
    x = np.linspace(x_min, x_max, 500)

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(
        values,
        bins=bins,
        range=(x_min, x_max),
        density=False,
        alpha=0.6,
        color="steelblue",
        edgecolor="black",
        linewidth=0.4,
        label="peaks",
    )
    ax.set_xlabel("baseline-corrected waveform peak")
    ax.set_ylabel("counts")
    ax.grid(alpha=0.3)

    ax2 = ax.twinx()
    ax2.plot(
        x,
        stats.norm.pdf(x, details["raw_mean"], details["raw_sigma"]),
        "r-",
        lw=2.0,
        label=f"raw N({details['raw_mean']:.3f}, {details['raw_sigma']:.3f}^2)",
    )
    if details["core_sigma"] > 0.0:
        ax2.plot(
            x,
            stats.norm.pdf(x, details["core_mean"], details["core_sigma"]),
            "g--",
            lw=1.8,
            label=f"MAD core N({details['core_mean']:.3f}, {details['core_sigma']:.3f}^2)",
        )
    if details["window_sigma"] > 0.0:
        ax2.plot(
            x,
            stats.norm.pdf(x, details["window_mean"], details["window_sigma"]),
            "b-.",
            lw=1.8,
            label=(
                f"±{details['window_percent']:.1f}% window N("
                f"{details['window_mean']:.3f}, {details['window_sigma']:.3f}^2)"
            ),
        )
    ax2.set_ylabel("probability density")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="best")
    ax.set_title("Energy-resolution diagnostic")
    fig.tight_layout()
    fig.savefig(Path(path) / "fit_curve.pdf")
    plt.close(fig)


@dataclass(frozen=True)
class SignalRunResult:
    angle_deg: float
    run_path: Path
    stats: dict[str, Any]
    mean_track_angle_deg: float | None
    edep_relative_std: float | None


def analyze_signal_run(
    run_path: str | Path,
    *,
    angle_deg: float | None = None,
    electrode_index: int = 0,
    peak_window_fraction: float = 0.05,
    output_root: str | Path | None = None,
) -> SignalRunResult:
    """Analyze one timestamp-angle signal run and write diagnostics."""
    run_path = Path(run_path)
    if angle_deg is None:
        angle_deg = _parse_angle(run_path)
    if angle_deg is None:
        raise ValueError(f"Cannot determine angle for {run_path}")

    data = read_run_events(run_path, electrode_index)
    peaks = waveform_peaks(data["waveforms"])
    stats_result = energy_resolution_stats(
        peaks,
        peak_window_fraction=peak_window_fraction,
    )

    track_angles = []
    for pin, pout in zip(data["par_in"], data["par_out"]):
        if not (np.all(np.isfinite(pin)) and np.all(np.isfinite(pout))):
            continue
        delta = pout - pin
        track_angles.append(
            math.degrees(math.atan2(math.hypot(delta[0], delta[1]), abs(delta[2])))
        )
    mean_track_angle = float(np.mean(track_angles)) if track_angles else None

    finite_edep = data["e_dep"][np.isfinite(data["e_dep"]) & (data["e_dep"] > 0.0)]
    edep_relative_std = (
        float(np.std(finite_edep) / abs(np.mean(finite_edep)))
        if finite_edep.size > 1 and np.mean(finite_edep) != 0.0
        else None
    )

    if output_root is not None:
        output_path = Path(output_root) / f"{angle_deg:g}deg"
        output_path.mkdir(parents=True, exist_ok=True)
        draw_fit_curve(peaks, output_path, stats_result)
        stats_result = dict(stats_result)
        stats_result.update(
            {
                "angle_deg": float(angle_deg),
                "mean_track_angle_deg": mean_track_angle,
                "edep_relative_std": edep_relative_std,
                "run_path": str(run_path),
            }
        )
        (output_path / "run_diagnostics.json").write_text(
            json.dumps(stats_result, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        (output_path / "energy_resolution.txt").write_text(
            f"Raw energy resolution: {stats_result['raw_resolution']:.8%}\n"
            f"Core energy resolution: {stats_result['core_resolution']:.8%}\n"
            f"±{stats_result['window_percent']:.1f}% window energy resolution: "
            f"{stats_result['window_resolution']:.8%}\n"
            f"Events: {stats_result['events_total']}\n"
            f"Core events: {stats_result['events_core']}\n",
            encoding="utf-8",
        )

    return SignalRunResult(
        float(angle_deg), run_path, stats_result, mean_track_angle, edep_relative_std
    )
