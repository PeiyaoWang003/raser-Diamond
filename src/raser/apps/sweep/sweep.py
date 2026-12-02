# raser/apps/xray/sweep.py
import json
import os
import time
from functools import partial
from concurrent.futures import ProcessPoolExecutor, as_completed
import re
from pathlib import Path
from raser.supports.output import output

def run_sweep(args_tuple, kwargs, sweep_parameter):
    from raser.apps.signal import gen_signal_scan

    parameter_value, i = args_tuple
    kwargs['job'] = i
    # 可在此更新 g4_json 或其它配置文件
    # 调用信号生成（需确保 gen_signal_sweep.main 接受 kwargs）
    gen_signal_scan.main(kwargs)

def run_simulation(g4_json, kwargs):
    folder_path = kwargs['folder_path']
    scan_number = kwargs['scan_number']
    sweep_parameter = kwargs['sweep_parameter']
    sweep_range = kwargs['sweep_range']
    sweep_step = kwargs['sweep_step']
    sweep_number = kwargs['sweep_number']
    max_processes = min(scan_number, os.cpu_count() or 4)

    for number in range(sweep_number):
        parameter_value = sweep_range[0] + number * sweep_step
        subfolder_name = f"{sweep_parameter}_{parameter_value}"
        subfolder_path = os.path.join(folder_path, subfolder_name)
        os.makedirs(subfolder_path, exist_ok=True)
        kwargs['subfolder_path'] = subfolder_path

        # 更新 g4_json（或其他配置）
        with open(g4_json, 'r') as f:
            dict_data = json.load(f)
        dict_data[sweep_parameter] = parameter_value
        with open(g4_json, 'w') as f:
            json.dump(dict_data, f, indent=4)

        args = [(parameter_value, i) for i in range(scan_number)]
        func = partial(run_sweep, kwargs=kwargs, sweep_parameter=sweep_parameter)
        with ProcessPoolExecutor(max_workers=max_processes) as executor:
            futures = [executor.submit(func, arg) for arg in args]
            for future in as_completed(futures):
                try:
                    future.result()
                except Exception as e:
                    print(f"任务失败: {e}")

def extract_number(path):
    name = Path(path).name
    match = re.search(r'\d+\.?\d*', name)
    return float(match.group()) if match else 0

def energy_resolution_calculation(kwargs):
    """Analyze timestamp-angle ROOT runs below the detector ``signal`` path.

    The folders produced by the signal jobs have names such as
    ``2026_1026_113539_027647-0`` and contain ``batch/*.root``.  The old
    implementation looked for a non-existent ``.core`` module and assumed a
    sweep-parameter directory layout, so it could not reliably analyze these
    runs.
    """
    import json
    from datetime import datetime

    from raser.supports.paths import work_root
    from .energy_resolution import analyze_signal_run, discover_signal_runs

    explicit = kwargs.get("subfolder_path")
    if explicit:
        signal_root = Path(explicit).expanduser()
    elif kwargs.get("signal_root"):
        # ``signal_root`` is already a complete path, including custom
        # directories such as ``signal/energy-resolution-new``.  Do not
        # append ``<detector>/signal`` to it.
        signal_root = Path(kwargs["signal_root"]).expanduser()
    else:
        signal_root = Path(work_root()) / kwargs["det_name"] / "signal"

    runs = discover_signal_runs(signal_root)
    print(f"Signal analysis root: {signal_root}")
    print(f"Signal runs discovered: {len(runs)}")
    analysis_root = Path(
        kwargs.get("analysis_path")
        or signal_root / ("energy_resolution_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    )
    kwargs["analysis_path"] = str(analysis_root)
    analysis_root.mkdir(parents=True, exist_ok=True)

    sweep_list = []
    energy_resolution_list = []
    summary = []
    peak_window_percent = float(kwargs.get("peak_window_percent", 5.0))
    if not 0.0 < peak_window_percent < 100.0:
        raise ValueError("peak_window_percent must be between 0 and 100")
    for angle, run_path in runs:
        result = analyze_signal_run(
            run_path,
            angle_deg=angle,
            electrode_index=int(kwargs.get("electrode", 0)),
            peak_window_fraction=peak_window_percent / 100.0,
            output_root=analysis_root,
        )
        details = result.stats
        sweep_list.append(float(angle))
        energy_resolution_list.append(float(details["core_resolution"]))
        summary.append(
            {
                "angle_deg": float(angle),
                "run_path": str(run_path),
                "events_total": details["events_total"],
                "events_core": details["events_core"],
                "raw_mean": details["raw_mean"],
                "raw_sigma": details["raw_sigma"],
                "raw_resolution": details["raw_resolution"],
                "core_mean": details["core_mean"],
                "core_sigma": details["core_sigma"],
                "core_resolution": details["core_resolution"],
                "core_fraction": details["core_fraction"],
                "events_window": details["events_window"],
                "window_fraction": details["window_fraction"],
                "window_center": details["window_center"],
                "window_lower": details["window_lower"],
                "window_upper": details["window_upper"],
                "window_percent": details["window_percent"],
                "window_mean": details["window_mean"],
                "window_sigma": details["window_sigma"],
                "window_resolution": details["window_resolution"],
                "mean_track_angle_deg": result.mean_track_angle_deg,
                "edep_relative_std": result.edep_relative_std,
            }
        )
        print(
            f"angle={angle:g} deg, events={details['events_total']}, "
            f"raw={details['raw_resolution']:.6%}, "
            f"core={details['core_resolution']:.6%}, "
            f"window±{details['window_percent']:.1f}%="
            f"{details['window_resolution']:.6%}, "
            f"track={result.mean_track_angle_deg}"
        )

    (analysis_root / "energy_resolution_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    with (analysis_root / "energy_resolution_summary.csv").open("w", encoding="utf-8") as stream:
        stream.write(
            "angle_deg,events_total,events_core,raw_resolution,core_resolution,"
            "raw_sigma,core_sigma,core_fraction,events_window,window_fraction,"
            "window_center,window_lower,window_upper,window_percent,window_mean,"
            "window_sigma,window_resolution,mean_track_angle_deg,edep_relative_std,run_path\n"
        )
        for row in summary:
            stream.write(
                ",".join(
                    str(row.get(key, ""))
                    for key in (
                        "angle_deg",
                        "events_total",
                        "events_core",
                        "raw_resolution",
                        "core_resolution",
                        "raw_sigma",
                        "core_sigma",
                        "core_fraction",
                        "events_window",
                        "window_fraction",
                        "window_center",
                        "window_lower",
                        "window_upper",
                        "window_percent",
                        "window_mean",
                        "window_sigma",
                        "window_resolution",
                        "mean_track_angle_deg",
                        "edep_relative_std",
                        "run_path",
                    )
                )
                + "\n"
            )

    return sweep_list, energy_resolution_list
