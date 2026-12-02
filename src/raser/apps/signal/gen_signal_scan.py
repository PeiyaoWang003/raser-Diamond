#!/usr/bin/env python3
# -*- encoding: utf-8 -*-
'''
@Description: The main program of Raser induced current simulation      
@Date       : 2024/09/26 15:11:20
@Author     : Yuhang Tan, Chenxi Fu
@version    : 2.0
'''
import sys
import os
import csv
from array import array
import subprocess
import json
import random

import ROOT
ROOT.gROOT.SetBatch(True)

from raser.apps._planning import execution_seed

ELECTRON_CHARGE_C = 1.60217733e-19

from raser.core.device import build_device as bdv
from raser.core.field import devsim_field as devfield
from raser.core.current import cal_current as ccrt
from raser.core.frontend.legacy_readout import Amplifier
from raser.core.metrics import waveform_stats
from raser.supports.output import create_path
from raser.supports.paths import component_path
from raser.supports.paths import optional_component_path
from .runtime import apply_signal_plan
from .draw_save import draw_drift_path
from .runtime import build_current, build_interaction, is_toy_mip_source


CAPTURE_FIELDS = (
    "event", "carrier_type", "carrier_index", "step",
    "x_um", "y_um", "z_um", "weight", "mode",
)


def _capture_csv_path(output_path, instance_number):
    return os.path.join(output_path, "capture_positions_%s.csv" % instance_number)


def _capture_writer(output_path, instance_number):
    path = _capture_csv_path(output_path, instance_number)
    stream = open(path, "w", newline="", encoding="utf-8")
    writer = csv.DictWriter(stream, fieldnames=CAPTURE_FIELDS)
    writer.writeheader()
    return stream, writer


def _write_capture_records(writer, event, my_current):
    for system in (
        getattr(my_current, "electron_system", None),
        getattr(my_current, "hole_system", None),
    ):
        if system is None:
            continue
        for record in getattr(system, "capture_records", ()):
            row = {name: record.get(name, "") for name in CAPTURE_FIELDS}
            row["event"] = int(event)
            writer.writerow(row)


def _copy_histogram(target, source):
    target_axis = target.GetXaxis()
    source_axis = source.GetXaxis()
    same_axis = (
        target.GetNbinsX() == source.GetNbinsX()
        and target_axis.GetXmin() == source_axis.GetXmin()
        and target_axis.GetXmax() == source_axis.GetXmax()
    )
    if not same_axis:
        raise ValueError(
            f"Cannot copy histogram {source.GetName()} to {target.GetName()}: "
            "binning differs"
        )
    target.Reset()
    for bin_idx in range(1, source.GetNbinsX() + 1):
        target.SetBinContent(bin_idx, source.GetBinContent(bin_idx))


def _current_axis(my_d):
    dimension = 1 if my_d.is_plugin() else my_d.dimension
    time_bin = ccrt.t_bin[dimension]
    time_start = ccrt.t_start[dimension]
    time_end = ccrt.t_end[dimension]
    n_bins = int((time_end + ccrt.t_tol - time_start) / time_bin)
    return n_bins, time_start, time_end


def _event_stats_file_path(output_path, instance_number):
    return os.path.join(output_path, "stats_%s.root"%(instance_number))


def _hist_abs_max(hist):
    max_value = 0.0
    for bin_idx in range(1, hist.GetNbinsX() + 1):
        max_value = max(max_value, abs(hist.GetBinContent(bin_idx)))
    return max_value


def _hist_abs_integral(hist, t_bin):
    charge = 0.0
    for bin_idx in range(1, hist.GetNbinsX() + 1):
        charge += abs(hist.GetBinContent(bin_idx)) * t_bin
    return charge


def _daq_thresholds(my_d):
    with open(component_path("adc", my_d.daq + ".json")) as f_in:
        daq_dict = json.load(f_in)
    return daq_dict["threshold"], daq_dict["amplitude_threshold"]


def _nan_number(value):
    if value is None:
        return float("nan")
    return value


def _amplified_metrics(ele_current, my_d, threshold, amplitude_threshold):
    amplitudes = []
    charges = []
    toas = []
    tots = []
    cfd50s = []
    row = {}
    for i in range(my_d.read_ele_num):
        amplified_current = ele_current.amplified_currents[i]
        amplitude, peak_bin = waveform_stats.get_amplitude(amplified_current)
        if amplitude < threshold:
            amplitude = 0
            charge = 0
            toa = None
            tot = 0
            cfd50 = None
        else:
            charge = waveform_stats.get_charge(amplified_current)
            toa = waveform_stats.get_ToA(amplified_current, threshold, peak_bin)
            tot = waveform_stats.get_ToT(amplified_current, threshold, peak_bin)
            cfd50 = waveform_stats.get_CFD50(
                amplified_current,
                waveform_stats.CFD,
                peak_bin,
            )
        amplitudes.append(amplitude)
        charges.append(charge)
        toas.append(toa)
        tots.append(tot)
        cfd50s.append(cfd50)
        row["amplified_amplitude_%s"%(i)] = amplitude
        row["amplified_charge_%s"%(i)] = charge
        row["amplified_ToA_%s"%(i)] = _nan_number(toa)
        row["amplified_ToT_%s"%(i)] = tot
        row["amplified_CFD50_%s"%(i)] = _nan_number(cfd50)

    if max(amplitudes) < amplitude_threshold:
        row["amplified_amplitude"] = float("nan")
        row["amplified_charge"] = float("nan")
        row["amplified_ToA"] = float("nan")
        row["amplified_ToT"] = float("nan")
        row["amplified_CFD50"] = float("nan")
    elif my_d.read_ele_num == 1:
        row["amplified_amplitude"] = amplitudes[0]
        row["amplified_charge"] = charges[0]
        row["amplified_ToA"] = _nan_number(toas[0])
        row["amplified_ToT"] = tots[0]
        row["amplified_CFD50"] = _nan_number(cfd50s[0])
    else:
        row["amplified_amplitude"] = _nan_number(
            waveform_stats.get_total_amp(amplitudes, amplitude_threshold)
        )
        row["amplified_charge"] = _nan_number(waveform_stats.get_total_amp(charges, 0.0))
        row["amplified_ToA"] = _nan_number(waveform_stats.get_conjoined_time(toas))
        row["amplified_ToT"] = _nan_number(waveform_stats.get_total_amp(tots, 10e-9))
        row["amplified_CFD50"] = _nan_number(
            waveform_stats.get_conjoined_time(cfd50s)
        )
    return row


def _write_cce_event_stats(
    my_d,
    my_f,
    my_g4,
    total_events,
    instance_number,
    g4_seed,
    output_path,
):
    start_n = instance_number * total_events
    end_n = (instance_number + 1) * total_events
    # 防止每个事件创建的 TH1F 自动挂到输出 TFile，
    # 避免 charge+1、charge-1、charge1 重名和 double free
    ROOT.TH1.AddDirectory(False)
    fieldnames = [
        "event",
        "e_dep",
        "par_in_x",
        "par_in_y",
        "par_in_z",
        "par_out_x",
        "par_out_y",
        "par_out_z",
        "source_incidence_angle_deg",
        "particle_count",
        "particle_sum_e_dep",
        "particle_closure_error",
        "voltage",
        "irradiation_flux",
        "generated_pairs",
        "generated_charge",
        "cce",
        "amplified_amplitude",
        "amplified_charge",
        "amplified_ToA",
        "amplified_ToT",
        "amplified_CFD50",
    ]
    for i in range(my_d.read_ele_num):
        fieldnames.append("induced_charge_%s"%(i))
        fieldnames.append("current_peak_%s"%(i))
        fieldnames.append("amplified_amplitude_%s"%(i))
        fieldnames.append("amplified_charge_%s"%(i))
        fieldnames.append("amplified_ToA_%s"%(i))
        fieldnames.append("amplified_ToT_%s"%(i))
        fieldnames.append("amplified_CFD50_%s"%(i))

    effective_number = 0
    sum_cce = 0.0
    threshold, amplitude_threshold = _daq_thresholds(my_d)
    file_path = _event_stats_file_path(output_path, instance_number)
    root_file = ROOT.TFile(file_path, "RECREATE")
    event_tree = ROOT.TTree("events", "CCE scalar event statistics")
    branches = {name: array("d", [0.0]) for name in fieldnames}
    for name, value in branches.items():
        event_tree.Branch(name, value, "%s/D"%(name))

    particle_tree = ROOT.TTree(
        "particle_edep", "Per-track energy-deposition statistics"
    )
    particle_event = array("i", [0])
    particle_track = array("i", [0])
    particle_parent = array("i", [0])
    particle_steps = array("i", [0])
    particle_e_dep = array("d", [0.0])
    particle_eh_pairs = array("d", [0.0])
    particle_angle = array("d", [float(
        getattr(my_d, "g4_config", {}).get(
            "source_incidence_angle_deg", float("nan")
        )
    )])
    for name, value, leaf in (
        ("event", particle_event, "event/I"),
        ("track_id", particle_track, "track_id/I"),
        ("parent_id", particle_parent, "parent_id/I"),
        ("steps", particle_steps, "steps/I"),
        ("e_dep_MeV", particle_e_dep, "e_dep_MeV/D"),
        ("eh_pairs", particle_eh_pairs, "eh_pairs/D"),
        ("source_incidence_angle_deg", particle_angle,
         "source_incidence_angle_deg/D"),
    ):
        particle_tree.Branch(name, value, leaf)

    for event in range(start_n,end_n):
        print("run events number:%s"%(event))
        batch = event - start_n
        if not is_toy_mip_source(my_g4) and len(my_g4.p_steps[batch]) <= 5:
            continue
        effective_number += 1
        my_current = build_current(
            my_d,
            my_f,
            my_g4,
            batch,
            keep_drift_paths=False,
        )
        ele_current = Amplifier(
            my_current.sum_cu,
            my_d.amplifier,
            seed=g4_seed + event - start_n,
            CDet=my_d.capacitance,
            is_cut=True,
        )
        selected_batch = getattr(my_g4, "selected_batch_number", batch)
        par_in = my_g4.p_steps_current[selected_batch][0]
        par_out = my_g4.p_steps_current[selected_batch][-1]
        generated_charge = (
            float(my_current.generated_pairs)
            * ELECTRON_CHARGE_C
        )        
        row = {
            "event": event,
            "e_dep": my_g4.edep_devices[event-start_n],
            "par_in_x": par_in[0],
            "par_in_y": par_in[1],
            "par_in_z": par_in[2],
            "par_out_x": par_out[0],
            "par_out_y": par_out[1],
            "par_out_z": par_out[2],
            "source_incidence_angle_deg": float(
                getattr(my_d, "g4_config", {}).get(
                    "source_incidence_angle_deg", float("nan")
                )
            ),
            "voltage": my_d.voltage,
            "irradiation_flux": my_d.irradiation_flux,
            "generated_pairs": my_current.generated_pairs,
            "generated_charge": my_current.generated_pairs * ELECTRON_CHARGE_C,
        }
        track_events = getattr(my_g4, "track_steps", None)
        tracks = (
            track_events[batch]
            if track_events is not None and batch < len(track_events)
            else {}
        )
        particle_total = 0.0
        for track_id, track_data in tracks.items():
            energies = track_data["energies"]
            particle_e_dep[0] = sum(float(value) for value in energies)
            particle_total += particle_e_dep[0]
            particle_event[0] = event
            particle_track[0] = int(track_id)
            particle_parent[0] = int(track_data.get("parent_id", 0))
            particle_steps[0] = len(energies)
            particle_eh_pairs[0] = particle_e_dep[0] * 1.0e6 / 13.1
            particle_tree.Fill()
        row["particle_count"] = len(tracks)
        row["particle_sum_e_dep"] = particle_total
        row["particle_closure_error"] = particle_total - float(row["e_dep"])
        collected_charge = 0.0
        for i in range(my_d.read_ele_num):
            # 分别读取空穴和电子电流，避免 sum_cu 被 ROOT 重名对象覆盖
            hole_charge = _hist_abs_integral(
                my_current.positive_cu[i],
                my_current.t_bin,
            )

            electron_charge = _hist_abs_integral(
                my_current.negative_cu[i],
                my_current.t_bin,
            )

            induced_charge = (
                float(hole_charge)
                + float(electron_charge)
            )

            row["induced_charge_%s" % i] = induced_charge

            current_peak = max(
                _hist_abs_max(my_current.positive_cu[i]),
                _hist_abs_max(my_current.negative_cu[i]),
            )

            row["current_peak_%s" % i] = current_peak

            collected_charge += induced_charge        
        # for i in range(my_d.read_ele_num):
        #     row["induced_charge_%s"%(i)] = _hist_abs_integral(
        #         my_current.sum_cu[i],
        #         my_current.t_bin,
        #                 )
        #     row["current_peak_%s"%(i)] = _hist_abs_max(
        #             my_current.sum_cu[i]
        #                 )
        # for i in range(my_d.read_ele_num):
        #     row["induced_charge_%s"%(i)] = _hist_abs_integral(
        #         my_current.sum_cu[i],
        #         my_current.t_bin,
        #     )
            row["current_peak_%s"%(i)] = _hist_abs_max(my_current.sum_cu[i])
            row.update(_amplified_metrics(ele_current, my_d, threshold, amplitude_threshold))
        if generated_charge > 0.0:
            event_cce = (
                collected_charge
                / generated_charge
            )
        else:
            event_cce = 0.0

        event_cce = min(
            max(event_cce, 0.0),
            1.0,
        )

        row["cce"] = event_cce
        sum_cce += event_cce

        print(
            "CCE debug: generated=%.6e, collected=%.6e, cce=%.6f"
            % (
                generated_charge,
                collected_charge,
                event_cce,
            ),
            flush=True,
        )

        row.update(
            _amplified_metrics(
                ele_current,
                my_d,
                threshold,
                amplitude_threshold,
            )
        )            
        for name in fieldnames:
            branches[name][0] = _nan_number(row.get(name))
        event_tree.Fill()

    total_events_in_job = end_n - start_n
    detection_efficiency = (
            effective_number / (end_n - start_n)
                            )

    mean_cce = (
            sum_cce / effective_number
            if effective_number > 0
            else 0.0
                )

    run_tree = ROOT.TTree(
                "run",
                "CCE run statistics",
                )
    # detection_efficiency = effective_number/(end_n-start_n)
    # run_tree = ROOT.TTree("run", "CCE run statistics")
    run_stats = {
    "generated_events": array(
        "d",
        [float(end_n - start_n)],
    ),
    "effective_events": array(
        "d",
        [float(effective_number)],
    ),
    "detection_efficiency": array(
        "d",
        [float(detection_efficiency)],
    ),
    "mean_cce": array(
        "d",
        [float(mean_cce)],
    ),
    }
    # run_stats = {
    #     "generated_events": array("d", [float(end_n-start_n)]),
    #     "effective_events": array("d", [float(effective_number)]),
    #     "detection_efficiency": array("d", [float(detection_efficiency)]),
    # }
    for name, value in run_stats.items():
        run_tree.Branch(name, value, "%s/D"%(name))
    run_tree.Fill()
    root_file.cd()
    event_tree.Write()
    particle_tree.Write()
    run_tree.Write()
    root_file.Close()
    print("detection_efficiency=%s"% detection_efficiency,flush=True)
    print("mean_cce=%s"% mean_cce,flush=True)
    # print("detection_efficiency=%s"%detection_efficiency, flush=True)


def _sample_plot_events(start_n, end_n, sample_count):
    if sample_count <= 0:
        return set()
    total_events = end_n - start_n
    if total_events <= sample_count:
        return set(range(start_n, end_n))
    step = total_events / sample_count
    return {start_n + int(index * step) for index in range(sample_count)}


def _draw_signal_sample(my_d, my_g4, my_f, my_current, ele_current, event, output_path):
    sample_path = os.path.join(
        os.path.dirname(output_path),
        "plots",
        "event_%03d"%(event),
    )
    create_path(sample_path)
    draw_drift_path(my_d, my_g4, my_f, my_current, sample_path)
    my_current.draw_currents(sample_path)
    ele_current.draw_waveform(my_current.sum_cu, sample_path)


def batch_loop(
    my_d,
    my_f,
    my_g4,
    g4_seed,
    total_events,
    instance_number,
    output_path,
    store_waveforms=True,
    plot_samples=0,
    write_cce_stats=False,
):
    """
    Description:
        Batch run some events to get time resolution
    Parameters:
    ---------
    start_n : int
        Start number of the event
    end_n : int
        end number of the event 
    detection_efficiency: float
        The ration of hit particles/total_particles           
    @Returns:
    ---------
        None
    @Modify:
    ---------
        2021/09/07
    """
    # CCE uses its dedicated scalar-statistics tree. Signal scans still run
    # the compact event/step/particle loop when waveforms are disabled.
    if write_cce_stats:
        _write_cce_event_stats(
            my_d,
            my_f,
            my_g4,
            total_events,
            instance_number,
            g4_seed,
            output_path,
        )
        return
    start_n = instance_number * total_events
    end_n = (instance_number + 1) * total_events

    effective_number = 0
    plot_events = _sample_plot_events(start_n, end_n, plot_samples)
    # Keep capture positions only for explicit sample/single-signal runs.
    capture_stream = capture_writer = None
    if plot_samples > 0:
        capture_stream, capture_writer = _capture_writer(output_path, instance_number)

    # datas that varies in each event

    event_array = array('i', [0])
    e_dep_array = array('d', [0.])
    par_in_array = array('d', [0., 0., 0.])
    par_out_array = array('d', [0., 0., 0.])

    # TODO: manage the extra datas inside a dict

    tree = ROOT.TTree("tree", "Waveform Data")
    tree.Branch("event", event_array, "event/I")
    tree.Branch("e_dep", e_dep_array, "e_dep/D")
    tree.Branch("par_in", par_in_array, "par_in[3]/D")
    tree.Branch("par_out", par_out_array, "par_out[3]/D")

    # datas that are constant in each event

    voltage_array = array('d', [my_d.voltage])
    irradiation_array = array('d', [my_d.irradiation_flux])
    g4_str = ROOT.std.string()
    g4_str.assign(my_d.g4experiment)
    amplifier_str = ROOT.std.string()
    amplifier_str.assign(my_d.amplifier)
    
    tree.Branch("voltage", voltage_array, "voltage/D")
    tree.Branch("irradiation_flux", irradiation_array, "irradiation_flux/D")
    tree.Branch("g4experiment", g4_str)
    tree.Branch("amplifier", amplifier_str)

    # Keep the Geant4 step-resolved energy deposition in a separate tree.
    # The event-level ``e_dep`` branch above is only the sum over all steps;
    # without this tree the depth profile cannot be reconstructed from ROOT
    # output after the Geant4 object has been destroyed.
    step_tree = ROOT.TTree("edep_steps", "Geant4 step-resolved energy deposition")
    step_event = array('i', [0])
    step_track = array('i', [0])
    step_parent = array('i', [0])
    step_index = array('i', [0])
    step_x = array('d', [0.0])
    step_y = array('d', [0.0])
    step_z = array('d', [0.0])
    step_e_dep = array('d', [0.0])
    step_eh_pairs = array('d', [0.0])
    step_path_um = array('d', [0.0])
    step_depth_um = array('d', [0.0])
    step_angle_deg = array('d', [float(
        getattr(my_d, "g4_config", {}).get(
            "source_incidence_angle_deg", float("nan")
        )
    )])
    step_tree.Branch("event", step_event, "event/I")
    step_tree.Branch("track_id", step_track, "track_id/I")
    step_tree.Branch("parent_id", step_parent, "parent_id/I")
    step_tree.Branch("step", step_index, "step/I")
    step_tree.Branch("x_um", step_x, "x_um/D")
    step_tree.Branch("y_um", step_y, "y_um/D")
    step_tree.Branch("z_um", step_z, "z_um/D")
    step_tree.Branch("e_dep_step_MeV", step_e_dep, "e_dep_step_MeV/D")
    step_tree.Branch("eh_pairs", step_eh_pairs, "eh_pairs/D")
    step_tree.Branch("path_um", step_path_um, "path_um/D")
    step_tree.Branch("depth_um", step_depth_um, "depth_um/D")
    step_tree.Branch("source_incidence_angle_deg", step_angle_deg,
                     "source_incidence_angle_deg/D")

    particle_tree = ROOT.TTree(
        "particle_edep", "Per-track energy-deposition statistics"
    )
    particle_event = array('i', [0])
    particle_track = array('i', [0])
    particle_parent = array('i', [0])
    particle_steps = array('i', [0])
    particle_edep = array('d', [0.0])
    particle_pairs = array('d', [0.0])
    particle_angle = array('d', [float(
        getattr(my_d, "g4_config", {}).get(
            "source_incidence_angle_deg", float("nan")
        )
    )])
    particle_tree.Branch("event", particle_event, "event/I")
    particle_tree.Branch("track_id", particle_track, "track_id/I")
    particle_tree.Branch("parent_id", particle_parent, "parent_id/I")
    particle_tree.Branch("steps", particle_steps, "steps/I")
    particle_tree.Branch("e_dep_MeV", particle_edep, "e_dep_MeV/D")
    particle_tree.Branch("eh_pairs", particle_pairs, "eh_pairs/D")
    particle_tree.Branch("source_incidence_angle_deg", particle_angle,
                         "source_incidence_angle_deg/D")

    if store_waveforms:
        n_bins, time_start, time_end = _current_axis(my_d)
        current = [
            ROOT.TH1F("current_%s"%(i), "current_%s"%(i), n_bins, time_start, time_end)
            for i in range(my_d.read_ele_num)
        ]
        amplified_waveform = [
            ROOT.TH1F(
                "amplified_waveform_%s"%(i),
                "amplified_waveform_%s"%(i),
                n_bins,
                time_start,
                time_end,
            )
            for i in range(my_d.read_ele_num)
        ]
        for i in range(my_d.read_ele_num):
            tree.Branch("current_%s"%(i), current[i])
            tree.Branch("amplified_waveform_%s"%(i), amplified_waveform[i])
    # Note: TTree.Branch() needs the binded variable (namely the address) to be valid and the same while Fill(), 
    # so don't put the Branch() into other methods/functions!

    for event in range(start_n,end_n):
        print("run events number:%s"%(event))
        batch = event - start_n
        if is_toy_mip_source(my_g4) or len(my_g4.p_steps[batch]) > 5:
            effective_number += 1
            my_current = build_current(
                my_d,
                my_f,
                my_g4,
                batch,
                keep_drift_paths=event in plot_events,
            )

            if capture_writer is not None:
                _write_capture_records(capture_writer, event, my_current)

            if store_waveforms:
                ele_current = Amplifier(
                    my_current.sum_cu,
                    my_d.amplifier,
                    seed=g4_seed + event - start_n,
                    CDet=my_d.capacitance,
                    is_cut=True,
                )
            else:
                ele_current = None

            if event in plot_events:
                _draw_signal_sample(
                    my_d,
                    my_g4,
                    my_f,
                    my_current,
                    ele_current,
                    event,
                    output_path,
                )

            event_array[0] = event
            e_dep_array[0] = my_g4.edep_devices[event-start_n]
            # ``particle_edep`` retains the track grouping from Geant4.  The
            # event-level e_dep branch remains the sum over all tracks.
            track_events = getattr(my_g4, "track_steps", None)
            tracks = (
                track_events[batch]
                if track_events is not None and batch < len(track_events)
                else {}
            )
            for track_id, track_data in tracks.items():
                energies = track_data["energies"]
                particle_event[0] = event
                particle_track[0] = int(track_id)
                particle_parent[0] = int(track_data.get("parent_id", 0))
                particle_steps[0] = len(energies)
                particle_edep[0] = sum(float(value) for value in energies)
                particle_pairs[0] = particle_edep[0] * 1.0e6 / 13.1
                particle_tree.Fill()

            # assume the list of electrons is sorted by particle injection trace
            # and all inside the active region of the detector
            selected_batch = getattr(my_g4, "selected_batch_number", batch)
            par_in_array[0], par_in_array[1], par_in_array[2] = my_g4.p_steps_current[selected_batch][0]
            par_out_array[0], par_out_array[1], par_out_array[2] = my_g4.p_steps_current[selected_batch][-1]

            # Write one row per Geant4 step.  The carrier model uses the same
            # energy_steps list and 13.1 eV pair-creation energy for diamond,
            # so ``eh_pairs`` is directly usable for electron/hole source
            # density plots.  ``path_um`` is the cumulative distance along
            # the recorded track and is less ambiguous than z for oblique
            # incidence; ``depth_um`` is the z displacement from the first
            # recorded point (positive toward increasing z).
            for track_id, track_data in tracks.items():
                points = track_data["positions"]
                energies = track_data["energies"]
                n_steps = min(len(points), len(energies))
                path_accum = 0.0
                for step_number in range(n_steps):
                    raw_point = points[step_number]
                    point = [
                        float(raw_point[0]) + my_d.l_x / 2.0,
                        float(raw_point[1]) + my_d.l_y / 2.0,
                        float(raw_point[2]) - getattr(my_g4, "init_tz_device", 0.0),
                    ]
                    if step_number > 0:
                        raw_prev = points[step_number - 1]
                        prev = [
                            float(raw_prev[0]) + my_d.l_x / 2.0,
                            float(raw_prev[1]) + my_d.l_y / 2.0,
                            float(raw_prev[2]) - getattr(my_g4, "init_tz_device", 0.0),
                        ]
                        path_accum += (
                            (float(point[0]) - float(prev[0])) ** 2
                            + (float(point[1]) - float(prev[1])) ** 2
                            + (float(point[2]) - float(prev[2])) ** 2
                        ) ** 0.5
                    step_event[0] = event
                    step_track[0] = int(track_id)
                    step_parent[0] = int(track_data.get("parent_id", 0))
                    step_index[0] = step_number
                    step_x[0] = float(point[0])
                    step_y[0] = float(point[1])
                    step_z[0] = float(point[2])
                    step_e_dep[0] = float(energies[step_number])
                    step_eh_pairs[0] = step_e_dep[0] * 1.0e6 / 13.1
                    step_path_um[0] = path_accum
                    step_depth_um[0] = float(point[2]) - float(points[0][2])
                    step_tree.Fill()

            # Note: TTree.Fill() needs the binded variable (namely the address) to be valid and the same with Branch(), 
            # so don't put Fill() into other methods/functions!
            if store_waveforms:
                for i in range(my_d.read_ele_num):
                    _copy_histogram(current[i], my_current.sum_cu[i])
                    _copy_histogram(amplified_waveform[i], ele_current.amplified_currents[i])

            # Barely clone another TH1F will cause segmentation fault
            tree.Fill()

    detection_efficiency =  effective_number/(end_n-start_n) 
    print("detection_efficiency=%s"%detection_efficiency, flush=True)

    file_path = os.path.join(
        output_path,
        "signal_"+
        str(instance_number)+
        str(my_d.voltage)+
        str(my_d.irradiation_flux)+
        str(my_d.bound)+
        str(my_d.g4experiment)+
        str(my_d.amplifier)+
        ".root",
    )
    file = ROOT.TFile(file_path, "RECREATE")
    # Keep compact scan files compressed; no waveform histograms are written
    # unless this is an explicit single/sample signal run.
    file.SetCompressionLevel(6)
    tree.Write()
    step_tree.Write()
    particle_tree.Write()
    file.Close()
    if capture_stream is not None:
        capture_stream.close()

def main(kwargs):
    det_name = kwargs['det_name']
    my_d = bdv.Detector(det_name)
    apply_signal_plan(my_d, kwargs)
    if kwargs['voltage'] is not None:
        my_d.voltage = float(kwargs['voltage'])

    if kwargs['irradiation'] != None:
        my_d.irradiation_flux = float(kwargs['irradiation'])
    if kwargs.get("events_per_job") is not None:
        my_d.g4_config["total_events"] = int(kwargs["events_per_job"])
    if kwargs.get("g4_vis_driver"):
        my_d.g4_config["g4_vis_driver"] = kwargs["g4_vis_driver"]

    if kwargs.get("g4_vis"):
        my_d.g4_config["g4_vis_output"] = os.path.join(
            kwargs["_run_path"],
            "g4_geometry",
        )
    my_f = devfield.DevsimField(
        my_d.device,
        my_d.dimension,
        my_d.voltage,
        my_d.read_out_contact,
        my_d.mesher,
        is_plugin=my_d.is_plugin(),
        irradiation_flux=my_d.irradiation_flux,
        bounds=my_d.bound,
        field_set=kwargs["_field_set"],
        field_directory=kwargs["_field_directory"],
        interpolation_bins=my_d.device_dict.get("field_interpolation_bins"),
    )
    if "lgad" in my_d.det_model:
        my_d.gain_rate_cal(my_f)

    g4_dic = my_d.g4_config
    total_events = int(g4_dic['total_events'])

    job_number = kwargs['job']
    instance_number = job_number

    g4_seed = execution_seed(kwargs, offset=instance_number * total_events)
    random.seed(g4_seed)
    interaction_options = {}
    if kwargs.get("_g4_action_initialization") is not None:
        interaction_options["MyActionInitialization"] = kwargs[
            "_g4_action_initialization"
        ]
    my_g4 = build_interaction(
        my_d,
        g4_seed,
        kwargs.get("g4_vis", False),
        **interaction_options,
    )

    ele_json = optional_component_path("afe", my_d.amplifier + ".json")
    ele_cir = optional_component_path("afe", my_d.amplifier + ".cir")
    if ele_json is not None and os.path.exists(ele_json):
        ROOT.gRandom.SetSeed(instance_number) # to ensure time resolution result reproducible
    elif ele_cir is not None and os.path.exists(ele_cir):
        # subprocess.run(['ngspice -b '+ele_cir], shell=True)
        # noise_raw = "./output/elec/" + amplifier + "/noise.raw" # need to be fixed in the .cir
        # try:
        #     with open(noise_raw, 'r') as f_in:
        #         lines = f_in.readlines()
        #         freq, noise = [],[]
        #         for line in lines:
        #             freq.append(float(line.split()[0]))
        #         noise.append(float(line.split()[1]))
        # except FileNotFoundError:
        #     print("Warning: ngspice .noise experiment is not set.")
        #     print("Please check the .cir file or make sure you have set an TRNOISE source.")
        # TODO: fix noise seed, add noise from ngspice .noise spectrum
        pass
    
    is_cce = kwargs.get("workflow") == "cce"
    # Keep current and amplified waveform branches for energy-resolution
    # analysis. Capture-position CSV is controlled separately by plot_samples.
    store_waveforms = not is_cce
    try:
        batch_loop(
            my_d,
            my_f,
            my_g4,
            g4_seed,
            total_events,
            instance_number,
            kwargs["_run_batch_path"],
            store_waveforms=store_waveforms,
            plot_samples=kwargs.get("_signal_plot_samples", 0),
            write_cce_stats=is_cce,
        )
    finally:
        my_g4.close()
    sys.stdout.flush()
    sys.stderr.flush()
