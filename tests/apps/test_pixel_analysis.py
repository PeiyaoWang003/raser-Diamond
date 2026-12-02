from __future__ import annotations

import numpy as np
import pytest

from raser.apps.signal.analyze_pixel import (
    ELECTRON_CHARGE_C,
    PixelEvent,
    PixelLayout,
    analyze_event,
    reconstruct,
    summarize,
    truth_at_z,
)


def test_equal_shared_charge_reconstructs_pixel_boundary() -> None:
    centers = PixelLayout(3, 3, 1500, 1500).centers
    charges = np.zeros(9)
    charges[4:6] = 100
    result = reconstruct(charges, centers, np.ones(9, dtype=bool))
    assert result is not None
    centroid, digital = result
    assert centroid == pytest.approx([3000, 2250])
    assert digital == pytest.approx([2250, 2250])


def test_truth_uses_sensor_reference_plane_not_first_carrier_packet() -> None:
    pin = np.array([2000.0, 2200.0, 5.0])
    pout = np.array([2490.0, 2200.0, 495.0])
    assert truth_at_z(pin, pout, 250) == pytest.approx([2245, 2200])
    with pytest.raises(ValueError):
        truth_at_z(pin, pout, 0)


def synthetic_event() -> PixelEvent:
    times = np.arange(5, dtype=float) * 1e-9
    currents = np.zeros((9, 5))
    currents[4] = np.array([0, 0, 100, 100, 0]) * ELECTRON_CHARGE_C / 1e-9
    # A neighbor sees bipolar induction, with zero net collected charge.
    currents[5] = np.array([0, -50, 0, 50, 0]) * ELECTRON_CHARGE_C / 1e-9
    waves = np.zeros((9, 5))
    waves[4] = [0, 0, 1, 2, 0]
    return PixelEvent(
        0,
        np.array([2250.0, 2250.0, 5.0]),
        np.array([2250.0, 2250.0, 495.0]),
        times,
        currents,
        waves,
    )


def test_bipolar_neighbor_is_not_mistaken_for_charge_sharing() -> None:
    event = synthetic_event()
    row = analyze_event(event, PixelLayout(3, 3, 1500, 1500), 0.5, 250)
    assert row["net_charge_5_e"] == pytest.approx(0)
    assert row["ideal_raw_dx_um"] == pytest.approx(0)
    assert row["ideal_raw_dy_um"] == pytest.approx(0)
    assert row["thresholded_dx_um"] == pytest.approx(0)


def test_cfd50_crossing_matches_known_linear_leading_edge() -> None:
    row = analyze_event(synthetic_event(), PixelLayout(3, 3, 1500, 1500), 0.5, 250)
    assert row["timing_channel_1based"] == 5
    assert row["cfd50_ns"] == pytest.approx(2.0)
    assert row["cfd50_minus_t0_ps"] == pytest.approx(2000)


def test_pre_cut_event_remains_in_efficiency_and_rejection_counts() -> None:
    event = synthetic_event()
    event.waveforms_mv[:] = 0
    row = analyze_event(event, PixelLayout(3, 3, 1500, 1500), 0.5, 250)
    report = summarize([row])
    assert row["ideal_raw_dx_um"] == pytest.approx(0)
    assert row["thresholded_dx_um"] is None
    assert row["cfd50_ns"] is None
    assert report["events"] == 1
    assert report["stored_waveforms_all_zero"] == 1
    assert report["trigger_efficiency"] == 0
    assert report["cfd50_minus_t0_ps"]["count"] == 0
