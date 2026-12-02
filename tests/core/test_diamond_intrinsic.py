from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import devsim
import numpy as np
import pytest

from raser.core.field.create_parameter import create_parameter
from raser.core.field.loop_section import loop_section
from raser.core.field.model_create import CreateSolution
from raser.core.field.physics_diamond_intrinsic import create_intrinsic_models
from raser.core.field.physics_diamond_intrinsic import validate_levels

pytestmark = pytest.mark.devsim


def options():
    source = (
        Path(__file__).resolve().parents[2]
        / "src/raser/components/device/Diamond-Pixel-Intrinsic.json"
    )
    return json.loads(source.read_text())["diamond_intrinsic"]


@pytest.fixture
def diamond():
    devsim.reset_devsim()
    name, region = "IntrinsicTrapTest", "bulk"
    devsim.create_1d_mesh(mesh=name)
    devsim.add_1d_mesh_line(mesh=name, pos=0, ps=0.0025, tag="bottom")
    devsim.add_1d_mesh_line(mesh=name, pos=0.05, ps=0.0025, tag="top")
    devsim.add_1d_region(
        mesh=name, material="Diamond", region=region, tag1="bottom", tag2="top"
    )
    devsim.add_1d_contact(mesh=name, name="backplane", tag="bottom", material="metal")
    devsim.add_1d_contact(mesh=name, name="pixel", tag="top", material="metal")
    devsim.finalize_mesh(mesh=name)
    devsim.create_device(mesh=name, device=name)
    devsim.node_model(device=name, region=region, name="NetDoping", equation="0")
    detector = SimpleNamespace(
        device_dict={
            "temperature": 300,
            "irradiation": {"irradiation_model": "DiamondIntrinsic"},
            "diamond_intrinsic": options(),
        }
    )
    create_parameter(detector, name, region)
    try:
        yield name, region
    finally:
        devsim.reset_devsim()


def values(device, region, model):
    return np.array(
        devsim.get_node_model_values(device=device, region=region, name=model)
    )


def test_intrinsic_srh_has_zero_net_recombination_in_thermal_equilibrium(diamond):
    device, region = diamond
    ni = float(devsim.get_parameter(device=device, region=region, name="n_i"))
    for carrier in ("Electrons", "Holes"):
        CreateSolution(device, region, carrier)
        devsim.set_node_values(
            device=device, region=region, name=carrier, values=[ni] * 21
        )
    create_intrinsic_models(device, region, 0)
    devsim.set_parameter(
        device=device, region=region, name="IntrinsicDefectScale", value=1
    )
    assert np.max(np.abs(values(device, region, "U_r"))) < 1e-50
    assert np.min(values(device, region, "TrappingRate_n")) > 0
    assert np.min(values(device, region, "TrappingRate_p")) > 0


def test_donor_acceptor_charge_and_vacant_capture_states(diamond):
    device, region = diamond
    for carrier in ("Electrons", "Holes"):
        CreateSolution(device, region, carrier)
    count = len(values(device, region, "x"))
    create_intrinsic_models(device, region, 0)
    devsim.set_parameter(
        device=device, region=region, name="IntrinsicDefectScale", value=1
    )
    for n, p, expected_positive, expected_negative in (
        (1e30, 1e-30, 0, 1e11),
        (1e-30, 1e30, 1e11, 0),
    ):
        devsim.set_node_values(
            device=device, region=region, name="Electrons", values=[n] * count
        )
        devsim.set_node_values(
            device=device, region=region, name="Holes", values=[p] * count
        )
        assert values(device, region, "TrappedHoles") == pytest.approx(
            expected_positive, abs=1e-5
        )
        assert values(device, region, "TrappedElectrons") == pytest.approx(
            expected_negative, abs=1e-5
        )
        for name in ("NVHAcceptor", "NitrogenDonor"):
            occupied = values(device, region, f"IntrinsicOccupied_{name}")
            empty = values(device, region, f"IntrinsicEmpty_{name}")
            assert occupied + empty == pytest.approx(1e11)
        assert np.min(values(device, region, "TrappingRate_n")) >= 0
        assert np.min(values(device, region, "TrappingRate_p")) >= 0
    devsim.set_parameter(
        device=device, region=region, name="IntrinsicDefectScale", value=0
    )
    for model in (
        "TrappedElectrons",
        "TrappedHoles",
        "TrappingRate_n",
        "TrappingRate_p",
        "U_r",
    ):
        assert values(device, region, model) == pytest.approx(0, abs=0)


def test_full_intrinsic_loading_and_dark_500um_bias_sweep(diamond):
    device, region = diamond
    devsim.circuit_element(name="V1", n1="backplane_bias", n2="0", value=0)
    paras = {
        "Cylindrical_coordinate": False,
        "weightfield": False,
        "absolute_error_Initial": 1e10,
        "relative_error_Initial": 1e-8,
        "maximum_iterations_Initial": 300,
        "absolute_error_VoltageSteps": 1e20,
        "relative_error_VoltageSteps": 1e-8,
        "maximum_iterations_VoltageSteps": 200,
    }
    loop = loop_section(paras, device, region, None, True)
    loop.initial_solver("backplane", None, "DiamondIntrinsic", 0, None)
    assert (
        devsim.get_parameter(device=device, region=region, name="IntrinsicDefectScale")
        == 1
    )
    for bias in np.linspace(0, 300, 601):
        loop.loop_solver("backplane", bias, 1)
    potential = values(device, region, "Potential")
    assert potential[0] == pytest.approx(300)
    assert potential[-1] == pytest.approx(0)
    for model in (
        "Potential",
        "Electrons",
        "Holes",
        "TrappingRate_n",
        "TrappingRate_p",
    ):
        assert np.all(np.isfinite(values(device, region, model)))


def test_density_scan_changes_every_target_density_and_rejects_invalid_input():
    cfg = options()
    base = validate_levels(cfg)
    cfg["density_scale"] = 10
    scaled = validate_levels(cfg)
    assert [r["density_cm3"] for r in scaled] == pytest.approx(
        [10 * r["density_cm3"] for r in base]
    )
    cfg["density_scale"] = -1
    with pytest.raises(ValueError, match="density_scale"):
        validate_levels(cfg)


def test_bias_failure_restores_last_converged_state(diamond, monkeypatch):
    device, region = diamond
    devsim.circuit_element(name="V1", n1="backplane_bias", n2="0", value=0)
    paras = {
        "Cylindrical_coordinate": False,
        "weightfield": False,
        "absolute_error_Initial": 1e10,
        "relative_error_Initial": 1e-8,
        "maximum_iterations_Initial": 300,
        "absolute_error_VoltageSteps": 1e20,
        "relative_error_VoltageSteps": 1e-8,
        "maximum_iterations_VoltageSteps": 200,
    }
    loop = loop_section(paras, device, region, None, True)
    loop.initial_solver("backplane", None, "DiamondIntrinsic", 0, None)
    original = {
        name: values(device, region, name)
        for name in ("Potential", "Electrons", "Holes")
    }

    def fail_solve(**kwargs):
        for name, array in original.items():
            devsim.set_node_values(
                device=device, region=region, name=name, values=array + 1
            )
        raise devsim.error("injected Newton failure")

    monkeypatch.setattr(devsim, "solve", fail_solve)
    with pytest.raises(devsim.error, match="injected Newton failure"):
        loop.loop_solver("backplane", 0.5, 1)
    for name, array in original.items():
        np.testing.assert_array_equal(values(device, region, name), array)
    assert devsim.get_parameter(device=device, name="backplane_bias") == 0
