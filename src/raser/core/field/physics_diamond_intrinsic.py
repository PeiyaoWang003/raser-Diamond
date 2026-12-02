"""Non-irradiated diamond impurity traps and full-density continuation.

Energies: eV from the nearest band edge; density: cm^-3; cross sections: cm^2;
capture rates: s^-1. N/NVH energies describe growth-related impurity states. Example densities
and cross sections are sensitivity-study inputs requiring sensor calibration.
Donors have +q when empty; acceptors have -q when electron-occupied.
SRH degeneracy is one. Positive DD carrier solutions are used without a floor.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
import json
import math
import re
from typing import Any

import devsim

from .model_create import CreateNodeModel, CreateNodeModelDerivative


def validate_levels(options: Mapping[str, Any]) -> list[dict[str, Any]]:
    scale = float(options.get("density_scale", 1.0))
    if not math.isfinite(scale) or scale < 0:
        raise ValueError("diamond_intrinsic.density_scale must be finite and >= 0")
    levels = options.get("levels")
    if not isinstance(levels, list) or not levels:
        raise ValueError("diamond_intrinsic.levels must be a nonempty list")
    parsed = []
    names: set[str] = set()
    for entry in levels:
        name = str(entry["name"])
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in names:
            raise ValueError("Intrinsic defect names must be unique identifiers")
        names.add(name)
        kind = entry["kind"]
        if kind not in ("donor", "acceptor"):
            raise ValueError(f"{name}: kind must be donor or acceptor")
        values = {
            key: float(entry[key])
            for key in (
                "density_cm3",
                "energy_from_band_ev",
                "sigma_n_cm2",
                "sigma_p_cm2",
            )
        }
        if not all(math.isfinite(v) for v in values.values()):
            raise ValueError(f"{name}: parameters must be finite")
        if values["density_cm3"] < 0 or values["energy_from_band_ev"] <= 0:
            raise ValueError(f"{name}: invalid density or band-edge energy")
        if values["sigma_n_cm2"] <= 0 or values["sigma_p_cm2"] <= 0:
            raise ValueError(f"{name}: capture cross sections must be positive")
        values["density_cm3"] *= scale
        if not math.isfinite(values["density_cm3"]):
            raise ValueError(f"{name}: scaled density must be finite")
        parsed.append({"name": name, "kind": kind, **values})
    return parsed


def configure_intrinsic(device: str, region: str, options: Mapping[str, Any]) -> None:
    """Persist the validated run-specific table as a region parameter."""
    if devsim.get_material(device=device, region=region) != "Diamond":
        raise ValueError("DiamondIntrinsic requires material Diamond")
    levels = validate_levels(options)
    devsim.set_parameter(
        device=device,
        region=region,
        name="DiamondIntrinsicLevels",
        value=json.dumps(levels),
    )
    devsim.set_parameter(
        device=device,
        region=region,
        name="IntrinsicDefectScale",
        value=0.0,
    )


def create_intrinsic_models(device: str, region: str, flux: float) -> None:
    """Create donor/acceptor charge, SRH recombination, and capture-rate maps."""
    if float(flux) != 0.0:
        raise ValueError("DiamondIntrinsic uses fixed growth impurities; use fluence=0")
    levels = json.loads(
        devsim.get_parameter(
            device=device,
            region=region,
            name="DiamondIntrinsicLevels",
        )
    )
    eg = float(devsim.get_parameter(device=device, region=region, name="E_g"))
    q = float(devsim.get_parameter(device=device, region=region, name="ElectronCharge"))
    kt = float(devsim.get_parameter(device=device, region=region, name="k_T"))
    nc = float(devsim.get_parameter(device=device, region=region, name="N_c"))
    nv = float(devsim.get_parameter(device=device, region=region, name="N_v"))
    velocity = float(
        devsim.get_parameter(device=device, region=region, name="vel_mean")
    )
    negative, positive, electron_rate, hole_rate, recombination = [], [], [], [], []
    for level in levels:
        name = level["name"]
        distance = level["energy_from_band_ev"] * q
        if distance >= eg:
            raise ValueError(f"{name}: trap energy must lie inside the band gap")
        et = eg / 2 - distance if level["kind"] == "donor" else -eg / 2 + distance
        for key, value in (
            ("Nt", level["density_cm3"]),
            ("Et", et),
            ("SigmaN", level["sigma_n_cm2"]),
            ("SigmaP", level["sigma_p_cm2"]),
            ("CaptureN", velocity * level["sigma_n_cm2"]),
            ("CaptureP", velocity * level["sigma_p_cm2"]),
            ("N1", nc * math.exp(-(eg / 2 - et) / kt)),
            ("P1", nv * math.exp(-(eg / 2 + et) / kt)),
        ):
            devsim.set_parameter(
                device=device,
                region=region,
                name=f"Intrinsic{key}_{name}",
                value=value,
            )
        nt = f"(IntrinsicDefectScale*IntrinsicNt_{name})"
        cn, cp = f"IntrinsicCaptureN_{name}", f"IntrinsicCaptureP_{name}"
        n1, p1 = f"IntrinsicN1_{name}", f"IntrinsicP1_{name}"
        den = f"({cn}*(Electrons+{n1})+{cp}*(Holes+{p1}))"
        occupied = f"({nt}*({cn}*Electrons+{cp}*{p1})/{den})"
        empty = f"({nt}*({cp}*Holes+{cn}*{n1})/{den})"
        for label, expression in (("Occupied", occupied), ("Empty", empty)):
            model = f"Intrinsic{label}_{name}"
            CreateNodeModel(device, region, model, expression)
            CreateNodeModelDerivative(
                device, region, model, expression, "Electrons", "Holes"
            )
        if level["kind"] == "donor":
            positive.append(f"IntrinsicEmpty_{name}")
        else:
            negative.append(f"IntrinsicOccupied_{name}")
        electron_rate.append(f"({cn}*IntrinsicEmpty_{name})")
        hole_rate.append(f"({cp}*IntrinsicOccupied_{name})")
        recombination.append(f"({nt}*{cn}*{cp}*(Electrons*Holes-n_i^2)/{den})")
        print(
            f"[DiamondIntrinsic] {name} ({level['kind']}): "
            f"N_target={level['density_cm3']:.6e} cm^-3; "
            "loading scale starts at 0"
        )
    for model, terms in (
        ("TrappedElectrons", negative),
        ("TrappedHoles", positive),
        ("TrappingRate_n", electron_rate),
        ("TrappingRate_p", hole_rate),
        ("U_r", recombination),
    ):
        expression = "+".join(terms) or "0"
        CreateNodeModel(device, region, model, expression)
        CreateNodeModelDerivative(
            device, region, model, expression, "Electrons", "Holes"
        )


def continue_intrinsic(
    device: str,
    region: str,
    solve: Callable[[], None],
    save: Callable[[], None],
    restore: Callable[[], None],
) -> None:
    """Load ALL intrinsic density from 0 to 1; reject an incomplete solution."""
    accepted, step, attempts = 0.0, 1.0e-4, 0
    while accepted < 1.0:
        trial = min(1.0, accepted + step)
        save()
        devsim.set_parameter(
            device=device,
            region=region,
            name="IntrinsicDefectScale",
            value=trial,
        )
        try:
            solve()
        except devsim.error as exc:
            restore()
            devsim.set_parameter(
                device=device,
                region=region,
                name="IntrinsicDefectScale",
                value=accepted,
            )
            step *= 0.5
            attempts += 1
            if step < 1.0e-10 or attempts >= 100:
                raise RuntimeError(
                    "DiamondIntrinsic continuation failed at "
                    f"scale={trial:.8g}; last converged scale={accepted:.8g}. "
                    "The full-density field has not been obtained."
                ) from exc
            print(f"[DiamondIntrinsic] retry: accepted={accepted:.8g}, step={step:.8g}")
            continue
        accepted = trial
        print(f"[DiamondIntrinsic] converged scale={accepted:.8g}")
        step = min(step * 2.0, 0.25)
