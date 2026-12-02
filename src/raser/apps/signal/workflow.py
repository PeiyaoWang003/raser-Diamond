"""Signal component resolution and dry-run plan."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from raser.apps._planning import WorkflowPlan
from raser.apps._planning import component_selection
from raser.components import load_component
from raser.components import load_source
from raser.core.device import resolve_device
from raser.core.field import FieldConfiguration
from raser.supports.paths import PACKAGE_ROOT
from raser.supports.paths import project_path


CONFIG_PATH = PACKAGE_ROOT / "apps" / "signal" / "signal.json"


def load_defaults() -> dict[str, Any]:
    with CONFIG_PATH.open(encoding="utf-8") as stream:
        return json.load(stream)


def _state(kwargs) -> dict:
    values: dict[str, Any] = {}
    if kwargs.get("voltage") is not None:
        values["bias_voltage"] = float(kwargs["voltage"])
    if kwargs.get("irradiation") is not None:
        values["irradiation"] = {"fluence": float(kwargs["irradiation"])}
    return values


def _work(kwargs) -> dict:
    events = int(kwargs.get("events_per_job") or 1)
    if events <= 0:
        raise ValueError("Events per job must be positive")
    jobs = int(kwargs.get("scan") or 1)
    if jobs <= 0:
        raise ValueError("Job count must be positive")
    return {
        "events_per_job": events,
        "jobs": jobs,
        "seed": int(kwargs.get("seed") or 0),
    }


def _apply_incidence_angle(source: dict[str, Any], angle_deg: float) -> None:
    """Rotate a straight source track about the detector normal.

    Geant4 source configurations use ``par_in`` and ``par_out`` in microns.
    For the planar diamond geometry the normal is the z axis.  We retain the
    entrance point and the z span, then add the requested x displacement so
    that ``atan(|dx/dz|)`` equals ``angle_deg``.  An existing horizontal
    direction supplies the azimuth; otherwise +x is used.
    """
    if not isinstance(source, dict):
        raise TypeError("source configuration must be a JSON object")

    angle = float(angle_deg)
    if not math.isfinite(angle) or angle < 0.0 or angle >= 90.0:
        raise ValueError("angle_deg must be finite and in the range [0, 90)")

    par_in = source.get("par_in")
    par_out = source.get("par_out")
    if not (
        isinstance(par_in, (list, tuple))
        and isinstance(par_out, (list, tuple))
        and len(par_in) >= 3
        and len(par_out) >= 3
    ):
        raise ValueError("source must define 3D par_in and par_out points")

    z_span = float(par_out[2]) - float(par_in[2])
    if z_span == 0.0:
        raise ValueError("cannot apply incidence angle to a zero z-span source")

    old_dx = float(par_out[0]) - float(par_in[0])
    old_dy = float(par_out[1]) - float(par_in[1])
    horizontal_norm = math.hypot(old_dx, old_dy)
    if horizontal_norm == 0.0:
        azimuth_x, azimuth_y = 1.0, 0.0
    else:
        azimuth_x = old_dx / horizontal_norm
        azimuth_y = old_dy / horizontal_norm

    horizontal_span = abs(z_span) * math.tan(math.radians(angle))
    source["par_out"] = [
        float(par_in[0]) + azimuth_x * horizontal_span,
        float(par_in[1]) + azimuth_y * horizontal_span,
        float(par_out[2]),
    ]
    source["source_incidence_angle_deg"] = angle

def build_plan(
    kwargs,
    *,
    g4setup=None,
    workflow: str = "signal",
    default_source: str | None = None,
    default_afe: str | None = None,
) -> WorkflowPlan:
    defaults = load_defaults()

    device = resolve_device(
        kwargs["det_name"],
        state=_state(kwargs),
    )

    field = FieldConfiguration.from_device(device)

    # 默认使用当前配置计算出的 Field 目录
    field_directory = field.directory(device)
    field_selector = field.digest

    # 如果命令行指定 --field，则强制使用指定 Field 目录
    requested_field = kwargs.get("field")
    if requested_field and str(requested_field).lower() != "default":
        requested_field = str(requested_field)

        candidate = Path(requested_field).expanduser()
        if not candidate.is_absolute():
            candidate = project_path("field", requested_field)

        candidate = candidate.resolve()

        if not candidate.is_dir():
            raise FileNotFoundError(
                f"指定的 Field 目录不存在: {candidate}"
            )

        field_directory = candidate
        field_selector = requested_field

    source_path, source = load_source(
        kwargs.get("source")
        or default_source
        or defaults["source"]
    )
    if kwargs.get("angle_deg") is not None:
        _apply_incidence_angle(source, kwargs["angle_deg"])

    afe_path, afe = load_component(
        "afe",
        kwargs.get("amplifier")
        or default_afe
        or defaults["afe"],
    )

    if not device.definition.electrical:
        raise ValueError(
            f"Device {device.name} requires electrical values for Frontend"
        )

    components = [
        component_selection("Source", source_path, source),
        component_selection("AFE", afe_path, afe),
    ]

    if g4setup is not None:
        path, values = g4setup
        components.append(
            component_selection("G4Setup", path, values)
        )

    return WorkflowPlan(
        workflow=workflow,
        device=device.as_dict(),
        field={
            "configuration": field.as_dict(),
            "hash": field_selector,
            "directory": str(field_directory),
        },
        components=tuple(components),
        stages=("Interaction", "Current", "Frontend"),
        output=Path(project_path(workflow)),
        work=_work(kwargs),
    )
# def build_plan(
#     kwargs,
#     *,
#     g4setup=None,
#     workflow: str = "signal",
#     default_source: str | None = None,
#     default_afe: str | None = None,
# ) -> WorkflowPlan:
#     defaults = load_defaults()
#     device = resolve_device(kwargs["det_name"], state=_state(kwargs))
#     field = FieldConfiguration.from_device(device)

#     source_path, source = load_source(
#         kwargs.get("source") or default_source or defaults["source"]
#     )
#     afe_path, afe = load_component(
#         "afe", kwargs.get("amplifier") or default_afe or defaults["afe"]
#     )
#     if not device.definition.electrical:
#         raise ValueError(
#             f"Device {device.name} requires electrical values for Frontend"
#         )

#     components = [
#         component_selection("Source", source_path, source),
#         component_selection("AFE", afe_path, afe),
#     ]
#     if g4setup is not None:
#         path, values = g4setup
#         components.append(component_selection("G4Setup", path, values))

#     return WorkflowPlan(
#         workflow=workflow,
#         device=device.as_dict(),
#         field={
#             "configuration": field.as_dict(),
#             "hash": field.digest,
#             "directory": str(field.directory(device)),
#         },
#         components=tuple(components),
#         stages=("Interaction", "Current", "Frontend"),
#         output=Path(project_path(workflow)),
#         work=_work(kwargs),
#     )
