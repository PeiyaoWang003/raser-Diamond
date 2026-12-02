"""Build the independent Diamond-Pixel Gmsh 2.2 tetrahedral mesh.

Input geometry uses detector (x, y, z) in microns. Output mesh coordinates
use (detector z, detector x, detector y) in cm for the existing non-SDE
DevsimField reader. No external mesher or simulation package is required.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
import json
import math
import re
from pathlib import Path
from typing import Any

DEFINITION = Path(__file__).with_name("Diamond-Pixel.json")
OUTPUT = Path(__file__).with_suffix("")
CUBE_TETS = (
    (0, 1, 2, 6),
    (0, 2, 3, 6),
    (0, 3, 7, 6),
    (0, 7, 4, 6),
    (0, 4, 5, 6),
    (0, 5, 1, 6),
)
Point = tuple[float, float, float]
Face = tuple[int, int, int]
Tet = tuple[int, int, int, int]


@dataclass(frozen=True)
class Pad:
    name: str
    ix: int
    iy: int
    x0: float
    x1: float
    y0: float
    y1: float


@dataclass
class Mesh:
    points: list[Point]
    tetrahedra: list[Tet]
    surfaces: dict[str, list[Face]]
    summary: dict[str, Any]


def read_definition() -> dict[str, Any]:
    return json.loads(DEFINITION.read_text(encoding="utf-8"))


def pads_for(device: dict[str, Any]) -> list[Pad]:
    pads = []
    for iy in range(device["y_ele_num"]):
        for ix in range(device["x_ele_num"]):
            px, py = device["p_x"], device["p_y"]
            gx = device["pixel_geometry"]["gap_x_um"]
            gy = device["pixel_geometry"]["gap_y_um"]
            pads.append(
                Pad(
                    f"pixel_{ix}_{iy}",
                    ix,
                    iy,
                    ix * px + gx / 2,
                    (ix + 1) * px - gx / 2,
                    iy * py + gy / 2,
                    (iy + 1) * py - gy / 2,
                )
            )
    return pads


def validate_definition(device: dict[str, Any]) -> list[Pad]:
    for axis in ("x", "y"):
        count = device[f"{axis}_ele_num"]
        pitch = device[f"p_{axis}"]
        gap = device["pixel_geometry"][f"gap_{axis}_um"]
        if type(count) is not int or count < 1:
            raise ValueError(f"Pixel count on {axis} must be a positive integer")
        if not (math.isfinite(pitch) and math.isfinite(gap) and 0 < gap < pitch):
            raise ValueError(f"Gap on {axis} must be finite and between zero and pitch")
        if not math.isclose(device[f"l_{axis}"], count * pitch):
            raise ValueError(f"l_{axis} must equal count times pitch")
    sizes = [device["l_z"], *device["mesh_generation"].values()]
    if any(not math.isfinite(v) or v <= 0 for v in sizes):
        raise ValueError("Thickness and mesh spacings must be finite and positive")
    pads = pads_for(device)
    names = [p.name for p in pads]
    if names != [c["name"] for c in device["read_out_contact"]]:
        raise ValueError("Readout order must be iy * x_ele_num + ix")
    contacts = device["mesh"]["gmsh_mesh"]["contact"]
    expected = {"backplane", *names}
    if len(contacts) != len(expected) or {c["name"] for c in contacts} != expected:
        raise ValueError("Mesh requires all independent pixels and the backplane")
    if any(c["name"] != c["gmsh_name"] for c in contacts):
        raise ValueError("Contact names must match Gmsh physical names")
    physical_names = [
        entry["gmsh_name"] for entry in device["mesh"]["gmsh_mesh"]["region"] + contacts
    ] + ["insulator"]
    if len(set(physical_names)) != len(physical_names) or any(
        not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name) for name in physical_names
    ):
        raise ValueError(
            "DEVSIM physical names must be unique identifiers using letters, "
            "digits and underscores"
        )
    if device["bias"]["electrode"] != "backplane":
        raise ValueError("This model biases the backplane")
    return pads


def subdivide(breaks: list[float], spacings: list[float]) -> list[float]:
    result = [breaks[0]]
    for low, high, step in zip(breaks, breaks[1:], spacings):
        count = max(1, math.ceil((high - low) / step))
        result.extend(low + (high - low) * k / count for k in range(1, count + 1))
    return result


def cross(a: Point, b: Point) -> Point:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def subtract(a: Point, b: Point) -> Point:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def volume(points: list[Point], tet: Tet) -> float:
    p, q, r, s = (points[i] for i in tet)
    a, b, c = subtract(q, p), subtract(r, p), subtract(s, p)
    return sum(x * y for x, y in zip(a, cross(b, c))) / 6


def area(points: list[Point], face: Face) -> float:
    p, q, r = (points[i] for i in face)
    return math.sqrt(sum(v * v for v in cross(subtract(q, p), subtract(r, p)))) / 2


def build_mesh(device: dict[str, Any]) -> Mesh:
    """Return a conforming mesh; reject inverted, cracked or shorted geometry."""
    pads = validate_definition(device)
    settings = device["mesh_generation"]
    axes = []
    for axis in ("x", "y"):
        gap = device["pixel_geometry"][f"gap_{axis}_um"]
        boundaries = {0.0, float(device[f"l_{axis}"])}
        boundaries.update(getattr(p, f"{axis}{end}") for p in pads for end in (0, 1))
        breaks = sorted(boundaries)
        steps = [
            min(settings["lateral_step_um"], gap / 2)
            if high - low <= gap
            else settings["lateral_step_um"]
            for low, high in zip(breaks, breaks[1:])
        ]
        axes.append(subdivide(breaks, steps))
    thickness = float(device["l_z"])
    layer = min(settings["depth_step_um"], thickness / 4)
    axes.append(
        subdivide(
            [0, layer, thickness - layer, thickness],
            [
                settings["surface_step_um"],
                settings["depth_step_um"],
                settings["surface_step_um"],
            ],
        )
    )
    nx, ny, nz = map(len, axes)
    points: list[Point] = list(product(axes[0], axes[1], axes[2]))

    def node(ix: int, iy: int, iz: int) -> int:
        return (ix * ny + iy) * nz + iz

    tetrahedra = []
    faces: Counter[tuple[int, ...]] = Counter()
    volumes = []
    corners = (
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    )
    for ix, iy, iz in product(range(nx - 1), range(ny - 1), range(nz - 1)):
        cube = [node(ix + dx, iy + dy, iz + dz) for dx, dy, dz in corners]
        for a, b, c, d in CUBE_TETS:
            tet = (cube[a], cube[b], cube[c], cube[d])
            tetrahedra.append(tet)
            volumes.append(volume(points, tet))
            for face in (
                (tet[1], tet[2], tet[3]),
                (tet[0], tet[2], tet[3]),
                (tet[0], tet[1], tet[3]),
                (tet[0], tet[1], tet[2]),
            ):
                faces[tuple(sorted(face))] += 1
    surfaces: dict[str, list[Face]] = defaultdict(list)
    for indices, count in faces.items():
        if count == 2:
            continue
        if count != 1:
            raise ValueError("Non-manifold tetrahedral face")
        face = (indices[0], indices[1], indices[2])
        vertices = [points[i] for i in face]
        name = "insulator"
        if all(p[2] == 0 for p in vertices):
            name = "backplane"
        elif all(p[2] == thickness for p in vertices):
            cx = sum(p[0] for p in vertices) / 3
            cy = sum(p[1] for p in vertices) / 3
            for pad in pads:
                if pad.x0 < cx < pad.x1 and pad.y0 < cy < pad.y1:
                    name = pad.name
                    break
        elif not any(
            all(p[j] == bound for p in vertices)
            for j, length in ((0, device["l_x"]), (1, device["l_y"]))
            for bound in (0, length)
        ):
            raise ValueError("Unmatched face inside the diamond")
        surfaces[name].append(face)
    expected_volume = device["l_x"] * device["l_y"] * thickness
    if min(volumes) <= 0 or not math.isclose(
        math.fsum(volumes), expected_volume, rel_tol=1e-10
    ):
        raise ValueError("Invalid tetrahedral orientation or total volume")
    areas = {
        name: math.fsum(area(points, f) for f in group)
        for name, group in surfaces.items()
    }
    contact_nodes: dict[str, set[int]] = {}
    for name in ["backplane"] + [p.name for p in pads]:
        ids = {i for face in surfaces[name] for i in face}
        if not ids or any(ids & previous for previous in contact_nodes.values()):
            raise ValueError(f"Missing or shorted contact: {name}")
        contact_nodes[name] = ids
    for pad in pads:
        expected = (pad.x1 - pad.x0) * (pad.y1 - pad.y0)
        if not math.isclose(areas[pad.name], expected, rel_tol=1e-10):
            raise ValueError(f"Incorrect pad area: {pad.name}")
    lx, ly = device["l_x"], device["l_y"]
    if not math.isclose(areas["backplane"], lx * ly, rel_tol=1e-10):
        raise ValueError("Backplane does not cover the bottom surface")
    expected_area = 2 * (lx * ly + thickness * (lx + ly))
    if not math.isclose(math.fsum(areas.values()), expected_area, rel_tol=1e-10):
        raise ValueError("Incomplete boundary surface")
    summary = {
        "device": device["det_name"],
        "nodes": len(points),
        "tetrahedra": len(tetrahedra),
        "grid_shape": [nx, ny, nz],
        "detector_dimensions_um": [lx, ly, thickness],
        "gmsh_coordinates": "(detector z, detector x, detector y) in cm",
        "volume_um3": math.fsum(volumes),
        "minimum_tet_volume_um3": min(volumes),
        "surface_area_um2": areas,
        "contact_nodes": {name: len(ids) for name, ids in contact_nodes.items()},
        "contacts_disjoint": True,
        "boundary_complete": True,
        "readout_order": [p.name for p in pads],
        "field_solved": False,
    }
    return Mesh(points, tetrahedra, dict(surfaces), summary)


def write_msh(path: Path, device: dict[str, Any], mesh: Mesh) -> None:
    """Write physical surface triangles and volume tetrahedra in cm."""
    path.parent.mkdir(parents=True, exist_ok=True)
    names = ["backplane"] + [p.name for p in pads_for(device)] + ["insulator"]
    tags = {name: i + 1 for i, name in enumerate(names)}
    volume_tag = len(names) + 1
    volume_name = device["mesh"]["gmsh_mesh"]["region"][0]["gmsh_name"]
    count = len(mesh.tetrahedra) + sum(map(len, mesh.surfaces.values()))
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(
            f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n{volume_tag}\n"
        )
        for name in names:
            stream.write(f'2 {tags[name]} "{name}"\n')
        stream.write(f'3 {volume_tag} "{volume_name}"\n$EndPhysicalNames\n')
        stream.write(f"$Nodes\n{len(mesh.points)}\n")
        for i, (x, y, z) in enumerate(mesh.points, 1):
            stream.write(f"{i} {z * 1e-4:.15g} {x * 1e-4:.15g} {y * 1e-4:.15g}\n")
        stream.write(f"$EndNodes\n$Elements\n{count}\n")
        element = 0
        for name in names:
            for face in mesh.surfaces[name]:
                element += 1
                ids = " ".join(str(i + 1) for i in face)
                stream.write(f"{element} 2 2 {tags[name]} {tags[name]} {ids}\n")
        for tet in mesh.tetrahedra:
            element += 1
            ids = " ".join(str(i + 1) for i in tet)
            stream.write(f"{element} 4 2 {volume_tag} {volume_tag} {ids}\n")
        stream.write("$EndElements\n")


def generate_mesh(destination: str | Path | None = None) -> Path:
    """Generate this detector only; return its mesh path."""
    device = read_definition()
    path = DEFINITION.parent / device["mesh"]["gmsh_mesh"]["file"]
    if destination is not None:
        path = Path(destination)
    mesh = build_mesh(device)
    write_msh(path, device, mesh)
    path.with_suffix(".summary.json").write_text(
        json.dumps(mesh.summary, indent=2) + "\n", encoding="utf-8"
    )
    return path


def draw_layout(device: dict[str, Any], destination: Path) -> None:
    # Plotting is optional; mesh generation uses only the standard library.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    fig, (top, side) = plt.subplots(1, 2, figsize=(10.8, 5))
    for pad in pads_for(device):
        x0, y0 = pad.x0 / 1000, pad.y0 / 1000
        top.add_patch(
            Rectangle(
                (x0, y0),
                (pad.x1 - pad.x0) / 1000,
                (pad.y1 - pad.y0) / 1000,
                facecolor="#69b4d5",
                edgecolor="#204860",
            )
        )
        top.text(
            (pad.x0 + pad.x1) / 2000,
            (pad.y0 + pad.y1) / 2000,
            f"({pad.ix}, {pad.iy})\nCH {pad.iy * device['x_ele_num'] + pad.ix + 1}",
            ha="center",
            va="center",
            fontsize=9,
        )
    width, height = device["l_x"] / 1000, device["l_z"] / 1000
    top.set(
        xlim=(0, width),
        ylim=(0, device["l_y"] / 1000),
        xlabel="x (mm)",
        ylabel="y (mm)",
        title="Independent surface electrodes",
    )
    top.set_aspect("equal")
    side.add_patch(
        Rectangle((0, 0), width, height, facecolor="#e6f0f6", edgecolor="#456")
    )
    for pad in pads_for(device):
        if pad.iy == device["y_ele_num"] // 2:
            side.plot(
                [pad.x0 / 1000, pad.x1 / 1000], [height, height], color="#247ca5", lw=5
            )
    side.plot([0, width], [0, 0], color="#d99133", lw=5)
    side.text(
        width / 2,
        height / 2,
        f"Diamond\n{device['l_z']:g} um",
        ha="center",
        va="center",
    )
    side.text(width / 2, height + 0.05, "Pixel electrodes: 0 V", ha="center")
    side.text(
        width / 2,
        -0.07,
        f"Backplane: {device['bias']['voltage']:+g} V",
        ha="center",
        va="top",
    )
    side.set(
        xlim=(-0.1, width + 0.1),
        ylim=(-0.25, height + 0.25),
        xlabel="x (mm)",
        ylabel="z (mm)",
        title="Central section (z scale enlarged)",
    )
    fig.suptitle(
        f"Diamond pixel detector: {device['l_x'] / 1000:g} x {device['l_y'] / 1000:g} mm"
        f", {device['x_ele_num']} x {device['y_ele_num']} pixels\n"
        f"Pitch: {device['p_x']:g} um; initial gap: {device['pixel_geometry']['gap_x_um']:g} um",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(destination, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--plot",
        action="store_true",
        help="Also write geometry.png; requires matplotlib",
    )
    args = parser.parse_args()
    path = generate_mesh()
    if args.plot:
        draw_layout(read_definition(), path.parent / "geometry.png")
    print(f"Mesh: {path}")
    print("Geometry checks passed. Electric and weighting fields have not been solved.")


if __name__ == "__main__":
    main()
