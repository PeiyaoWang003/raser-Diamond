from __future__ import annotations

from copy import deepcopy
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, ClassVar
import unittest

from raser.components.device.diamond_pixel import (
    Mesh,
    area,
    build_mesh,
    pads_for,
    read_definition,
    validate_definition,
    volume,
    write_msh,
)


class DiamondPixelMeshTests(unittest.TestCase):
    device: ClassVar[dict[str, Any]]
    mesh: ClassVar[Mesh]

    @classmethod
    def setUpClass(cls) -> None:
        cls.device = read_definition()
        cls.mesh = build_mesh(cls.device)

    def test_volume_and_all_tetrahedral_orientations(self) -> None:
        volumes = [volume(self.mesh.points, tet) for tet in self.mesh.tetrahedra]
        self.assertGreater(min(volumes), 0)
        self.assertAlmostEqual(math.fsum(volumes), 4500 * 4500 * 500, places=4)

    def test_electrodes_are_separated_and_have_physical_area(self) -> None:
        contacts: dict[str, set[int]] = {}
        for name in ["backplane"] + [pad.name for pad in pads_for(self.device)]:
            faces = self.mesh.surfaces[name]
            ids = {i for face in faces for i in face}
            for other in contacts.values():
                self.assertFalse(ids & other, "Electrode contacts must not share nodes")
            contacts[name] = ids
            expected = 4500**2 if name == "backplane" else 1400**2
            self.assertAlmostEqual(
                math.fsum(area(self.mesh.points, face) for face in faces), expected
            )
            z = 0 if name == "backplane" else 500
            self.assertTrue(all(self.mesh.points[i][2] == z for i in ids))
        self.assertEqual(len(contacts), 10)

    def test_gap_and_outer_edges_are_insulating(self) -> None:
        points = self.mesh.points
        gaps = [
            face
            for face in self.mesh.surfaces["insulator"]
            if all(points[i][2] == 500 for i in face)
        ]
        self.assertTrue(gaps)
        expected = 4500**2 - 9 * 1400**2
        self.assertAlmostEqual(math.fsum(area(points, face) for face in gaps), expected)

    def test_mesh_export_uses_legacy_axis_order_and_centimetres(self) -> None:
        with TemporaryDirectory() as directory:
            path = Path(directory) / "pixel.msh"
            write_msh(path, self.device, self.mesh)
            lines = path.read_text(encoding="ascii").splitlines()
        begin = lines.index("$Nodes")
        count = int(lines[begin + 1])
        coordinates = [
            tuple(map(float, line.split()[1:]))
            for line in lines[begin + 2 : begin + 2 + count]
        ]
        bounds = [max(p[j] for p in coordinates) for j in range(3)]
        for observed, expected in zip(bounds, (0.05, 0.45, 0.45)):
            self.assertAlmostEqual(observed, expected)
        for observed_point, (x, y, z) in zip(coordinates, self.mesh.points):
            for value, expected in zip(observed_point, (z * 1e-4, x * 1e-4, y * 1e-4)):
                self.assertAlmostEqual(value, expected)
        self.assertIn('3 12 "Diamond_Pixel"', lines)

    def test_changed_gap_changes_pad_area_without_changing_bulk_volume(self) -> None:
        device = deepcopy(self.device)
        device["pixel_geometry"] = {"gap_x_um": 200, "gap_y_um": 300}
        mesh = build_mesh(device)
        self.assertAlmostEqual(mesh.summary["volume_um3"], 4500 * 4500 * 500, places=4)
        self.assertAlmostEqual(
            mesh.summary["surface_area_um2"]["pixel_1_1"], 1300 * 1200
        )

    def test_rejects_shorting_gap_and_inconsistent_array_extent(self) -> None:
        for key, value in (("gap_x_um", 0), ("gap_y_um", 1500)):
            device = deepcopy(self.device)
            device["pixel_geometry"][key] = value
            with self.assertRaises(ValueError):
                validate_definition(device)
        device = deepcopy(self.device)
        device["l_x"] = 4000
        with self.assertRaises(ValueError):
            validate_definition(device)

    def test_rejects_physical_names_that_devsim_cannot_parse(self) -> None:
        device = deepcopy(self.device)
        device["mesh"]["gmsh_mesh"]["region"][0]["gmsh_name"] = "Diamond-Pixel"
        with self.assertRaisesRegex(ValueError, "DEVSIM physical names"):
            validate_definition(device)

    def test_readout_channels_follow_xy_positions(self) -> None:
        pads = pads_for(self.device)
        self.assertEqual(
            [p.name for p in pads], [c["name"] for c in self.device["read_out_contact"]]
        )
        self.assertEqual(pads[4].name, "pixel_1_1")
        for index, pad in enumerate(pads):
            self.assertEqual(index, pad.iy * 3 + pad.ix)


if __name__ == "__main__":
    unittest.main()
