from __future__ import annotations

import math
from pathlib import Path

import pytest

from raser.components.device.diamond_pixel import generate_mesh
from raser.core.device.build_device import Detector

pytestmark = pytest.mark.devsim


def test_generated_mesh_imports_with_all_contacts_and_correct_bulk_volume(
    tmp_path: Path,
) -> None:
    import devsim
    from raser.core.field.create_mesh import DevsimMesh

    path = generate_mesh(tmp_path / "pixel.msh")
    detector = Detector("Diamond-Pixel")
    detector.device = "DiamondPixelImportTest"
    detector.device_dict["mesh"]["gmsh_mesh"]["file"] = str(path)
    importer = DevsimMesh(detector, {"weightfield": False})
    try:
        importer.createGmshMesh()
        device, region = detector.device, detector.region
        expected = {"backplane"} | {
            contact["name"] for contact in detector.read_out_contact
        }
        assert set(devsim.get_contact_list(device=device)) == expected
        assert list(devsim.get_region_list(device=device)) == [region]
        volume = math.fsum(
            devsim.get_node_model_values(
                device=device, region=region, name="NodeVolume"
            )
        )
        assert volume == pytest.approx(4500 * 4500 * 500 * 1e-12, rel=1e-10)
        contact_nodes: dict[str, set[int]] = {}
        depths = devsim.get_node_model_values(device=device, region=region, name="x")
        for contact in sorted(expected):
            nodes = {
                node
                for element in devsim.get_element_node_list(
                    device=device, region=region, contact=contact
                )
                for node in element
            }
            assert nodes
            for previous in contact_nodes.values():
                assert nodes.isdisjoint(previous)
            contact_nodes[contact] = nodes
            depth = 0.0 if contact == "backplane" else 0.05
            assert all(depths[node] == pytest.approx(depth) for node in nodes)
    finally:
        if detector.device in devsim.get_device_list():
            devsim.delete_device(device=detector.device)
        devsim.delete_mesh(mesh=detector.device)
