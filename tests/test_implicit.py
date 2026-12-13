"""Tests for the implicit (Warp) lattice backend. Run on the CPU so they work
without a GPU; the kernels are identical on CUDA."""

import numpy as np
import pytest

import lq.implicit as li
from lq.implicit import _device
from lq.implicit._grid import resolve_voxel_size

CPU = dict(device="cpu")
BEAMS = (10.0, 1.0, 1.5, 1.2, 1.8, 2, 1, 2)
SHEET = (20.0, 1.0, 2.0, 1, 1, 2)

LATTICES = {
    "bcc": lambda **k: li.bcc_heterogeneous_lattice(*BEAMS, **k),
    "bccz": lambda **k: li.bcc_heterogeneous_lattice(*BEAMS, topology="bccz", **k),
    "fcc": lambda **k: li.fcc_heterogeneous_lattice(*BEAMS, **k),
    "sfccz": lambda **k: li.fcc_heterogeneous_lattice(*BEAMS, type="sfccz", **k),
    "fbcc": lambda **k: li.fbcc_heterogeneous_lattice(*BEAMS, **k),
    "sfbccz": lambda **k: li.fbcc_heterogeneous_lattice(*BEAMS, type="sfbccz", **k),
    "cubic": lambda **k: li.cubic_heterogeneous_lattice(*BEAMS, **k),
    "diamond": lambda **k: li.diamond_heterogeneous_lattice(*BEAMS, **k),
    "tco": lambda **k: li.tco_heterogeneous_lattice(*BEAMS, **k),
    "tcubic": lambda **k: li.tcubic_heterogeneous_lattice(*BEAMS, 0.2, 0.8, **k),
    "rco": lambda **k: li.rco_heterogeneous_lattice(*BEAMS, 0.5, 0.8, "linear_truncation", **k),
    "martensite": lambda **k: li.fcc_martensite(10, 1, 1.2, 1, 2, 2, **k),
    "cylinder": lambda **k: li.cylinder(2, 45, 10, 10, 1, 2, 10, 30, **k),
    "gyroid": lambda **k: li.gyroid_heterogeneous_lattice(*SHEET, **k),
    "schwartz_p": lambda **k: li.schwartz_p_heterogeneous_lattice(*SHEET, rule="sin", **k),
    "schwartz_d": lambda **k: li.schwartz_d_heterogeneous_lattice(*SHEET, rule="parabola", **k),
    "transition": lambda **k: li.transition_layer(1.0, 2.0, 20.0, 1, 2, "Y-", **k),
}


@pytest.mark.parametrize("name", LATTICES)
def test_mesh_is_closed_and_oriented(name):
    m = LATTICES[name](**CPU)
    assert m.n_triangles > 0
    assert m.is_watertight()
    assert m.volume() > 0


@pytest.mark.parametrize("fn, area", [
    (li.gyroid_homogeneous_lattice, 3.092),
    (lambda L, t, *n, **k: li.schwartz_p_heterogeneous_lattice(L, t, t, *n, **k), 2.345),
    (lambda L, t, *n, **k: li.schwartz_d_heterogeneous_lattice(L, t, t, *n, **k), 1.919),
])
def test_sheet_volume_matches_surface_area(fn, area):
    # Mid-surface area of one cell is area * L^2, so volume ~ area * L^2 * t.
    m = fn(20.0, 1.0, 1, 1, 1, **CPU)
    assert m.volume() == pytest.approx(area * 400 * 1.0, rel=0.05)
    lo, hi = m.bounds()
    np.testing.assert_allclose(lo, 0, atol=1e-3)
    np.testing.assert_allclose(hi, 20, atol=1e-3)


def test_sheet_grading_lies_between_extremes():
    kw = dict(voxel_size=0.25, **CPU)
    thin = li.gyroid_homogeneous_lattice(20, 1.0, 1, 1, 3, **kw).volume()
    thick = li.gyroid_homogeneous_lattice(20, 2.0, 1, 1, 3, **kw).volume()
    assert thin < li.gyroid_heterogeneous_lattice(20, 1.0, 2.0, 1, 1, 3, **kw).volume() < thick


def test_single_strut_volume():
    m = li.beam_lattice([[(0, 0, 0), (6, 0, 8)]], 0.5, voxel_size=0.1, **CPU)
    assert m.volume() == pytest.approx(np.pi * 0.25 * 10 + np.pi / 6, rel=0.02)


def test_shared_struts_take_the_larger_radius():
    one = li.beam_lattice([[(0, 0, 0), (9, 0, 0)]], 1.0, voxel_size=0.2, **CPU)
    two = li.beam_lattice([[(9, 0, 0), (0, 0, 0)], [(0, 0, 0), (9, 0, 0)]], [0.5, 1.0], voxel_size=0.2, **CPU)
    assert two.volume() == pytest.approx(one.volume())


def test_bcc_position_and_rotation():
    m = li.bcc_heterogeneous_lattice(10, 1, 1, 1.2, 1.2, 1, 1, 2, position=(5, 0, 0), rotation=(0, 90, 0), **CPU)
    lo, hi = m.bounds()  # Z turns into X
    np.testing.assert_allclose(lo, [4.4, -0.6, -10.6], atol=0.05)
    np.testing.assert_allclose(hi, [25.6, 10.6, 0.6], atol=0.05)


def test_voxel_size_rule():
    assert resolve_voxel_size(0.9, 3) == pytest.approx(0.3)
    assert resolve_voxel_size(0.9, 3, printer_resolution=0.4) == pytest.approx(0.4)
    assert resolve_voxel_size(0.9, 3, printer_resolution=0.05) == pytest.approx(0.3)
    assert resolve_voxel_size(0.9, 3, voxel_size=0.1, printer_resolution=0.4) == pytest.approx(0.1)
    with pytest.warns(UserWarning, match="two voxels"):
        resolve_voxel_size(0.9, 3, voxel_size=0.6)
    with pytest.raises(ValueError):
        resolve_voxel_size(0.9, 3, voxel_size=0)


def test_falls_back_to_cpu_when_gpu_fails(monkeypatch):
    monkeypatch.setattr(_device.wp, "get_cuda_device_count", lambda: 1)

    def build(device):
        if device != "cpu":
            raise RuntimeError("out of memory")
        return device

    with pytest.warns(UserWarning, match="out of memory"):
        assert _device.run_on_device(build) == "cpu"
    with pytest.raises(RuntimeError):
        _device.run_on_device(build, "cuda:0")


def test_invalid_arguments():
    with pytest.raises(ValueError):
        li.gyroid_heterogeneous_lattice(20, 1, 2, 1, 1, 1, direction="w", **CPU)
    with pytest.raises(ValueError):
        li.cubic_heterogeneous_lattice(*BEAMS, rule="cosine", **CPU)
    with pytest.raises(TypeError):
        li.fcc_heterogeneous_lattice(*BEAMS, type="bcc", **CPU)
    with pytest.raises(ValueError):
        li.rco_heterogeneous_lattice(*BEAMS, 0.5, 1.5, **CPU)


def test_write_stl(tmp_path):
    m = li.gyroid_homogeneous_lattice(20, 1.0, 1, 1, 1, **CPU)
    path = tmp_path / "g.stl"
    m.write_stl(path)
    assert path.stat().st_size == 84 + 50 * m.n_triangles
