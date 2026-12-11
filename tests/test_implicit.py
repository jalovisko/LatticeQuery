"""Tests for the implicit (Warp) lattice backend. Run on the CPU so they work
without a GPU; the kernels are identical on CUDA."""

import numpy as np
import pytest

from lq.implicit import gyroid_heterogeneous_lattice, gyroid_homogeneous_lattice

DEVICE = "cpu"
L = 20.0


def test_homogeneous_gyroid_is_closed_and_oriented():
    m = gyroid_homogeneous_lattice(L, 1.0, 1, 1, 1, device=DEVICE)
    assert m.n_triangles > 0
    assert m.is_watertight()
    assert m.volume() > 0


def test_bounds_match_lattice_box():
    m = gyroid_homogeneous_lattice(L, 1.0, 2, 1, 1, voxel_size=0.5, device=DEVICE)
    lo, hi = m.bounds()
    np.testing.assert_allclose(lo, [0, 0, 0], atol=1e-3)
    np.testing.assert_allclose(hi, [2 * L, L, L], atol=1e-3)


def test_volume_fraction_matches_gyroid_surface_area():
    # Gyroid area per volume is ~3.0919 / L, so a thin sheet has VF ~ 3.09 t / L.
    t = 1.0
    m = gyroid_homogeneous_lattice(L, t, 1, 1, 1, device=DEVICE)
    vf = m.volume() / L**3
    assert vf == pytest.approx(3.0919 * t / L, rel=0.05)


def test_grading_lies_between_extremes():
    kw = dict(voxel_size=0.25, device=DEVICE)
    thin = gyroid_homogeneous_lattice(L, 1.0, 1, 1, 3, **kw).volume()
    thick = gyroid_homogeneous_lattice(L, 2.0, 1, 1, 3, **kw).volume()
    graded = gyroid_heterogeneous_lattice(L, 1.0, 2.0, 1, 1, 3, direction="z", **kw)
    assert graded.is_watertight()
    assert thin < graded.volume() < thick


def test_invalid_direction():
    with pytest.raises(ValueError):
        gyroid_heterogeneous_lattice(L, 1.0, 2.0, 1, 1, 1, direction="w", device=DEVICE)


def test_write_stl(tmp_path):
    m = gyroid_homogeneous_lattice(L, 1.0, 1, 1, 1, voxel_size=1.0, device=DEVICE)
    path = tmp_path / "g.stl"
    m.write_stl(path)
    assert path.stat().st_size == 84 + 50 * m.n_triangles
