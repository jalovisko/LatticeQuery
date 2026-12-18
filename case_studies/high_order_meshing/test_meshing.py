"""Fast checks of the mesher and the finite-element solver (CPU).

    pytest case_studies/high_order_meshing
"""

import numpy as np
import pytest

import fields
from fem import homogenize, isotropic, quadrature
from adapt import adapt
from mesher import FACES, Mesh, _volumes, background, boundary_faces, mesh_cell

CELLS = {"gyroid": fields.gyroid(0.15), "schwartz_p": fields.schwartz_p(0.15), "schwartz_d": fields.schwartz_d(0.15),
         "bcc": fields.lattice("bcc", 0.1, 0.12), "rod": fields.rod(0.2)}


def test_quadrature_integrates_cubics():
    points, w = quadrature(2)
    assert w.sum() == pytest.approx(1 / 6)
    assert (w * points[:, 0] ** 3).sum() == pytest.approx(1 / 120)
    assert (w * points.prod(1)).sum() == pytest.approx(1 / 720)


@pytest.mark.parametrize("order", (1, 2))
def test_solid_cell_is_exact(order):
    r = homogenize(mesh_cell(fields.solid(), 4, order), xp=np)
    np.testing.assert_allclose(r.C, isotropic(), atol=1e-12)
    assert r.volume_fraction == pytest.approx(1)


@pytest.mark.parametrize("name", CELLS)
def test_mesh_is_closed_and_on_the_surface(name):
    f = CELLS[name]
    mesh = mesh_cell(f, 12)
    element, face = boundary_faces(mesh.tets)  # also raises on non-conforming faces
    triangles = mesh.tets[element[:, None], FACES[face]]
    # Every boundary vertex lies on the surface: no hidden holes or hanging faces.
    assert np.abs(f(mesh.points[np.unique(triangles)])).max() < 1e-6
    # A closed surface: every edge is shared by an even number of triangles.
    edges = np.sort(triangles[:, [(0, 1), (1, 2), (0, 2)]].reshape(-1, 2), axis=1)
    assert (np.unique(edges, axis=0, return_counts=True)[1] % 2 == 0).all()


def test_quadratic_rod_converges_fast():
    area = np.pi * 0.2 ** 2
    error = lambda n, order: abs(homogenize(mesh_cell(CELLS["rod"], n, order), xp=np).young_modulus((0, 0, 1)) / area - 1)
    assert error(12, 1) > 1e-2
    assert error(12, 2) < 1e-4


def test_gyroid_is_cubic_and_cut_anywhere():
    C = homogenize(mesh_cell(CELLS["gyroid"], 12), xp=np).C
    assert np.ptp(np.diag(C)[:3]) < 1e-2 * C[0, 0]
    assert np.abs(C[:3, 3:]).max() < 1e-2 * C[0, 0]
    shifted = lambda p: CELLS["gyroid"](p + [0.13, 0.29, 0.41])
    np.testing.assert_allclose(homogenize(mesh_cell(shifted, 12), xp=np).C, C, atol=1e-2 * C[0, 0])


def test_element_stiffness_energy_of_a_quadratic_field():
    # One curved-node-free Tet10 under u = (x^2, 0, 0): energy = 1/2 (lam + 2 mu) int 4 x^2.
    v = np.array([[0, 0, 0], [0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]])
    from mesher import EDGES, shape_gradients
    x = np.concatenate([v, v[EDGES].mean(1)])
    points, w = quadrature(3)
    dN = shape_gradients(points, 10)
    J = np.einsum("qna,ni->qia", dN, x)
    G = np.einsum("qna,qai->qni", dN, np.linalg.inv(J))
    strain = np.einsum("n,qni->qi", x[:, 0] ** 2, G)
    integral = (w * np.linalg.det(J) * strain[:, 0] ** 2).sum()
    assert integral == pytest.approx(4 * 0.3 ** 5 / 60)
    assert np.abs(strain[:, 1:]).max() < 1e-12


def test_local_refinement_stays_conforming():
    grid = background(5)
    rng = np.random.default_rng(0)
    for _ in range(4):
        grid = grid.refine(rng.choice(len(grid.tets), 30, replace=False))
        assert np.abs(_volumes(grid.points, grid.tets)).sum() / 6 == pytest.approx(1)
        assert len(boundary_faces(grid.tets)[0]) == 0  # raises if a face has more than two elements
    assert Mesh(grid.points, grid.tets).min_dihedral()[0] > 44
    mesh = mesh_cell(CELLS["bcc"], grid)
    triangles = mesh.tets[:, :4][boundary_faces(mesh.tets)[0]]
    assert len(triangles) and mesh.parents.max() < len(grid.tets)


def test_adaptivity_lowers_the_estimate_and_the_stiffness():
    _, _, history = adapt(CELLS["bcc"], 10, tol=0, max_steps=5, xp=np)
    estimate = [h["discretisation"] + h["geometry"] for h in history]
    assert estimate[-1] < 0.5 * estimate[0]
    assert history[-1]["E100"] < history[0]["E100"]
