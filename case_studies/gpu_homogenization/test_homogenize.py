"""Fast checks of the homogenization solver (CPU, small grids).

    pytest case_studies/gpu_homogenization
"""

import numpy as np
import pytest

import microstructures as ms
from homogenize import cp, homogenize, lame
from validate import backus, bulk_shear, hashin_shtrikman_upper


def test_homogeneous_solid_is_exact():
    r = homogenize(np.ones((9, 9, 9)), xp=np)
    lam, mu = lame(1.0, 0.3)
    assert r.cubic() == pytest.approx((lam + 2 * mu, lam, mu))
    assert r.young_modulus((1, 2, 3)) == pytest.approx(1.0)


@pytest.mark.parametrize("n, layers", [(15, 4), (15, 8), (17, 5)])
def test_laminate_matches_backus(n, layers):
    phi = np.zeros((n, n, n))
    phi[:, :, :layers] = 1
    r = homogenize(phi, xp=np)
    np.testing.assert_allclose(r.C, backus(layers / n), atol=1e-8)


def test_gyroid_symmetry_and_bounds():
    r = homogenize(ms.gyroid_sheet(17, 0.15), xp=np)
    C = r.C
    # Cubic symmetry, up to voxel sampling.
    assert np.ptp(np.diag(C)[:3]) < 1e-3 * C[0, 0]
    assert np.ptp(np.diag(C)[3:]) < 1e-3 * C[0, 0]
    assert np.abs(C[:3, 3:]).max() < 1e-3 * C[0, 0]
    K, G = bulk_shear(C)
    Kb, Gb = hashin_shtrikman_upper(r.volume_fraction)
    assert 0 < K <= Kb and 0 < G <= Gb


@pytest.mark.skipif(cp is None, reason="CuPy not installed")
def test_gpu_matches_cpu():
    try:
        cp.cuda.runtime.getDeviceCount()
    except Exception:
        pytest.skip("No GPU")
    phi = ms.gyroid_sheet(17, 0.15)
    np.testing.assert_allclose(homogenize(phi, xp=cp).C, homogenize(phi, xp=np).C, atol=1e-10)
