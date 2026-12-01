"""Tests that kill the mutations found by the round-1 review: the step of Phi (1/(2 kappa)), the free-end corner of the
stiffness matrix, and the duplicated stiffness implementations (grid.py vs obstacle.py)."""
import numpy as np
import pytest

from nematicon_oc import obstacle as ob
from nematicon_oc.grid import ControlMesh
from nematicon_oc.obstacle import phi_step


def dense_K(nc, Delta):
    """P1 stiffness matrix assembled element by element (independent of the banded/matvec implementations)."""
    K = np.zeros((nc + 1, nc + 1))
    for e in range(nc):
        K[e:e + 2, e:e + 2] += np.array([[1.0, -1.0], [-1.0, 1.0]]) / Delta
    return K


@pytest.mark.parametrize("bc", ["free", "fixed"])
def test_phi_equals_linear_solution_when_bounds_inactive(make_problem, bc):
    """kappa large and bounds inactive: Phi(q) = argmin 1/2 p^T K p - (b/kappa)^T p, i.e. K_FF p_F = b_F/kappa - K_FD q_D.
    The step of Phi is 1/(2 kappa): with 1/kappa instead the two sides would differ by a factor ~2 in (Phi(q) - q)."""
    P = make_problem(N=32, nz=100, nc=25, bc=bc, kappa=1e4)
    cfg, mesh = P.cfg, P.mesh
    q = P.enforce_bc(5.0 + 0.4 * np.sin(np.linspace(0, 3, 26)))
    _, grad, _ = P.value_and_grad(q)
    b = P.load_vector(q)
    s = P.sobolev_gradient(grad)
    phi, info = phi_step(q, s, cfg.kappa, mesh.Delta, cfg.m, cfg.M, bc=bc)
    assert not (info.active_up.any() or info.active_lo.any())
    K = dense_K(cfg.nc, mesh.Delta)
    F = np.arange(1, cfg.nc + 1) if bc == "free" else np.arange(1, cfg.nc)
    D = np.setdiff1d(np.arange(cfg.nc + 1), F)
    pF = np.linalg.solve(K[np.ix_(F, F)], b[F] / cfg.kappa - K[np.ix_(F, D)] @ q[D])
    expected = q.copy()
    expected[F] = pF
    assert np.max(np.abs(phi - expected)) < 1e-12
    assert np.max(np.abs(phi - q)) > 1e-7  # the test is not vacuous


@pytest.mark.parametrize("bc", ["free", "fixed"])
def test_sobolev_gradient_matches_dense_solve(make_problem, bc):
    P = make_problem(N=32, nz=100, nc=25, bc=bc, kappa=1e-3)
    rng = np.random.default_rng(4)
    g = rng.standard_normal(26)
    g[P.fixed] = 0.0
    s = P.sobolev_gradient(g)
    K = dense_K(25, P.mesh.Delta)
    F = np.arange(1, 26) if bc == "free" else np.arange(1, 25)
    ref = np.zeros(26)
    ref[F] = np.linalg.solve(K[np.ix_(F, F)], g[F])
    assert np.max(np.abs(s - ref)) < 1e-11 * max(1.0, np.abs(ref).max())
    assert np.all(s[P.fixed] == 0.0)


@pytest.mark.parametrize("bc", ["free", "fixed"])
def test_the_two_stiffness_implementations_agree(bc):
    """grid.ControlMesh (matvec, banded) and obstacle (matvec, _banded_K, free-range slice) against the dense assembly."""
    nc, zeta = 20, 5.0
    mesh = ControlMesh(zeta, nc, 4 * nc)
    D = mesh.Delta
    K = dense_K(nc, D)
    rng = np.random.default_rng(1)
    v = rng.standard_normal(nc + 1)
    assert np.max(np.abs(mesh.stiffness_matvec(v) - K @ v)) < 1e-12
    assert np.max(np.abs(ob.stiffness_matvec(v, D) - K @ v)) < 1e-12
    assert abs(mesh.seminorm2(v) - v @ K @ v) < 1e-12
    ab = mesh.stiffness_banded()
    assert np.max(np.abs(ab - ob._banded_K(nc + 1, D))) < 1e-14
    lo, hi = ob.free_range(nc, bc)
    sl = mesh.free_slice(bc)
    assert (sl.start, sl.stop) == (lo, hi)
    dense_band = np.zeros((3, hi - lo))
    Kff = K[lo:hi, lo:hi]
    dense_band[1] = np.diag(Kff)
    dense_band[0, 1:] = np.diag(Kff, 1)
    dense_band[2, :-1] = np.diag(Kff, -1)
    # (the corner slots ab[0, 0] and ab[2, -1] of a sliced band are unused by solve_banded: compare the rest)
    for band in (ab[:, lo:hi], ob._banded_K(nc + 1, D)[:, lo:hi]):
        diff = np.abs(band - dense_band)
        diff[0, 0] = diff[2, -1] = 0.0
        assert diff.max() < 1e-14
