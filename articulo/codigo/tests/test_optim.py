"""Optimisers: descent properties on a small problem."""
import numpy as np
import pytest

from nematicon_oc.optim import fbsm_armijo, fbsm_relajado, lbfgsb, pg_L2_armijo, spg_H1, stationarity_residual


@pytest.fixture(scope="module")
def small(make_problem):
    return make_problem(N=32, nz=100, nc=25, bc="free", kappa=1e-3)


def test_fbsm_armijo_monotone(small):
    r = fbsm_armijo(small, max_iter=12)
    J = r.history["J"]
    assert np.all(np.diff(J) <= 1e-12 * np.abs(J[:-1]))
    assert J[-1] < 0.5 * J[0]
    assert not r.history["increase"].any()


def test_spg_nonmonotone_bounded(small):
    r = spg_H1(small, max_iter=15, memory=5)
    J = r.history["J"]
    assert J[-1] < 0.5 * J[0]
    # GLL guarantee: J_{k+1} <= max(J_{k-4..k}) (up to the Armijo slack, which is <= 0)
    for k in range(len(J) - 1):
        assert J[k + 1] <= max(J[max(0, k - 4):k + 1]) * (1 + 1e-12)


def test_pg_L2_monotone(small):
    r = pg_L2_armijo(small, max_iter=10)
    assert not r.history["increase"].any()


def test_lbfgsb_reduces_J_and_stays_in_box(small):
    r = lbfgsb(small, max_fun=30)
    assert r.J < 0.5 * r.history["J"][0]
    cfg = small.cfg
    assert r.q.min() >= cfg.m - 1e-12 and r.q.max() <= cfg.M + 1e-12


def test_fbsm_relajado_runs_and_counts(small):
    r = fbsm_relajado(small, eta=0.1, n_iter=5)
    assert len(r.history["J"]) == 6
    assert r.counters["state"] == 6 and r.counters["adjoint"] == 6  # n_iter + 1 gradient evaluations


def test_stationarity_residual_vanishes_when_g_zero(make_problem):
    """Target = u[q=5]: q = 5 (constant) is a stationary point: gradient 0, Phi(q) = q."""
    P = make_problem(N=32, nz=100, nc=25, bc="free", kappa=1e-3, target="ref")
    # replace the target by u[q == 5](zeta): exact minimiser is q == 5
    from nematicon_oc.gradient import ControlProblem
    from nematicon_oc.problems import make_target
    qc = np.full(26, 5.0)
    P2 = ControlProblem(P.cfg, P.u0, make_target(P.cfg, P.grid, P.u0, qc), grid=P.grid)
    assert stationarity_residual(P2, qc) < 1e-10
