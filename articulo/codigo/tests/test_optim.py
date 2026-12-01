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


@pytest.mark.parametrize("bc", ["free", "fixed"])
def test_phi_is_descent_direction(make_problem, bc):
    """d = Phi(q) - q satisfies J'(q)[d] <= -2 kappa ||d||_K^2 (also with active constraints)."""
    from nematicon_oc.optim import _phi_direction

    P = make_problem(N=32, nz=100, nc=25, bc=bc, kappa=1e-3)
    rng = np.random.default_rng(2)
    for scale in (0.2, 1.0, 3.0):
        q = P.enforce_bc(5.0 + scale * np.cumsum(rng.standard_normal(26)) / 5.0)
        q[P.free] = np.clip(q[P.free], P.cfg.m, P.cfg.M)
        J, grad, _ = P.value_and_grad(q)
        d, res, _ = _phi_direction(P, q, grad)
        assert float(grad @ d) <= -2 * P.cfg.kappa * res**2 * (1 - 1e-9) - 0.0 or res < 1e-12


def test_rho_and_relative_stopping_rule(make_problem):
    """rho = 2 kappa ||Phi(q)-q||_K is recorded and the common rule rho <= rtol rho0 stops the solvers."""
    from nematicon_oc.optim import production_solve

    P = make_problem(N=32, nz=100, nc=25, bc="fixed", kappa=1e-1)
    out = production_solve(P, budget=300, rtol=1e-4)
    for name, r in out["results"].items():
        h = r.history
        assert np.allclose(h["rho"], 2 * P.cfg.kappa * h["residual"])
        assert r.rho <= 1e-4 * h["rho"][0] * (1 + 1e-9), (name, r.rho / h["rho"][0])
        assert r.counters["adjoint"] < 300  # stopped by the rule, not by the budget
    assert out["diff_inf"] < 1e-2 and out["best"] in out["results"]


def test_armijo_warm_start_is_default_and_cheaper(make_problem):
    P = make_problem(N=32, nz=100, nc=25, bc="fixed", kappa=1e-3)
    warm = fbsm_armijo(P, max_iter=8, rtol=0.0)
    plain = fbsm_armijo(P, max_iter=8, rtol=0.0, warm_start=False)
    assert warm.params["warm_start"] is True
    assert warm.counters["state"] < plain.counters["state"]
    assert not warm.history["increase"].any()
