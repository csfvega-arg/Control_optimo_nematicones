"""Arrow 4: obstacle problem (PDAS), DST solvers, comparators, closed forms."""
import numpy as np
import pytest

from nematicon_oc.obstacle import (
    closed_form_obstacle, lie_trotter_obstacle, obstacle_lbfgsb, project_H1, projected_sor,
    solve_obstacle_qp, solve_poisson_dst, solve_poisson_dst_spectral, stiffness_matvec,
)

ZETA = 5.0


def hat_load(c, nc, bc):
    """Exact P1 load of the constant g = c."""
    D = ZETA / nc
    b = np.full(nc + 1, c * D)
    b[0] = b[-1] = 0.5 * c * D
    return b, D


def pfixed(q0, nc, bc, qz=None):
    pf = {0: q0}
    if bc == "fixed":
        pf[nc] = q0 if qz is None else qz
    return pf


def test_tridiagonal_equals_discrete_dst_to_roundoff():
    """No active constraints, bc fixed: tridiagonal solve == DST-I with discrete eigenvalues (1e-12)."""
    rng = np.random.default_rng(1)
    for nc in (16, 50, 128):
        D = ZETA / nc
        g = rng.standard_normal(nc + 1)
        load = D * g
        q0, qz = 5.0, 6.3
        p, info = solve_obstacle_qp(load, D, -1e9, 1e9, {0: q0, nc: qz}, "fixed")
        d = solve_poisson_dst(g[1:-1], q0, qz, ZETA, discrete=True)
        assert info.iterations == 1
        assert np.max(np.abs(p - d)) < 1e-12 * max(1.0, np.max(np.abs(p)))


def test_spectral_dst_converges_second_order_to_closed_form():
    """Draft's DST with continuous eigenvalues: error vs closed form (g = c) decays like Delta^2."""
    c, q0 = 0.3, 5.0
    ncs = np.array([16, 32, 64, 128, 256])
    errs = []
    for nc in ncs:
        z = np.linspace(0, ZETA, nc + 1)
        q = solve_poisson_dst_spectral(np.full(nc - 1, c), q0, q0, ZETA)
        ex, _ = closed_form_obstacle(z, c, q0, ZETA, 0.0, 100.0, "fixed")
        errs.append(np.max(np.abs(q - ex)))
    slope = -np.polyfit(np.log(ncs), np.log(errs), 1)[0]
    assert 1.7 < slope < 2.3, (slope, errs)


@pytest.mark.parametrize("bc", ["fixed", "free"])
def test_no_contact_closed_form(bc):
    """Without contact the P1 solution is exact at the nodes (quadratic solution): error << Delta^2."""
    c, q0 = 0.2, 5.0
    for nc in (10, 40, 160):
        b, D = hat_load(c, nc, bc)
        p, info = solve_obstacle_qp(b, D, 4.0, 8.0, pfixed(q0, nc, bc), bc)
        q, ci = closed_form_obstacle(np.linspace(0, ZETA, nc + 1), c, q0, ZETA, 4.0, 8.0, bc)
        assert not ci["contact"]
        assert np.max(np.abs(p - q)) < 1e-11 * nc**2  # round-off only: the P1 solution is nodally exact
        assert np.max(np.abs(p - q)) < D**2


@pytest.mark.parametrize("bc", ["fixed", "free"])
@pytest.mark.parametrize("c,m,M", [(2.0, 4.0, 8.0), (-2.0, 2.0, 8.0), (0.5, 4.0, 5.9)])
def test_contact_closed_form_order_two_and_kkt(bc, c, m, M):
    """With contact: KKT residual < 1e-12, error vs closed form has observed order ~2."""
    q0 = 5.0
    ncs = np.array([25, 50, 100, 200, 400])
    errs = []
    for nc in ncs:
        b, D = hat_load(c, nc, bc)
        p, info = solve_obstacle_qp(b, D, m, M, pfixed(q0, nc, bc), bc)
        assert info.converged
        assert info.kkt_residual < 1e-12, info.kkt_residual
        q, ci = closed_form_obstacle(np.linspace(0, ZETA, nc + 1), c, q0, ZETA, m, M, bc)
        assert ci["contact"]
        # multiplier signs: lam >= 0 on upper contact, <= 0 on lower contact
        assert np.all(info.lam[info.active_up] >= -1e-10)
        assert np.all(info.lam[info.active_lo] <= 1e-10)
        errs.append(np.sqrt(D * np.sum((p - q) ** 2)))  # discrete L2 error
    slope = -np.polyfit(np.log(ncs), np.log(errs), 1)[0]
    assert 1.6 < slope < 2.6, (slope, errs)


@pytest.mark.parametrize("bc", ["fixed", "free"])
def test_pdas_vs_independent_comparators(bc):
    """PDAS == projected SOR to 1e-8 (and == L-BFGS-B to 1e-6) on random loads with active contact."""
    rng = np.random.default_rng(5)
    nc = 40
    D = ZETA / nc
    for trial in range(4):
        z = np.linspace(0, ZETA, nc + 1)
        g = 25.0 * np.sin(2 * np.pi * z / ZETA * (1 + trial)) + rng.standard_normal(nc + 1)
        load = D * g
        pf = pfixed(5.0, nc, bc, 5.3)
        p, info = solve_obstacle_qp(load, D, 4.4, 5.9, pf, bc)
        assert info.active_up.any() or info.active_lo.any()
        s, _ = projected_sor(load, D, 4.4, 5.9, pf, bc, tol=1e-14)
        l, _ = obstacle_lbfgsb(load, D, 4.4, 5.9, pf, bc)
        assert np.max(np.abs(p - s)) < 1e-8
        # L-BFGS-B stalls at ~1e-8 (cond(K) ~ 4 (nc/zeta)^2 hurts a first-order method); 1e-6 is its limit
        assert np.max(np.abs(p - l)) < 1e-6


@pytest.mark.parametrize("bc", ["fixed", "free"])
def test_projection_idempotent_and_nonexpansive(bc):
    """project_H1 is idempotent and non-expansive in the K seminorm."""
    rng = np.random.default_rng(11)
    nc = 60
    D = ZETA / nc
    Knorm = lambda v: np.sqrt(v @ stiffness_matvec(v, D))
    for _ in range(20):
        w1 = 5.0 + 2.5 * np.cumsum(rng.standard_normal(nc + 1)) / np.sqrt(nc)
        w2 = w1 + 0.7 * np.cumsum(rng.standard_normal(nc + 1)) / np.sqrt(nc)
        w1[0] = w2[0] = 5.0  # same Dirichlet data
        if bc == "fixed":
            w1[-1] = w2[-1] = 5.0
        p1, _ = project_H1(w1, D, 4.5, 5.8, bc)
        p2, _ = project_H1(w2, D, 4.5, 5.8, bc)
        pp1, _ = project_H1(p1, D, 4.5, 5.8, bc)
        assert np.max(np.abs(pp1 - p1)) < 1e-11
        assert Knorm(p1 - p2) <= Knorm(w1 - w2) * (1 + 1e-10)
        assert p1[1:].min() >= 4.5 - 1e-12 and p1[1:].max() <= 5.8 + 1e-12


def test_lie_trotter_stopping_criterion():
    """The original criterion max|dq| < tol stops at a residual ~ tol/dt; diff/dt < tol does not."""
    nc, c, q0 = 128, 0.3, 5.0
    D = ZETA / nc
    g = np.full(nc + 1, c)
    q_ini = np.full(nc + 1, q0)
    z = np.linspace(0, ZETA, nc + 1)
    exact, _ = closed_form_obstacle(z, c, q0, ZETA, 4.0, 8.0, "fixed")
    spectral = solve_poisson_dst_spectral(np.full(nc - 1, c), q0, q0, ZETA)
    tol = 1e-4
    resid_old, resid_new = [], []
    for dt in (0.002, 0.001, 0.0005):
        qo, io = lie_trotter_obstacle(g, q_ini, ZETA, q0, q0, 4.0, 8.0, dt, 200.0, tol, 10**6, "diff")
        qn, inn = lie_trotter_obstacle(g, q_ini, ZETA, q0, q0, 4.0, 8.0, dt, 200.0, tol, 10**6, "diff_over_dt")
        assert io["converged"] and inn["converged"]
        resid_old.append(np.max(np.abs(qo - spectral)))
        resid_new.append(np.max(np.abs(qn - spectral)))
        assert np.max(np.abs(qn - exact)) < 1e-3
    # early stop: the old criterion leaves a much larger distance to the equilibrium than the new one
    assert all(o > 5 * n for o, n in zip(resid_old, resid_new))
