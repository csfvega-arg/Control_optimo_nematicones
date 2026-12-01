"""State solver: conservation, elliptic residual, order, configuration."""
import numpy as np

from nematicon_oc.config import Config
from nematicon_oc.diagnostics import rel_l2_diff
from nematicon_oc.grid import make_grid
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.problems import nodal, q_ref_E1, vortex_beam
from nematicon_oc.state import elliptic_residual


def test_mass_conservation_default_params():
    """|‖u(zeta)‖²/‖u0‖² − 1| < 1e-9 with the default physical parameters (N=128, nz=400)."""
    cfg = Config(N=128, nz=400, nc=100)
    grid = make_grid(cfg.N, cfg.R)
    u0 = vortex_beam(grid)
    P = ControlProblem(cfg, u0, u0, grid=grid)
    for qn in (np.full(101, 5.0), nodal(q_ref_E1, cfg)):
        uend = P.solve_state(qn, store=False)
        drift = abs(grid.norm2(uend) / grid.norm2(u0) - 1.0)
        assert drift < 1e-9, drift


def test_elliptic_residual(default_problem):
    """Stored theta satisfies (-nu Lap + q) theta = |u|^2 to round-off at every stored node."""
    P = default_problem
    cfg = P.cfg
    qn = nodal(q_ref_E1, cfg)
    P.solve_state(qn, store=True)
    qf = P.mesh.q_fine(qn)
    worst = 0.0
    for n in range(0, cfg.nz + 1, 37):
        u = P.U[n]
        worst = max(worst, elliptic_residual(P.grid, cfg.nu, qf[n], P.TH[n], u.real**2 + u.imag**2))
    assert worst < 1e-12, worst


def test_integrator_order_four():
    """Error of u(zeta) vs nz has slope 4 (RK4 with integrating factor)."""
    grid = make_grid(32, 20.0)
    u0 = vortex_beam(grid)
    qn = np.array([5.0, 6.0])  # one control cell: nz must be a multiple of 4
    sols = {}
    for nz in (32, 64, 128, 256, 2048):
        P = ControlProblem(Config(N=32, nz=nz, nc=1, kappa=0.0), u0, u0, grid=grid)
        sols[nz] = P.solve_state(qn, store=False)
    ref = sols[2048]
    nzs = np.array([32, 64, 128, 256])
    err = np.array([np.sqrt(grid.norm2(sols[n] - ref) / grid.norm2(ref)) for n in nzs])
    slope = np.polyfit(np.log(1.0 / nzs), np.log(err), 1)[0]
    assert 3.8 < slope < 4.2, (slope, err)


def test_config_roundtrip():
    cfg = Config(N=64, nz=200, nc=50, bc="fixed", kappa=0.02)
    assert Config.from_json(cfg.to_json()) == cfg


def test_config_rejects_bad_mesh():
    import pytest

    with pytest.raises(ValueError):
        Config(nz=400, nc=200)  # 400 is not a multiple of 4*200
    with pytest.raises(ValueError):
        Config(bc="neumann")


def test_rel_l2_diff_nested_grids():
    g1, g2 = make_grid(32, 20.0), make_grid(64, 20.0)
    f = lambda g: np.exp(-(g.X**2 + g.Y**2) / 9.0).astype(complex)
    assert rel_l2_diff(g1, f(g1), g2, f(g2)) < 1e-14


def _free_gaussian(grid, z, w0):
    """Exact solution of i u_z + (1/2) Lap u = 0 with u(0) = exp(-r^2/w0^2) (2D)."""
    a = 1.0 + 2j * z / w0**2
    return np.exp(-(grid.X**2 + grid.Y**2) / (w0**2 * a)) / a


def test_free_propagation_exact_solution():
    """Linear limit (tiny amplitude => coupling term ~1e-12): u(zeta) matches the exact Gaussian
    solution of i u_z + Lap u/2 = 0 to < 1e-10 (checks the half-step factor exp(-i sigma h/4))."""
    w0, eps = 3.0, 1e-5
    cfg = Config(N=96, R=30.0, nz=400, nc=100, kappa=0.0)  # R large: periodic images ~ e^-45
    grid = make_grid(cfg.N, cfg.R)
    u0 = eps * _free_gaussian(grid, 0.0, w0)
    P = ControlProblem(cfg, u0, u0, grid=grid)
    uend = P.solve_state(np.full(101, 5.0), store=False)
    exact = eps * _free_gaussian(grid, cfg.zeta, w0)
    rel = np.sqrt(grid.norm2(uend - exact) / grid.norm2(exact))
    assert rel < 1e-10, rel


def test_free_backward_propagation_of_adjoint():
    """Adjoint integrator with the coupling switched off (U = theta = 0): p(zeta) = exact free solution
    at zeta must be mapped back to p(0) = u0 (checks the backward factor exp(+i sigma h/2) for step 2h)."""
    from nematicon_oc.adjoint import propagate_adjoint

    w0 = 3.0
    cfg = Config(N=96, R=30.0, nz=400, nc=100, kappa=0.0)  # R large: periodic images ~ e^-45
    grid = make_grid(cfg.N, cfg.R)
    U = np.zeros((cfg.nz + 1, cfg.N, cfg.N), dtype=complex)
    TH = np.zeros((cfg.nz + 1, cfg.N, cfg.N))
    pz = _free_gaussian(grid, cfg.zeta, w0)
    _, p0 = propagate_adjoint(grid, cfg.nu, U, TH, np.full(cfg.nz + 1, 5.0), pz, cfg.zeta / cfg.nz, cfg.nz,
                              want_p0=True)
    exact0 = _free_gaussian(grid, 0.0, w0)
    rel = np.sqrt(grid.norm2(p0 - exact0) / grid.norm2(exact0))
    assert rel < 1e-10, rel
