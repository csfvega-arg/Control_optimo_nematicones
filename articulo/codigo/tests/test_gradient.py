"""Adjoint gradient vs finite differences, Taylor test, AMOP variants, Simpson load."""
import numpy as np
import pytest

from nematicon_oc.gradient import simpson_load


def _directions(nc, bc, rng, n=3):
    out = []
    z = np.linspace(0, 1, nc + 1)
    out.append(np.sin(np.pi * z) * z)  # smooth, vanishes at 0 and 1
    for _ in range(n - 1):
        d = np.zeros(nc + 1)
        d[1:nc] = rng.standard_normal(nc - 1)
        d = np.convolve(d, np.ones(3) / 3, "same") if rng.random() < 0.5 else d
        out.append(d)
    for d in out:
        d[0] = 0.0
        if bc == "fixed":
            d[-1] = 0.0
    if bc == "free":  # make sure the free end is exercised too
        out[0] = z**2 * np.cos(2 * z)
        out[0][0] = 0.0
    return out


def _fd(P, q, d, eps=1e-4):
    return (P.value(q + eps * d, store=False) - P.value(q - eps * d, store=False)) / (2 * eps)


@pytest.mark.parametrize("bc", ["free", "fixed"])
@pytest.mark.parametrize("kappa", [0.0, 1e-2])
def test_gradient_vs_finite_differences(make_problem, bc, kappa):
    """Relative error of J'(q)[dq] (corrected adjoint) vs centred differences of J_h < 1e-6.

    Threshold justification: with this smooth q the measured worst error over the 3 directions is 3.3e-8 for every
    (bc, kappa) combination (N=64, nz=400, nc=100), i.e. a ~30x margin; the error is the O(h^4) time-discretisation difference
    between the discrete adjoint used here (continuous adjoint integrated with step 2h) and the exact gradient of J_h, plus the
    O(eps^2) = 1e-8 error of the centred finite difference (eps = 1e-4). Round-off in the FD is ~1e-11.
    """
    P = make_problem(N=64, nz=400, nc=100, bc=bc, kappa=kappa)
    rng = np.random.default_rng(7)
    q = P.enforce_bc(5.0 + 0.8 * np.sin(2 * np.pi * np.linspace(0, 1, 101)) * np.linspace(0, 1, 101))
    J, grad, _ = P.value_and_grad(q)
    worst = 0.0
    for d in _directions(100, bc, rng):
        fd = _fd(P, q, d)
        ad = float(grad @ d)
        worst = max(worst, abs(ad - fd) / abs(fd))
    assert worst < 1e-6, worst


@pytest.mark.parametrize("bc", ["free", "fixed"])
def test_gradient_rough_control(make_problem, bc):
    """Rough nodal control (jumps of ~0.5 between neighbouring nodes): the P1 kinks make the adjoint integrand
    much less smooth, so the O(h^4) constant grows. Measured worst relative error: 2.2e-4 (fixed), 3.1e-4 (free), so the
    documented tolerance is 1e-3 (~3x margin); the smooth-control test above keeps the sharp 1e-6 threshold."""
    P = make_problem(N=64, nz=400, nc=100, bc=bc, kappa=1e-2)
    rng = np.random.default_rng(11)
    q = P.enforce_bc(np.clip(5.0 + 0.5 * rng.standard_normal(101), 4.2, 6.0))
    _, grad, _ = P.value_and_grad(q)
    for d in _directions(100, bc, rng):
        fd = _fd(P, q, d)
        assert abs(float(grad @ d) - fd) / abs(fd) < 1e-3


def test_taylor_slope_two(default_problem):
    """|J(q+eps d) - J(q) - eps grad.d| ~ eps^2 over a range of eps (slope in [1.9, 2.1])."""
    P = default_problem
    rng = np.random.default_rng(3)
    q = np.full(101, 5.0) + 0.5 * np.sin(np.linspace(0, 3, 101))
    d = np.convolve(rng.standard_normal(101), np.ones(7) / 7, "same")
    d[0] = 0.0
    J0, grad, _ = P.value_and_grad(q)
    gd = float(grad @ d)
    eps = 10.0 ** np.arange(-2, -5.1, -0.5)
    R = np.array([abs(P.value(q + e * d, store=False) - J0 - e * gd) for e in eps])
    slope = np.polyfit(np.log(eps), np.log(R), 1)[0]
    assert 1.9 < slope < 2.1, (slope, R)


def test_taylor_slope_one_for_amop44(default_problem):
    """The adjoint printed in AMOP (44d,f) is not the gradient: Taylor remainder has slope 1."""
    P = default_problem
    q = np.full(101, 5.0) + 0.5 * np.sin(np.linspace(0, 3, 101))
    d = np.sin(np.linspace(0, 3, 101)) ** 2
    d[0] = 0.0
    J0, grad, _ = P.value_and_grad(q, variant="amop_44")
    gd = float(grad @ d)
    eps = 10.0 ** np.arange(-2, -5.1, -0.5)
    R = np.array([abs(P.value(q + e * d, store=False) - J0 - e * gd) for e in eps])
    slope = np.polyfit(np.log(eps), np.log(R), 1)[0]
    assert 0.9 < slope < 1.1, (slope, R)


@pytest.mark.parametrize("variant", ["amop_44", "amop_38"])
def test_amop_variants_wrong(default_problem, variant):
    """AMOP (44d,f) and (38a,c) give an O(1) relative error in the directional derivative."""
    P = default_problem
    q = np.full(101, 5.0) + 0.5 * np.sin(np.linspace(0, 3, 101))
    d = np.sin(np.linspace(0, np.pi, 101))
    d[0] = 0.0
    fd = _fd(P, q, d)
    _, g, _ = P.value_and_grad(q, variant=variant)
    rel = abs(float(g @ d) - fd) / abs(fd)
    # kappa-term is identical in all variants; compare only tracking part of the derivative
    _, g0, _ = P.value_and_grad(q, variant="corrected")
    assert rel > 0.1, rel
    assert abs(float(g0 @ d) - fd) / abs(fd) < 1e-6


def test_simpson_load_exact_for_quadratics():
    """b_j = int G phi_j dz is exact when G is quadratic (G*phi_j cubic: Simpson per control cell)."""
    nc, r, zeta = 7, 2, 3.0
    Delta, H = zeta / nc, zeta / (nc * 2 * r)
    zH = np.linspace(0, zeta, nc * 2 * r + 1)
    Gfun = lambda z: 1.0 + z - 0.5 * z**2
    b = simpson_load(Gfun(zH), nc, r, H)
    xg, wg = np.polynomial.legendre.leggauss(6)
    Z = np.linspace(0, zeta, nc + 1)
    ref = np.zeros(nc + 1)
    for c in range(nc):  # exact Gauss-Legendre on each cell
        zz = 0.5 * (Z[c] + Z[c + 1]) + 0.5 * Delta * xg
        ww = 0.5 * Delta * wg
        t = (zz - Z[c]) / Delta
        ref[c] += np.sum(ww * Gfun(zz) * (1 - t))
        ref[c + 1] += np.sum(ww * Gfun(zz) * t)
    assert np.max(np.abs(b - ref)) < 1e-13
    assert abs(b.sum() - (zeta + zeta**2 / 2 - zeta**3 / 6)) < 1e-13  # partition of unity


def test_counters_and_cache(make_problem):
    P = make_problem(N=32, nz=100, nc=25, bc="free", kappa=1e-3)
    q = np.full(26, 5.0)
    P.value(q)
    assert (P.counters.state, P.counters.adjoint) == (1, 0)
    P.value_and_grad(q)  # reuses the cached state
    assert (P.counters.state, P.counters.adjoint) == (1, 1)
    P.value_and_grad(q + 0.1 * np.arange(26) / 25 * (np.arange(26) > 0))
    assert (P.counters.state, P.counters.adjoint) == (2, 2)


def test_sobolev_gradient(make_problem):
    P = make_problem(N=32, nz=100, nc=25, bc="fixed", kappa=1e-3)
    rng = np.random.default_rng(0)
    g = rng.standard_normal(26)
    g[[0, -1]] = 0
    s = P.sobolev_gradient(g)
    Ks = P.mesh.stiffness_matvec(s)
    assert s[0] == 0 and s[-1] == 0
    assert np.max(np.abs(Ks[1:-1] - g[1:-1])) < 1e-10


def test_cell_integrals_match_simpson_total():
    from nematicon_oc.gradient import cell_integrals

    nc, r, zeta = 6, 2, 3.0
    H = zeta / (nc * 2 * r)
    z = np.linspace(0, zeta, nc * 2 * r + 1)
    G = 1.0 + z - 0.5 * z**2
    c = cell_integrals(G, nc, r, H)
    assert c.shape == (nc,)
    assert abs(c.sum() - (zeta + zeta**2 / 2 - zeta**3 / 6)) < 1e-13


def test_dilate_preserves_mass_and_is_exact_for_gaussian():
    from nematicon_oc.grid import make_grid
    from nematicon_oc.problems import dilate, gaussian_beam

    g = make_grid(64, 20.0)
    u = gaussian_beam(g, 3.0, 3.0)
    assert np.max(np.abs(dilate(g, u, 1.0) - u)) < 1e-13
    for s in (0.9, 1 / 1.03):
        d = dilate(g, u, s)
        exact = s * 3.0 * np.exp(-(s**2) * (g.X**2 + g.Y**2) / 9.0)
        assert np.max(np.abs(d - exact)) < 1e-12
        assert abs(g.norm2(d) / g.norm2(u) - 1) < 1e-12
