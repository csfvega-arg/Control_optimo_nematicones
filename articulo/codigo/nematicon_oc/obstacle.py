"""Arrow 4: the 1D obstacle problem (projection on the box in the H1 seminorm).

All routines work on the P1 nodal values ``p_0..p_nc`` of the control mesh and on the
stiffness matrix ``K = (1/Delta) tridiag(-1, 2, -1)`` (corners ``1/Delta``).

Primitive: ``solve_obstacle_qp`` minimises ``1/2 p^T K p - load^T p`` over ``m <= p_j <= M``
on the free nodes, with the Dirichlet nodes prescribed. ``project_H1(w)`` is the
H1 projection of ``w`` and ``Phi`` the fourth arrow of the draft.

Also here (for validation only): spectral/discrete DST Poisson solvers, projected SOR,
the Lie-Trotter flow of the draft, and the closed-form solutions for ``g = const``.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.fft import dst
from scipy.linalg import solve_banded


# ---------------------------------------------------------------------------
# stiffness helpers
# ---------------------------------------------------------------------------
def stiffness_matvec(p: np.ndarray, Delta: float) -> np.ndarray:
    d = np.diff(p) / Delta
    out = np.zeros(p.size)
    out[:-1] -= d
    out[1:] += d
    return out


def _banded_K(n: int, Delta: float) -> np.ndarray:
    ab = np.zeros((3, n))
    ab[0, 1:] = -1.0 / Delta
    ab[2, :-1] = -1.0 / Delta
    ab[1, :] = 2.0 / Delta
    ab[1, 0] = ab[1, -1] = 1.0 / Delta
    return ab


def free_range(nc: int, bc: str) -> tuple[int, int]:
    """Half-open index range ``[lo, hi)`` of the free nodes."""
    return (1, nc + 1) if bc == "free" else (1, nc)


@dataclass
class ObstacleInfo:
    """Diagnostics of a PDAS solve (arrays have length ``nc+1``; zeros on fixed nodes)."""

    iterations: int
    converged: bool
    lam: np.ndarray        # multiplier lambda = load - K p (>= 0 on the upper contact set, <= 0 on the lower)
    active_up: np.ndarray  # boolean mask, p = M
    active_lo: np.ndarray  # boolean mask, p = m
    kkt_residual: float    # || p - clip(p + (Delta/2) lam, m, M) ||_inf on the free nodes (zero iff KKT holds)


# ---------------------------------------------------------------------------
# core: PDAS on the free nodes
# ---------------------------------------------------------------------------
def solve_obstacle_qp(
    load: np.ndarray,
    Delta: float,
    m: float,
    M: float,
    p_fixed: dict[int, float] | None = None,
    bc: str = "free",
    p_init: np.ndarray | None = None,
    c: float | None = None,
    max_iter: int | None = None,
):
    """Solve ``min 1/2 p^T K p - load^T p``  s.t.  ``m <= p_j <= M`` (free nodes).

    Parameters
    ----------
    load : load vector of length ``nc+1`` (entries at the fixed nodes are ignored).
    p_fixed : prescribed values ``{0: q0, nc: qzeta}`` at the Dirichlet nodes (node 0 always;
        node ``nc`` iff ``bc == 'fixed'``).
    c : PDAS parameter (default: ``1/Delta``; any ``c > 0`` converges for this M-matrix; the number of
        iterations is insensitive to it).
    max_iter : default ``2*n + 50`` (the iteration count grows roughly like ``0.3 nc`` for contact sets of
        macroscopic size, each iteration costing one tridiagonal solve).

    Returns ``(p, info)`` with ``p`` of length ``nc+1`` and ``info`` an ``ObstacleInfo``.
    Primal-dual active set method of Hintermueller-Ito-Kunisch (2002).
    """
    nc = load.size - 1
    lo, hi = free_range(nc, bc)
    n = hi - lo
    if max_iter is None:
        max_iter = 2 * n + 50
    if c is None:
        c = 1.0 / Delta
    p_full = np.zeros(nc + 1)
    for j, v in (p_fixed or {}).items():
        p_full[j] = v
    # reduced load: f = load_F - K_FD p_D
    Kd = stiffness_matvec(p_full, Delta)  # only the fixed entries are nonzero in p_full here
    f = load[lo:hi] - Kd[lo:hi]
    ab = _banded_K(nc + 1, Delta)[:, lo:hi]
    diag = ab[1].copy()
    off = -1.0 / Delta

    def Kff_mul(v):
        out = diag * v
        out[:-1] += off * v[1:]
        out[1:] += off * v[:-1]
        return out

    # initial guess: the unconstrained values themselves (so the first active sets are
    # those of the plain clipping); with zero multiplier the sets are {p > M}, {p < m}
    p = np.array(p_init[lo:hi], dtype=float) if p_init is not None else np.full(n, 0.5 * (m + M))
    lam = np.zeros(n)
    up = lam + c * (p - M) > 0
    lo_ = (lam + c * (p - m) < 0) & ~up
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        act = up | lo_
        inact = ~act
        pn = np.zeros(n)
        pn[up] = M
        pn[lo_] = m
        if inact.any():
            rhs = (f - Kff_mul(pn))[inact]
            idx = np.flatnonzero(inact)
            nI = idx.size
            abI = np.zeros((3, nI))
            abI[1] = diag[idx]
            adj = (np.diff(idx) == 1)
            abI[0, 1:] = np.where(adj, off, 0.0)
            abI[2, :-1] = np.where(adj, off, 0.0)
            pn[idx] = solve_banded((1, 1), abI, rhs)
        lam = f - Kff_mul(pn)
        lam[inact] = 0.0
        p = pn
        up_new = lam + c * (p - M) > 0
        lo_new = (lam + c * (p - m) < 0) & ~up_new
        if np.array_equal(up_new, up) and np.array_equal(lo_new, lo_):
            converged = True
            break
        up, lo_ = up_new, lo_new
    # exact multiplier of the final iterate
    lam = f - Kff_mul(p)
    # scale-free KKT residual: lam has units of K p ~ 2 p / Delta, so Delta*lam/2 has units of p
    res = float(np.max(np.abs(p - np.clip(p + 0.5 * Delta * lam, m, M)))) if n else 0.0
    out = p_full.copy()
    out[lo:hi] = p
    lam_full = np.zeros(nc + 1)
    lam_full[lo:hi] = lam
    au = np.zeros(nc + 1, bool)
    al = np.zeros(nc + 1, bool)
    au[lo:hi] = up
    al[lo:hi] = lo_
    return out, ObstacleInfo(it, converged, lam_full, au, al, res)


def project_H1(
    w: np.ndarray,
    Delta: float,
    m: float,
    M: float,
    bc: str = "free",
    p_fixed: dict[int, float] | None = None,
    **kw,
):
    """H1 projection: ``argmin 1/2 (p-w)^T K (p-w)`` s.t. ``m <= p <= M`` (free), ``p = p_fixed``.

    By default the Dirichlet nodes keep the values of ``w`` (the case of Sobolev-gradient
    steps, where ``w - q`` vanishes there). Returns ``(p, info)``.
    """
    nc = w.size - 1
    fixed_nodes = [0] if bc == "free" else [0, nc]
    pf = {j: float(w[j]) for j in fixed_nodes}
    if p_fixed:
        pf.update(p_fixed)
    # With p_D prescribed, the reduced load of the QP is K_FF w_F - K_FD (p_D - w_D)
    # = (K w)_F - K_FD p_D, and solve_obstacle_qp subtracts K_FD p_D itself, so load = K w.
    load = stiffness_matvec(w, Delta)
    return solve_obstacle_qp(load, Delta, m, M, p_fixed=pf, bc=bc, p_init=w, **kw)


def phi_step(q: np.ndarray, s: np.ndarray, kappa: float, Delta: float, m: float, M: float, bc: str = "free", **kw):
    """Fourth arrow ``Phi(q) = P_H1(q - s/(2 kappa))`` with ``s`` the Sobolev gradient."""
    return project_H1(q - s / (2.0 * kappa), Delta, m, M, bc=bc, **kw)


# ---------------------------------------------------------------------------
# DST (spectral) solvers for  -p'' = g  with Dirichlet data
# ---------------------------------------------------------------------------
def solve_poisson_dst(g_int: np.ndarray, q0: float, qz: float, zeta: float, discrete: bool = True) -> np.ndarray:
    """Solve ``-p'' = g`` on ``[0, zeta]`` with ``p(0) = q0``, ``p(zeta) = qz`` by DST-I.

    ``g_int`` holds ``g`` at the ``nc-1`` interior nodes. With ``discrete=True`` the
    eigenvalues are those of the 3-point Laplacian, ``(4/Delta^2) sin^2(k pi/(2 nc))``, and
    the result equals the tridiagonal (finite-difference/P1 with ``load = Delta*g``)
    solution to round-off. With ``discrete=False`` they are the continuous ones
    ``(k pi/zeta)^2`` as in the draft (``solve_poisson_dst_spectral``).
    Returns the full nodal vector (length ``nc+1``).
    """
    n = g_int.size
    nc = n + 1
    Delta = zeta / nc
    k = np.arange(1, n + 1)
    if discrete:
        lam = (4.0 / Delta**2) * np.sin(k * np.pi / (2.0 * nc)) ** 2
    else:
        lam = (k * np.pi / zeta) ** 2
    z = Delta * np.arange(1, nc)
    lift = q0 + (qz - q0) * z / zeta
    gh = dst(g_int, type=1, norm="ortho")
    sol = dst(gh / lam, type=1, norm="ortho")
    out = np.empty(nc + 1)
    out[0], out[-1] = q0, qz
    out[1:-1] = lift + sol
    return out


def solve_poisson_dst_spectral(g_int: np.ndarray, q0: float, qz: float, zeta: float) -> np.ndarray:
    """Draft formula: DST with the *continuous* eigenvalues ``(k pi/zeta)^2``."""
    return solve_poisson_dst(g_int, q0, qz, zeta, discrete=False)


# ---------------------------------------------------------------------------
# comparators (validation only)
# ---------------------------------------------------------------------------
def projected_sor(
    load: np.ndarray,
    Delta: float,
    m: float,
    M: float,
    p_fixed: dict[int, float] | None = None,
    bc: str = "free",
    omega: float = 1.7,
    tol: float = 1e-13,
    max_iter: int = 200000,
):
    """Projected SOR (Cryer) for the same QP as ``solve_obstacle_qp``. Returns ``(p, iterations)``."""
    nc = load.size - 1
    lo, hi = free_range(nc, bc)
    p = np.zeros(nc + 1)
    for j, v in (p_fixed or {}).items():
        p[j] = v
    p[lo:hi] = np.clip(0.5 * (m + M), m, M)
    d = np.full(nc + 1, 2.0 / Delta)
    d[0] = d[-1] = 1.0 / Delta
    off = 1.0 / Delta
    it = 0
    for it in range(1, max_iter + 1):
        change = 0.0
        for j in range(lo, hi):
            r = load[j] + off * (p[j - 1] if j > 0 else 0.0) + off * (p[j + 1] if j < nc else 0.0)
            new = (1.0 - omega) * p[j] + omega * r / d[j]
            new = min(max(new, m), M)
            change = max(change, abs(new - p[j]))
            p[j] = new
        if change < tol:
            break
    return p, it


def obstacle_lbfgsb(load, Delta, m, M, p_fixed=None, bc="free"):
    """Independent comparator: ``scipy`` L-BFGS-B on the same QP (tight tolerances)."""
    from scipy.optimize import minimize

    nc = load.size - 1
    lo, hi = free_range(nc, bc)
    p0 = np.zeros(nc + 1)
    for j, v in (p_fixed or {}).items():
        p0[j] = v

    def fg(x):
        p = p0.copy()
        p[lo:hi] = x
        Kp = stiffness_matvec(p, Delta)
        return 0.5 * p @ Kp - load[lo:hi] @ p[lo:hi], (Kp - load)[lo:hi]

    res = minimize(fg, np.full(hi - lo, 0.5 * (m + M)), jac=True, method="L-BFGS-B",
                   bounds=[(m, M)] * (hi - lo), options=dict(maxiter=100000, ftol=1e-300, gtol=1e-14, maxcor=50))
    p = p0.copy()
    p[lo:hi] = res.x
    return p, res


def lie_trotter_obstacle(
    g_nodal: np.ndarray,
    q_ini: np.ndarray,
    zeta: float,
    q0: float,
    qz: float,
    m: float,
    M: float,
    dt: float,
    beta: float,
    tol: float,
    max_iter: int,
    stop: str = "diff",
    eigenvalues: str = "continuous",
):
    """Lie-Trotter flow of the draft for ``-q'' = g``, ``q(0)=q0``, ``q(zeta)=qz``, ``m <= q <= M``.

    One iteration = exact linear step in the DST basis (``u_hat_k <- e^{-lam dt} u_hat_k +
    (1-e^{-lam dt})/lam g_hat_k`` with ``lam_k = (k pi/zeta)^2``) followed by the penalty
    step ``q <- e^{-beta dt} q + (1-e^{-beta dt}) M`` where ``q > M`` (idem for ``m``).

    ``stop``: ``"diff"`` = original criterion ``max|q_{n+1}-q_n| < tol``;
    ``"diff_over_dt"`` = corrected criterion ``max|q_{n+1}-q_n|/dt < tol``.

    Returns ``(q_full, info)`` with ``info = {iterations, converged, diff, history}``.
    """
    nc = g_nodal.size - 1
    n = nc - 1
    Delta = zeta / nc
    k = np.arange(1, n + 1)
    if eigenvalues == "continuous":
        lam = (k * np.pi / zeta) ** 2
    else:
        lam = (4.0 / Delta**2) * np.sin(k * np.pi / (2.0 * nc)) ** 2
    z = Delta * np.arange(1, nc)
    lift = q0 + (qz - q0) * z / zeta
    gh = dst(g_nodal[1:-1], type=1, norm="ortho")
    e = np.exp(-lam * dt)
    eb = np.exp(-beta * dt)
    q = np.array(q_ini[1:-1], dtype=float, copy=True)
    hist = []
    diff = np.inf
    it = 0
    thr = tol if stop == "diff" else tol * dt
    while it < max_iter:
        prev = q.copy()
        uh = dst(q - lift, type=1, norm="ortho")
        uh = e * uh + (1.0 - e) / lam * gh
        q = dst(uh, type=1, norm="ortho") + lift
        up = q > M
        dn = q < m
        q[up] = eb * q[up] + (1.0 - eb) * M
        q[dn] = eb * q[dn] + (1.0 - eb) * m
        diff = float(np.max(np.abs(q - prev)))
        hist.append(diff)
        it += 1
        if diff < thr:
            break
    out = np.empty(nc + 1)
    out[0], out[-1] = q0, qz
    out[1:-1] = q
    return out, dict(iterations=it, converged=bool(diff < thr), diff=diff, history=np.array(hist))


# ---------------------------------------------------------------------------
# closed-form solutions of  min int (1/2 p'^2 - c p),  g = c const
# ---------------------------------------------------------------------------
def closed_form_obstacle(z: np.ndarray, c: float, q0: float, zeta: float, m: float, M: float,
                         bc: str = "free", qz: float | None = None) -> tuple[np.ndarray, dict]:
    """Closed-form minimiser for ``g == c`` (continuous problem).

    * fixed ends (``q(0)=q0=q(zeta)``, requires ``qz == q0``), no contact: ``q0 + c z (zeta - z)/2``;
      free end, no contact: ``q0 + c (zeta z - z^2/2)``;
    * contact with ``M`` (``c > 0``) or ``m`` (``c < 0``): ``B - c (z-a)^2/2`` on ``[0, a]`` with
      ``a = sqrt(2 |B - q0|/|c|)``, ``q = B`` on ``[a, zeta]`` (free) or ``[a, zeta-a]`` and symmetric (fixed).
    Returns ``(q(z), info)`` with ``info = {contact: bool, a: float or None}``.
    """
    z = np.asarray(z, dtype=float)
    if bc == "fixed" and qz is not None and abs(qz - q0) > 0:
        raise ValueError("closed form implemented for q(zeta) = q0 only")
    if c == 0:
        return np.full_like(z, q0), dict(contact=False, a=None)
    B = M if c > 0 else m
    if bc == "fixed":
        free_q = q0 + 0.5 * c * z * (zeta - z)
        peak = q0 + c * zeta**2 / 8.0
    else:
        free_q = q0 + c * (zeta * z - 0.5 * z**2)
        peak = q0 + c * zeta**2 / 2.0
    contact = (peak > M) if c > 0 else (peak < m)
    if not contact:
        return free_q, dict(contact=False, a=None)
    a = float(np.sqrt(2.0 * abs(B - q0) / abs(c)))
    if bc == "fixed":
        zz = np.minimum(z, zeta - z)  # symmetry
    else:
        zz = z
    q = np.where(zz < a, B - 0.5 * c * (zz - a) ** 2, B)
    return q, dict(contact=True, a=a)
