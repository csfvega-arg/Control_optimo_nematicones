"""Arrow 3 and the reduced problem: Simpson loads, ``J_h``, gradient, Sobolev gradient.

``ControlProblem`` is the object every optimiser works with. It owns the transverse grid,
the nested z-meshes and the (large) state buffers, evaluates

    J_h(q) = dx^2 sum |u_nz - u1|^2 + kappa q^T K q ,
    grad_j = -2 b_j + 2 kappa (K q)_j ,       b_j = int G phi_j dz  (composite Simpson),

and counts the number of state and adjoint solves. The last evaluated state is cached,
so a line-search trial that is accepted does not have to be solved again for its gradient.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import solve_banded

from . import adjoint as _adj
from .config import Config
from .grid import ControlMesh, Grid, make_grid
from .state import propagate_state


def simpson_load(G: np.ndarray, nc: int, r: int, H: float) -> np.ndarray:
    """``b_j = int_0^zeta G(z) phi_j(z) dz`` with composite Simpson on each control cell.

    ``G`` holds the values at the H-nodes (length ``nc*2r + 1``); each control cell has
    ``2r`` H-subintervals. ``phi_j`` are the P1 hat functions of the control mesh.
    """
    m = 2 * r
    if G.size != nc * m + 1:
        raise ValueError("G has the wrong length for (nc, r)")
    w = np.ones(m + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    w *= H / 3.0
    t = np.arange(m + 1) / m
    wl = w * (1.0 - t)  # weight for the left node of the cell
    wr = w * t
    # cell c uses H-nodes c*m .. (c+1)*m
    idx = np.arange(nc)[:, None] * m + np.arange(m + 1)[None, :]
    Gc = G[idx]  # (nc, m+1)
    b = np.zeros(nc + 1)
    b[:-1] += Gc @ wl
    b[1:] += Gc @ wr
    return b


def cell_integrals(G: np.ndarray, nc: int, r: int, H: float) -> np.ndarray:
    """``int_{Z_{c}}^{Z_{c+1}} G dz`` for every control cell (composite Simpson), length ``nc``."""
    m = 2 * r
    w = np.ones(m + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    w *= H / 3.0
    idx = np.arange(nc)[:, None] * m + np.arange(m + 1)[None, :]
    return G[idx] @ w


@dataclass
class Counters:
    """Number of PDE solves performed so far."""

    state: int = 0
    adjoint: int = 0

    def total(self) -> int:
        return self.state + self.adjoint

    def snapshot(self) -> dict:
        return {"state": self.state, "adjoint": self.adjoint}


class ControlProblem:
    """Reduced optimal control problem ``min_q J_h(q)`` for a given ``(u0, u1)`` and ``Config``."""

    def __init__(self, cfg: Config, u0: np.ndarray, u1: np.ndarray, grid: Grid | None = None):
        self.cfg = cfg
        self.grid = grid if grid is not None else make_grid(cfg.N, cfg.R)
        self.mesh = ControlMesh(cfg.zeta, cfg.nc, cfg.nz)
        self.u0 = np.asarray(u0, dtype=complex)
        self.u1 = np.asarray(u1, dtype=complex)
        self.counters = Counters()
        self._U: np.ndarray | None = None
        self._TH: np.ndarray | None = None
        self._cache_key: bytes | None = None
        self._cache_uend: np.ndarray | None = None
        self.free = self.mesh.free_slice(cfg.bc)
        self.fixed = self.mesh.fixed_nodes(cfg.bc)
        self._K_banded = self.mesh.stiffness_banded()

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def _key(qn: np.ndarray) -> bytes:
        return hashlib.blake2b(np.ascontiguousarray(qn, dtype=float).tobytes(), digest_size=16).digest()

    def _alloc(self) -> None:
        if self._U is None:
            nz, N = self.cfg.nz, self.cfg.N
            self._U = np.empty((nz + 1, N, N), dtype=complex)
            self._TH = np.empty((nz + 1, N, N), dtype=float)

    def initial_control(self) -> np.ndarray:
        """Constant control ``q = q0`` (with ``q_nc = qzeta`` if ``bc == 'fixed'``)."""
        q = np.full(self.cfg.nc + 1, self.cfg.q0, dtype=float)
        if self.cfg.bc == "fixed":
            q[-1] = self.cfg.qzeta
        return q

    def enforce_bc(self, qn: np.ndarray) -> np.ndarray:
        """Copy of ``qn`` with the Dirichlet nodes set to their prescribed values."""
        q = np.array(qn, dtype=float, copy=True)
        q[0] = self.cfg.q0
        if self.cfg.bc == "fixed":
            q[-1] = self.cfg.qzeta
        return q

    # -------------------------------------------------------------- state solve
    def solve_state(self, qn: np.ndarray, store: bool = True) -> np.ndarray:
        """Solve the state for the nodal control ``qn``; return ``u(zeta)``.

        With ``store=True`` the fields at all fine nodes are kept in internal buffers
        (``self.U``, ``self.TH``; they are *overwritten* by the next solve) and the result
        is cached so that ``value_and_grad`` at the same ``qn`` skips the forward solve.
        """
        cfg = self.cfg
        key = self._key(qn)
        if key == self._cache_key:
            return self._cache_uend
        qh = self.mesh.q_half(qn)
        if store:
            self._alloc()
            uend = propagate_state(self.grid, cfg.nu, self.u0, qh, self.mesh.h, cfg.nz, cfg.workers, self._U, self._TH)
            self._cache_key, self._cache_uend = key, uend
        else:
            uend = propagate_state(self.grid, cfg.nu, self.u0, qh, self.mesh.h, cfg.nz, cfg.workers)
        self.counters.state += 1
        return uend

    @property
    def U(self) -> np.ndarray:
        """Stored ``u_n`` of the last stored solve (view into an internal buffer)."""
        return self._U

    @property
    def TH(self) -> np.ndarray:
        """Stored ``theta_n`` of the last stored solve (view into an internal buffer)."""
        return self._TH

    # ----------------------------------------------------------------- J and gradient
    def tracking(self, uend: np.ndarray) -> float:
        return self.grid.norm2(uend - self.u1)

    def regularization(self, qn: np.ndarray) -> float:
        """``kappa * int qdot^2``."""
        return self.cfg.kappa * self.mesh.seminorm2(qn)

    def value(self, qn: np.ndarray, store: bool = True) -> float:
        """``J_h(q)`` (one state solve, unless cached)."""
        uend = self.solve_state(qn, store=store)
        return self.tracking(uend) + self.regularization(qn)

    def value_parts(self, qn: np.ndarray, store: bool = True) -> tuple[float, float, float]:
        """``(J, tracking, regularisation)``."""
        uend = self.solve_state(qn, store=store)
        tr, rg = self.tracking(uend), self.regularization(qn)
        return tr + rg, tr, rg

    def adjoint_G(self, qn: np.ndarray, variant: str = "corrected") -> np.ndarray:
        """Solve the state (cached) and the costate; return ``G_n`` on the H-nodes."""
        uend = self.solve_state(qn, store=True)
        cfg = self.cfg
        G, _ = _adj.propagate_adjoint(
            self.grid, cfg.nu, self._U, self._TH, self.mesh.q_fine(qn), uend - self.u1,
            self.mesh.h, cfg.nz, variant=variant, workers=cfg.workers,
        )
        self.counters.adjoint += 1
        return G

    def load_vector(self, qn: np.ndarray, variant: str = "corrected") -> np.ndarray:
        """``b_j = int G phi_j dz`` (Simpson) -- the P1 load vector of the tracking term."""
        G = self.adjoint_G(qn, variant)
        return simpson_load(G, self.cfg.nc, self.mesh.r, self.mesh.H)

    def value_and_grad(self, qn: np.ndarray, variant: str = "corrected"):
        """``(J_h, grad, (tracking, regularisation))``.

        ``grad`` has length ``nc+1`` with zeros at the Dirichlet nodes. It is the exact
        gradient of ``J_h`` up to the ``O(h^4)`` error of the discrete adjoint.
        """
        qn = np.asarray(qn, dtype=float)
        uend = self.solve_state(qn, store=True)
        tr, rg = self.tracking(uend), self.regularization(qn)
        b = self.load_vector(qn, variant)
        grad = -2.0 * b + 2.0 * self.cfg.kappa * self.mesh.stiffness_matvec(qn)
        grad[self.fixed] = 0.0
        return tr + rg, grad, (tr, rg)

    def directional_derivative(self, qn: np.ndarray, dq: np.ndarray, variant: str = "corrected") -> float:
        """``J'(q)[dq]`` through the adjoint (``dq`` zero at the Dirichlet nodes)."""
        _, grad, _ = self.value_and_grad(qn, variant)
        return float(grad @ dq)

    # ------------------------------------------------------------ Sobolev gradient
    def sobolev_gradient(self, grad: np.ndarray) -> np.ndarray:
        """``s`` with ``K_FF s_F = grad_F`` and ``s = 0`` at the fixed nodes."""
        s = np.zeros_like(grad)
        sl = self.free
        ab = self._K_banded[:, sl]
        s[sl] = solve_banded((1, 1), ab, grad[sl])
        return s

    def K_norm(self, d: np.ndarray) -> float:
        """``sqrt(d^T K d)`` (H1 seminorm of the P1 function with nodal values ``d``)."""
        return float(np.sqrt(self.mesh.seminorm2(d)))
