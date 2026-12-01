"""Transverse grid, Fourier symbols, inner products and the 1D control mesh."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Grid:
    """Periodic ``N x N`` grid on ``[-R, R)^2`` (endpoint not repeated).

    ``sigma`` is the Fourier symbol of ``-Laplacian`` on the full FFT layout;
    ``sigma_r`` is the same restricted to the ``rfft2`` layout (used for real fields).
    """

    N: int
    R: float
    dx: float
    x: np.ndarray
    X: np.ndarray
    Y: np.ndarray
    sigma: np.ndarray
    sigma_r: np.ndarray

    @property
    def dA(self) -> float:
        return self.dx * self.dx

    def inner(self, a: np.ndarray, b: np.ndarray) -> float:
        """Real L2 inner product ``Re int conj(a) b`` (rectangle rule)."""
        if np.iscomplexobj(a) or np.iscomplexobj(b):
            return float(np.sum(a.real * b.real + a.imag * b.imag) * self.dA)
        return float(np.sum(a * b) * self.dA)

    def norm2(self, a: np.ndarray) -> float:
        """Squared L2 norm ``int |a|^2``."""
        if np.iscomplexobj(a):
            return float(np.sum(a.real**2 + a.imag**2) * self.dA)
        return float(np.sum(a * a) * self.dA)


def make_grid(N: int, R: float) -> Grid:
    dx = 2.0 * R / N
    x = -R + dx * np.arange(N)
    X, Y = np.meshgrid(x, x, indexing="ij")
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    sigma = k[:, None] ** 2 + k[None, :] ** 2
    kr = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
    sigma_r = k[:, None] ** 2 + kr[None, :] ** 2
    return Grid(N=N, R=R, dx=dx, x=x, X=X, Y=Y, sigma=sigma, sigma_r=sigma_r)


@dataclass(frozen=True)
class ControlMesh:
    """Nested z-meshes: fine ``h``, adjoint ``H=2h`` and control ``Delta``.

    ``nz = 4 r nc`` with integer ``r >= 1``: every control cell holds ``4r`` fine steps,
    i.e. ``2r`` H-intervals (even, as composite Simpson requires). Control nodes are
    ``Z_j = j Delta``, fine nodes ``z_n = n h``; ``fine_per_node = 4r`` is the number
    of fine steps between consecutive control nodes.
    """

    zeta: float
    nc: int
    nz: int

    @property
    def h(self) -> float:
        return self.zeta / self.nz

    @property
    def H(self) -> float:
        return 2.0 * self.zeta / self.nz

    @property
    def Delta(self) -> float:
        return self.zeta / self.nc

    @property
    def r(self) -> int:
        return self.nz // (4 * self.nc)

    @property
    def Z(self) -> np.ndarray:
        return np.linspace(0.0, self.zeta, self.nc + 1)

    @property
    def z_fine(self) -> np.ndarray:
        return np.linspace(0.0, self.zeta, self.nz + 1)

    def q_fine(self, qn: np.ndarray) -> np.ndarray:
        """P1 control evaluated at the fine nodes ``z_n = n h`` (length nz+1)."""
        return np.interp(self.z_fine, self.Z, qn)

    def q_half(self, qn: np.ndarray) -> np.ndarray:
        """P1 control at the half-fine nodes ``z = n h/2`` (length 2 nz+1)."""
        z = np.linspace(0.0, self.zeta, 2 * self.nz + 1)
        return np.interp(z, self.Z, qn)

    def free_slice(self, bc: str) -> slice:
        """Contiguous slice of the free control nodes (node 0 is always fixed)."""
        return slice(1, self.nc + 1) if bc == "free" else slice(1, self.nc)

    def fixed_nodes(self, bc: str) -> np.ndarray:
        return np.array([0]) if bc == "free" else np.array([0, self.nc])

    # --- P1 stiffness matrix K = (1/Delta) tridiag(-1, 2, -1), corners 1/Delta --
    def stiffness_banded(self) -> np.ndarray:
        """Full ``(nc+1)x(nc+1)`` stiffness matrix in ``solve_banded`` (1,1) layout."""
        n = self.nc + 1
        D = self.Delta
        ab = np.zeros((3, n))
        ab[0, 1:] = -1.0 / D
        ab[2, :-1] = -1.0 / D
        ab[1, :] = 2.0 / D
        ab[1, 0] = ab[1, -1] = 1.0 / D
        return ab

    def stiffness_matvec(self, q: np.ndarray) -> np.ndarray:
        """``K q`` for the full P1 stiffness matrix (so ``q^T K q = int qdot^2``)."""
        d = np.diff(q) / self.Delta
        out = np.zeros_like(q, dtype=float)
        out[:-1] -= d
        out[1:] += d
        return out

    def seminorm2(self, q: np.ndarray) -> float:
        """``int qdot^2 dz = q^T K q`` for the P1 function with nodal values q."""
        return float(np.sum(np.diff(q) ** 2) / self.Delta)
