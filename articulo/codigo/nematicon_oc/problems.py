"""Initial data, reference controls and construction of targets."""
from __future__ import annotations

import numpy as np

from .config import Config
from .grid import Grid


# ------------------------------------------------------------------ initial data
def vortex_beam(grid: Grid, a1: float = 2.5, beta1: float = 3.5) -> np.ndarray:
    """``u0 = a1 (x + i y) exp(-(x^2+y^2)/beta1^2)`` (beam with a vortex; notebook default)."""
    return a1 * (grid.X + 1j * grid.Y) * np.exp(-(grid.X**2 + grid.Y**2) / beta1**2)


def gaussian_beam(grid: Grid, a: float, w0: float = 3.0) -> np.ndarray:
    """``u0 = a exp(-r^2/w0^2)`` (real Gaussian)."""
    return (a * np.exp(-(grid.X**2 + grid.Y**2) / w0**2)).astype(complex)


# ------------------------------------------------------------ test / reference controls
def q_ref_E1(z: np.ndarray, zeta: float = 5.0) -> np.ndarray:
    """Two-bump reference control of the notebook (``q_target``); ``q(0) = q(zeta) = 5``."""
    s = np.asarray(z, dtype=float) / zeta
    bump1 = np.exp(-(((s - 0.28) / 0.16) ** 2))
    bump2 = np.exp(-(((s - 0.68) / 0.20) ** 2))
    return 5.0 + 1.8 * s * (1.0 - s) * (1.8 * bump1 - 2.4 * bump2)


def q_constant(z: np.ndarray, value: float) -> np.ndarray:
    return np.full_like(np.asarray(z, dtype=float), value)


def q_sine(z: np.ndarray, zeta: float = 5.0, amp: float = 1.0, base: float = 5.0) -> np.ndarray:
    """``base + amp sin(2 pi z/zeta)``."""
    return base + amp * np.sin(2.0 * np.pi * np.asarray(z, dtype=float) / zeta)


def nodal(qfun, cfg: Config) -> np.ndarray:
    """Nodal values of a control function on the control mesh (the P1 interpolant)."""
    Z = np.linspace(0.0, cfg.zeta, cfg.nc + 1)
    return np.asarray(qfun(Z), dtype=float)


# ------------------------------------------------------------------ targets
def make_target(cfg: Config, grid: Grid, u0: np.ndarray, qn: np.ndarray, workers: int | None = None) -> np.ndarray:
    """Target ``u1 = u[q](zeta)`` generated with the *same* discretisation as the optimisation.

    Using the discrete state map guarantees that ``q`` is an exact minimiser of the
    tracking term when ``q`` is admissible (E1) and removes any discretisation mismatch.
    """
    from .grid import ControlMesh
    from .state import propagate_state

    mesh = ControlMesh(cfg.zeta, cfg.nc, cfg.nz)
    w = cfg.workers if workers is None else workers
    return propagate_state(grid, cfg.nu, np.asarray(u0, dtype=complex), mesh.q_half(qn), mesh.h, cfg.nz, w)


# ------------------------------------------------------------ dilated targets
def dilate(grid: Grid, u: np.ndarray, s: float) -> np.ndarray:
    """``u1(x) = s * u(s x)`` by spectral (Fourier) interpolation of the band-limited periodic field ``u``.

    For ``s < 1`` the field is widened by ``1/s`` and the mass ``int |u|^2`` is preserved (2D). The Nyquist
    mode is evaluated as a cosine (real symmetric splitting). ``u`` must be negligible near the box edge
    (the points ``s x`` stay inside the box, so no wrap-around occurs).
    """
    N = grid.N
    C = np.fft.fft2(u) / (N * N)
    k = np.fft.fftfreq(N, d=1.0 / N) * (2.0 * np.pi / (2.0 * grid.R))  # angular wavenumbers
    y = s * grid.x + grid.R  # FFT convention: node j <-> x_j + R = j dx
    E = np.exp(1j * np.outer(y, k))  # (N points, N modes)
    # Nyquist: coefficient at index N/2 represents cos(k y) (split half between +-k)
    idx = np.where(np.isclose(np.abs(k), np.pi * N / (2.0 * grid.R)))[0]
    if idx.size:
        E[:, idx] = np.cos(np.outer(y, k[idx]))
    return s * (E @ C @ E.T)
