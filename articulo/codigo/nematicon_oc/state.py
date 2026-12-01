"""Arrow 1: state ``(u, theta)`` given the control ``q``.

    u_z = (i/2) Lap u + 2 i theta u ,     (-nu Lap + q(z)) theta = |u|^2 ,   u(0) = u0 .

Fixed-step RK4 with integrating factor (Lawson) on the Fourier side. The control
enters through its values at ``z_n``, ``z_n + h/2`` and ``z_{n+1}`` (``q_half``), so
the discrete cost is a smooth function of the nodal control values.
"""
from __future__ import annotations

import numpy as np
import scipy.fft as sfft

from .grid import Grid


def solve_elliptic(grid: Grid, nu: float, q: float, rhs: np.ndarray, workers: int = 1) -> np.ndarray:
    """Solve ``(-nu Lap + q) psi = rhs`` for a *real* field ``rhs`` (``q`` scalar)."""
    N = grid.N
    rh = sfft.rfft2(rhs, workers=workers)
    rh /= nu * grid.sigma_r + q
    return sfft.irfft2(rh, s=(N, N), workers=workers)


def elliptic_residual(grid: Grid, nu: float, q: float, theta: np.ndarray, rhs: np.ndarray, workers: int = 1) -> float:
    """Relative L2 residual ``|| (-nu Lap + q) theta - rhs || / || rhs ||`` (spectral Laplacian)."""
    th = sfft.rfft2(theta, workers=workers)
    lap = sfft.irfft2((nu * grid.sigma_r + q) * th, s=(grid.N, grid.N), workers=workers)
    return float(np.sqrt(grid.norm2(lap - rhs) / grid.norm2(rhs)))


def propagate_state(
    grid: Grid,
    nu: float,
    u0: np.ndarray,
    q_half: np.ndarray,
    h: float,
    nz: int,
    workers: int = 1,
    U: np.ndarray | None = None,
    TH: np.ndarray | None = None,
) -> np.ndarray:
    """Integrate the state from ``z=0`` to ``z=zeta`` with ``nz`` RK4 steps.

    Parameters
    ----------
    q_half : control at ``z = n h/2``, length ``2 nz + 1``.
    U, TH : optional preallocated buffers ``(nz+1, N, N)`` (complex / float). If given,
        ``u_n`` and ``theta_n`` are stored at every fine node (needed by the adjoint).

    Returns
    -------
    ``u(zeta)`` (complex ``N x N`` array, not a view of ``U``).
    """
    N = grid.N
    sig_r = grid.sigma_r
    ifft2, fft2 = sfft.ifft2, sfft.fft2
    rfft2, irfft2 = sfft.rfft2, sfft.irfft2
    E = np.exp(-0.25j * grid.sigma * h)  # half-step factor exp(L h/2), L = -i sigma/2
    E2 = E * E

    def nonlin(uh: np.ndarray, q: float, keep: int | None = None) -> np.ndarray:
        u = ifft2(uh, workers=workers)
        rho = u.real**2 + u.imag**2
        rh = rfft2(rho, workers=workers)
        rh /= nu * sig_r + q
        th = irfft2(rh, s=(N, N), workers=workers)
        if keep is not None:
            U[keep] = u
            TH[keep] = th
        u *= th
        u *= 2j
        return fft2(u, workers=workers)

    store = U is not None
    uh = fft2(np.asarray(u0, dtype=complex), workers=workers)
    hh = 0.5 * h
    for n in range(nz):
        k1 = nonlin(uh, q_half[2 * n], n if store else None)
        a = uh + hh * k1
        a *= E
        k2 = nonlin(a, q_half[2 * n + 1])
        a = E * uh
        a += hh * k2
        k3 = nonlin(a, q_half[2 * n + 1])
        a = E2 * uh
        a += h * E * k3
        k4 = nonlin(a, q_half[2 * n + 2])
        # u_{n+1} = E2 u_n + h/6 (E2 k1 + 2 E (k2 + k3) + k4)
        k2 += k3
        k2 *= 2.0 * E
        k1 *= E2
        k1 += k2
        k1 += k4
        k1 *= h / 6.0
        uh = E2 * uh
        uh += k1
    u_end = ifft2(uh, workers=workers)
    if store:
        rho = u_end.real**2 + u_end.imag**2
        U[nz] = u_end
        TH[nz] = solve_elliptic(grid, nu, q_half[2 * nz], rho, workers)
    return u_end
