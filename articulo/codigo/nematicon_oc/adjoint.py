"""Arrow 2: costate ``(p, y)`` (backward) and the integrand ``G(z) = <y, theta>``.

Corrected adjoint system (derived in ``articulo/HALLAZGOS_INICIALES.md``)::

    p_z = (i/2) Lap p + 2 i theta p - 2 u y ,   (-nu Lap + q) y = 2 Im(conj(u) p) ,   p(zeta) = u(zeta) - u1 .

The *incorrect* systems printed in AMOP 2024 are available only for the comparison
table of experiment E0 (``variant="amop_44"`` and ``variant="amop_38"``); they define
a different ``(p, y)`` but keep the same formula ``J'(q)[dq] = -2 int <y, theta> dq dz``:

    amop_44 (eq. 44d,f):  p_z = (i/2) Lap p + 2 theta p + 2 u y ,   (-nu Lap + q) y = -2 Re(conj(u) p)
    amop_38 (eq. 38a,c):  p_z = (i/2) Lap p + 2 theta p - 2 u y ,   (-nu Lap + q) y = -2 Re(conj(u) p)

The backward integration uses RK4 with integrating factor and step ``H = 2h`` on the
*stored* state ``(u_n, theta_n)`` (no interpolation in z): stages at nodes ``n, n-1, n-1, n-2``.
"""
from __future__ import annotations

import numpy as np
import scipy.fft as sfft

from .grid import Grid

VARIANTS = ("corrected", "amop_44", "amop_38")


def _variant_ops(variant: str):
    """Return ``(rhs_y, nonlin)`` for the chosen variant.

    ``rhs_y(u, p)`` gives the forcing of the elliptic equation of ``y`` (real field) and
    ``nonlin(theta, u, p, y)`` the non-diffusive part of ``p_z`` (complex field).
    """
    if variant == "corrected":
        def rhs_y(u, p):
            return 2.0 * (u.real * p.imag - u.imag * p.real)  # 2 Im(conj(u) p)

        def nonlin(th, u, p, y):
            return 2j * th * p - 2.0 * u * y
    elif variant in ("amop_44", "amop_38"):
        sgn = 1.0 if variant == "amop_44" else -1.0

        def rhs_y(u, p):
            return -2.0 * (u.real * p.real + u.imag * p.imag)  # -2 Re(conj(u) p)

        def nonlin(th, u, p, y):
            return 2.0 * th * p + sgn * 2.0 * u * y
    else:
        raise ValueError(f"unknown adjoint variant {variant!r}; choose from {VARIANTS}")
    return rhs_y, nonlin


def propagate_adjoint(
    grid: Grid,
    nu: float,
    U: np.ndarray,
    TH: np.ndarray,
    q_fine: np.ndarray,
    p_final: np.ndarray,
    h: float,
    nz: int,
    variant: str = "corrected",
    workers: int = 1,
    want_p0: bool = False,
):
    """Integrate the costate backward from ``z_nz`` to ``z_0`` with step ``H = 2h``.

    Parameters
    ----------
    U, TH : stored state, shape ``(nz+1, N, N)``.
    q_fine : control at fine nodes, length ``nz+1``.
    p_final : ``p(zeta) = u(zeta) - u1``.

    Returns
    -------
    G : ``G_n = dx^2 sum y_n theta_n`` at the even nodes ``n = 0, 2, ..., nz`` (length ``nz/2+1``).
    p0 : ``p(0)`` if ``want_p0`` else ``None``.
    """
    if nz % 2:
        raise ValueError("nz must be even")
    N = grid.N
    sig_r = grid.sigma_r
    fft2, ifft2 = sfft.fft2, sfft.ifft2
    rfft2, irfft2 = sfft.rfft2, sfft.irfft2
    rhs_y, nonlin_p = _variant_ops(variant)
    Eb = np.exp(0.5j * grid.sigma * h)  # exp(+i sigma h/2) = conj(E): half of a backward H step
    Eb2 = Eb * Eb
    tau = -2.0 * h  # signed step
    dA = grid.dA

    def stage(ph: np.ndarray, n: int, want_y: bool = False):
        p = ifft2(ph, workers=workers)
        u = U[n]
        rh = rfft2(rhs_y(u, p), workers=workers)
        rh /= nu * sig_r + q_fine[n]
        y = irfft2(rh, s=(N, N), workers=workers)
        f = nonlin_p(TH[n], u, p, y)
        out = fft2(f, workers=workers)
        if want_y:
            return out, float(np.sum(y * TH[n]) * dA)
        return out

    G = np.empty(nz // 2 + 1)
    ph = fft2(np.asarray(p_final, dtype=complex), workers=workers)
    ht = 0.5 * tau
    for n in range(nz, 0, -2):
        k1, G[n // 2] = stage(ph, n, True)
        a = ph + ht * k1
        a *= Eb
        k2 = stage(a, n - 1)
        a = Eb * ph
        a += ht * k2
        k3 = stage(a, n - 1)
        a = Eb2 * ph
        a += tau * Eb * k3
        k4 = stage(a, n - 2)
        k2 += k3
        k2 *= 2.0 * Eb
        k1 *= Eb2
        k1 += k2
        k1 += k4
        k1 *= tau / 6.0
        ph = Eb2 * ph
        ph += k1
    _, G[0] = stage(ph, 0, True)
    p0 = ifft2(ph, workers=workers) if want_p0 else None
    return G, p0
