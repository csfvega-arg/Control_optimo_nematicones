"""Diagnostics: mass, widths, peak intensity, profiles."""
from __future__ import annotations

import numpy as np

from .grid import Grid


def mass(grid: Grid, u: np.ndarray) -> float:
    return grid.norm2(u)


def rms_width(grid: Grid, u: np.ndarray) -> float:
    """``w = ( int |x|^2 |u|^2 / int |u|^2 )^{1/2}`` (centred at the origin of the box)."""
    I = u.real**2 + u.imag**2
    r2 = grid.X**2 + grid.Y**2
    return float(np.sqrt(np.sum(r2 * I) / np.sum(I)))


def peak_intensity(u: np.ndarray) -> float:
    return float(np.max(u.real**2 + u.imag**2))


def edge_mass_fraction(grid: Grid, u: np.ndarray, band: int = 5) -> float:
    """Fraction of the mass within ``band`` grid points of the box boundary (periodic-box check)."""
    I = u.real**2 + u.imag**2
    mask = np.zeros_like(I, dtype=bool)
    mask[:band, :] = mask[-band:, :] = mask[:, :band] = mask[:, -band:] = True
    return float(I[mask].sum() / I.sum())


def rel_l2_diff(grid_a: Grid, ua: np.ndarray, grid_b: Grid, ub: np.ndarray) -> float:
    """Relative L2 difference ``||ua - ub|| / ||ub||`` of fields on nested grids.

    The finer field is sampled at the nodes of the coarser grid (``N_fine`` must be a
    multiple of ``N_coarse``; both grids share the box and the node ``-R``). The norm is
    the one of the coarse grid and the reference (denominator) is ``ub``.
    """
    Na, Nb = grid_a.N, grid_b.N
    if Na == Nb:
        return float(np.sqrt(grid_a.norm2(ua - ub) / grid_a.norm2(ub)))
    if Na > Nb:
        if Na % Nb:
            raise ValueError("grids are not nested")
        s = Na // Nb
        ua = ua[::s, ::s]
        g = grid_b
    else:
        if Nb % Na:
            raise ValueError("grids are not nested")
        s = Nb // Na
        ub = ub[::s, ::s]
        g = grid_a
    return float(np.sqrt(g.norm2(ua - ub) / g.norm2(ub)))
