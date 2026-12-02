"""Caso (b) de la Sec. 7.6: integral de g=G/kappa sobre el intervalo inactivo interior entre el contacto con M y el contacto con m,
con MI solucion independiente (L-BFGS-B) a nc=100 y 200 (N=64). Teorema (iii): la integral vale 0 para el control exacto; en el discreto es O(Delta |g|)."""
import sys, os
from pathlib import Path
import numpy as np
AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI)); sys.path.insert(0, str(AQUI.parents[1] / "revision/herramientas"))
import nematicon_ref as nr
from validar_optimizador import setup, q_ref, target, ZETA
import validar_optimizador as V
kap, m, M = 1e-4, 4.7, 5.3
for nc in (100, 200, 400):
    cfg, u0 = setup(64, nc, kap)
    Z = np.linspace(0, ZETA, nc + 1); u1 = target(cfg, u0, q_ref(Z))
    arr = np.loadtxt(AQUI / f"q_indep_caja_b_N64_nc{nc}.csv", delimiter=',', skiprows=1)
    q = arr[:, 1]
    ev = nr.evaluate(cfg, q, u0, u1, 'linear', adjoint=True)
    G = ev['G']; za = nr.z_adj(cfg); g = G / kap
    up = np.where(q >= M - 1e-9)[0]; lo = np.where(q <= m + 1e-9)[0]
    # primer tramo en M y primer tramo en m
    a = up[up < nc // 2].max(); b = lo.min()
    sel = (za >= Z[a] - 1e-12) & (za <= Z[b] + 1e-12)
    wa = nr.simpson_weights(sel.sum() if sel.sum() % 2 else sel.sum() - 1, za[1] - za[0]) if False else None
    zz, gg = za[sel], g[sel]
    I = np.trapezoid(gg, zz); Iabs = np.trapezoid(np.abs(gg), zz)
    sl = np.diff(q) / (ZETA / nc)
    print(f"nc={nc}: intervalo inactivo [{Z[a]:.3f},{Z[b]:.3f}] (entre M y m)  int g = {I:+.4f}  int|g| = {Iabs:.3f}  max|g| en el = {np.abs(gg).max():.2f}  Delta*max|g| = {np.abs(gg).max()*ZETA/nc:.3f}")
    print(f"        g en los extremos del intervalo: g({Z[a]:.3f})={g[sel][0]:+.3f}, g({Z[b]:.3f})={g[sel][-1]:+.3f}; pendientes q' en las celdas vecinas: {sl[a]:+.4f} (sale de M), {sl[b-1]:+.4f} (entra a m)")
    # identidad discreta: sum_j b_j/kappa (nodos libres del intervalo) = diferencia de pendientes
