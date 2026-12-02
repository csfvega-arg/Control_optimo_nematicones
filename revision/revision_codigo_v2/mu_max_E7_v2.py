"""[v2: kappa=80,65,50] Chequeo INDEPENDIENTE de la teoria del barrido puro (Sec. 7.8): el barrido q -> Phi(q) linealizado es e+ = -(K^-1 T''/(2 kappa)) e,
asi que contrae iff kappa > mu_max/2 con mu_max = autovalor dominante de K_FF^{-1} T'' (T'' = hessiano del termino terminal).
Con MI gradiente (nematicon_ref) y MI L-BFGS-B resuelvo E2(b) con kappa=100 y estimo mu_max por iteracion de potencias con
diferencias finitas centradas del gradiente de T (kappa=0). Compara con 2*kappa*c ~ 131 de exp_07."""
import sys
from dataclasses import replace
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI)); sys.path.insert(0, str(ROOT / "revision/herramientas"))
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "articulo/codigo/experiments"))
import nematicon_ref as nr
from validar_optimizador import setup, lbfgs, ZETA
import _common as C   # solo para construir el blanco (b) u1 = 0.9 u_sc(0.9x) con la funcion dilate del G1 (definicion del problema)
nc = 100
cfg, u0 = setup(64, nc, 100.0)
u_sc = nr.evaluate(replace(cfg, kappa=0.0), np.full(nc + 1, 5.0), u0, u0, 'linear')['uz']
from nematicon_oc.problems import dilate
from nematicon_oc.grid import make_grid
u1 = dilate(make_grid(64, 20.0), u_sc, 0.9)
for kap in (80.0, 65.0, 50.0):
    c = replace(cfg, kappa=kap)
    q, info = lbfgs(c, u0, u1, np.full(nc + 1, 5.0), 4.0, 8.0, 400, ftol=1e-15, gtol=1e-12)
    act = int(np.sum((q <= 4 + 1e-9) | (q >= 8 - 1e-9)))
    print(f"kappa={kap:g}: J={info['J']:.6f} T={info['T']:.6f} nfev={info['nfev']} nodos en cotas={act}; min q={q.min():.3f} max q={q.max():.3f}", flush=True)
    c0 = replace(cfg, kappa=0.0)
    D = ZETA / nc
    # K_FF (fijo) en nodos interiores
    n = nc - 1
    K = (np.diag(2 * np.ones(n)) - np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)) / D
    rng = np.random.default_rng(0)
    v = rng.standard_normal(n); v /= np.sqrt(v @ K @ v)
    eps = 1e-3
    mu = None
    for it in range(25):
        qp = q.copy(); qp[1:-1] += eps * v
        qm = q.copy(); qm[1:-1] -= eps * v
        gp = nr.grad_J_nodal(c0, qp, u0, u1, 'linear')[1][1:-1]; gm = nr.grad_J_nodal(c0, qm, u0, u1, 'linear')[1][1:-1]
        Hv = (gp - gm) / (2 * eps)                      # T'' v (dual)
        w = np.linalg.solve(K, Hv)                      # K^-1 T'' v
        mu_new = float(v @ K @ w) / float(v @ K @ v)    # cociente de Rayleigh en la metrica K
        v = w / np.sqrt(w @ K @ w)
        if mu is not None and abs(mu_new - mu) < 1e-4 * abs(mu_new): mu = mu_new; break
        mu = mu_new
    print(f"   mu_max (potencias, {it+1} it, eps={eps}) = {mu:.2f}  -> umbral kappa > mu_max/2 = {mu/2:.1f}; factor de contraccion predicho mu/(2 kappa) = {mu/(2*kap):.4f}", flush=True)
