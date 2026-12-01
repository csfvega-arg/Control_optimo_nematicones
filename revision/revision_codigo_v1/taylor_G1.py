"""Test de Taylor propio sobre el codigo del G1 (control suave, direccion suave), con la tolerancia/orden calculados por mi.
Reporta residuos y orden observado entre pares consecutivos de eps, para 'corrected', 'amop_44', 'amop_38'."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo"))
from nematicon_oc.config import Config
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import vortex_beam, make_target, nodal, q_ref_E1
N = 64
for kappa, bc in ((0.0, "free"), (1e-2, "fixed")):
    cfg = Config(N=N, nz=400, nc=100, kappa=kappa, bc=bc)
    grid = make_grid(N, cfg.R); u0 = vortex_beam(grid)
    P = ControlProblem(cfg, u0, make_target(cfg, grid, u0, nodal(q_ref_E1, cfg)), grid=grid)
    s = np.linspace(0, 1, 101)
    q = 5 + 0.8 * np.sin(2 * np.pi * s) * s; q[0] = 5.0
    if bc == "fixed": q[-1] = 5.0
    d = np.sin(np.pi * s) * (1 + 0.5 * np.cos(2.3 * s)); d[0] = 0
    if bc == "fixed": d[-1] = 0
    J0 = P.value(q)
    print(f"--- kappa={kappa} bc={bc} N={N}: J0={J0:.8f}")
    eps = 2.0 ** -np.arange(1, 11)
    Jp = np.array([P.value(q + e * d, store=False) for e in eps])
    for var in ("corrected", "amop_44", "amop_38"):
        _, g, _ = P.value_and_grad(q, variant=var)
        gd = float(g @ d)
        R = np.abs(Jp - J0 - eps * gd)
        ordr = np.log(R[:-1] / R[1:]) / np.log(2)
        print(f"{var:10s} dJ={gd:+.9f}  residuos: " + " ".join(f"{r:.2e}" for r in R))
        print(f"{'':10s} ordenes:  " + " ".join(f"{o:.2f}" for o in ordr))
