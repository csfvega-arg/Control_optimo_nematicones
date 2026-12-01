"""Error de DISCRETIZACION del J y dJ del G1 (nz=400, nc=100, N=64): comparacion con mi rk4 con sub mayor y con mi esquema de Strang
(esquema distinto, orden 2) a paso mucho mas fino, y con N=128. Mismo q nodal P1, mismos u0,u1 (los de G1)."""
import sys
from dataclasses import replace
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "revision/herramientas"))
from nematicon_oc.config import Config
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import vortex_beam, make_target, nodal, q_ref_E1
import nematicon_ref as nr
def build(N):
    cfg = Config(N=N, nz=400, nc=100, kappa=1e-3)
    grid = make_grid(N, cfg.R); u0 = vortex_beam(grid)
    return cfg, grid, u0, make_target(cfg, grid, u0, nodal(q_ref_E1, cfg))
s = np.linspace(0, 1, 101)
q = 5.0 + 0.8 * np.sin(2 * np.pi * s) * s
dq = np.sin(np.pi * s) * (1 + 0.5 * np.cos(5 * s)) * 0.7; dq[0] = 0
cfg, grid, u0, u1 = build(64)
P = ControlProblem(cfg, u0, u1, grid=grid)
J1, g1, _ = P.value_and_grad(q); d1 = float(g1 @ dq)
print(f"G1 (N=64, nz=400):  J={J1:.13f}  dJ[dq]={d1:.12f}")
def mine(N, sub, scheme):
    c = nr.Cfg(N=N, L=40.0, nu=200.0, zeta=5.0, nz=100, sub=sub, kappa=1e-3, scheme=scheme)
    Jv, g, _ = nr.grad_J_nodal(c, q, u0 if N == 64 else None, u1, 'linear') if N == 64 else (None, None, None)
    return Jv, float(g[1:] @ dq[1:])
for sub, sch in ((2, 'rk4'), (8, 'rk4'), (16, 'rk4'), (32, 'strang'), (64, 'strang')):
    Jv, dv = mine(64, sub, sch)
    print(f"mio {sch:6s} sub={sub:3d}: J={Jv:.13f} dif.rel.J vs G1={abs(Jv-J1)/J1:.2e} | dJ={dv:.12f} dif.rel.dJ vs G1={abs(dv-d1)/abs(d1):.2e}")
cfg2, grid2, u02, u12 = build(128)
P2 = ControlProblem(cfg2, u02, u12, grid=grid2)
J2, g2, _ = P2.value_and_grad(q); d2 = float(g2 @ dq)
print(f"G1 (N=128, nz=400): J={J2:.13f} dif.rel.J vs N=64: {abs(J2-J1)/J1:.2e}; dJ dif.rel.: {abs(d2-d1)/abs(d1):.2e}  (error espacial N=64 vs 128)")
