"""Reproduce y evalua la afirmacion de articulo/resultados/exp_00_verificacion/cruce_grupo2.txt.
(1) Valores de G1 con control P1 nodal (nc=100..800) vs mis valores nodales con nematicon_ref (misma discretizacion).
(2) La extrapolacion de Richardson en Delta^2: razon de diferencias sucesivas (debe ser 4) y dependencia del par usado.
(3) El valor de referencia (control continuo suave) con mi codigo a varias resoluciones temporales: error propio del valor de ref.
"""
import json, os, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "revision/herramientas"))
import nematicon_ref as nr
g1 = json.load(open(ROOT / "articulo/resultados/exp_00_verificacion/cruce_grupo2.json"))
ZETA = 2.0
q_fun = lambda z: 1.2 + 0.4*np.cos(1.7*z) + 0.15*np.sin(0.9*z+0.3)
dq_fun = lambda z: np.sin(np.pi*z/ZETA)*(1+0.5*np.cos(2.3*z))
qd_fun = lambda z: -0.4*1.7*np.sin(1.7*z) + 0.15*0.9*np.cos(0.9*z+0.3)
def dqd_fun(z):
    a = np.pi/ZETA
    return a*np.cos(a*z)*(1+0.5*np.cos(2.3*z)) + np.sin(a*z)*(-0.5*2.3*np.sin(2.3*z))
for kap in (0.0, 0.05):
    ref = {0.0: -1.776337930, 0.05: -1.754059631}[kap]
    print(f"=== kappa={kap}: valor de referencia del G2 (README_herramientas/test_taylor) = {ref}")
    d = {int(k): v for k, v in g1[str(kap)]["adjoint_by_nc"].items()}
    ncs = sorted(d)
    # (1) mis valores nodales
    for nc in ncs[:3]:
        cfg = nr.Cfg(N=32, L=14.0, nu=0.8, zeta=ZETA, nz=nc, sub=2, kappa=kap)
        u0 = nr.parse_field('u0_ref', cfg); u1 = nr.parse_field('u1_ref', cfg)
        Z = np.linspace(0, ZETA, nc+1)
        Jv, gg, _ = nr.grad_J_nodal(cfg, q_fun(Z), u0, u1, 'linear')
        mine = float(gg @ dq_fun(Z))
        print(f"  nc={nc:4d}: G1 {d[nc]:+.10f}  mio (nodal P1, mi nz=nc, sub=2) {mine:+.10f}  dif.rel G1-mio = {abs(mine-d[nc])/abs(mine):.1e}")
    # (2) Richardson
    diffs = [d[a]-d[b] for a, b in zip(ncs[:-1], ncs[1:])]
    print("  diferencias sucesivas G1:", " ".join(f"{x:+.3e}" for x in diffs), " razones:", " ".join(f"{diffs[i]/diffs[i+1]:.4f}" for i in range(len(diffs)-1)))
    for a, b in ((100, 200), (200, 400), (400, 800)):
        ex = (4*d[b]-d[a])/3
        print(f"  Richardson (nc={a},{b}): {ex:+.10f}  dif.rel vs ref G2 = {abs(ex-ref)/abs(ref):.2e}")
    # Richardson de segundo nivel (Delta^2 y Delta^4) con 3 mallas
    r1 = [(4*d[b]-d[a])/3 for a, b in ((100,200),(200,400),(400,800))]
    r2 = [(16*r1[i+1]-r1[i])/15 for i in range(2)]
    print("  Richardson 2o nivel (D^4):", " ".join(f"{x:+.10f}" for x in r2), " dif.rel vs ref:", " ".join(f"{abs(x-ref)/abs(ref):.1e}" for x in r2))
    # (3) valor de referencia con control continuo a varias resoluciones temporales (mi codigo)
    print("  mi dJ con control CONTINUO (q,dq funciones; nz=100) segun sub (paso temporal adjunto h/sub):")
    vals = {}
    for sub in (2, 4, 8, 16):
        cfg = nr.Cfg(N=32, L=14.0, nu=0.8, zeta=ZETA, nz=100, sub=sub, kappa=kap)
        u0 = nr.parse_field('u0_ref', cfg); u1 = nr.parse_field('u1_ref', cfg)
        r = nr.evaluate(cfg, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
        vals[sub] = nr.directional_from_G(cfg, r['G'], dq_fun, qd_fun, dqd_fun)
    best = vals[16]
    for sub in vals:
        print(f"    sub={sub:2d}: {vals[sub]:+.12f}  (dif.rel. vs sub=16: {abs(vals[sub]-best)/abs(best):.1e})")
    print(f"  => dif.rel(ref G2 publicada, sub=2) vs mi sub=16: {abs(ref-best)/abs(best):.2e};  Richardson G1 (400,800) vs mi sub=16: {abs((4*d[800]-d[400])/3-best)/abs(best):.2e}")
