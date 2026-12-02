"""Espectro de Gauss-Newton de T en q_ref (metrica K, N=64, 30 modos seno) con MI implementacion (nematicon_ref), para
varios eps de las diferencias centradas del gradiente; compara con el G1-v2 (R1 de 1e-3/5e-4, R2 de 5e-4/2.5e-4) guardado en
resultados/exp_01_gemelo/gn_spectrum.json. Los arrays u0, u1 y q_ref se toman del G1 como DATOS; el gradiente es el mio."""
import sys, json, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "revision/herramientas"))
from nematicon_oc.config import Config
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import vortex_beam, make_target, nodal, q_ref_E1
import nematicon_ref as nr
N, nc, nk = 64, 100, 30
cfg = Config(N=N, nz=400, nc=nc, kappa=0.0, bc="fixed")
grid = make_grid(N, cfg.R); u0 = vortex_beam(grid)
qref = nodal(q_ref_E1, cfg); u1 = make_target(cfg, grid, u0, qref)
c2 = nr.Cfg(N=N, L=2*cfg.R, nu=cfg.nu, zeta=cfg.zeta, nz=nc, sub=2, kappa=0.0, scheme='rk4')
D = cfg.zeta/nc
j = np.arange(nc+1)
Phi = np.array([np.sin(k*np.pi*j/nc) for k in range(1, nk+1)])
Phi /= np.sqrt([np.sum(np.diff(p)**2)/D for p in Phi])[:, None]
J0, g0, _ = nr.grad_J_nodal(c2, qref, u0, u1, 'linear')
print(f"J(q_ref)={J0:.3e}  ||g||_inf={np.max(np.abs(g0)):.2e}", flush=True)
eps_list = (2e-3, 1e-3, 5e-4, 2.5e-4, 1.25e-4)
Hb = {}
for e in eps_list:
    t = time.time(); HP = np.empty((nk, nc+1))
    for k in range(nk):
        _, gp, _ = nr.grad_J_nodal(c2, qref + e*Phi[k], u0, u1, 'linear')
        _, gm, _ = nr.grad_J_nodal(c2, qref - e*Phi[k], u0, u1, 'linear')
        HP[k] = (gp-gm)/(2*e)
    H = Phi @ HP.T; Hb[e] = 0.5*(H+H.T)
    print(f"eps={e:g} done ({time.time()-t:.0f}s)", flush=True)
ev = lambda H: np.sort(np.linalg.eigvalsh(H))[::-1]
R = lambda a, b: (4*Hb[b]-Hb[a])/3.0   # Richardson de (a, b=a/2)
mu = {"raw_"+f"{e:g}": ev(Hb[e]) for e in eps_list}
mu["R(2e-3,1e-3)"] = ev(R(2e-3, 1e-3)); mu["R1(1e-3,5e-4)"] = ev(R(1e-3, 5e-4)); mu["R2(5e-4,2.5e-4)"] = ev(R(5e-4, 2.5e-4)); mu["R3(2.5e-4,1.25e-4)"] = ev(R(2.5e-4, 1.25e-4))
g1 = json.loads((ROOT/"articulo/resultados/exp_01_gemelo/gn_spectrum.json").read_text())
mu["G1_R2"] = np.array(g1["mu_R2"]); mu["G1_R1"] = np.array(g1["mu_R1"])
cols = ["G1_R2", "R2(5e-4,2.5e-4)", "R3(2.5e-4,1.25e-4)", "G1_R1", "R1(1e-3,5e-4)", "raw_0.001", "raw_0.002"]
print("k   " + "  ".join(f"{c:>20s}" for c in cols) + "   G1_R2/mio_R3   rel(R2,R3) mio")
for k in range(16):
    r = mu["R2(5e-4,2.5e-4)"][k]; r3 = mu["R3(2.5e-4,1.25e-4)"][k]
    print(f"{k+1:2d}  " + "  ".join(f"{mu[c][k]:20.4e}" for c in cols) + f"   {mu['G1_R2'][k]/r3:10.3f}   {abs(r-r3)/abs(r3):9.2e}")
json.dump({k: v.tolist() for k, v in mu.items()}, open(Path(__file__).with_name("gn_v2_indep.json"), "w"))
