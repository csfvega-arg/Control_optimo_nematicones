"""Espectro de Gauss-Newton de T en q_ref SIN usar el adjunto: en q_ref T=0, luego el hessiano de T es 2 W^T W con W = d u(zeta)/d q
(jacobiano del estado discreto, en L2 real), restringido a los 30 primeros modos seno K-ortonormales. W se obtiene por diferencias
centradas (Richardson) del ESTADO (no del gradiente). Es independiente del adjunto/gradiente del G1 y del mio. Compara con G1-v2 guardado."""
import sys, json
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
qref = nodal(q_ref_E1, cfg)
c2 = nr.Cfg(N=N, L=2*cfg.R, nu=cfg.nu, zeta=cfg.zeta, nz=nc, sub=2, kappa=0.0, scheme='rk4')
dA = (2*cfg.R/N)**2
D = cfg.zeta/nc; j = np.arange(nc+1)
Phi = np.array([np.sin(k*np.pi*j/nc) for k in range(1, nk+1)])
Phi /= np.sqrt([np.sum(np.diff(p)**2)/D for p in Phi])[:, None]
state = lambda q: nr.evaluate(c2, q, u0, u0, 'linear')['uz']
def W(eps):
    cols = []
    for k in range(nk):
        cols.append(((state(qref+eps*Phi[k]) - state(qref-eps*Phi[k]))/(2*eps)).ravel())
    return np.array(cols)                                   # nk x (N*N) complex
def gram(Wm):
    G = np.real(np.conj(Wm) @ Wm.T) * dA                    # <w_i, w_j> = Re int conj(w_i) w_j
    return 2*G
H = {e: gram(W(e)) for e in (1e-3, 5e-4, 2.5e-4)}
ev = lambda M: np.sort(np.linalg.eigvalsh(0.5*(M+M.T)))[::-1]
R1 = (4*H[5e-4]-H[1e-3])/3; R2 = (4*H[2.5e-4]-H[5e-4])/3
mu1, mu2 = ev(R1), ev(R2)
mur = {e: ev(H[e]) for e in H}
g = json.loads((ROOT/"articulo/resultados/exp_01_gemelo/gn_spectrum.json").read_text())
G2 = np.array(g["mu_R2"]); G1 = np.array(g["mu_R1"])
print("k   mu_gram_R2(5e-4,2.5e-4)   mu_gram_R1   G1_R2 (guardado)   G1_R2/gram_R2   rel(R1,R2) gram")
for k in range(18):
    print(f"{k+1:2d}  {mu2[k]:20.4e} {mu1[k]:14.4e} {G2[k]:16.4e} {G2[k]/mu2[k]:12.4f} {abs(mu1[k]-mu2[k])/abs(mu2[k]):12.2e}")
json.dump(dict(gram_R2=mu2.tolist(), gram_R1=mu1.tolist(), G1_R2=G2.tolist()), open(Path(__file__).with_name("gn_gram_indep.json"), "w"))
