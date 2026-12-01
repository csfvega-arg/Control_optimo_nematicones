"""Contraste numerico: codigo del Grupo 1 (nematicon_oc) vs implementacion independiente (revision/herramientas/nematicon_ref.py).
Misma discretizacion temporal (mi sub=2*r <-> G1 nz=4*nc*r), mismos campos u0,u1 (se pasan los MISMOS arrays), mismo q nodal P1.
Compara J, termino terminal, penalizacion, gradiente nodal completo y dJ[dq].
Uso: python contraste_G1_vs_indep.py   (python del venv con numpy/scipy)"""
import sys, time, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo"))
sys.path.insert(0, str(ROOT / "revision/herramientas"))
from nematicon_oc.config import Config
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import vortex_beam, make_target, nodal, q_ref_E1
import nematicon_ref as nr

def run(label, N, R, nu, zeta, nc, r, kappa, u0, u1, qn, dq, bc="free", m=-1e9, M=1e9, q0=None):
    cfg1 = Config(N=N, R=R, zeta=zeta, nu=nu, nz=4*nc*r, nc=nc, q0=qn[0], qzeta=qn[-1], m=-1e3, M=1e3, kappa=kappa, bc=bc)
    grid = make_grid(N, R)
    P = ControlProblem(cfg1, u0, u1, grid=grid)
    t=time.time(); J1, g1, (tr1, rg1) = P.value_and_grad(qn); t1=time.time()-t
    cfg2 = nr.Cfg(N=N, L=2*R, nu=nu, zeta=zeta, nz=nc, sub=2*r, kappa=kappa, scheme='rk4')
    t=time.time(); J2, g2, info = nr.grad_J_nodal(cfg2, qn, u0, u1, 'linear'); t2=time.time()-t
    sl = slice(1, nc) if bc == "fixed" else slice(1, nc+1)
    gd = np.max(np.abs(g1[sl]-g2[sl])); gn = np.max(np.abs(g2[sl]))
    d1 = float(g1 @ dq); d2 = float(g2[1:] @ dq[1:]) if bc=="free" else float(g2[1:-1] @ dq[1:-1])
    d1 = float(g1[sl] @ dq[sl])
    d2 = float(g2[sl] @ dq[sl])
    # FD de J_h (G1) para dJ[dq] (Richardson)
    e=1e-3
    f = lambda eps: (P.value(qn+eps*dq, store=False)-P.value(qn-eps*dq, store=False))/(2*eps)
    fd = (4*f(e)-f(2*e))/3
    row = dict(label=label, N=N, nc=nc, nz_G1=4*nc*r, kappa=kappa, J_G1=J1, J_ind=J2, relJ=abs(J1-J2)/abs(J2),
               term_G1=tr1, term_ind=info['term'], pen_G1=rg1, pen_ind=info['pen'],
               gradmax_absdiff=gd, gradmax_rel=gd/gn, dJ_G1=d1, dJ_ind=d2, rel_dJ=abs(d1-d2)/abs(d2), dJ_FD_G1=fd, rel_dJ_G1_vs_FD=abs(d1-fd)/abs(fd), t_G1=t1, t_ind=t2)
    print(json.dumps(row, indent=None)); sys.stdout.flush()
    return row

rows = []
rng = np.random.default_rng(11)
# --- Caso A: parametros por defecto de G1 (nu=200, R=20, zeta=5), u0 vortice, u1 = u[q_ref_E1](zeta)
for N in (64, 128):
    cfg = Config(N=N, nz=400, nc=100, kappa=1e-3)
    grid = make_grid(N, cfg.R); u0 = vortex_beam(grid)
    u1 = make_target(cfg, grid, u0, nodal(q_ref_E1, cfg))
    s = np.linspace(0,1,101)
    q_s = 5.0 + 0.8*np.sin(2*np.pi*s)*s            # q suave
    q_r = 5.0 + 0.3*rng.standard_normal(101); q_r[0]=5.0   # q RUGOSO (ruido nodal)
    dq = np.sin(np.pi*s)*(1+0.5*np.cos(5*s))*0.7; dq[0]=0
    for tag,q in (("A_defecto_q_suave",q_s),("A_defecto_q_rugoso",q_r)):
        for kappa in (0.0, 1e-3):
            rows.append(run(f"{tag}_k{kappa:g}", N, cfg.R, 200.0, 5.0, 100, 1, kappa, u0, u1, q, dq))
# --- Caso B: parametros del cruce con el G2 (nu=0.8, zeta=2, L=14) pero N=64
N=64; R=7.0; nc=100
grid = make_grid(N, R)
def gauss(A,w,x0,y0,kx,ky):
    r2=(grid.X-x0)**2+(grid.Y-y0)**2
    return (A*np.exp(-r2/(2*w**2))*np.exp(1j*(kx*grid.X+ky*grid.Y))).astype(complex)
u0=gauss(1.5,1.0,0.4,-0.3,0.3,-0.2); u1=gauss(0.9,1.1,-0.3,0.2,0.5,0.0)
Z=np.linspace(0,2.0,nc+1)
q=1.2+0.4*np.cos(1.7*Z)+0.15*np.sin(0.9*Z+0.3); dq=np.sin(np.pi*Z/2.0)*(1+0.5*np.cos(2.3*Z))
for kappa in (0.0,0.05):
    rows.append(run(f"B_cruce_N64_k{kappa:g}", N, R, 0.8, 2.0, nc, 1, kappa, u0,u1,q,dq))
# --- Caso B2: sub mas fino (r=2) para ver que la diferencia no es de truncamiento comun
rows.append(run("B_cruce_N64_r2_k0.05", N, R, 0.8, 2.0, 50, 2, 0.05, u0,u1,q[::2].copy(),dq[::2].copy()))
# --- Caso C: extremo FIJO q(0)=q(zeta)=5 (bc="fixed"), parametros por defecto de G1, N=64
cfg = Config(N=64, nz=400, nc=100, kappa=1e-3)
grid = make_grid(64, cfg.R); u0 = vortex_beam(grid)
u1 = make_target(cfg, grid, u0, nodal(q_ref_E1, cfg))
s = np.linspace(0, 1, 101)
qf = 5.0 + 0.8 * np.sin(2*np.pi*s) * s * (1 - s) * 4; qf[0] = qf[-1] = 5.0
qrg = 5.0 + 0.3*rng.standard_normal(101); qrg[0] = qrg[-1] = 5.0
dqf = np.sin(np.pi*s) * (1 + 0.5*np.cos(5*s)) * 0.7; dqf[0] = dqf[-1] = 0
for tag, q in (("C_fijo_q_suave", qf), ("C_fijo_q_rugoso", qrg)):
    for kappa in (0.0, 1e-3):
        rows.append(run(f"{tag}_k{kappa:g}", 64, cfg.R, 200.0, 5.0, 100, 1, kappa, u0, u1, q, dqf, bc="fixed"))
Path(__file__).with_name("contraste_G1_vs_indep.json").write_text(json.dumps(rows, indent=1))
