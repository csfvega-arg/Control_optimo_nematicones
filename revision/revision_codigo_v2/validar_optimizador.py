"""Validacion cruzada del optimizador del Grupo 1 con L-BFGS-B INDEPENDIENTE (scipy + nematicon_ref.py del G2).
No importa nada de articulo/codigo: reconstruye el problema a partir de las formulas del texto/README
(u0 = a1 (x+iy) exp(-r^2/beta1^2), q_ref_E1, nu=200, R=20 (L=40), zeta=5, nc=100, caja [4,8], bc fijo q(0)=q(zeta)=5).
Misma discretizacion temporal que G1 (mi nz=nc, sub=2  <->  G1 nz=4 nc), verificada a 1e-14 en contraste_G1_vs_indep.py.

  python validar_optimizador.py gemelo --N 64 --kappas 1e-3 [--cont]     # twin experiment (Sec. 7.4)
  python validar_optimizador.py caja_a --N 64 --ncs 100,200,400          # caso (a): u1=u[q=9], kappa=3e-2, caja [4,8]
  python validar_optimizador.py caja_b --N 128                           # caso (b): caja [4.7,5.3], kappa=1e-4, objetivo q_ref
  python validar_optimizador.py gn --N 64                                # espectro de Gauss-Newton de T en q_ref (metrica K)
"""
import argparse, json, os, sys, time
from dataclasses import replace
import numpy as np
from scipy.optimize import minimize
AQUI = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(AQUI, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "revision", "herramientas"))
import nematicon_ref as nr

ZETA = 5.0
def q_ref(z, zeta=ZETA):
    s = np.asarray(z, float) / zeta
    return 5.0 + 1.8 * s * (1 - s) * (1.8 * np.exp(-(((s - 0.28) / 0.16) ** 2)) - 2.4 * np.exp(-(((s - 0.68) / 0.20) ** 2)))

def setup(N, nc, kappa, R=20.0, nu=200.0):
    cfg = nr.Cfg(N=N, L=2 * R, nu=nu, zeta=ZETA, nz=nc, sub=2, kappa=kappa, scheme="rk4")
    g = nr.grids(cfg)
    u0 = 2.5 * (g.X + 1j * g.Y) * np.exp(-(g.X ** 2 + g.Y ** 2) / 3.5 ** 2)
    return cfg, u0

def target(cfg, u0, qn):
    return nr.evaluate(replace(cfg, kappa=0.0), qn, u0, u0, 'linear')['uz']

def K_seminorm2(qn, zeta=ZETA):
    return float(np.sum(np.diff(qn) ** 2) / (zeta / (len(qn) - 1)))

def lbfgs(cfg, u0, u1, qini, m, M, maxfun, ftol=1e-15, gtol=1e-12, free_end=False, log=None):
    nc = cfg.nz
    q0, qz = qini[0], qini[-1]
    cnt = [0]
    def full(x):
        return np.concatenate([[q0], x, [] if free_end else [qz]])
    def fun(x):
        Jv, gg, _ = nr.grad_J_nodal(cfg, full(x), u0, u1, 'linear')
        cnt[0] += 1
        return Jv, (gg[1:] if free_end else gg[1:-1])
    x0 = np.clip(qini[1:] if free_end else qini[1:-1], m, M)
    t = time.time()
    res = minimize(fun, x0, jac=True, method='L-BFGS-B', bounds=[(m, M)] * x0.size,
                   options=dict(maxfun=maxfun, maxiter=10 ** 7, maxcor=30, ftol=ftol, gtol=gtol))
    q = full(res.x)
    ev = nr.evaluate(cfg, q, u0, u1, 'linear')
    return q, dict(J=ev['J'], T=ev['term'], reg=ev['pen'], nfev=cnt[0], nit=int(res.nit), msg=str(res.message), t=time.time() - t)

def kkt_and_contacts(cfg, u0, u1, q, m, M, tol=1e-9):
    """Gradiente nodal / (2 kappa) (multiplicador), conjuntos de contacto y pendientes junto a ellos."""
    nc = cfg.nz; D = ZETA / nc
    Jv, gr, _ = nr.grad_J_nodal(cfg, q, u0, u1, 'linear')
    up = q >= M - tol; lo = q <= m + tol
    up[[0, -1]] = False; lo[[0, -1]] = False
    free = ~(up | lo); free[[0, -1]] = False
    # violacion KKT proyectada del gradiente nodal (escala: gradiente nodal ~ D * densidad)
    viol = np.where(up[1:-1], np.maximum(gr[1:-1], 0), np.where(lo[1:-1], np.maximum(-gr[1:-1], 0), np.abs(gr[1:-1])))
    out = dict(kkt_viol_max=float(viol.max()), gmax_free=float(np.abs(gr[free]).max()) if free.any() else 0.0)
    sl = np.diff(q) / D
    cont = []
    for nm, mask in (("M", up), ("m", lo)):
        i = 0
        while i <= nc:
            if mask[i]:
                j = i
                while j + 1 <= nc and mask[j + 1]: j += 1
                def fit_zero(cells):
                    # ajuste lineal de la pendiente por celda vs punto medio; devuelve cruce por cero (en z) y pendiente extrapolada
                    cells = [c for c in cells if 0 <= c < nc]
                    if len(cells) < 3: return None, None
                    zm = (np.array(cells) + 0.5) * D; sv = sl[cells]
                    A = np.polyfit(zm, sv, 1)
                    return float(-A[1] / A[0]), float(A[0])
                zl, al = fit_zero([i - 1, i - 2, i - 3]) if i >= 1 else (None, None)
                zr, ar = fit_zero([j, j + 1, j + 2]) if j < nc else (None, None)
                cont.append(dict(bound=nm, i0=i, i1=j, z0=i * D, z1=j * D, n=j - i + 1,
                                 slope_in=float(abs(sl[i - 1])) if i >= 1 else None,
                                 slope_out=float(abs(sl[j])) if j < nc else None,
                                 slopes_left=[float(x) for x in sl[max(i - 6, 0):i]],
                                 slopes_right=[float(x) for x in sl[j:j + 6]],
                                 fit_cross_left_in_cells=None if zl is None else float((zl - i * D) / D),
                                 fit_cross_right_in_cells=None if zr is None else float((zr - j * D) / D),
                                 fit_gradient_left=al, fit_gradient_right=ar))
                i = j + 1
            else:
                i += 1
    cont.sort(key=lambda c: c['i0'])
    out['contacts'] = cont
    out['max_abs_slope'] = float(np.abs(sl).max())
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('caso'); ap.add_argument('--N', type=int, default=64)
    ap.add_argument('--kappas', default='1e-3'); ap.add_argument('--cont', action='store_true')
    ap.add_argument('--ncs', default='100'); ap.add_argument('--maxfun', type=int, default=3000)
    ap.add_argument('--nc', type=int, default=100); ap.add_argument('--eps', type=float, default=2e-3)
    a = ap.parse_args()
    res_all = {}
    if a.caso == 'gemelo':
        qprev = None
        for kap in [float(k) for k in a.kappas.split(',')]:
            cfg, u0 = setup(a.N, 100, kap)
            Z = np.linspace(0, ZETA, 101); qr = q_ref(Z)
            u1 = target(cfg, u0, qr)
            qini = np.full(101, 5.0) if (qprev is None or not a.cont) else qprev.copy()
            q, info = lbfgs(cfg, u0, u1, qini, 4.0, 8.0, a.maxfun)
            qprev = q
            Jref = kap * K_seminorm2(qr)
            l2 = lambda d: float(np.sqrt(ZETA / 100 * np.sum(d[:-1] ** 2 + d[:-1] * d[1:] + d[1:] ** 2) / 3))
            q5 = np.full(101, 5.0)
            info.update(kappa=kap, N=a.N, J_ref=Jref, qdot_norm=float(np.sqrt(K_seminorm2(q))), qdot_ref=float(np.sqrt(K_seminorm2(qr))),
                        relL2err=l2(q - qr) / l2(qr - q5), errinf=float(np.max(np.abs(q - qr))), qmax=float(q.max()), qmin=float(q.min()))
            kk = kkt_and_contacts(cfg, u0, u1, q, 4.0, 8.0)
            info['kkt_viol_max'] = kk['kkt_viol_max']; info['gmax_free'] = kk['gmax_free']
            # comparacion con G1 (resultado guardado), si existe
            npz = os.path.join(ROOT, 'articulo', 'resultados', 'exp_01_gemelo', f"solve_N{a.N}_k{kap:.0e}".replace('+', '') + '.npz')
            if os.path.exists(npz):
                z = np.load(npz); js = json.load(open(npz.replace('.npz', '.json')))
                qg = z['q_' + js['best']]
                info['G1_best'] = js['best']; info['G1_J'] = js['J']
                info['rel_dJ_vs_G1'] = abs(info['J'] - js['J']) / js['J']
                info['dq_inf_vs_G1'] = float(np.max(np.abs(q - qg)))
                info['dq_inf_vs_G1_lbfgsb'] = float(np.max(np.abs(q - z['q_lbfgsb'])))
                info['dq_inf_vs_G1_spg'] = float(np.max(np.abs(q - z['q_spg_H1'])))
            print(json.dumps(info), flush=True)
            res_all[str(kap)] = info
            np.savetxt(os.path.join(AQUI, f"q_indep_gemelo_N{a.N}_k{kap:.0e}.csv"), np.column_stack([Z, q, qr]), delimiter=',', header='z,q_indep,q_ref', comments='')
    elif a.caso in ('caja_a', 'caja_b'):
        for nc in [int(x) for x in a.ncs.split(',')]:
            if a.caso == 'caja_a':
                kap, m, M = 3e-2, 4.0, 8.0
                cfg, u0 = setup(a.N, nc, kap); Z = np.linspace(0, ZETA, nc + 1)
                qt = np.full(nc + 1, 9.0)
            else:
                kap, m, M = 1e-4, 4.7, 5.3
                cfg, u0 = setup(a.N, nc, kap); Z = np.linspace(0, ZETA, nc + 1)
                qt = q_ref(Z)
            u1 = target(cfg, u0, qt)
            qini = np.full(nc + 1, 5.0)
            q, info = lbfgs(cfg, u0, u1, qini, m, M, a.maxfun)
            kk = kkt_and_contacts(cfg, u0, u1, q, m, M)
            info.update(kk); info.update(case=a.caso, N=a.N, nc=nc, kappa=kap)
            print(json.dumps(info), flush=True)
            np.savetxt(os.path.join(AQUI, f"q_indep_{a.caso}_N{a.N}_nc{nc}.csv"), np.column_stack([Z, q]), delimiter=',', header='z,q', comments='')
    elif a.caso == 'gn':
        cfg, u0 = setup(a.N, 100, 0.0); nc = 100
        Z = np.linspace(0, ZETA, nc + 1); qr = q_ref(Z); u1 = target(cfg, u0, qr)
        j = np.arange(nc + 1)
        Phi = np.array([np.sin(k * np.pi * j / nc) for k in range(1, 31)])
        Phi /= np.sqrt([K_seminorm2(p) for p in Phi])[:, None]
        eps = a.eps
        HP = np.empty_like(Phi)
        for k in range(30):
            gp = nr.grad_J_nodal(cfg, qr + eps * Phi[k], u0, u1, 'linear')[1]
            gm = nr.grad_J_nodal(cfg, qr - eps * Phi[k], u0, u1, 'linear')[1]
            HP[k] = (gp - gm) / (2 * eps)
        Hb = Phi @ HP.T; asym = np.max(np.abs(Hb - Hb.T)) / np.max(np.abs(Hb)); Hb = .5 * (Hb + Hb.T)
        mu = np.sort(np.linalg.eigvalsh(Hb))[::-1]
        print('asim', asym); print('mu', ' '.join(f"{x:.3e}" for x in mu))
        json.dump(dict(mu=list(mu), asym=asym, eps=eps), open(os.path.join(AQUI, f'gn_indep_eps{eps:g}.json'), 'w'))
if __name__ == '__main__':
    main()
