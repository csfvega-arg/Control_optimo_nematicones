"""
solver_independiente.py -- Optimizador independiente del control q(z) (L-BFGS-B) usando el
gradiente discreto de nematicon_ref.py.

Problema (discreto): minimizar J(q) = ||u(zeta)-u1||^2 + kappa * int q'^2  sobre q nodal
(q_0..q_nz, interpolacion afin a trozos por defecto), con q_0 y q_nz FIJOS y cotas m <= q_j <= M.

Casos (--caso, se pueden dar varios separados por coma; por defecto 'checkgrad,recuperacion,caja'):
  checkgrad     scipy.optimize.check_grad en un caso chico: gradiente discreto vs dif. finitas del J discreto.
  recuperacion  u1 = u[q_target](zeta) con q_target NO constante (recta + bulto gaussiano), generado con
                una malla temporal 2x mas fina y q_target exacto (sin "crimen inverso" temporal);
                arranque distinto (recta entre los valores de borde) y continuacion en kappa -> 0.
                Reporta J inicial/final, ||q-q_target||, y si el termino terminal -> ~0 cuando kappa -> 0.
  caja          mismo objetivo, pero con la cota superior M por DEBAJO del pico de q_target, de modo que la
                caja [m,M] queda ACTIVA en un conjunto de medida positiva. Reporta q*, J*, el conjunto de
                contacto, el gradiente proyectado (KKT), el signo del multiplicador y q' en el borde del
                contacto (debe ser ~0: q* es C^1 en el borde del contacto; el valor discreto es O(h)).
Ejemplo:  python3 solver_independiente.py --caso recuperacion --N 32 --nz 100
Todo es parametrizable; las semillas son fijas (--semilla).
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from dataclasses import replace

import numpy as np
from scipy.optimize import check_grad, minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nematicon_ref as nr  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
_log: list[str] = []


def out(s=''):
    print(s, flush=True)
    _log.append(s)


# ------------------------------------------------------------------------------------------
def q_target_fun(args):
    """q_target(z) = recta (q0 -> qz) + bulto gaussiano A exp(-(z-z0)^2/(2 w^2))."""
    def f(z):
        z = np.asarray(z, float)
        return args.q0 + (args.qz - args.q0) * z / args.zeta + args.A * np.exp(-(z - args.z0) ** 2 / (2 * args.w ** 2))
    return f


def make_problem(args):
    cfg = nr.Cfg(N=args.N, L=args.L, nu=args.nu, zeta=args.zeta, nz=args.nz, sub=args.sub,
                 kappa=0.0, scheme=args.esquema)
    u0 = nr.parse_field(args.u0, cfg)
    qt = q_target_fun(args)
    # objetivo u1 generado con malla temporal doble y q_target exacto (esquema rk4 de referencia)
    cfg_t = replace(cfg, nz=2 * cfg.nz, scheme='rk4', kappa=0.0)
    u1 = nr.solve_state(cfg_t, nr.make_control(cfg_t, qt), u0, store=False)['uz']
    zn = np.linspace(0, cfg.zeta, cfg.nz + 1)
    return cfg, u0, u1, zn, qt(zn)


def optimizar(cfg, u0, u1, qini, lo, hi, interp, maxiter, verbose=True):
    """L-BFGS-B sobre los nodos interiores (q_0, q_nz fijos). Devuelve (q, res, J_terminal)."""
    q0, qz = qini[0], qini[-1]
    nfev = [0]

    def fun(x):
        q = np.concatenate([[q0], x, [qz]])
        Jv, g, _ = nr.grad_J_nodal(cfg, q, u0, u1, interp)
        nfev[0] += 1
        return Jv, g[1:-1]

    bounds = [(lo, hi)] * (cfg.nz - 1)
    res = minimize(fun, np.clip(qini[1:-1], lo, hi), jac=True, method='L-BFGS-B', bounds=bounds,
                   options=dict(maxiter=maxiter, maxcor=30, ftol=1e-14, gtol=1e-10, maxfun=2 * maxiter))
    q = np.concatenate([[q0], res.x, [qz]])
    ev = nr.evaluate(cfg, q, u0, u1, interp)
    return q, res, ev


def l2norm(zn, d):
    return float(np.sqrt(np.trapezoid(d ** 2, zn)))


def guardar_csv(path, zn, **cols):
    arr = np.column_stack([zn] + list(cols.values()))
    np.savetxt(path, arr, delimiter=',', header='z,' + ','.join(cols), comments='')


# ------------------------------------------------------------------------------------------
def caso_checkgrad(args):
    out("\n=== CASO checkgrad: scipy.optimize.check_grad (gradiente discreto vs dif. finitas del J discreto) ===")
    out("  nz=12, N=16, kappa=0.05, q RUGOSO (seno + ruido de semilla fija); epsilon FD = 1e-6 (adelantada).")
    out("  El gradiente es el del adjunto CONTINUO discretizado: difiere del J discreto por O((h/sub)^p) (p=4 rk4, p=2 strang);")
    out("  se muestra como decrece al subir 'sub'. (El piso ~2e-6 con interp=linear es el error de la dif. finita adelantada.)")
    out(f"  {'esquema':8s} {'interp':7s} {'sub':>4s} {'|g_adj-g_FD|_2':>15s} {'|g|_2':>8s} {'rel':>9s}")
    for esquema, subs in (('rk4', (2, 4, 8)), ('strang', (8, 16, 32))):
        for interp in ('linear', 'cubic'):
            for sub in subs:
                rng = np.random.default_rng(args.semilla)
                cfg = nr.Cfg(N=16, L=10.0, nu=args.nu, zeta=args.zeta, nz=12, sub=sub, kappa=0.05, scheme=esquema)
                u0 = nr.parse_field(args.u0, cfg); u1 = nr.parse_field(args.u1_check, cfg)
                zn = np.linspace(0, cfg.zeta, cfg.nz + 1)
                q0 = 1.2 + 0.3 * np.sin(2 * zn) + 0.05 * rng.standard_normal(zn.size)
                f = lambda x: nr.J(cfg, x, u0, u1, interp)
                gfun = lambda x: nr.grad_J_nodal(cfg, x, u0, u1, interp)[1]
                err = check_grad(f, gfun, q0, epsilon=1e-6)
                gn = np.linalg.norm(gfun(q0))
                out(f"  {esquema:8s} {interp:7s} {sub:4d} {err:15.2e} {gn:8.3f} {err / gn:9.1e}")


def caso_recuperacion(args):
    out("\n=== CASO recuperacion: q_target = recta + bulto gaussiano; u1 = u[q_target](zeta) ===")
    cfg, u0, u1, zn, qt = make_problem(args)
    out(f"  N={cfg.N} L={cfg.L} nu={cfg.nu} zeta={cfg.zeta} nz={cfg.nz} sub={cfg.sub} esquema={cfg.scheme} "
        f"interp={args.interp}  cotas [{args.m},{args.M}]")
    out(f"  q_target: q0={qt[0]:.4f} qz={qt[-1]:.4f} max={qt.max():.4f} min={qt.min():.4f}"
        f"  (bulto A={args.A}, z0={args.z0}, w={args.w})")
    qini = args.q0 + (qt[-1] - qt[0]) * zn / cfg.zeta + (qt[0] - args.q0)       # recta: arranque distinto
    qini[0], qini[-1] = qt[0], qt[-1]
    Jini = nr.evaluate(replace(cfg, kappa=0.0), qini, u0, u1, args.interp)['term']
    out(f"  arranque: recta; J_terminal(arranque) = {Jini:.6e}; ||q_ini - q_target||_L2 = {l2norm(zn, qini - qt):.4f}")
    q = qini.copy()
    out(f"  {'kappa':>9} {'iter':>5} {'nfev':>5} {'J_ini':>11} {'J_fin':>11} {'term_fin':>11} {'pen':>10} "
        f"{'||q-qt||_L2':>12} {'max|q-qt|':>10} {'t[s]':>7}")
    kappas = [float(k) for k in args.kappas.split(',')]
    for kap in kappas:
        c = replace(cfg, kappa=kap)
        Jin = nr.evaluate(c, q, u0, u1, args.interp)['J']
        t = time.time()
        q, res, ev = optimizar(c, u0, u1, q, args.m, args.M, args.interp, args.maxiter)
        out(f"  {kap:9.1e} {res.nit:5d} {res.nfev:5d} {Jin:11.4e} {ev['J']:11.4e} {ev['term']:11.4e} {ev['pen']:10.3e} "
            f"{l2norm(zn, q - qt):12.4e} {np.max(np.abs(q - qt)):10.3e} {time.time() - t:7.1f}")
    ev = nr.evaluate(replace(cfg, kappa=0.0), q, u0, u1, args.interp)
    out(f"  FINAL (ultimo kappa={kappas[-1]:g}): J_terminal = {ev['term']:.3e} (arranque {Jini:.3e}); "
        f"||q-q_target||_L2 = {l2norm(zn, q - qt):.3e} (arranque {l2norm(zn, qini - qt):.3e})")
    out(f"  |u(zeta)|_L2^2 = {ev['mass'][-1]:.6f}  vs |u0|^2 = {ev['mass'][0]:.6f}")
    guardar_csv(os.path.join(args.salida, 'q_recuperacion.csv'), zn, q=q, q_target=qt, q_ini=qini)
    np.save(os.path.join(args.salida, 'u1_recuperacion.npy'), u1)     # objetivo, para usar con contrastar.py


def caso_caja(args):
    out("\n=== CASO caja: caja [m,M] ACTIVA (M < max q_target) ===")
    cfg, u0, u1, zn, qt = make_problem(args)
    M = args.M_caja
    out(f"  q_target: max={qt.max():.4f} > M={M}: la cota superior debe activarse. m={args.m}. kappa={args.kappa_caja}")
    qini = np.clip(qt[0] + (qt[-1] - qt[0]) * zn / cfg.zeta, args.m, M)
    qini[0], qini[-1] = qt[0], qt[-1]
    resultados = {}
    for fac in (0.5, 1):                     # malla gruesa (nz/2) y la pedida (nz): ver q' -> 0 en el borde
        c = replace(cfg, nz=int(cfg.nz * fac), kappa=args.kappa_caja)
        u1c = u1                            # mismo objetivo fisico
        znc = np.linspace(0, c.zeta, c.nz + 1)
        qi = np.interp(znc, zn, qini)
        t = time.time()
        q, res, ev = optimizar(c, u0, u1c, qi, args.m, M, args.interp, args.maxiter)
        # --- diagnosticos ---
        Jv, g, _ = nr.grad_J_nodal(c, q, u0, u1c, args.interp)
        gi = g[1:-1]; qi_ = q[1:-1]
        act = qi_ >= M - 1e-10
        # violacion KKT: libres -> |g|; en la cota superior debe ser g<=0 (el J quiere subir q): violacion = max(g,0)
        viol = np.where(act, np.maximum(gi, 0.0), np.abs(gi))
        dq = np.diff(q) / c.h
        idx = np.where(q >= M - 1e-10)[0]
        out(f"  --- nz={c.nz} (h={c.h:.4f}) iter={res.nit} nfev={res.nfev} t={time.time() - t:.1f}s ---")
        out(f"  J* = {ev['J']:.8e}   (terminal {ev['term']:.6e} + penalizacion {ev['pen']:.4e})")
        out(f"  ||q*-q_target||_L2 = {l2norm(znc, q - np.interp(znc, zn, qt)):.4e}; max q* = {q.max():.6f}; min q* = {q.min():.6f}")
        out(f"  nodos en contacto (q=M): {idx.size} de {c.nz + 1} -> medida del contacto ~ {idx.size * c.h:.4f}")
        out(f"  KKT: max violacion proyectada = {viol.max():.2e}  (max|g| libre = {np.abs(gi[~act]).max() if (~act).any() else 0:.2e}); "
            f"g en contacto: max = {gi[act].max() if act.any() else 0:+.2e}, min = {gi[act].min() if act.any() else 0:+.2e} "
            f"(multiplicador >=0 <=> g<=0)")
        info = dict(h=c.h)
        if idx.size:
            jl, jr = idx[0], idx[-1]
            sl_l = dq[jl - 1]          # pendiente en el intervalo que ENTRA al contacto
            sl_r = dq[jr]              # pendiente en el intervalo que SALE del contacto
            smax = np.abs(dq).max()
            qdd_l = (dq[jl - 1] - dq[jl - 2]) / c.h
            out(f"  borde izquierdo del contacto: z={znc[jl]:.4f}: pendiente entrante q' = {sl_l:+.4e}; "
                f"borde derecho: z={znc[jr]:.4f}: pendiente saliente q' = {sl_r:+.4e}; max|q'| = {smax:.3e}")
            out(f"  cociente |q'_borde|/max|q'| = {abs(sl_l) / smax:.2e} (izq), {abs(sl_r) / smax:.2e} (der)")
            qh_l = abs(dq[jl - 1] - dq[jl - 2]); qh_r = abs(dq[jr + 1] - dq[jr])   # |q''| h: escala de una malla
            out(f"  escala de referencia |q''| h (salto de pendiente entre intervalos vecinos): {qh_l:.3e} (izq), {qh_r:.3e} (der)"
                f" -> q'_borde / (|q''|h) = {abs(sl_l) / qh_l:.2f}, {abs(sl_r) / qh_r:.2f}  (<=1: la pendiente en el borde es < una malla de curvatura)")
            info.update(sl=sl_l, sr=sl_r, smax=smax)
            # perfil de q' cerca del borde izquierdo (4 intervalos antes)
            out("  q' antes del contacto (izq.): " + ', '.join(f"{v:+.3f}" for v in dq[max(jl - 6, 0):jl + 1]))
            out("  q' despues del contacto (der.): " + ', '.join(f"{v:+.3f}" for v in dq[jr:jr + 7]))
        resultados[fac] = info
        if fac == 1:
            guardar_csv(os.path.join(args.salida, 'q_caja.csv'), znc, q=q, q_target=np.interp(znc, zn, qt))
    if all('sl' in r for r in resultados.values()):
        a, b = resultados[0.5], resultados[1]
        out(f"  refinamiento: |q'_borde,izq| {abs(a['sl']):.3e} -> {abs(b['sl']):.3e}; "
            f"|q'_borde,der| {abs(a['sr']):.3e} -> {abs(b['sr']):.3e}  (decrecen con h: la pendiente en el ultimo intervalo libre esta acotada por |q''| h)")


# ------------------------------------------------------------------------------------------
def parse():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--caso', default='checkgrad,recuperacion,caja')
    p.add_argument('--N', type=int, default=48); p.add_argument('--L', type=float, default=14.0)
    p.add_argument('--nu', type=float, default=0.8); p.add_argument('--zeta', type=float, default=2.0)
    p.add_argument('--nz', type=int, default=200); p.add_argument('--sub', type=int, default=2)
    p.add_argument('--esquema', default='rk4', choices=['rk4', 'strang'])
    p.add_argument('--interp', default='linear', choices=['linear', 'cubic'])
    p.add_argument('--u0', default='u0_ref', help="preset 'nombre:clave=val,...' o .npy complejo")
    p.add_argument('--u1-check', dest='u1_check', default='u1_ref')
    p.add_argument('--m', type=float, default=0.5); p.add_argument('--M', type=float, default=3.0)
    p.add_argument('--q0', type=float, default=1.0); p.add_argument('--qz', type=float, default=1.4)
    p.add_argument('--A', type=float, default=0.7, help='amplitud del bulto de q_target')
    p.add_argument('--z0', type=float, default=1.0); p.add_argument('--w', type=float, default=0.3)
    p.add_argument('--kappas', default='1e-2,1e-3,1e-4,1e-5', help='continuacion en kappa (caso recuperacion)')
    p.add_argument('--M-caja', dest='M_caja', type=float, default=1.45, help='cota superior activa del caso caja')
    p.add_argument('--kappa-caja', dest='kappa_caja', type=float, default=2e-2)
    p.add_argument('--maxiter', type=int, default=300)
    p.add_argument('--semilla', type=int, default=0)
    p.add_argument('--salida', default=os.path.join(AQUI, 'salidas'))
    return p.parse_args()


def main():
    args = parse()
    os.makedirs(args.salida, exist_ok=True)
    t0 = time.time()
    out("solver_independiente.py -- " + ' '.join(sys.argv[1:]))
    for c in args.caso.split(','):
        {'checkgrad': caso_checkgrad, 'recuperacion': caso_recuperacion, 'caja': caso_caja}[c.strip()](args)
    out(f"\ntiempo total: {time.time() - t0:.1f} s")
    with open(os.path.join(args.salida, 'solver_salida_' + args.caso.replace(',', '_') + '.txt'), 'w') as f:
        f.write('\n'.join(_log) + '\n')


if __name__ == '__main__':
    main()
