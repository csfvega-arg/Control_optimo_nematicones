"""
test_taylor.py -- Verificacion del estado, del adjunto y del gradiente de nematicon_ref.py.

Ejecutar:   python3 test_taylor.py            (o: pytest -q test_taylor.py)
Salidas:    salidas/test_taylor_salida.txt, salidas/taylor_loglog.png

Pruebas (todas con q SUAVE dado como funcion, evaluado exactamente en la malla fina):
  T1  solucion exacta (u0 constante en x: u = u0 exp(2 i |u0|^2 int dz/q)).
  T2  conservacion de int|u|^2 (RK4-IF y Strang).
  T3  convergencia temporal (nz) del estado, de J y de la derivada direccional (ambos esquemas).
  T4  convergencia espacial (N) vs referencia fina (espectral).
  T5  derivada direccional: adjunto vs diferencias finitas centradas (kappa=0 y kappa>0),
      continua (control como funcion) y discreta (control nodal cubico/lineal).
  T6  coincidencia entre los dos integradores (RK4-IF y Strang) en G(z) y en el gradiente.
  T7  tabla de Taylor |J(q+e dq)-J(q)-e J'[dq]| ~ e^2 (e=2^-k) con kappa=0 y kappa>0.
  T8  controles negativos (adjunto AMOP 38/43 y variante Re en lugar de Im): deben FALLAR.
Los umbrales se fijaron SIN retocar tras ver los resultados (ver README).
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nematicon_ref as nr  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
SAL = os.path.join(AQUI, 'salidas')
os.makedirs(SAL, exist_ok=True)

# --------------------------- utilidades de salida ---------------------------------------
_log_lines: list[str] = []
CHECKS: list[tuple[str, bool, str]] = []


def out(s: str = ''):
    print(s, flush=True)
    _log_lines.append(s)


def check(nombre: str, ok: bool, detalle: str = ''):
    CHECKS.append((nombre, bool(ok), detalle))
    out(f"  [{'PASS' if ok else 'FAIL'}] {nombre}  {detalle}")


def orden(errs, ratio=2.0):
    return [np.log(errs[i] / errs[i + 1]) / np.log(ratio) for i in range(len(errs) - 1)]


# --------------------------- problema de prueba -----------------------------------------
NU, ZETA, KAPPA = 0.8, 2.0, 0.05


def q_fun(z):
    return 1.2 + 0.4 * np.cos(1.7 * z) + 0.15 * np.sin(0.9 * z + 0.3)


def qd_fun(z):
    return -0.4 * 1.7 * np.sin(1.7 * z) + 0.15 * 0.9 * np.cos(0.9 * z + 0.3)


def dq_fun(z):          # direccion: dq(0)=dq(zeta)=0
    return np.sin(np.pi * z / ZETA) * (1.0 + 0.5 * np.cos(2.3 * z))


def dqd_fun(z):
    a = np.pi / ZETA
    return (a * np.cos(a * z) * (1.0 + 0.5 * np.cos(2.3 * z))
            - np.sin(a * z) * 0.5 * 2.3 * np.sin(2.3 * z))


def make(N=32, nz=100, sub=2, kappa=KAPPA, scheme='rk4', L=14.0):
    cfg = nr.Cfg(N=N, L=L, nu=NU, zeta=ZETA, nz=nz, sub=sub, kappa=kappa, scheme=scheme)
    return cfg, nr.parse_field('u0_ref', cfg), nr.parse_field('u1_ref', cfg)


def fd5(f, e):
    """Derivada centrada de 4o orden (Richardson) de f(eps) en 0."""
    return (8 * (f(e) - f(-e)) - (f(2 * e) - f(-2 * e))) / (12 * e)


def dir_fd(cfg, u0, u1, e=1e-3):
    f = lambda t: nr.J(cfg, lambda z: q_fun(z) + t * dq_fun(z), u0, u1,
                       qdot=lambda z: qd_fun(z) + t * dqd_fun(z))
    return fd5(f, e)


def dir_adj(cfg, u0, u1, variant='correct'):
    r = nr.evaluate(cfg, q_fun, u0, u1, adjoint=True, variant=variant, qdot=qd_fun)
    return nr.directional_from_G(cfg, r['G'], dq_fun, qd_fun, dqd_fun), r


# --------------------------- T1 -----------------------------------------------------------
def t1_exacta():
    out("\n=== T1. Solucion exacta (u0 constante en x): u(zeta) = u0 exp(2 i |u0|^2 int_0^zeta dz/q) ===")
    out("    (se comprueba el ORDEN del error al refinar nz; sub=2)")
    from scipy.integrate import quad
    a = 1.3 * np.exp(0.4j)
    I = quad(lambda z: 1 / q_fun(z), 0, ZETA, epsabs=1e-14)[0]
    ex = a * np.exp(2j * abs(a) ** 2 * I)
    for scheme, nzs, ord_esp in (('rk4', (10, 20, 40), 4), ('strang', (20, 40, 80), 2)):
        errs = []
        for nz in nzs:
            cfg = nr.Cfg(N=16, L=8.0, nu=NU, zeta=ZETA, nz=nz, sub=2, scheme=scheme)
            uz = nr.solve_state(cfg, nr.make_control(cfg, q_fun), a * np.ones((16, 16), complex), store=False)['uz']
            errs.append(np.max(np.abs(uz - ex)))
        o = orden(errs)
        out(f"  esquema={scheme:6s} nz={nzs}: max|u-u_exacta| = {['%.2e' % e for e in errs]}  ordenes {np.round(o, 2)}")
        check(f"T1 exacta {scheme}: orden ~{ord_esp}", abs(o[-1] - ord_esp) < 0.3, f"(orden {o[-1]:.2f})")


# --------------------------- T2 -----------------------------------------------------------
def t2_masa():
    out("\n=== T2. Conservacion de int|u|^2 a lo largo de z (deriva relativa maxima) ===")
    for scheme, sub, tol in [('rk4', 2, 1e-8), ('strang', 4, 1e-12)]:
        cfg, u0, u1 = make(scheme=scheme, sub=sub)
        s = nr.solve_state(cfg, nr.make_control(cfg, q_fun), u0, store=False)
        dr = np.max(np.abs(s['mass'] / s['mass'][0] - 1))
        out(f"  esquema={scheme:6s}: max|M(z)/M(0)-1| = {dr:.2e}   (M(0)={s['mass'][0]:.6f})")
        check(f"T2 masa {scheme}", dr < tol, f"({dr:.1e} < {tol:.0e})")


# --------------------------- T3 -----------------------------------------------------------
def t3_temporal():
    out("\n=== T3. Convergencia en dz (nz = intervalos de control; N=32, sub=2) ===")
    cfgR, u0, u1 = make(nz=320, sub=2, scheme='rk4')
    ref = nr.evaluate(cfgR, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
    dref = nr.directional_from_G(cfgR, ref['G'], dq_fun, qd_fun, dqd_fun)
    out(f"  referencia: rk4 nz=320 sub=2: J={ref['J']:.12f}  dJ[dq]={dref:.12f}")
    nzs = [10, 20, 40, 80]
    res = {}
    for scheme in ('rk4', 'strang'):
        eu, eJ, ed = [], [], []
        out(f"  --- esquema {scheme} ---")
        out(f"  {'nz':>5} {'h':>8} {'|u-u_ref|_L2':>14} {'|J-J_ref|':>12} {'|dJ-dJ_ref|':>13}")
        for nz in nzs:
            cfg, u0, u1 = make(nz=nz, sub=2, scheme=scheme)
            r = nr.evaluate(cfg, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
            d = nr.directional_from_G(cfg, r['G'], dq_fun, qd_fun, dqd_fun)
            eu.append(np.sqrt(np.sum(np.abs(r['uz'] - ref['uz']) ** 2) * nr.grids(cfg).dA))
            eJ.append(abs(r['J'] - ref['J']))
            ed.append(abs(d - dref))
            out(f"  {nz:5d} {cfg.h:8.4f} {eu[-1]:14.3e} {eJ[-1]:12.3e} {ed[-1]:13.3e}")
        ou, od = orden(eu), orden(ed)
        out(f"  ordenes observados u: {np.round(ou, 2)}   dJ: {np.round(od, 2)}")
        res[scheme] = (ou, od)
    check("T3 orden temporal rk4 (u) ~4", 3.5 < res['rk4'][0][-1] < 4.6, f"{res['rk4'][0][-1]:.2f}")
    check("T3 orden temporal rk4 (dJ) ~4", 3.3 < res['rk4'][1][-1] < 4.8, f"{res['rk4'][1][-1]:.2f}")
    check("T3 orden temporal strang (u) ~2", 1.8 < res['strang'][0][-1] < 2.3, f"{res['strang'][0][-1]:.2f}")
    check("T3 orden temporal strang (dJ) ~2", 1.8 < res['strang'][1][-1] < 2.3, f"{res['strang'][1][-1]:.2f}")


# --------------------------- T4 -----------------------------------------------------------
def t4_espacial():
    out("\n=== T4. Convergencia espacial (N; L=14; nz=40, rk4) vs N=128 ===")
    def run(N):
        cfg, u0, u1 = make(N=N, nz=40, sub=2)
        r = nr.evaluate(cfg, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
        d = nr.directional_from_G(cfg, r['G'], dq_fun, qd_fun, dqd_fun)
        return cfg, r, d
    cR, rR, dR = run(128)
    out(f"  referencia N=128: J={rR['J']:.12f}  dJ={dR:.12f}")
    out(f"  {'N':>4} {'dx':>7} {'|u-u_ref|_L2':>14} {'|J-J_ref|':>12} {'|dJ-dJ_ref|':>13} {'cola espectral':>15}")
    errs = {}
    for N in (16, 32, 64):
        if 128 % N:
            continue
        cfg, r, d = run(N)
        st = 128 // N
        eu = np.sqrt(np.sum(np.abs(r['uz'] - rR['uz'][::st, ::st]) ** 2) * nr.grids(cfg).dA)
        # cola espectral: max |u^| en |k|>2/3 kmax relativo al maximo
        uh = np.abs(np.fft.fft2(r['uz']))
        g = nr.grids(cfg)
        kmax = np.pi / (cfg.lx / cfg.nx)
        cola = uh[np.sqrt(g.sig) > 2 * kmax / 3].max() / uh.max()
        out(f"  {N:4d} {cfg.lx / N:7.3f} {eu:14.3e} {abs(r['J'] - rR['J']):12.3e} "
            f"{abs(d - dR):13.3e} {cola:15.2e}")
        errs[N] = (eu, abs(d - dR))
    check("T4 N=64 vs N=128: error u < 1e-9", errs[64][0] < 1e-9, f"{errs[64][0]:.1e}")
    check("T4 convergencia espectral: error dJ(N=64) < 1e-3 * error dJ(N=32)", errs[64][1] < 1e-3 * errs[32][1],
          f"({errs[32][1]:.1e} -> {errs[64][1]:.1e})")
    out("  (nota: con N=32 el error de J/dJ es ~1e-7; los tests de gradiente comparan adjunto y FD con la")
    out("   MISMA malla, asi que no dependen de ese error)")


# --------------------------- T5 -----------------------------------------------------------
def t5_gradiente():
    out("\n=== T5. Derivada direccional: adjunto vs diferencias finitas centradas (stencil 5 pts, e=1e-3) ===")
    out("  (control como funcion; dq(0)=dq(zeta)=0; N=32, nz=100, sub=2)")
    out(f"  {'esquema':8s} {'kappa':>6} {'dJ dif.fin.':>15} {'dJ adjunto':>15} {'err.rel':>10}")
    for scheme, sub in (('rk4', 2), ('strang', 8)):
        for kap in (0.0, KAPPA):
            cfg, u0, u1 = make(kappa=kap, scheme=scheme, sub=sub)
            fd = dir_fd(cfg, u0, u1)
            ad, _ = dir_adj(cfg, u0, u1)
            er = abs(ad - fd) / abs(fd)
            out(f"  {scheme:8s} {kap:6.2f} {fd:15.9f} {ad:15.9f} {er:10.2e}")
            tol = 1e-6 if scheme == 'rk4' else 1e-4
            check(f"T5 FD vs adjunto {scheme} kappa={kap}", er < tol, f"({er:.1e} < {tol:.0e})")
    out("  --- control NODAL (gradiente del J DISCRETO; direccion nodal dq_j=dq(z_j)) ---")
    out(f"  {'esquema':8s} {'interp':>7} {'kappa':>6} {'dif.fin.':>15} {'g.dq':>15} {'err.rel':>10}")
    for scheme, sub in (('rk4', 2), ('strang', 8)):
        for interp in ('linear', 'cubic'):
            cfg, u0, u1 = make(kappa=KAPPA, scheme=scheme, sub=sub, nz=100)
            zn = np.linspace(0, ZETA, cfg.nz + 1)
            qn, dn = q_fun(zn), dq_fun(zn)
            Jv, gr, _ = nr.grad_J_nodal(cfg, qn, u0, u1, interp)
            f = lambda t: nr.J(cfg, qn + t * dn, u0, u1, interp)
            fd = fd5(f, 1e-3)
            er = abs(gr @ dn - fd) / abs(fd)
            out(f"  {scheme:8s} {interp:>7} {KAPPA:6.2f} {fd:15.9f} {gr @ dn:15.9f} {er:10.2e}")
            tol = 1e-6 if scheme == 'rk4' else 1e-4
            check(f"T5 nodal {scheme}/{interp}", er < tol, f"({er:.1e} < {tol:.0e})")
    out("  --- Discreto vs continuo: grad_L2 nodal (lineal) vs -2G - 2 kappa q'' (q'' analitica) ---")
    cfg, u0, u1 = make(kappa=KAPPA, nz=100)
    zn = np.linspace(0, ZETA, cfg.nz + 1)
    _, gl2, info = nr.grad_J_L2(cfg, q_fun(zn), u0, u1, 'linear')
    G = info['G'][::cfg.sub]
    qdd = -0.4 * 1.7 ** 2 * np.cos(1.7 * zn) - 0.15 * 0.9 ** 2 * np.sin(0.9 * zn + 0.3)
    cont = -2 * G - 2 * KAPPA * qdd
    d = np.max(np.abs(gl2[1:-1] - cont[1:-1])) / np.max(np.abs(cont[1:-1]))
    out(f"  max_interior |grad_L2 - (-2G-2 kappa q'')| / max|.| = {d:.2e}  (O(h^2) por q lineal a trozos)")
    check("T5 grad_L2 ~ -2G-2kq''", d < 5e-3, f"({d:.1e})")


# --------------------------- T6 -----------------------------------------------------------
def t6_coincidencia_esquemas():
    out("\n=== T6. Coincidencia RK4-IF (orden 4) vs Strang (orden 2): G(z) y gradiente ===")
    cfgA, u0, u1 = make(nz=100, sub=2, scheme='rk4')
    A = nr.evaluate(cfgA, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
    dA = nr.directional_from_G(cfgA, A['G'], dq_fun, qd_fun, dqd_fun)
    out(f"  rk4 (nz=100,sub=2): J={A['J']:.10f} dJ[dq]={dA:.10f}")
    out(f"  {'strang sub':>10} {'nz':>5} {'J':>14} {'|J-J_rk4|':>11} {'max|G-G_rk4|/max|G|':>20} {'|dJ-dJ_rk4|/|dJ|':>18}")
    prev = None
    for sub, nz in ((2, 100), (4, 100), (8, 100), (16, 100)):
        cfgB, _, _ = make(nz=nz, sub=sub, scheme='strang')
        B = nr.evaluate(cfgB, q_fun, u0, u1, adjoint=True, qdot=qd_fun)
        dB = nr.directional_from_G(cfgB, B['G'], dq_fun, qd_fun, dqd_fun)
        # comparar G en nodos de control comunes
        zA, zB = nr.z_adj(cfgA), nr.z_adj(cfgB)
        GB = np.interp(zA, zB, B['G'])
        eG = np.max(np.abs(GB - A['G'])) / np.max(np.abs(A['G']))
        eJ = abs(B['J'] - A['J'])
        ed = abs(dB - dA) / abs(dA)
        out(f"  {sub:10d} {nz:5d} {B['J']:14.10f} {eJ:11.2e} {eG:20.2e} {ed:18.2e}")
        prev = (eJ, ed)
    check("T6 Strang(sub=16) y RK4 coinciden en dJ a < 1e-4", prev[1] < 1e-4, f"({prev[1]:.1e})")
    check("T6 Strang(sub=16) y RK4 coinciden en J a < 1e-5", prev[0] < 1e-5, f"({prev[0]:.1e})")


# --------------------------- T7 / T8 --------------------------------------------------------
def taylor_tabla(variantes, kap, ks=range(1, 11)):
    cfg, u0, u1 = make(kappa=kap)
    J0 = nr.J(cfg, q_fun, u0, u1, qdot=qd_fun)
    dirs = {}
    for v in variantes:
        dirs[v], _ = dir_adj(cfg, u0, u1, v)
    fd = dir_fd(cfg, u0, u1)
    eps = [2.0 ** -k for k in ks]
    Jp = [nr.J(cfg, lambda z, e=e: q_fun(z) + e * dq_fun(z), u0, u1,
               qdot=lambda z, e=e: qd_fun(z) + e * dqd_fun(z)) for e in eps]
    res = {v: [abs(Jp[i] - J0 - eps[i] * dirs[v]) for i in range(len(eps))] for v in variantes}
    return eps, res, dirs, fd


def imprimir_tabla(titulo, eps, res, dirs, fd):
    vs = list(res)
    out(titulo)
    out(f"  dJ dif.fin.(5pts) = {fd:+.9f}")
    for v in vs:
        out(f"  dJ adjunto[{v:8s}] = {dirs[v]:+.9f}   err.rel = {abs(dirs[v] - fd) / abs(fd):.2e}")
    head = f"  {'eps':>10}" + ''.join(f" | {v:>8s}: resid  orden" for v in vs)
    out(head)
    for i, e in enumerate(eps):
        row = f"  {e:10.6f}"
        for v in vs:
            r = res[v][i]
            o = (np.log(res[v][i - 1] / r) / np.log(2.0)) if i > 0 else float('nan')
            row += f" | {r:18.3e} {o:6.2f}"
        out(row)


def t7_t8_taylor():
    out("\n=== T7. Tabla de Taylor (rk4, N=32, nz=100): residuo |J(q+e dq)-J(q)-e J'(q)[dq]|, e=2^-k ===")
    out("    (si el gradiente es correcto el residuo es O(e^2): orden observado ~2)")
    allres = {}
    for kap in (0.0, KAPPA):
        eps, res, dirs, fd = taylor_tabla(['correct'], kap)
        imprimir_tabla(f"\n  --- kappa = {kap} ---", eps, res, dirs, fd)
        allres[('ok', kap)] = (eps, res['correct'])
        o = [np.log(res['correct'][i] / res['correct'][i + 1]) / np.log(2) for i in range(1, 6)]
        check(f"T7 orden de Taylor ~2 (kappa={kap})", np.all(np.abs(np.array(o) - 2) < 0.1),
              f"(ordenes {np.round(o, 3)})")
        er = abs(dirs['correct'] - fd) / abs(fd)
        check(f"T7 dJ adjunto vs FD err.rel<1e-6 (kappa={kap})", er < 1e-6, f"({er:.1e})")
    out("\n=== T8. Controles negativos (deben FALLAR): adjunto de AMOP 38/43 y variante con Re en lugar de Im ===")
    out("    kappa=0. Un gradiente erroneo da residuo O(e) (orden ~1) y error relativo O(1).")
    eps, res, dirs, fd = taylor_tabla(['correct', 're', 'amop38', 'amop43'], 0.0)
    imprimir_tabla("", eps, res, dirs, fd)
    allres[('neg', 0.0)] = (eps, res)
    for v in ('re', 'amop38', 'amop43'):
        er = abs(dirs[v] - fd) / abs(fd)
        o = np.log(res[v][-2] / res[v][-1]) / np.log(2)
        check(f"T8 control negativo '{v}' FALLA (err.rel>0.1)", er > 0.1, f"(err.rel {er:.2e}; orden Taylor {o:.2f})")
    return allres


def figura(allres):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception as ex:  # pragma: no cover
        out(f"(sin figura: {ex})")
        return
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    col = {'correct': '#1f77b4', 're': '#d62728', 'amop38': '#ff7f0e', 'amop43': '#7f3fbf'}
    ax = axs[0]
    for kap, mk in ((0.0, 'o-'), (KAPPA, 's--')):
        eps, r = allres[('ok', kap)]
        ax.loglog(eps, r, mk, color=col['correct'], label=f'adjunto correcto, kappa={kap}')
    e = np.array(allres[('ok', 0.0)][0])
    ax.loglog(e, allres[('ok', 0.0)][1][3] * (e / e[3]) ** 2, 'k:', label=r'$\propto\epsilon^2$')
    ax.set_xlabel(r'$\epsilon$'); ax.set_ylabel('residuo de Taylor'); ax.legend(); ax.grid(alpha=.3, which='both')
    ax.set_title('Test de Taylor: orden 2')
    ax = axs[1]
    eps, res = allres[('neg', 0.0)]
    for v, r in res.items():
        ax.loglog(eps, r, 'o-', color=col[v], label=v)
    e = np.array(eps)
    ax.loglog(e, res['amop38'][3] * (e / e[3]), 'k:', label=r'$\propto\epsilon$')
    ax.loglog(e, res['correct'][3] * (e / e[3]) ** 2, 'k--', label=r'$\propto\epsilon^2$')
    ax.set_xlabel(r'$\epsilon$'); ax.legend(); ax.grid(alpha=.3, which='both')
    ax.set_title('Controles negativos (kappa=0): orden 1')
    fig.tight_layout()
    fig.savefig(os.path.join(SAL, 'taylor_loglog.png'), dpi=130)
    out(f"\n  figura: {os.path.join('salidas', 'taylor_loglog.png')}")


# --------------------------- main ---------------------------------------------------------
def main():
    t0 = time.time()
    out("test_taylor.py -- verificacion de nematicon_ref.py")
    out(f"parametros base: N=32, L=14, nu={NU}, zeta={ZETA}, kappa={KAPPA}, nz=100, sub=2")
    t1_exacta(); t2_masa(); t3_temporal(); t4_espacial(); t5_gradiente(); t6_coincidencia_esquemas()
    allres = t7_t8_taylor()
    figura(allres)
    nf = sum(1 for _, ok, _ in CHECKS if not ok)
    out(f"\n=== RESUMEN: {len(CHECKS) - nf}/{len(CHECKS)} comprobaciones PASS; tiempo total {time.time() - t0:.1f} s ===")
    for n, ok, d in CHECKS:
        if not ok:
            out(f"  FAIL: {n} {d}")
    with open(os.path.join(SAL, 'test_taylor_salida.txt'), 'w') as f:
        f.write('\n'.join(_log_lines) + '\n')
    return nf


def test_all():  # para pytest
    assert main() == 0


if __name__ == '__main__':
    sys.exit(1 if main() else 0)
