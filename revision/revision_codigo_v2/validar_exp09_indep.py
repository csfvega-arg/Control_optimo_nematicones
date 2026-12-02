"""Contraste INDEPENDIENTE de exp_09_regularidad (E9) con MIS soluciones (L-BFGS-B + nematicon_ref, no importa articulo/codigo):
 (a) cruce por cero del ajuste lineal de las pendientes de las 3 celdas inactivas adyacentes a cada extremo de contacto (casos a y b,
     nc=100/200/400) con mis controles q_indep_caja_{a,b}_N64_nc*.csv (ya validados en la ronda 1), vs part_a.json del G1;
 (c) q'(zeta) extrapolada desde las 4 celdas previas a la ultima (lineal y cuadratica), problema gemelo kappa=1e-3, extremo LIBRE y FIJO,
     nc=100/200 (y 400 con --nc400), con mi propio solver; vs part_c.json del G1.
Uso: python validar_exp09_indep.py [--nc400]"""
import sys, json, time
from pathlib import Path
import numpy as np
AQUI = Path(__file__).resolve().parent
ROOT = AQUI.parents[1]
sys.path.insert(0, str(AQUI)); sys.path.insert(0, str(ROOT / "revision/herramientas"))
import nematicon_ref as nr
from validar_optimizador import setup, q_ref, target, ZETA, lbfgs, kkt_and_contacts
RES = ROOT / "articulo/resultados/exp_09_regularidad"
A = json.loads((RES / "part_a.json").read_text())
print("=== (a) extremos de contacto: cruce por cero (celdas) y |q'| extrapolado en el nodo de contacto: MIO vs G1 ===")
cases = {"a": dict(kap=3e-2, m=4.0, M=8.0), "b": dict(kap=1e-4, m=4.7, M=5.3)}
maxdx = 0.0; n_ends = 0; xs = []
for case, par in cases.items():
    for nc in (100, 200, 400):
        cfg, u0 = setup(64, nc, par['kap'])
        arr = np.loadtxt(AQUI / f"q_indep_caja_{case}_N64_nc{nc}.csv", delimiter=',', skiprows=1)
        q = arr[:, 1]
        kk = kkt_and_contacts(cfg, u0, None, q, par['m'], par['M']) if False else None
        # (no necesito el gradiente: solo las pendientes) -> reimplemento aqui el ajuste
        D = ZETA / nc; sl = np.diff(q) / D
        up = q >= par['M'] - 1e-9; lo = q <= par['m'] + 1e-9
        runs = []
        for nm, mask in (("M", up), ("m", lo)):
            i = 0
            while i <= nc:
                if mask[i]:
                    j = i
                    while j + 1 <= nc and mask[j + 1]: j += 1
                    runs.append((nm, i, j)); i = j + 1
                else: i += 1
        for nm, i, j in sorted(runs, key=lambda r: r[1]):
            for side, c in (("left", i), ("right", j)):
                cells = [c - 1 - t for t in range(3)] if side == "left" else [c + t for t in range(3)]
                g1 = [r for r in A if r['case'] == case and r['nc'] == nc and r['bound'] == nm and r['side'] == side]
                if min(cells) < 0 or max(cells) > nc - 1:
                    print(f"  caso {case} nc={nc} {nm}-{side} nodo {c}: <3 celdas (n/a); G1 available={g1[0]['available'] if g1 else None}")
                    continue
                x = np.array([(k + 0.5) - c for k in cells]); y = sl[cells]
                b, a = np.polyfit(x, y, 1); x0 = -a / b
                dx = abs(x0 - g1[0]['x0']) if g1 else np.nan
                maxdx = max(maxdx, dx); n_ends += 1; xs.append(abs(x0))
                print(f"  caso {case} nc={nc:3d} {nm}-{side:5s} nodo {c:3d}: x0 mio={x0:+.3f} G1={g1[0]['x0']:+.3f} | |q'|(nodo) mio={abs(a):.4e} G1={g1[0]['abs_a']:.4e} | max|q'| mio={np.abs(sl).max():.2f}")
print(f"--> {n_ends} extremos; max |x0| (mio) = {max(xs):.3f} celdas; max diferencia de x0 con el G1 = {maxdx:.3f} celdas")

print("\n=== (c) q'(zeta) extrapolada, gemelo kappa=1e-3, extremo libre vs fijo: MIO vs G1 ===")
C = json.loads((RES / "part_c.json").read_text())
import sys as _s
ncs = (100, 200, 400) if "--nc400" in _s.argv else (100, 200)
kap = 1e-3
out = []
for free in (True, False):
    q = None
    for nc in ncs:
        cfg, u0 = setup(64, nc, kap)
        Z = np.linspace(0, ZETA, nc + 1); u1 = target(replace_cfg := cfg, u0, q_ref(Z)) if False else target(cfg, u0, q_ref(Z))
        qini = np.interp(Z, np.linspace(0, ZETA, len(q)), q) if q is not None else np.full(nc + 1, 5.0)
        t = time.time()
        q, info = lbfgs(cfg, u0, u1, qini, 4.0, 8.0, 4000, ftol=1e-16, gtol=1e-13, free_end=free)
        D = ZETA / nc; s = np.diff(q) / D
        cells = [nc - 5, nc - 4, nc - 3, nc - 2]; x = np.array([(j + 0.5) - nc for j in cells])
        lin = np.polyval(np.polyfit(x, s[cells], 1), 0.0); quad = np.polyval(np.polyfit(x, s[cells], 2), 0.0)
        g1 = [r for r in C if r['problem'] == 'e1' and r['nc'] == nc and r['bc'] == ('free' if free else 'fixed')][0]
        print(f"  {'libre' if free else 'fijo '} nc={nc:3d}: lin mio={lin:+.4e} G1={g1['qdot_lin']:+.4e} | quad mio={quad:+.4e} G1={g1['qdot_quad']:+.4e} | max|q'| mio={np.abs(s).max():.3f} G1={g1['max_abs_slope']:.3f} | q(zeta) mio={q[-1]:.5f} | nfev={info['nfev']} ({info['t']:.0f}s) {info['msg'][:40]}", flush=True)
        out.append(dict(free=free, nc=nc, lin=lin, quad=quad, maxslope=float(np.abs(s).max())))
json.dump(out, open(AQUI / "validar_exp09_indep_c.json", "w"), indent=1)
