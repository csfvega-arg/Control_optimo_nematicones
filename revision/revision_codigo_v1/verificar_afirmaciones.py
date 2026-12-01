"""Verifica afirmaciones del texto (Sec. 7 y conclusiones) contra las salidas GUARDADAS por el G1 (articulo/resultados). Solo lee."""
import json, glob
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[2] / "articulo/resultados"
L = lambda p: json.load(open(R / p))
print("=== (i) Algoritmo 1 (FBSM-Armijo): monotonia recalculada desde las historias guardadas (J[k+1]<=J[k]) ===")
for name in ("A", "B"):
    for var in ("fbsm_armijo", "fbsm_armijo_plain", "spg_H1", "lbfgsb", "pg_L2", "fbsm_eta1", "fbsm_eta01"):
        p = R / f"exp_06_metodos/{name}_{var}.npz"
        if not p.exists(): continue
        z = np.load(p); J = z["h__J"]; rho = z["h__rho"]
        inc = int(np.sum(np.diff(J) > 1e-14 * np.abs(J[:-1])))
        print(f"  {name} {var:18s} iter={len(J)-1:4d}  subidas de J={inc:4d}  J0={J[0]:.4e} Jfin={J[-1]:.6e}  rho/rho0={rho[-1]/rho[0]:.2e}  estados={int(z['h__n_state'][-1])} adj={int(z['h__n_adjoint'][-1])}")
print("\n=== (i-bis) Filas con asteriscos (marcas) y regla: re-derivadas de los JSON de produccion ===")
def mark(rel, CONV=1e-4, DIFF=1e-2):
    d = L(rel); s = d["summary"]; jmin = min(s[m]["J"] for m in s)
    rr = min(s[m]["rho"]/s[m]["rho0"] for m in s if s[m]["J"] <= jmin*(1+1e-6))
    both = {m: s[m]["rho"]/s[m]["rho0"] for m in s}
    return rr, ("**" if rr > CONV else ("*" if d["diff_inf"] > DIFF else "")), both, d["diff_inf"], d["best"]
for rel in sorted(glob.glob(str(R / "exp_01_gemelo/solve_N*.json")) + glob.glob(str(R / "exp_02_kappa/solve_*.json"))):
    r = Path(rel).relative_to(R).as_posix()
    rr, mk, both, di, best = mark(r)
    print(f"  {r:38s} rho/rho0(mejor)={rr:.1e} marca='{mk}' diff_inf={di:.1e} best={best} spg={both['spg_H1']:.1e} lbfgsb={both['lbfgsb']:.1e}")
print("\n=== (ii) Barrido puro (exp_07): kappa donde converge y 2*kappa*c ===")
for r in L("exp_07_barrido/summary.json"):
    print(f"  kappa={r['kappa']:g}: converge={r['converged']} it={r['iters_to_1e6']} c={r['contraction']:.4f} 2kc={r['contraction_x_2kappa']:.1f} subidas={r['increases']} rho60/rho0={r['rho_ratio_last_over_first']:.2e}")
print("  -> el umbral observado esta entre kappa=30 (no converge) y kappa=100 (converge); 'kappa>~65' es la prediccion lineal mu_max/2 con mu_max=130, NO un valor observado.")
print("\n=== (iii) Dominio R (exp_05 iv) ===")
for R_ in (20, 30, 40):
    d = L(f"exp_05_convergencia/iv_R{R_}.json"); print(f"  R={R_}: " + ", ".join(f"{k}={v:.6g}" for k, v in d.items() if isinstance(v, float))[:300])
print(json.dumps(L("exp_05_convergencia/part_iv_state.json"))[:600])
print("\n=== (iv) Haz gaussiano (exp_04): fraccion del cambio de ancho pedido ===")
d = L("exp_04_fisico/summary.json")
print(d.keys())
for r in d["rows"]:
    print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k in ("target", "name", "kappa", "w_unc", "w_ctrl", "w_target", "frac", "T_rel_unc", "T_rel_ctrl", "rho_rel", "diff_inf", "best")})
print("\n=== (v) Extremo libre (exp_08) ===")
d = L("exp_08_libre/summary.json")
for k, v in d["cases"].items(): print("  ", k, {a: (round(b, 6) if isinstance(b, float) else b) for a, b in v.items()})
for v in d["end_slope"]: print("  ", v)
