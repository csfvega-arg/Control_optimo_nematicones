"""Cifras de 07_experimentos.tex / 09_apendices.tex (v2) contrastadas con las salidas GUARDADAS (articulo/resultados). Solo lee.
Imprime cada afirmacion, el valor recalculado y OK/REVISAR."""
import json, re, inspect, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "articulo/resultados"
L = lambda p: json.load(open(R / p))
def chk(desc, val, cond, fmt="{}"):
    print(f"[{'OK' if cond else 'REVISAR'}] {desc}: " + (fmt.format(val) if not isinstance(val, str) else val))
# ---- 7.4 gemelo
m = L("exp_01_gemelo/summary_main.json"); s = L("exp_01_gemelo/summary_solvers.json")
fac = [r["J_ref"] / r["J"] for r in m]; chk("J(q_ref)/J(q): factor entre 1.2 y 5", [round(f, 2) for f in fac], min(fac) > 1.2 and max(fac) < 5.1)
chk("J(q_ref)/kappa = 2.81", m[0]["J_ref"] / m[0]["kappa"], abs(m[0]["J_ref"] / m[0]["kappa"] - 2.81) < 0.005)
chk("T entre 2.4e-3 y 3.6e-6", [r["T"] for r in m], max(r["T"] for r in m) < 2.5e-3 and min(r["T"] for r in m) > 3.5e-6)
n1 = 736.6; chk("T/|u1|^2 entre 3e-6 y 5e-9 (|u1|^2=736.6)", [r["T"] / n1 for r in m], max(r["T"] for r in m) / n1 < 3.3e-6 and min(r["T"] for r in m) / n1 > 4.8e-9)
d = [r["diff_inf"] for r in s if r["kappa"] >= 1e-4]; chk("kappa>=1e-4: diff SPG-LB < 3e-6", d, max(d) < 3e-6)
e = [r["rel_err_L2"] for r in m if r["kappa"] >= 1e-4]; chk("kappa>=1e-4: e_rel entre 0.5 y 0.7", e, 0.5 <= min(e) and max(e) < 0.7)
# ---- continuacion
c = L("exp_10_continuacion/summary.json"); rows = c["rows"]
chk("continuacion e_rel = 0.25, 0.11, 0.074", [round(r["e_rel"], 3) for r in rows[1:]], [round(r["e_rel"], 2) for r in rows[1:3]] == [0.25, 0.11] and round(rows[3]["e_rel"], 3) == 0.074)
chk("gradientes 1035, 1461, 1502", [r["grads"] for r in rows[1:]], [r["grads"] for r in rows[1:]] == [1035, 1461, 1502])
chk("T/|u1|^2 final 2e-12", rows[3]["T"] / n1, abs(rows[3]["T"] / n1 - 2e-12) < 3e-13, "{:.3e}")
chk("|qdot| 1.02 -> 1.64; ref 1.68", (rows[0]["qdot"], rows[3]["qdot"], c["qdot_ref"]), abs(rows[0]["qdot"] - 1.02) < 0.005 and abs(rows[3]["qdot"] - 1.64) < 0.005 and abs(c["qdot_ref"] - 1.68) < 0.005, "{}")
chk("proj grad < 2e-8 (kappa=1e-7)", rows[3]["proj_grad_inf"], rows[3]["proj_grad_inf"] < 2e-8, "{:.2e}")
print("     (rho/rho0 de la continuacion, relativo al arranque de cada kappa:", [f"{r['rho_over_rho0']:.2e}" for r in rows], ")")
# ---- 7.5 kappa
k = L("exp_02_kappa/summary.json"); T0 = L("exp_02_kappa/T0.json")["T0"]
chk("T(q=5) blanco (a) = 397.4 ; (b) = 14.86", (T0["a"], T0["b"]), abs(T0["a"] - 397.4) < 0.05 and abs(T0["b"] - 14.86) < 0.005, "{}")
chk("(a) T/|u1|^2 <= 1.2e-5 para todo kappa", max(r["T_rel"] for r in k["a"]), max(r["T_rel"] for r in k["a"]) <= 1.2e-5, "{:.3e}")
chk("(b) T/|u1|^2 ~ 1.46e-2 y > 70 % de T0/|u1|^2", (min(r["T_rel"] for r in k["b"]), min(r["T"] for r in k["b"]) / T0["b"]), min(r["T"] for r in k["b"]) / T0["b"] > 0.70, "{}")
b = {r["kappa"]: r for r in k["b"]}
chk("(b) T de 12.3 (k=1e-1) a 10.9 (1e-3); |qdot|^2 de 7 a 132", (b[0.1]["T"], b[1e-3]["T"], b[0.1]["qdot2"], b[1e-3]["qdot2"]), abs(b[0.1]["T"] - 12.3) < 0.05 and abs(b[1e-3]["T"] - 10.9) < 0.06 and abs(b[0.1]["qdot2"] - 7) < 0.1 and abs(b[1e-3]["qdot2"] - 132) < 0.5, "{}")
sb = L("exp_02_kappa/solve_b_1e-05.json")["summary"]
print("     (b) kappa=1e-5:", {m_: (f"J={v['J']:.6e}", f"rho/rho0={v['rho']/v['rho0']:.2e}") for m_, v in sb.items()}, "diff_inf", L("exp_02_kappa/solve_b_1e-05.json")["diff_inf"])
# ---- marcas: re-derivar el control mostrado de cada fila de las tablas art_* con mi propia implementacion de la regla
def shown(rel):
    dd = L(rel); ss = dd["summary"]; jm = min(v["J"] for v in ss.values())
    cand = [m_ for m_ in ss if ss[m_]["J"] <= jm * (1 + 1e-6)]
    mm = min(cand, key=lambda m_: ss[m_]["rho"] / ss[m_]["rho0"])
    rr = ss[mm]["rho"] / ss[mm]["rho0"]
    return mm, rr, ("**" if rr > 1e-4 else ("" if dd["diff_inf"] <= 1e-2 else "*")), dd["diff_inf"]
def table_rhos(tex):
    t = (R / "tablas" / tex).read_text().splitlines()
    return [ln for ln in t if ln.strip().startswith(("$", "(", "&", "target")) or "\\cdot" in ln]
print("--- Regla de marcas (O3b): rho/rho0 del control mostrado, re-derivado de los JSON, vs celda de la tabla")
tw = (R / "tablas/art_twin.tex").read_text()
for r in m:
    mm, rr, mk, di = shown(f"exp_01_gemelo/solve_N{r['N']}_k{r['kappa']:.0e}".replace("e-0", "e-0").replace("e+00", "e+00") + ".json") if False else (None, None, None, None)
import glob
for p in sorted(glob.glob(str(R / "exp_01_gemelo/solve_N*.json")) + glob.glob(str(R / "exp_02_kappa/solve_*.json")) + glob.glob(str(R / "exp_04_fisico/solve_*.json"))):
    rel = Path(p).relative_to(R).as_posix(); mm, rr, mk, di = shown(rel)
    print(f"   {rel:40s} control mostrado={mm:7s} rho/rho0={rr:.1e} marca='{mk}' diff={di:.1e}")
# ---- 7.6 extremo libre / regularidad
Cc = L("exp_09_regularidad/part_c.json")
print("--- 7.8 extremo libre")
def get(prob, bc, nc): return [r for r in Cc if r["problem"] == prob and r["bc"] == bc and r["nc"] == nc][0]
lin_r, quad_r, frac = [], [], []
for prob in ("e1", "e2a"):
    for key, store in (("qdot_lin", lin_r), ("qdot_quad", quad_r)):
        v = [abs(get(prob, "free", nc)[key]) for nc in (100, 200, 400)]; store += [v[0] / v[1], v[1] / v[2]]
    g = get(prob, "free", 100); frac.append(max(abs(g["qdot_lin"]), abs(g["qdot_quad"])) / g["max_abs_slope"])
chk("razon lineal ~4 (cada vez que Delta se divide por 2)", [round(x, 2) for x in lin_r], 3.9 < min(lin_r) and max(lin_r) < 4.2)
chk("razon cuadratica entre 4.6 y 5.8 (texto)", [round(x, 3) for x in quad_r], min(quad_r) >= 4.55 and max(quad_r) <= 5.85)
chk("extremo libre <= 0.4 % de max|qdot| en la malla gruesa", [f"{100*x:.3f}%" for x in frac], max(frac) <= 0.004)
fx = [abs(get(p_, "fixed", nc)["qdot_lin"]) / get(p_, "fixed", nc)["max_abs_slope"] for p_ in ("e1", "e2a") for nc in (100, 200, 400)]
chk("extremo fijo: |qdot extrapolada| ~ max|qdot| (no decrece)", [round(x, 3) for x in fx], min(fx) > 0.9)
A = L("exp_09_regularidad/part_a.json"); av = [r for r in A if r["available"]]
chk("17 extremos con ajuste; max |x0| <= 0.47 celdas", (len(av), max(abs(r["x0"]) for r in av)), len(av) == 17 and max(abs(r["x0"]) for r in av) <= 0.47, "{}")
ma = [max(r["abs_a"] for r in av if r["case"] == "a" and r["nc"] == nc) for nc in (100, 200, 400)]
chk("caso (a): valor ajustado en el nodo 8.4 -> 1.3 (max sobre los 2 extremos)", [round(x, 2) for x in ma], round(ma[0], 1) == 8.4 and round(ma[2], 1) == 1.3)
com = [r for r in av if r["case"] == "b" and not (r["bound"] == "m" and r["side"] == "right")]
mb = [max(r["abs_a"] for r in com if r["nc"] == nc) for nc in (100, 200, 400)]
chk("caso (b): 0.14 -> 0.02 (3 extremos comunes)", [round(x, 4) for x in mb], round(mb[0], 2) == 0.14 and round(mb[2], 2) == 0.02)
ex = [r["abs_a"] for r in av if r["case"] == "b" and r["bound"] == "m" and r["side"] == "right"]
chk("caso (b) extremo extra: 0.72 y 0.18", [round(x, 2) for x in ex], [round(x, 2) for x in ex] == [0.72, 0.18])
mono = {}
for r in av: mono.setdefault((r["case"], r["bound"], r["side"]), []).append(r["abs_a"])
print("     monotonia por extremo (|q'_fit| en el nodo, mallas 100,200,400):", {kk: [f"{x:.3g}" for x in vv] for kk, vv in mono.items()})
B = L("exp_09_regularidad/part_b.json")
chk("int g = +0.084, -0.100, -0.004; int|g|~2.7", [(round(r["int_g"], 4), round(r["int_abs_g"], 2)) for r in B], [round(r["int_g"], 3) for r in B] == [0.084, -0.100, -0.004])
chk("|int g| < resolucion Delta(|g_l|+|g_r|)", [(abs(r["int_g"]) < r["bound_sum"]) for r in B], all(abs(r["int_g"]) < r["bound_sum"] for r in B))
sr = L("exp_09_regularidad/solver_report.json")
print("     solver_report (calidad de las soluciones de E9):"); [print("      ", {k_: (f"{v:.2e}" if isinstance(v, float) else v) for k_, v in r.items()}) for r in sr]
# ---- barrido
sw = L("exp_07_barrido/summary.json"); S_ = {r["kappa"]: r for r in sw}
chk("2*kappa*c entre 128 y 132 (kappa=1000,300,100,80)", [round(S_[x]["contraction_x_2kappa"], 2) for x in (1000.0, 300.0, 100.0, 80.0)], all(128 <= S_[x]["contraction_x_2kappa"] <= 132 for x in (1000.0, 300.0, 100.0, 80.0)))
chk("converge para kappa>=80; no converge <=65", {x: S_[x]["converged"] for x in (100.0, 80.0, 65.0, 50.0)}, S_[80.0]["converged"] and not S_[65.0]["converged"])
et = [S_[x]["eta_median_warm"] for x in S_ if not S_[x]["converged"]]
chk("eta_k (Alg. 1) = 1 si converge; entre 0.75 y 0.016 si no", (min(et), max(et), [S_[x]["eta_median_warm"] for x in S_ if S_[x]["converged"]]), max(et) == 0.75 and abs(min(et) - 0.015625) < 1e-9, "{}")
print("     n_iter de la tabla:", {x: S_[x]["n_iterations"] for x in S_})
# ---- 7.9
jv = L("exp_00_verificacion/J_vs_nz.json"); i = jv["nz"].index(400)
chk("error relativo de J con nz=400 vs 3200 = 5e-7", jv["rel_err_J"][i], abs(jv["rel_err_J"][i] - 5e-7) < 5e-8, "{:.3e}")
p6 = L("exp_05_convergencia/part_vi.json")["results"]
dw = [(max(p6[f"R{R_:g}|q{q:g}"]["w_rms"] for R_ in (20, 30, 40)) - min(p6[f"R{R_:g}|q{q:g}"]["w_rms"] for R_ in (20, 30, 40))) / p6[f"R40|q{q:g}"]["w_rms"] for q in (4.2, 5, 7)]
chk("ancho del haz gaussiano igual en R=20,30,40 hasta 2e-8", dw, max(dw) <= 2.5e-8 and max(dw) >= 1.5e-8, "{}")
