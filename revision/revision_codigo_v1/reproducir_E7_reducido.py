"""Reproduccion REDUCIDA de E7s (barrido puro vs kappa): solo kappa = 300, 100, 30 (los que acotan el umbral), 60 iteraciones, N=64,
llamando a las funciones del G1 (sin cache, sin escribir en articulo/). Compara con articulo/resultados/exp_07_barrido/summary.json."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "articulo/codigo/experiments"))
import _common as C
from nematicon_oc.optim import fbsm_relajado
saved = {r["kappa"]: r for r in json.load(open(ROOT / "articulo/resultados/exp_07_barrido/summary.json"))}
for k in (300.0, 100.0, 30.0):
    P = C.vortex_problem(N=64, kappa=k, bc="fixed", target=C.target_scaled(0.9))
    r = fbsm_relajado(P, None, eta=1.0, n_iter=59, rtol=0.0)
    h = r.history; rho = np.maximum(h["rho"], 1e-300)
    ok = np.where(h["rho"] > 1e-10 * h["rho"][0])[0]
    last = rho[ok[-11:]]; c = float(np.exp(np.mean(np.log(last[1:] / last[:-1]))))
    hit = np.where(h["rho"] <= 1e-6 * h["rho"][0])[0]
    s = saved[k]
    print(f"kappa={k:g}: reproducido: it_conv={int(hit[0]) if hit.size else -1} c={c:.4f} 2kc={2*k*c:.2f} subidas J={int(np.sum(h['increase']))} rho60/rho0={h['rho'][-1]/h['rho'][0]:.3e} | guardado: it={s['iters_to_1e6']} c={s['contraction']:.4f} 2kc={s['contraction_x_2kappa']:.2f} subidas={s['increases']} rho60/rho0={s['rho_ratio_last_over_first']:.3e}", flush=True)
