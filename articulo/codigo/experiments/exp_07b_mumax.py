"""E7b -- Direct estimate of mu_max (dominant eigenvalue of the Hessian of the tracking term in the K metric).

For kappa = 80 and 100 (problem A = E2(b), N=64, nz=400, nc=100, bc fixed), at the control to which the pure sweep (eta = 1)
converges (saved in exp_07_barrido/), power iteration on  A v = K_FF^{-1} [grad T(q + eps v) - grad T(q - eps v)] / (2 eps)
(grad T: euclidean gradient of the tracking term, i.e. the problem with kappa = 0; v normalised in the K norm, eps = 1e-3).
The result is compared with the product 2 kappa c observed in exp_07 (c = observed contraction factor) and with the threshold mu_max/2.

  python experiments/exp_07b_mumax.py [--quick]
Output: resultados/exp_07_barrido/mu_max.json
"""
from __future__ import annotations

import argparse
import json
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io

NAME = "exp_07_barrido"
KAPPAS = (80.0, 100.0)


def power_iteration(prob0, q, eps=1e-3, max_iter=60, tol=1e-6, seed=0, log=print):
    """Dominant eigenpair (by modulus) of A = K_FF^{-1} H, H = Hessian of T at q (prob0 has kappa = 0)."""
    rng = np.random.default_rng(seed)
    v = np.zeros_like(q)
    v[prob0.free] = rng.standard_normal(len(q[prob0.free]))
    v /= prob0.K_norm(v)
    mu_old, hist = None, []
    for it in range(1, max_iter + 1):
        _, gp, _ = prob0.value_and_grad(q + eps * v)
        _, gm, _ = prob0.value_and_grad(q - eps * v)
        w = prob0.sobolev_gradient((gp - gm) / (2 * eps))  # K_FF^{-1}[...] (zero on the fixed nodes)
        mu = float(v @ prob0.mesh.stiffness_matvec(w))  # Rayleigh quotient in the K inner product (||v||_K = 1)
        hist.append(mu)
        nw = prob0.K_norm(w)
        v = w / nw
        if mu_old is not None and abs(mu - mu_old) <= tol * abs(mu):
            return mu, it, abs(mu - mu_old) / abs(mu), hist
        mu_old = mu
    return mu, max_iter, abs(mu - mu_old) / abs(mu), hist


def main(quick=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    N = 32 if quick else 64
    kappas = (300.0,) if quick else KAPPAS
    f, log = C.open_log(out, append=True)
    log(f"=== E7b mu_max (quick={quick}) ===")
    summ = {}
    sp = out / "summary.json"
    if sp.exists():
        summ = {r["kappa"]: r for r in json.loads(sp.read_text())}
    res = {}
    for k in kappas:
        tag = f"k{k:g}" if k in (80.0, 65.0, 50.0) else C.kappa_tag(k)
        cache = out / f"sweep_{tag}.npz"
        if cache.exists():
            q = np.load(cache)["q"]
            src = f"final iterate of the pure sweep ({cache.name})"
        else:
            q = np.full(101, 5.0)
            src = "q == 5 (sweep not available: smoke-test fallback)"
        prob0 = C.vortex_problem(N=N, kappa=0.0, bc="fixed", target=C.target_scaled(0.9))
        mu, its, rel, hist = power_iteration(prob0, q, max_iter=8 if quick else 60, log=log)
        row = summ.get(k, {})
        res[f"{k:g}"] = dict(kappa=k, mu_max=mu, iterations=its, final_rel_change=rel, eps=1e-3, control=src, N=N, K_norm_normalisation=True,
                             threshold_mu_max_over_2=mu / 2.0, contraction_observed=row.get("contraction"), product_2kappa_c_observed=row.get("contraction_x_2kappa"),
                             predicted_contraction_mu_over_2kappa=mu / (2 * k), rayleigh_history=hist)
        log(f"E7b kappa={k:g}: mu_max = {mu:.4f} after {its} iterations (final relative change {rel:.2e}); mu_max/2 = {mu / 2:.3f}; observed 2*kappa*c = {row.get('contraction_x_2kappa')}; "
            f"predicted contraction mu_max/(2 kappa) = {mu / (2 * k):.4f} (observed {row.get('contraction')})")
    io.save_json(out / "mu_max.json", dict(results=res, method="power iteration on K_FF^{-1}[gradT(q+eps v)-gradT(q-eps v)]/(2 eps), v normalised in the K norm; problem A = E2(b)",
                                           wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    main(a.quick)
