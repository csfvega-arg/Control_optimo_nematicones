"""E7s -- The pure forward-backward sweep (eta = 1) as a function of kappa.

Problem E2(b) (N = 64, bc fixed). fbsm_relajado(eta=1), 60 iterations, kappa in {10, 3, 1, 0.3, 0.1, 0.03, 0.01, 0.001};
observed contraction factor of rho (geometric mean of rho_{k+1}/rho_k over the last 10 iterations), number of increases of J,
and the median accepted eta of plain Armijo backtracking (warm_start=False) on the same problem.

  python experiments/exp_07_barrido.py [--quick]
"""
from __future__ import annotations

import argparse
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.optim import fbsm_armijo, fbsm_relajado

NAME = "exp_07_barrido"
KAPPAS_SPEC = (10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.001)  # grid requested
KAPPAS_NEAR = (80.0, 65.0, 50.0)  # near the predicted threshold mu_max/2 (added in round 2); up to 400 iterations
KAPPAS = (1000.0, 300.0, 100.0) + KAPPAS_NEAR + (30.0,) + KAPPAS_SPEC  # extended upward: the sweep only contracts for kappa > mu_max/2 (see log)


def main(quick=False, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    N = 32 if quick else 64
    nit = 20 if quick else 60
    f, log = C.open_log(out, append=False)
    log(f"=== E7s quick={quick}: N={N}, {nit} iterations ===")
    rows, hist = [], {}
    for k in (1000.0, 300.0, 30.0, 10.0) if quick else KAPPAS:
        P = C.vortex_problem(N=N, kappa=k, bc="fixed", target=C.target_scaled(0.9))
        tag = f"k{k:g}" if k in KAPPAS_NEAR else C.kappa_tag(k)  # (the other tags are those of the cached round-1 runs)
        nsw = (400 if not quick else 60) if k in KAPPAS_NEAR else nit
        r = C.cached_opt(out / f"sweep_{tag}", lambda P=P, nsw=nsw: fbsm_relajado(P, None, eta=1.0, n_iter=nsw - 1, rtol=0.0), log, force)
        a = C.cached_opt(out / f"armijo_plain_{tag}", lambda P=P: fbsm_armijo(P, None, max_iter=nit - 1, rtol=0.0, warm_start=False), log, force)
        aw = C.cached_opt(out / f"armijo_warm_{tag}", lambda P=P: fbsm_armijo(P, None, max_iter=nit - 1, rtol=0.0, warm_start=True), log, force)
        h = r["hist"]
        rho = np.maximum(h["rho"], 1e-300)
        ok = np.where(h["rho"] > 1e-10 * h["rho"][0])[0]  # ignore the round-off floor once converged
        if ok.size >= 3:
            last = rho[ok[-11:]]
            contraction = float(np.exp(np.mean(np.log(last[1:] / last[:-1]))))
        else:
            contraction = float("nan")
        hit = np.where(h["rho"] <= 1e-6 * h["rho"][0])[0]
        iters_conv = int(hit[0]) if hit.size else -1
        ha = a["hist"]
        eta_acc = ha["eta"][1:]
        mask = np.isfinite(eta_acc) & (ha["rho"][:-1] > 1e-5 * ha["rho"][0])  # ignore the round-off regime of the Armijo test (slope ~ rho^2/kappa below J*1e-15)
        eta_acc = eta_acc[mask]
        hw = aw["hist"]
        eta_w = hw["eta"][1:]
        eta_w = eta_w[np.isfinite(eta_w) & (hw["rho"][:-1] > 1e-5 * hw["rho"][0])]
        row = dict(n_iterations=int(len(h["rho"]) - 1), eta_median_plain=float(np.median(eta_acc)) if eta_acc.size else float("nan"),
                   eta_median_warm=float(np.median(eta_w)) if eta_w.size else float("nan"), eta_min_warm=float(eta_w.min()) if eta_w.size else float("nan"),
                   J_warm_last=float(hw["J"][-1]), warm_n_state=int(hw["n_state"][-1]), plain_n_state=int(ha["n_state"][-1]), kappa=k, rho_first=float(h["rho"][0]), rho_last=float(h["rho"][-1]), rho_min=float(h["rho"].min()), rho_ratio_last_over_first=float(h["rho"][-1] / h["rho"][0]),
                   iters_to_1e6=iters_conv, contraction=contraction, contraction_x_2kappa=contraction * 2 * k, increases=int(np.sum(h["increase"])), J_last=float(h["J"][-1]), J_first=float(h["J"][0]),
                   eta_median=float(np.median(eta_acc)) if eta_acc.size else float("nan"), eta_min=float(eta_acc.min()) if eta_acc.size else float("nan"),
                   converged=bool(h["rho"][-1] <= 1e-6 * h["rho"][0]), J_armijo_last=float(a["hist"]["J"][-1]), armijo_rho_ratio=float(a["hist"]["rho"][-1] / a["hist"]["rho"][0]))
        rows.append(row)
        hist[k] = np.maximum(h["rho"], 1e-16 * h["rho"][0])
        log(f"E7s kappa={k:g}: rho {h['rho'][0]:.3e} -> {h['rho'][-1]:.3e} (min {h['rho'].min():.3e}); iterations to rho<=1e-6 rho0: {iters_conv}; contraction(last <=10 above round-off) = {contraction:.4f} (x 2 kappa = {contraction * 2 * k:.2f}); J increases = {row['increases']}/{row['n_iterations']} updates; "
            f"J {row['J_first']:.3e} -> {row['J_last']:.3e}; Armijo median eta: plain {row['eta_median']:.4g} (min {row['eta_min']:.3g}), warm start {row['eta_median_warm']:.4g} (min {row['eta_min_warm']:.3g}); converged to 1e-6: {row['converged']}")
    rows.sort(key=lambda r: -r["kappa"])
    io.save_json(out / "summary.json", rows)
    tex = [[io.sci(r["kappa"], 0 if r["kappa"] in (10.0, 1.0, 0.1, 0.01, 0.001) else 1) if False else f"${r['kappa']:g}$", io.sci(r["rho_last"] / r["rho_first"], 1), ("--" if not np.isfinite(r["contraction"]) else f"${r['contraction']:.3f}$"), ("--" if not np.isfinite(r["contraction"]) else f"${r['contraction_x_2kappa']:.1f}$"),
            f"${r['n_iterations']}$", f"${r['increases']}$", (f"yes ({r['iters_to_1e6']} it.)" if r["converged"] else "no"), (io.sci(r["eta_median"], 2) if r["eta_median"] < 1e-2 else f"${r['eta_median']:.3g}$")] for r in rows]
    io.write_latex_table(io.TABLES / "e7_sweep.tex",
                         ["$\\kappa$", "$\\rho_{\\rm last}/\\rho_0$", "contraction factor", "factor $\\times 2\\kappa$", "iterations", "$J$ increases", "converged ($\\rho\\le10^{-6}\\rho_0$)", "median plain-Armijo $\\eta$"], tex,
                         align="rrrrrrrr", comment=f"E7s: pure sweep eta=1, {nit} iterations (400 for kappa=50,65,80), problem E2(b), N={N}. Generated by exp_07_barrido.py")
    fig, ax = pl.new_fig(aspect=0.62)
    show = [1000.0, 100.0, 10.0, 0.1] if not quick else [1000.0, 300.0, 30.0, 10.0]
    for i, k in enumerate([k for k in show if k in hist]):
        ax.semilogy(np.arange(len(hist[k])), hist[k] / hist[k][0], label=rf"$\kappa={k:g}$", **pl.style(i, True, markevery=6))
    ax.set_xlabel("iteration"); ax.set_ylabel(r"$\rho/\rho_0$"); ax.legend(fontsize=7)
    pl.save_fig(fig, "e7_rho", io.FIGURES)
    io.save_params(out, dict(experiment=NAME, quick=quick, N=N, iterations=nit, kappas=KAPPAS, kappas_requested=KAPPAS_SPEC, problem="E2(b)", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.force)
