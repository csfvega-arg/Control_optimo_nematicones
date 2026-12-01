"""E6 -- Comparison of optimisation methods (N = 64, bc fixed, nz = 400, nc = 100).

Problem A: E2(b) (target 0.9 u_sc(0.9 x)) with kappa = 1e-2.   Problem B: E1 (target u[q_ref]) with kappa = 1e-3.
Methods: fbsm_relajado(eta=1), fbsm_relajado(eta=0.1), fbsm_armijo (warm start), spg_H1, lbfgsb, pg_L2_armijo; budget 600 gradients.
One extra run of fbsm_armijo WITHOUT warm start (problem B, 100 gradients) to quantify the cost of plain backtracking.

  python experiments/exp_06_metodos.py [--quick] [--problem A|B] [--assemble-only]
"""
from __future__ import annotations

import argparse
import json
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.optim import fbsm_armijo, fbsm_relajado, lbfgsb, pg_L2_armijo, spg_H1
from nematicon_oc.problems import nodal, q_ref_E1

NAME = "exp_06_metodos"
BUDGET = 600
METHODS = {
    "fbsm_eta1": ("FBSM $\\eta=1$", lambda P, b: fbsm_relajado(P, None, eta=1.0, n_iter=b - 1, rtol=1e-6)),
    "fbsm_eta01": ("FBSM $\\eta=0.1$", lambda P, b: fbsm_relajado(P, None, eta=0.1, n_iter=b - 1, rtol=1e-6)),
    "fbsm_armijo": ("FBSM-Armijo", lambda P, b: fbsm_armijo(P, None, max_iter=b - 1, rtol=1e-6, warm_start=True)),
    "spg_H1": ("SPG-$H^1$", lambda P, b: spg_H1(P, None, max_iter=b - 1, rtol=1e-6)),
    "lbfgsb": ("L-BFGS-B", lambda P, b: lbfgsb(P, None, max_fun=b, rtol=1e-6)),
    "pg_L2": ("PG-$L^2$ Armijo", lambda P, b: pg_L2_armijo(P, None, max_iter=b - 1, rtol=1e-6)),
}


def problem(name, N):
    if name == "A":
        return C.vortex_problem(N=N, kappa=1e-2, bc="fixed", target=C.target_scaled(0.9))
    return C.vortex_problem(N=N, kappa=1e-3, bc="fixed")


def run(out, name, quick, log, force=False):
    N = 32 if quick else 64
    b = 40 if quick else BUDGET
    P = problem(name, N)
    for m, (lab, fn) in METHODS.items():
        C.cached_opt(out / f"{name}_{m}", lambda fn=fn: fn(P, b), log, force)
    if name == "B":
        C.cached_opt(out / "B_fbsm_armijo_plain", lambda: fbsm_armijo(P, None, max_iter=(20 if quick else 100) - 1, rtol=1e-6, warm_start=False), log, force)


def assemble(out, quick, log):
    N = 32 if quick else 64
    summary = {}
    import matplotlib.pyplot as plt
    pl.set_style()
    for fig_name, ykey in (("e6_J", "J"), ("e6_rho", "rho")):
        fig, axs = plt.subplots(1, 2, figsize=(pl.TEXTWIDTH_IN * 1.15, pl.TEXTWIDTH_IN * 0.5))
        summary["_fig"] = fig_name
        for ax, name in zip(axs, "AB"):
            P = problem(name, N)
            runs_ = {}
            for m in METHODS:
                p = out / f"{name}_{m}"
                if p.with_suffix(".json").exists():
                    runs_[m] = C.cached_opt(p, None, log)
            if not runs_:
                continue
            # J_min: lowest J of any run of this problem (+ cached production solves of E1/E2 for the same problem, if present)
            Jmin = min(r["row"]["J"] for r in runs_.values())
            extra = []
            if not quick:
                ex = (io.RESULTS / "exp_02_kappa" / "solve_b_1e-02.json") if name == "A" else (io.RESULTS / "exp_01_gemelo" / "solve_N64_k1e-03.json")
                if ex.exists():
                    extra.append(json.loads(ex.read_text())["J"])
            Jmin = min([Jmin] + extra)
            for i, (m, r) in enumerate(runs_.items()):
                h = r["hist"]
                ns = np.maximum(h["n_state"] + h["n_adjoint"], 1)
                y = np.maximum(h["J"] - Jmin, 1e-16) if ykey == "J" else np.maximum(h["rho"], 1e-16)
                ax.loglog(ns, y, label=METHODS[m][0], **pl.style(i))
            ax.set_title("Problem " + name + (" (E2b, $\\kappa=10^{-2}$)" if name == "A" else " (E1, $\\kappa=10^{-3}$)"), fontsize=8)
            ax.set_xlabel("PDE solves (state + adjoint)")
            ax.set_ylabel(r"$J-J_{\min}$" if ykey == "J" else r"$\rho$")
            if ykey == "J":
                summary.setdefault(name, {})["Jmin"] = Jmin
        axs[0].legend(fontsize=5.5)
        fig.tight_layout()
        pl.save_fig(fig, fig_name, io.FIGURES)
    # table
    rows = []
    for name in "AB":
        P = problem(name, N)
        Jm = summary.get(name, {}).get("Jmin")
        qbest = None
        runs_ = {m: C.cached_opt(out / f"{name}_{m}", None, log) for m in METHODS if (out / f"{name}_{m}.json").exists()}
        if not runs_:
            continue
        mb = min(runs_, key=lambda m: runs_[m]["row"]["J"])
        qbest = runs_[mb]["q"]
        for m, r in runs_.items():
            row = r["row"]
            mono = row["n_increase"] == 0
            dq = np.max(np.abs(r["q"] - qbest))
            rows.append([name, METHODS[m][0], io.sci(row["J"], 4), io.sci(max(row["J"] - Jm, 0.0), 1) if Jm is not None else "--", io.sci(row["rho"] / row["rho0"], 1),
                         f"${row['n_state']}+{row['n_adjoint']}$", f"${row['n_increase']}$", "yes" if mono else "no", io.sci(dq, 1)])
            summary.setdefault(name, {})[m] = dict(row, dq_inf_vs_best=float(dq), best=mb)
            log(f"E6 problem {name} {m}: J={row['J']:.6e} (J-Jmin={row['J'] - Jm:.2e}) rho/rho0={row['rho'] / row['rho0']:.2e} solves={row['n_state']}+{row['n_adjoint']} "
                f"J-increases={row['n_increase']} |dq|_inf vs best({mb})={dq:.2e}")
        rows.append("MIDRULE")
    rows = rows[:-1] if rows and rows[-1] == "MIDRULE" else rows
    io.write_latex_table(io.TABLES / "e6_methods.tex",
                         ["problem", "method", "$J$ final", "$J-J_{\\min}$", "$\\rho/\\rho_0$", "solves (state+adjoint)", "$J$ increases", "monotone", "$\\|q-q_{\\rm best}\\|_\\infty$"],
                         rows, align="llrrrrrrr",
                         comment=f"E6: N={N}, bc fixed, budget {BUDGET} gradients. Problem A: E2(b), kappa=1e-2; B: E1, kappa=1e-3. J_min = lowest J found by any run. Generated by exp_06_metodos.py")
    p = out / "B_fbsm_armijo_plain"
    if p.with_suffix(".json").exists():
        pr = C.cached_opt(p, None, log)["row"]
        wm = C.cached_opt(out / "B_fbsm_armijo", None, log)
        hw = wm["hist"]
        k = min(len(hw["J"]) - 1, pr["iterations"])
        log(f"E6 warm vs plain Armijo (problem B): plain {pr['iterations']} iterations: J={pr['J']:.6e}, state/adjoint solves {pr['n_state']}/{pr['n_adjoint']} "
            f"({pr['n_state'] / max(pr['n_adjoint'], 1):.1f} state solves per gradient); warm at iteration {k}: J={hw['J'][k]:.6e}, solves {int(hw['n_state'][k])}/{int(hw['n_adjoint'][k])} "
            f"({hw['n_state'][k] / max(hw['n_adjoint'][k], 1):.1f} per gradient)")
        summary["warm_vs_plain"] = dict(plain=pr, warm_J_at_same_iter=float(hw["J"][k]), warm_n_state=int(hw["n_state"][k]), warm_n_adjoint=int(hw["n_adjoint"][k]), iteration=int(k))
    io.save_json(out / "summary.json", summary)


def main(quick=False, problem_=None, assemble_only=False, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    f, log = C.open_log(out, append=bool(problem_ or assemble_only))
    log(f"=== E6 quick={quick} problem={problem_} ===")
    if not assemble_only:
        for name in ([problem_] if problem_ else "AB"):
            run(out, name, quick, log, force)
    if not problem_ or assemble_only:
        assemble(out, quick, log)
        io.save_params(out, dict(experiment=NAME, quick=quick, N=64, nz=400, nc=100, bc="fixed", budget=BUDGET, methods=list(METHODS), rtol=1e-6, wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--problem", default="")
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.problem or None, a.assemble_only, a.force)
