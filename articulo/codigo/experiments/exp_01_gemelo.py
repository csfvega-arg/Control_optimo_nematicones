"""E1 -- Twin experiment: recover a known control (q_ref) from u1 = u[q_ref](zeta).

Vortex beam, bc = fixed (q(0) = q(zeta) = 5), start q == 5. For each kappa the two independent solvers
(spg_H1 and L-BFGS-B) are run with the common stopping rule rho <= 1e-6 rho(q_ini) or the gradient budget.
Also: Gauss-Newton spectrum of the tracking term at q_ref (explains the ill-conditioning).

  python experiments/exp_01_gemelo.py [--quick] [--cases N64_1e-02,N64_1e-03,...] [--assemble-only]
Outputs: articulo/resultados/exp_01_gemelo/, tablas/e1_*.tex, figuras/e1_*.pdf
"""
from __future__ import annotations

import argparse
import json
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.problems import nodal, q_ref_E1

NAME = "exp_01_gemelo"
KAPPAS = (1e-2, 1e-3, 1e-4, 1e-5)


def case_list(quick):
    cases = [(64, k) for k in KAPPAS] + [(128, 1e-3)]
    return [(32, 1e-2), (32, 1e-3)] if quick else cases


def run_case(out, N, kappa, quick, log, force=False):
    budget = (60 if quick else (1500 if N == 64 else 800))
    prob = C.vortex_problem(N=N, kappa=kappa, bc="fixed")
    qref = nodal(q_ref_E1, prob.cfg)
    base = out / f"solve_N{N}_k{C.kappa_tag(kappa)}"
    d = C.cached_production(base, prob, budget, 1e-6, log, force=force)
    return prob, qref, d


def gn_spectrum(out, log, quick, nk=30):
    """Hessian of the tracking term T at q_ref in the K metric, on the first ``nk`` sine modes (K-orthonormal).

    Hessian-vector products by centred differences of the (adjoint) gradient with step eps; Richardson extrapolation of pairs
    (eps, eps/2): R1 from (1e-3, 5e-4), R2 from (5e-4, 2.5e-4). An eigenvalue is *reliable* when R1 and R2 agree within 10 %.
    """
    N = 32 if quick else 64
    prob = C.vortex_problem(N=N, kappa=0.0, bc="fixed")
    cfg = prob.cfg
    qref = nodal(q_ref_E1, cfg)
    nc = cfg.nc
    j = np.arange(nc + 1)
    Phi = np.array([np.sin(k * np.pi * j / nc) for k in range(1, nk + 1)])
    Phi /= np.sqrt([prob.mesh.seminorm2(p) for p in Phi])[:, None]  # K-orthonormal (sines diagonalise K_FF)
    eps_list = (1e-3, 5e-4, 2.5e-4)
    _, g0, _ = prob.value_and_grad(qref)
    log(f"GN spectrum: N={N}; gradient of T at q_ref: ||g||_inf = {np.max(np.abs(g0)):.2e} (T(q_ref)=0); eps = {eps_list}")
    Hb = {}
    for eps in eps_list:
        HP = np.empty((nk, nc + 1))
        for k in range(nk):
            _, gp, _ = prob.value_and_grad(qref + eps * Phi[k])
            _, gm, _ = prob.value_and_grad(qref - eps * Phi[k])
            HP[k] = (gp - gm) / (2 * eps)
        H = Phi @ HP.T
        Hb[eps] = 0.5 * (H + H.T)
        log(f"  eps={eps:g}: symmetry defect {np.max(np.abs(H - H.T)) / np.max(np.abs(H)):.2e}")
    R1 = (4 * Hb[5e-4] - Hb[1e-3]) / 3.0
    R2 = (4 * Hb[2.5e-4] - Hb[5e-4]) / 3.0
    ev = lambda H: np.sort(np.linalg.eigvalsh(H))[::-1]
    mu_eps = {f"{e:g}": ev(Hb[e]) for e in eps_list}
    mu1, mu2 = ev(R1), ev(R2)
    rel = np.abs(mu1 - mu2) / np.maximum(np.abs(mu2), 1e-300)
    floor = float(np.max(np.abs(mu1 - mu2)[nk // 2:]))  # tail disagreement = noise level (the true tail is far smaller)
    reliable = (rel <= 0.10) & (mu2 > 0)
    # reliable = initial run of agreeing eigenvalues (no isolated coincidences in the noise)
    first_bad = int(np.argmin(reliable)) if not reliable.all() else nk
    reliable[first_bad:] = False
    log("GN spectrum (R2 = Richardson of 5e-4, 2.5e-4): " + ", ".join(f"{m:.3e}" for m in mu2[:10]))
    log("GN spectrum: R1 vs R2 relative difference (first 10): " + ", ".join(f"{r:.1e}" for r in rel[:10]))
    log(f"GN spectrum: reliable eigenvalues (R1, R2 agree within 10 %): k = 1..{int(reliable.sum())}; noise level estimate (tail |R1-R2|) = {floor:.2e}")
    io.save_csv(out / "gn_spectrum.csv", ["index", "mu_R2", "mu_R1", "rel_diff_R1_R2", "reliable"], [(i + 1, mu2[i], mu1[i], rel[i], bool(reliable[i])) for i in range(nk)])
    old = out / "gn_spectrum.json"
    old_mu = json.loads(old.read_text()).get("mu_old_eps2e-3", json.loads(old.read_text())["mu"]) if old.exists() else None
    io.save_json(out / "gn_spectrum.json", dict(N=N, nk=nk, eps=list(eps_list), eps_old=2e-3, symmetry_defect=None, mu=mu2, mu_R2=mu2, mu_R1=mu1, mu_by_eps=mu_eps,
                                                 rel_diff_R1_R2=rel, reliable=[bool(x) for x in reliable], n_reliable=int(reliable.sum()), noise_floor=floor,
                                                 rule="reliable iff |R1-R2| <= 10 % of R2 for all k' <= k (R1: eps 1e-3/5e-4; R2: 5e-4/2.5e-4)",
                                                 **({"mu_old_eps2e-3": old_mu} if old_mu is not None else {})))
    return mu2


def assemble(out, quick, log):
    cases = case_list(quick)
    rows_main, rows_cmp, sol = [], [], {}
    for N, k in cases:
        base = out / f"solve_N{N}_k{C.kappa_tag(k)}"
        if not base.with_suffix(".json").exists():
            log(f"[assemble] missing {base.name}")
            continue
        prob = C.vortex_problem(N=N, kappa=k, bc="fixed")
        qref = nodal(q_ref_E1, prob.cfg)
        d = C.cached_production(base, prob, 0, 0, log)
        q = d["q"]
        s = C.q_summary(prob, q, qref)
        q5 = np.full(prob.cfg.nc + 1, 5.0)
        J5 = prob.value(q5)
        Jref = k * prob.mesh.seminorm2(qref)  # J(q_ref) = kappa ||qdot_ref||^2 (tracking term is 0)
        qd_ref = np.sqrt(prob.mesh.seminorm2(qref))
        l2ref = C.l2_P1(qref - q5, prob.mesh.Delta)
        coh1 = s["T"] <= Jref * (1 + 1e-12)
        coh2 = np.sqrt(s["qdot_norm2"]) <= qd_ref * (1 + 1e-12)
        sol[(N, k)] = dict(q=q, qref=qref, d=d, s=s)
        row = dict(N=N, kappa=k, best=d["best"], J=s["J"], T=s["T"], reg=s["reg"], rho=s["rho"], rho0=d["summary"][d["best"]]["rho0"],
                   rel_err_L2=s["err_L2"] / l2ref, err_inf=s["err_inf"], J_ref=Jref, J_q5=J5, T_over_Jref=s["T"] / Jref,
                   qdot=np.sqrt(s["qdot_norm2"]), qdot_ref=qd_ref, coh_T=bool(coh1), coh_qdot=bool(coh2),
                   n_solves=d["summary"][d["best"]]["n_state"] + d["summary"][d["best"]]["n_adjoint"])
        rows_main.append(row)
        sp, lb = d["summary"]["spg_H1"], d["summary"]["lbfgsb"]
        rows_cmp.append(dict(N=N, kappa=k, J_spg=sp["J"], J_lbf=lb["J"], rho_spg=sp["rho"], rho_lbf=lb["rho"],
                             sol_spg=sp["n_state"] + sp["n_adjoint"], sol_lbf=lb["n_state"] + lb["n_adjoint"],
                             diff_inf=d["diff_inf"], diff_K=d["diff_K"]))
        log(f"E1 N={N} kappa={k:g}: best={d['best']} J={s['J']:.4e} (J(q_ref)={Jref:.4e}, J(5)={J5:.4e}) T={s['T']:.3e} "
            f"kappa|qdot|^2={s['reg']:.3e} rho={s['rho']:.2e} relL2err={row['rel_err_L2']:.3f} inf err={s['err_inf']:.3f} "
            f"T<=kappa|qdot_ref|^2: {coh1}  |qdot|<=|qdot_ref|: {coh2}")
    io.save_json(out / "summary_main.json", rows_main)
    io.save_json(out / "summary_solvers.json", rows_cmp)

    # --- tables
    def sci(x, d=2): return io.sci(x, d)
    tex = []
    for r in rows_main:
        tex.append([f"${r['N']}$", sci(r["kappa"], 0), sci(r["J"]), sci(r["T"]), sci(r["reg"]), sci(r["J_ref"]), sci(r["J_q5"]), sci(r["rho"] / r["rho0"], 1),
                    f"${r['rel_err_L2']:.3f}$", f"${r['err_inf']:.3f}$", "yes" if (r["coh_T"] and r["coh_qdot"]) else "no"])
    io.write_latex_table(io.TABLES / "e1_recovery.tex",
                         ["$N$", "$\\kappa$", "$J$", "$T$", "$\\kappa\\|\\dot q\\|^2$", "$J(q_{\\rm ref})$", "$J(q\\equiv5)$", "$\\rho/\\rho_0$",
                          "$\\|q-q_{\\rm ref}\\|_{L^2}/\\|q_{\\rm ref}-5\\|_{L^2}$", "$\\|q-q_{\\rm ref}\\|_\\infty$", "coherent"],
                         tex, align="rrrrrrrrrrr",
                         comment="E1 twin experiment, bc fixed, vortex beam, nz=400, nc=100. Best of {SPG-H1, L-BFGS-B}; "
                                 "coherent = T<=kappa|qdot_ref|^2 and |qdot|<=|qdot_ref|. Generated by exp_01_gemelo.py")
    tex2 = []
    for r in rows_cmp:
        tex2.append([f"${r['N']}$", sci(r["kappa"], 0), sci(r["J_spg"], 4), sci(r["J_lbf"], 4), sci(r["rho_spg"], 1), sci(r["rho_lbf"], 1),
                     f"${r['sol_spg']}$", f"${r['sol_lbf']}$", sci(r["diff_inf"], 1), sci(r["diff_K"], 1)])
    io.write_latex_table(io.TABLES / "e1_solvers.tex",
                         ["$N$", "$\\kappa$", "$J$ (SPG)", "$J$ (L-BFGS-B)", "$\\rho$ (SPG)", "$\\rho$ (L-BFGS-B)", "solves (SPG)",
                          "solves (L-BFGS-B)", "$\\|\\Delta q\\|_\\infty$", "$\\|\\Delta q\\|_K$"],
                         tex2, align="rrrrrrrrrr",
                         comment="E1: the two independent solvers; solves = state + adjoint solves. Generated by exp_01_gemelo.py")

    # --- figures
    sel = [(N, k) for (N, k) in sol if N == (32 if quick else 64)]
    if sel:
        fig, ax = pl.new_fig(aspect=0.66)
        Z = np.linspace(0, 5, len(sol[sel[0]]["q"]))
        ax.plot(Z, sol[sel[0]]["qref"], color="0.1", lw=2.4, label=r"$q_{\rm ref}$")
        for i, key in enumerate(sel):
            ax.plot(Z, sol[key]["q"], label=rf"$\kappa={key[1]:g}$", **pl.style(i))
        ax.set_xlabel(r"$z$"); ax.set_ylabel(r"$q(z)$"); ax.legend(ncol=2, fontsize=7)
        pl.save_fig(fig, "e1_controls", io.FIGURES)
    key = (32 if quick else 64, 1e-3)
    if key in sol:
        h = sol[key]["d"]["hist"]
        pl.set_style()
        import matplotlib.pyplot as plt
        fig, axs = plt.subplots(3, 1, figsize=(pl.TEXTWIDTH_IN, pl.TEXTWIDTH_IN * 1.0), sharex=True)
        for i, (m, lab) in enumerate((("spg_H1", "SPG-H1"), ("lbfgsb", "L-BFGS-B"))):
            hh = h[m]
            ns = hh["n_state"] + hh["n_adjoint"]
            kw = pl.style(i)
            axs[0].loglog(np.maximum(ns, 1), hh["J"], label=lab, **kw)
            axs[1].loglog(np.maximum(ns, 1), np.maximum(hh["tracking"], 1e-20), **kw)
            axs[2].loglog(np.maximum(ns, 1), np.maximum(hh["rho"], 1e-20), **kw)
        axs[0].set_ylabel(r"$J_h$"); axs[1].set_ylabel(r"$T$"); axs[2].set_ylabel(r"$\rho$")
        axs[2].set_xlabel("PDE solves (state + adjoint)")
        axs[0].legend()
        pl.save_fig(fig, "e1_history", io.FIGURES)


def gn_outputs(out, quick, log):
    """Figure + table of the reliable part of the Gauss-Newton spectrum and of mu_k/(2 kappa) (k <= 4)."""
    p = out / "gn_spectrum.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    mu = np.array(d["mu_R2"])
    rel = np.array(d["reliable"], dtype=bool)
    nrel = int(rel.sum())
    fig, ax = pl.new_fig(aspect=0.66)
    k = np.arange(1, nrel + 1)
    ax.semilogy(k, mu[:nrel], label=r"$\mu_k$ (Hessian of $T$ at $q_{\rm ref}$, $K$-metric; Richardson, $\varepsilon=5\cdot10^{-4},2.5\cdot10^{-4}$)", **pl.style(0, True))
    for i, kap in enumerate(KAPPAS):
        ax.axhline(2 * kap, color=pl.COLORS[(i + 1) % 8], ls=pl.LINESTYLES[(i + 1) % 8], lw=0.9, label=rf"$2\kappa={2 * kap:g}$")
    ax.set_xlabel(r"mode index $k$ (reliable eigenvalues only)"); ax.set_ylabel(r"eigenvalue"); ax.legend(fontsize=6)
    ax.set_xticks(range(1, max(nrel, 1) + 1))
    pl.save_fig(fig, "e1_gn_spectrum", io.FIGURES)
    rows = []
    for kap in KAPPAS:
        n = int(np.sum(mu[:nrel] > 2 * kap))
        ratios = [f"${mu[i] / (2 * kap):.2f}$" if i < nrel else "--" for i in range(4)]
        rows.append([io.sci(kap, 0), io.sci(2 * kap, 1), f"${n}$"] + ratios)
        log(f"E1 GN: kappa={kap:g}: reliable modes with mu_k > 2 kappa: {n} (of {nrel} reliable); mu_k/(2 kappa), k<=4: " + ", ".join(f"{mu[i] / (2 * kap):.3f}" for i in range(min(4, nrel))))
    io.write_latex_table(io.TABLES / "e1_gn_modes.tex", ["$\\kappa$", "$2\\kappa$", "number of reliable $k$ with $\\mu_k>2\\kappa$", "$\\mu_1/2\\kappa$", "$\\mu_2/2\\kappa$", "$\\mu_3/2\\kappa$", "$\\mu_4/2\\kappa$"], rows, align="rrrrrrr",
                         comment=f"E1: modes of q resolved by the tracking term (Hessian of T at q_ref, K metric, first 30 sine modes, Richardson-extrapolated finite differences; only the {nrel} reliable eigenvalues are used). Generated by exp_01_gemelo.py")


def main(quick=False, cases=None, assemble_only=False, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    mode = "a" if (cases or assemble_only) else "w"
    with open(out / "log.txt", mode, encoding="utf-8") as f:
        def log(*a):
            msg = " ".join(str(x) for x in a)
            f.write(msg + "\n"); f.flush(); print(msg, flush=True)
        log(f"=== E1 (quick={quick}, cases={cases}, assemble_only={assemble_only}) ===")
        if not assemble_only:
            todo = case_list(quick)
            if cases:
                todo = [c for c in todo if f"N{c[0]}_{C.kappa_tag(c[1])}" in cases]
            for N, k in todo:
                run_case(out, N, k, quick, log, force)
        if (not cases) or assemble_only:
            if "mu_R2" not in (json.loads((out / "gn_spectrum.json").read_text()) if (out / "gn_spectrum.json").exists() else {}) or force:
                gn_spectrum(out, log, quick)
            assemble(out, quick, log)
            gn_outputs(out, quick, log)
            io.save_params(out, dict(experiment=NAME, quick=quick, kappas=KAPPAS, bc="fixed", start="q=5",
                                     solvers="spg_H1 + lbfgsb, stop rho<=1e-6 rho0 or budget (1500 grads at N=64, 800 at N=128)",
                                     resolution="nz=400, nc=100", wall_s=time.perf_counter() - t0))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--cases", default="", help="comma list like N64_1e-03,N128_1e-03 (solve only these, no assembly)")
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, [c for c in a.cases.split(",") if c] or None, a.assemble_only, a.force)
