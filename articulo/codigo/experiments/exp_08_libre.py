"""E8 -- Free right end (bc = "free"): natural condition qdot(zeta) = 0.

  * E1 (kappa = 1e-3) and E2(a) (kappa = 1e-2, 1e-3) with bc = free, N = 64, production protocol;
  * free vs fixed controls in the same figure (fixed results are read from exp_01_gemelo / exp_02_kappa);
  * |qdot(zeta)| (backward difference in the last cell) vs the prediction Delta |g(zeta)| / 2 for nc = 100, 200 (and 400 for E2(a), kappa=1e-2).

  python experiments/exp_08_libre.py [--quick] [--cases ...] [--assemble-only]
"""
from __future__ import annotations

import argparse
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.optim import spg_H1

NAME = "exp_08_libre"
CASES = [("e1", 1e-3), ("e2a", 1e-2), ("e2a", 1e-3)]


def cid(t, k):
    return f"{t}_{C.kappa_tag(k)}"


def build(tgt, k, N, bc, nc=100, nz=None):
    nz = 4 * nc if nz is None else nz
    if tgt == "e1":
        return C.vortex_problem(N=N, nz=nz, nc=nc, kappa=k, bc=bc)
    return C.vortex_problem(N=N, nz=nz, nc=nc, kappa=k, bc=bc, target=np.full(nc + 1, 7.0))


def end_slope(prob, q):
    """(|qdot(zeta)| backward difference, Delta |g(zeta)|/2 with g = G/kappa at z = zeta)."""
    G = prob.adjoint_G(q)
    D = prob.mesh.Delta
    return abs(q[-1] - q[-2]) / D, D * abs(G[-1] / prob.cfg.kappa) / 2.0, G[-1] / prob.cfg.kappa


def main(quick=False, cases=None, assemble_only=False, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    N = 32 if quick else 64
    f, log = C.open_log(out, append=bool(cases or assemble_only))
    log(f"=== E8 quick={quick} cases={cases} ===")
    case_list = CASES[:1] if quick else CASES
    if not assemble_only:
        for t, k in case_list:
            if cases and cid(t, k) not in cases and "refine" not in cases:
                continue
            if "refine" not in (cases or []):
                C.cached_production(out / f"solve_{cid(t, k)}", build(t, k, N, "free"), 40 if quick else 400, 1e-6, log, force=force)
        if (not cases) or "refine" in cases:
            ref = [("e1", 1e-3, 200), ("e2a", 1e-2, 200), ("e2a", 1e-2, 400)] if not quick else [("e1", 1e-3, 25)]
            for t, k, nc in ref:
                P = build(t, k, N, "free", nc=nc)
                C.cached_opt(out / f"refine_{cid(t, k)}_nc{nc}", lambda P=P: spg_H1(P, None, max_iter=(40 if quick else 400) - 1, rtol=1e-6), log, force)
    if (not cases) or assemble_only:
        rows, tex = {}, []
        fig, axs = pl.new_fig(aspect=0.5, ncols=len(case_list))
        axs = np.atleast_1d(axs)
        for ax, (t, k) in zip(axs, case_list):
            base = out / f"solve_{cid(t, k)}"
            if not base.with_suffix(".json").exists():
                continue
            P = build(t, k, N, "free")
            d = C.cached_production(base, P, 0, 0, log)
            q = d["q"]
            s = C.q_summary(P, q)
            sl, pred, gz = end_slope(P, q)
            row = dict(kappa=k, J=s["J"], T=s["T"], reg=s["reg"], q_zeta=float(q[-1]), qdot_zeta=sl, pred=pred, g_zeta=gz, rho_rel=s["rho"] / d["summary"][d["best"]]["rho0"],
                       best=d["best"], diff_inf=d["diff_inf"])
            # fixed counterpart (cached, from E1/E2)
            fx = (io.RESULTS / "exp_01_gemelo" / "solve_N64_k1e-03") if t == "e1" else (io.RESULTS / "exp_02_kappa" / f"solve_a_{C.kappa_tag(k)}")
            if fx.with_suffix(".json").exists() and not quick:
                Pf = build(t, k, N, "fixed")
                df = C.cached_production(fx, Pf, 0, 0, log)
                sf = C.q_summary(Pf, df["q"])
                row.update(J_fixed=sf["J"], T_fixed=sf["T"], q_zeta_fixed=float(df["q"][-1]))
                Z = np.linspace(0, 5, len(q))
                ax.plot(Z, df["q"], label="fixed", **pl.style(1))
            Z = np.linspace(0, 5, len(q))
            ax.plot(Z, q, label="free", **pl.style(0))
            ax.set_title({"e1": "twin", "e2a": "target (a)"}[t] + rf", $\kappa={k:g}$", fontsize=8); ax.set_xlabel(r"$z$")
            rows[cid(t, k)] = row
            log(f"E8 {t} kappa={k:g}: free: J={s['J']:.4e} T={s['T']:.4e} q(zeta)={q[-1]:.4f} |qdot(zeta)|={sl:.3e} (Delta|g(zeta)|/2 = {pred:.3e}, g(zeta)={gz:.3e}) "
                f"| fixed: " + (f"J={row['J_fixed']:.4e} T={row['T_fixed']:.4e}" if "J_fixed" in row else "n/a"))
            tex.append([{"e1": "E1", "e2a": "E2(a)"}[t], io.sci(k, 0), "free", io.sci(s["J"], 4), io.sci(s["T"], 3), f"${q[-1]:.3f}$", io.sci(sl, 2)])
            if "J_fixed" in row:
                tex.append(["", "", "fixed", io.sci(row["J_fixed"], 4), io.sci(row["T_fixed"], 3), f"${row['q_zeta_fixed']:.3f}$", "--"])
        axs[0].set_ylabel(r"$q(z)$"); axs[0].legend(fontsize=7)
        pl.save_fig(fig, "e8_controls", io.FIGURES)
        io.write_latex_table(io.TABLES / "e8_free_end.tex", ["problem", "$\\kappa$", "right end", "$J$", "$T$", "$q(\\zeta)$", "$|\\dot q(\\zeta)|$"], tex, align="llllrrr",
                             comment=f"E8: free vs fixed right end, N={N}, nz=400, nc=100. |qdot(zeta)| = backward difference in the last cell. Generated by exp_08_libre.py")
        # refinement of the end slope
        rr, tex2 = [], []
        for t, k, nc in ([("e1", 1e-3, 100), ("e1", 1e-3, 200), ("e2a", 1e-2, 100), ("e2a", 1e-2, 200), ("e2a", 1e-2, 400)] if not quick else [("e1", 1e-3, 100), ("e1", 1e-3, 25)]):
            if nc == 100:
                base = out / f"solve_{cid(t, k)}"
                if not base.with_suffix(".json").exists():
                    continue
                P = build(t, k, N, "free")
                q = C.cached_production(base, P, 0, 0, log)["q"]
            else:
                base = out / f"refine_{cid(t, k)}_nc{nc}"
                if not base.with_suffix(".json").exists():
                    continue
                P = build(t, k, N, "free", nc=nc)
                q = C.cached_opt(base, None, log)["q"]
            sl, pred, gz = end_slope(P, q)
            rr.append(dict(problem=t, kappa=k, nc=nc, Delta=5.0 / nc, qdot_zeta=sl, pred=pred, g_zeta=gz, ratio=sl / pred))
            log(f"E8 refine {t} kappa={k:g} nc={nc}: |qdot(zeta)|={sl:.4e}, Delta|g(zeta)|/2={pred:.4e}, ratio {sl / pred:.4f}")
            tex2.append([{"e1": "E1", "e2a": "E2(a)"}[t], io.sci(k, 0), f"${nc}$", f"${5.0 / nc:.4f}$", io.sci(sl, 3), io.sci(pred, 3), f"${sl / pred:.3f}$"])
        io.write_latex_table(io.TABLES / "e8_end_slope.tex", ["problem", "$\\kappa$", "$n_c$", "$\\Delta$", "$|\\dot q(\\zeta)|$", "$\\Delta|g(\\zeta)|/2$", "ratio"], tex2,
                             align="llrrrrr", comment="E8: end slope vs mesh (free end). SPG-H1 for nc>100. Generated by exp_08_libre.py")
        io.save_json(out / "summary.json", dict(cases=rows, end_slope=rr))
        io.save_params(out, dict(experiment=NAME, quick=quick, N=N, nz="4 nc", bc="free", cases=CASES, production="spg_H1+lbfgsb budget 400 rtol 1e-6", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--cases", default="")
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, [c for c in a.cases.split(",") if c] or None, a.assemble_only, a.force)
