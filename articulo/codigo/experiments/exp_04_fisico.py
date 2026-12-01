"""E4 -- Targets with physical meaning (Gaussian beam u0 = a exp(-r^2/w0^2), w0 = 3).

Stage 1 (explore): for nu in {200, 50, 20} find the amplitude a* at which the uncontrolled (q == 5) RMS width stays constant
(w(zeta) = w(0), soliton-like regime) and measure w(zeta) for q = 4.2, 5, 7; pick nu (rule in the log) and check resolution.
Stage 2 (solve): targets u1 = s u_sc(s x), u_sc = uncontrolled output, widths 3 % wider / 3 % narrower / 10 % wider,
kappa in {1e-3, 1e-4}, bc fixed, N = 128; production protocol (SPG-H1 + L-BFGS-B from q == 5).
Stage 3 (assemble): tables and figures.

  python experiments/exp_04_fisico.py --stage {explore,solve,assemble,all} [--cases w3_1e-03,...] [--quick]
"""
from __future__ import annotations

import argparse
import json
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.config import Config
from nematicon_oc.diagnostics import peak_intensity, rel_l2_diff, rms_width
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import dilate, gaussian_beam

NAME = "exp_04_fisico"
W0 = 3.0
TARGETS = {"w3": 1 / 1.03, "n3": 1 / 0.97, "w10": 1 / 1.10}  # dilation parameter s (target width = w_sc / s)
TARGET_LABEL = {"w3": "3% wider", "n3": "3% narrower", "w10": "10% wider"}
KAPPAS = (1e-3, 1e-4)


def gauss_problem(nu, a, N, nz=400, nc=100, kappa=1e-3, target=None, R=20.0):
    cfg = Config(N=N, R=R, nu=nu, nz=nz, nc=nc, kappa=kappa, bc="fixed")
    grid = make_grid(N, R)
    u0 = gaussian_beam(grid, a, W0)
    u1 = u0 if target is None else target(cfg, grid, u0)
    return ControlProblem(cfg, u0, u1, grid=grid)


def out_width(nu, a, q, N, nz=400, nc=100):
    P = gauss_problem(nu, a, N, nz, nc)
    u = P.solve_state(np.full(nc + 1, q), store=False)
    return rms_width(P.grid, u), peak_intensity(u), u, P.grid


def explore(out, quick, log):
    Nx = 32 if quick else 64
    res = {}
    for nu in (200.0, 50.0, 20.0):
        amps = np.arange(0.5, 12.01, 0.5 if quick else 0.25)
        w0rms = None
        scan = []
        for a in amps:
            w, pk, _, g = out_width(nu, a, 5.0, Nx)
            if w0rms is None:
                w0rms = rms_width(g, gaussian_beam(g, a, W0))
            scan.append((a, w, pk))
        scan = np.array(scan)
        f = scan[:, 1] - w0rms
        idx = np.where((f[:-1] > 0) & (f[1:] <= 0))[0]
        entry = dict(nu=nu, w0_rms=w0rms, scan=scan.tolist(), root=None)
        if idx.size:
            lo, hi = scan[idx[0], 0], scan[idx[0] + 1, 0]
            flo = f[idx[0]]
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                fm = out_width(nu, mid, 5.0, Nx)[0] - w0rms
                if fm > 0:
                    lo, flo = mid, fm
                else:
                    hi = mid
            a_star = 0.5 * (lo + hi)
            entry["root"] = a_star
            ws = {q: out_width(nu, a_star, q, Nx)[0] for q in (4.2, 5.0, 7.0)}
            entry["w_zeta"] = ws
            entry["sensitivity"] = (ws[7.0] - ws[4.2]) / w0rms
            log(f"explore nu={nu:g}: N={Nx}: first root of w(zeta)=w(0) (q=5) at a*={a_star:.4f}; w(zeta) for q=4.2/5/7: "
                f"{ws[4.2]:.4f}/{ws[5.0]:.4f}/{ws[7.0]:.4f} (w(0)={w0rms:.4f}); sensitivity (w7-w4.2)/w0 = {entry['sensitivity']:.4f}")
        else:
            log(f"explore nu={nu:g}: no sign change of w(zeta)-w(0) in the scanned range")
        # coarse table around the root for the record
        res[f"nu{nu:g}"] = entry
        io.save_csv(out / f"exploracion_nu{nu:g}.csv", ["a", "w_zeta_q5", "peak_zeta_q5"], scan.tolist())
    # resolution checks at the production resolution (N=128, nz=400): N x2 and nz x2
    Nb = 64 if quick else 128
    for key, e in res.items():
        if e["root"] is None:
            e["resolution_ok"] = False
            continue
        a, nu = e["root"], e["nu"]
        _, _, ub, gb = out_width(nu, a, 5.0, Nb)
        _, _, uN, gN = out_width(nu, a, 5.0, 2 * Nb)
        _, _, uz, _ = out_width(nu, a, 5.0, Nb, nz=800)
        dN = rel_l2_diff(gb, ub, gN, uN)
        dz = float(np.sqrt(gb.norm2(ub - uz) / gb.norm2(uz)))
        e["resolution"] = dict(N=Nb, dN=dN, dnz=dz)
        e["resolution_ok"] = bool(dN <= 1e-6 and dz <= 1e-6)
        log(f"explore {key}: resolution at (N={Nb}, nz=400), a*={a:.4f}: |u(N)-u(2N)|/|u|={dN:.2e}, |u(nz)-u(2nz)|/|u|={dz:.2e} -> ok (<=1e-6): {e['resolution_ok']}")
    # selection rule
    s200 = res["nu200"].get("sensitivity")
    best_nu, best_a, reason = 200.0, 6.0, "default (nu=200, a=6)"
    cand = [(e["sensitivity"], e["nu"], e["root"]) for e in res.values() if e["nu"] < 200 and e["root"] is not None and e["resolution_ok"]]
    if cand and s200 is not None:
        sbest, nbest, abest = max(cand)
        if sbest >= 1.5 * s200:
            best_nu, best_a, reason = nbest, abest, f"nu={nbest:g} wins: sensitivity {sbest:.4f} >= 1.5 x {s200:.4f} (nu=200)"
        else:
            reason = f"no nu<200 gains >= 1.5x sensitivity over nu=200 ({s200:.4f}); best smaller-nu candidate: nu={nbest:g}, {sbest:.4f}"
    elif cand:
        sbest, nbest, abest = max(cand)
        best_nu, best_a, reason = nbest, abest, "only nu<200 candidates available"
    res["selection"] = dict(nu=best_nu, a=best_a, reason=reason, rule="choose nu<200 only if resolution ok and sensitivity >= 1.5x that of nu=200; else nu=200, a=6")
    log(f"explore: SELECTION nu={best_nu:g}, a={best_a:.4f}: {reason}")
    io.save_json(out / "exploracion.json", res)
    io.save_json(out / "seleccion.json", res["selection"])
    return res


def selection(out):
    return json.loads((out / "seleccion.json").read_text())


def build_case(out, tgt, kappa, N):
    sel = selection(out)
    s = TARGETS[tgt]

    def tfun(cfg, grid, u0):
        P = ControlProblem(cfg, u0, u0, grid=grid)
        return dilate(grid, P.solve_state(np.full(cfg.nc + 1, cfg.q0), store=False), s)
    return gauss_problem(sel["nu"], sel["a"], N, kappa=kappa, target=tfun)


def case_ids(quick):
    return [(t, k) for t in TARGETS for k in ((1e-3,) if quick else KAPPAS)]


def cid(t, k):
    return f"{t}_{C.kappa_tag(k)}"


def solve(out, quick, log, cases=None, force=False):
    N = 32 if quick else 128
    for t, k in case_ids(quick):
        if cases and cid(t, k) not in cases:
            continue
        prob = build_case(out, t, k, N)
        C.cached_production(out / f"solve_{cid(t, k)}", prob, 40 if quick else 400, 1e-6, log, force=force)


def phase_insensitive(grid, u, u1):
    n1 = grid.norm2(u1)
    inner = np.sum(np.conj(u1) * u) * grid.dA
    d_phase = (grid.norm2(u) + n1 - 2 * abs(inner)) / n1
    I1, I = u1.real**2 + u1.imag**2, u.real**2 + u.imag**2
    l1 = float(np.sum(np.abs(I - I1)) * grid.dA / n1)
    return float(d_phase), l1


def assemble(out, quick, log):
    N = 32 if quick else 128
    sel = selection(out)
    rows, store, tex = [], {}, []
    for t, k in case_ids(quick):
        base = out / f"solve_{cid(t, k)}"
        if not base.with_suffix(".json").exists():
            log(f"[assemble] missing {base.name}")
            continue
        prob = build_case(out, t, k, N)
        grid = prob.grid
        d = C.cached_production(base, prob, 0, 0, log)
        q = d["q"]
        u_c = prob.solve_state(q, store=True)
        wz = np.array([rms_width(grid, prob.U[n]) for n in range(0, prob.cfg.nz + 1, 4)])
        u_unc = prob.solve_state(np.full(prob.cfg.nc + 1, 5.0), store=True)
        wz_unc = np.array([rms_width(grid, prob.U[n]) for n in range(0, prob.cfg.nz + 1, 4)])
        ph, l1 = phase_insensitive(grid, u_c, prob.u1)
        ph0, l10 = phase_insensitive(grid, u_unc, prob.u1)
        n2 = grid.norm2(prob.u1)
        s = C.q_summary(prob, q)
        r = dict(target=t, kappa=k, best=d["best"], J=s["J"], T=s["T"], T_rel=s["T"] / n2, T_rel_uncontrolled=grid.norm2(u_unc - prob.u1) / n2,
                 phase_free=ph, phase_free_unc=ph0, L1_intensity=l1, L1_intensity_unc=l10, reg=s["reg"], rho_rel=s["rho"] / d["summary"][d["best"]]["rho0"],
                 w0=rms_width(grid, prob.u0), w_unc=rms_width(grid, u_unc), w_ctrl=rms_width(grid, u_c), w_target=rms_width(grid, prob.u1),
                 pk0=peak_intensity(prob.u0), pk_unc=peak_intensity(u_unc), pk_ctrl=peak_intensity(u_c), pk_target=peak_intensity(prob.u1),
                 qmin=float(q.min()), qmax=float(q.max()), diff_inf=d["diff_inf"], solves=d["summary"][d["best"]]["n_state"] + d["summary"][d["best"]]["n_adjoint"])
        rows.append(r)
        store[(t, k)] = dict(q=q, wz=wz, wz_unc=wz_unc, cut_c=(u_c[:, N // 2]), cut_unc=u_unc[:, N // 2], cut_t=prob.u1[:, N // 2], x=grid.x, r=r)
        log(f"E4 {t} ({TARGET_LABEL[t]}) kappa={k:g}: best={d['best']} J={s['J']:.4e} T/|u1|^2={r['T_rel']:.4e} (uncontrolled: {r['T_rel_uncontrolled']:.4e}); "
            f"phase-free {ph:.4e} (unc {ph0:.4e}); L1 intensity {l1:.4e} (unc {l10:.4e}); w: u0 {r['w0']:.4f}, unc {r['w_unc']:.4f}, ctrl {r['w_ctrl']:.4f}, target {r['w_target']:.4f}; "
            f"peak: u0 {r['pk0']:.3f}, unc {r['pk_unc']:.3f}, ctrl {r['pk_ctrl']:.3f}, target {r['pk_target']:.3f}; q in [{r['qmin']:.3f},{r['qmax']:.3f}] rho/rho0={r['rho_rel']:.1e}")
        tex.append([TARGET_LABEL[t], io.sci(k, 0), f"${r['w_unc']:.3f}$", f"${r['w_ctrl']:.3f}$", f"${r['w_target']:.3f}$", f"${r['pk_unc']:.2f}$",
                    f"${r['pk_ctrl']:.2f}$", f"${r['pk_target']:.2f}$", io.sci(r["T_rel"], 2), io.sci(r["phase_free"], 2), io.sci(r["L1_intensity"], 2)])
    io.save_json(out / "summary.json", dict(selection=sel, rows=rows))
    io.write_latex_table(io.TABLES / "e4_targets.tex",
                         ["target", "$\\kappa$", "$w$ (no control)", "$w$ (controlled)", "$w$ (target)", "peak (no control)", "peak (controlled)", "peak (target)",
                          "$T/\\|u_1\\|^2$", "phase-free", "$L^1$ intensity"],
                         tex, align="lrrrrrrrrrr",
                         comment=f"E4: Gaussian beam nu={sel['nu']:g}, a={sel['a']:.3f}, w0=3, N={N}; w = RMS width, peak = max |u|^2; phase-free = min_phi |u-e^{{i phi}}u1|^2/|u1|^2; "
                                 "L1 intensity = ||u|^2-|u1|^2||_L1/||u1||^2. Generated by exp_04_fisico.py")
    # figures
    import matplotlib.pyplot as plt
    if store:
        fig, ax = pl.new_fig(aspect=0.62)
        Z = np.linspace(0, 5, 101)
        for i, (key, v) in enumerate(store.items()):
            ax.plot(Z, v["q"], label=f"{TARGET_LABEL[key[0]]}, $\\kappa={key[1]:g}$", **pl.style(i))
        ax.set_xlabel(r"$z$"); ax.set_ylabel(r"$q(z)$"); ax.legend(fontsize=6, ncol=2)
        pl.save_fig(fig, "e4_controls", io.FIGURES)
        pl.set_style()
        fig, axs = plt.subplots(1, len(TARGETS), figsize=(pl.TEXTWIDTH_IN * 1.15, pl.TEXTWIDTH_IN * 0.42), sharey=False)
        zz = np.linspace(0, 5, len(next(iter(store.values()))["wz"]))
        for ax, t in zip(np.atleast_1d(axs), TARGETS):
            ks = [k for (tt, k) in store if tt == t]
            if not ks:
                continue
            v0 = store[(t, ks[0])]
            ax.plot(zz, v0["wz_unc"], label="no control", **pl.style(1))
            for i, k in enumerate(ks):
                ax.plot(zz, store[(t, k)]["wz"], label=rf"controlled, $\kappa={k:g}$", **pl.style(2 + i))
            ax.plot([5.0], [v0["r"]["w_target"]], marker="*", color="k", ls="none", ms=7, label="target")
            ax.set_title(TARGET_LABEL[t], fontsize=8); ax.set_xlabel(r"$z$")
        np.atleast_1d(axs)[0].set_ylabel(r"RMS width $w(z)$"); np.atleast_1d(axs)[0].legend(fontsize=5.5)
        fig.tight_layout()
        pl.save_fig(fig, "e4_width", io.FIGURES)
        fig, axs = plt.subplots(2, len(TARGETS), figsize=(pl.TEXTWIDTH_IN * 1.15, pl.TEXTWIDTH_IN * 0.8), sharex="col")
        for j, t in enumerate(TARGETS):
            ks = [k for (tt, k) in store if tt == t]
            if not ks:
                continue
            v = store[(t, ks[0])]
            m = np.abs(v["x"]) <= 8
            It = np.abs(v["cut_t"][m]) ** 2
            axs[0, j].plot(v["x"][m], np.abs(v["cut_unc"][m]) ** 2, label="no control", **pl.style(1))
            axs[1, j].plot(v["x"][m], np.abs(v["cut_unc"][m]) ** 2 - It, **pl.style(1))
            for i, k in enumerate(ks):
                Ic = np.abs(store[(t, k)]["cut_c"][m]) ** 2
                axs[0, j].plot(v["x"][m], Ic, label=rf"controlled, $\kappa={k:g}$", **pl.style(2 + i))
                axs[1, j].plot(v["x"][m], Ic - It, **pl.style(2 + i))
            axs[0, j].plot(v["x"][m], It, label="target", color="k", lw=0.9, ls=(0, (1, 1.5)))
            axs[0, j].set_title(TARGET_LABEL[t], fontsize=8)
            axs[1, j].axhline(0, color="k", lw=0.5); axs[1, j].set_xlabel(r"$x$")
        axs[0, 0].set_ylabel(r"$|u(x,0,\zeta)|^2$"); axs[0, 0].legend(fontsize=5.5)
        axs[1, 0].set_ylabel(r"$|u|^2-|u_1|^2$")
        fig.tight_layout()
        pl.save_fig(fig, "e4_profiles", io.FIGURES)


def main(quick=False, stage="all", cases=None, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    f, log = C.open_log(out, append=(stage != "all"))
    log(f"=== E4 stage={stage} quick={quick} ===")
    if stage in ("explore", "all") and (force or not (out / "seleccion.json").exists()):
        explore(out, quick, log)
    if stage in ("solve", "all"):
        solve(out, quick, log, cases, force)
    if stage in ("assemble", "all"):
        assemble(out, quick, log)
        io.save_params(out, dict(experiment=NAME, quick=quick, selection=selection(out), N=128, nz=400, nc=100, bc="fixed", kappas=KAPPAS,
                                 targets={k: dict(s=v, label=TARGET_LABEL[k]) for k, v in TARGETS.items()},
                                 production="spg_H1+lbfgsb budget 400 rtol 1e-6", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all")
    ap.add_argument("--cases", default="")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.stage, [c for c in a.cases.split(",") if c] or None, a.force)
