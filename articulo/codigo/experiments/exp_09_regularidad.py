"""E9 -- Non-tautological evidence for the regularity theorem (C^1 at contact, int g = 0, natural condition).

 (a) q-dot near the ends of the contact sets of the E3 cases (a) (u1 = u[q==9], kappa=3e-2) and (b) (box [4.7,5.3], q_ref, kappa=1e-4),
     N=64, nz=4 nc, nc = 100, 200, 400: linear least-squares fit of the cell slopes on the 3 inactive cells adjacent to each contact end;
     (i) zero crossing of the fit (in cells, relative to the first/last contact node), (ii) extrapolated |qdot| at the contact node.
 (b) int g over the interior inactive interval of case (b) (between the M-contact and the m-contact).
 (c) free end: qdot(zeta) extrapolated from the 4 cells before the last one (linear and quadratic), no use of g, vs the same
     quantity for the FIXED-end solution of the same problem (control: it must not tend to 0).

  python experiments/exp_09_regularidad.py --stage {solve_b,solve_c1,solve_c2,assemble,all} [--quick]
"""
from __future__ import annotations

import argparse
import json
import time

import _common as C
import exp_03_restricciones as E3
import exp_08_libre as E8
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.gradient import cell_integrals
from nematicon_oc.optim import lbfgsb

NAME = "exp_09_regularidad"
CASE_A = dict(kind="const9", kappa=3e-2, m=4.0, M=8.0)
CASE_B = dict(kind="narrow", kappa=1e-4, m=4.7, M=5.3)
NCS = (100, 200, 400)
E3DIR = lambda: io.RESULTS / "exp_03_restricciones"
E8DIR = lambda: io.RESULTS / "exp_08_libre"


def interp_to(q, nc_new):
    return np.interp(np.linspace(0, 1, nc_new + 1), np.linspace(0, 1, len(q)), q)


def q_start_b(out, quick):
    p = E3DIR() / ("solve_b_N32.npz" if quick else "solve_b_N128.npz")
    z = np.load(p)
    return z["q_lbfgsb"]


# ----------------------------------------------------------------------------- solves
def solve_b(out, quick, log, force=False):
    N = 32 if quick else 64
    nest = (25, 50) if quick else NCS
    q = q_start_b(out, quick)
    budget = 60 if quick else 800
    for nc in nest:
        prob = E3.make_case(CASE_B, N, nc=nc, nz=4 * nc)
        q0 = interp_to(q, nc)
        r = C.cached_opt(out / f"b_nc{nc}", lambda prob=prob, q0=q0: lbfgsb(prob, q0, max_fun=budget, rtol=1e-9), log, force)
        q = r["q"]


def solve_c(out, which, quick, log, force=False):
    N = 32 if quick else 64
    nest = (25, 50) if quick else NCS
    t, k = {"c1": ("e1", 1e-3), "c2": ("e2a", 1e-2)}[which]
    budget = 60 if quick else 400
    for bc in ("free", "fixed"):
        q = None
        for nc in nest:
            # reuse cached E8 / E1 / E2 solutions at nc=100 and E8 SPG solutions at nc=200,400 (free end) when available
            cached = None
            if not quick and bc == "free":
                if nc == 100:
                    cached = E8DIR() / f"solve_{E8.cid(t, k)}"
                else:
                    cached = E8DIR() / f"refine_{E8.cid(t, k)}_nc{nc}"
            if not quick and bc == "fixed" and nc == 100:
                cached = (io.RESULTS / "exp_01_gemelo" / "solve_N64_k1e-03") if t == "e1" else (io.RESULTS / "exp_02_kappa" / f"solve_a_{C.kappa_tag(k)}")
            if cached is not None and cached.with_suffix(".npz").exists():
                z = np.load(cached.with_suffix(".npz"))
                q = z["q"] if "q" in z.files else z["q_" + json.loads(cached.with_suffix(".json").read_text())["best"]]
                log(f"[reuse] {bc} {t} nc={nc}: {cached.name}")
                continue
            prob = E8.build(t, k, N, bc, nc=nc, nz=4 * nc)
            q0 = interp_to(q, nc) if q is not None else None
            r = C.cached_opt(out / f"{which}_{bc}_nc{nc}", lambda prob=prob, q0=q0: lbfgsb(prob, q0, max_fun=budget, rtol=1e-8), log, force)
            q = r["q"]


# ----------------------------------------------------------------------------- analysis helpers
def load_q(out, kind, nc, quick):
    """Return the nodal control used by the analysis ('a', 'b' cases or c-problems), or None."""
    if kind == "a":
        p = E3DIR() / f"refine_a_k{C.kappa_tag(CASE_A['kappa'])}_nc{nc}.npz"
        return np.load(p)["q"] if p.exists() else None
    if kind == "b":
        p = out / f"b_nc{nc}.npz"
        return np.load(p)["q"] if p.exists() else None
    return None


def end_fit(q, nc, c, side, ncell=3):
    """Linear LSQ fit of cell slopes on ``ncell`` inactive cells adjacent to the contact node ``c``.

    side = 'left': cells c-1, c-2, c-3 (contact set lies to the right); 'right': cells c, c+1, c+2.
    Position unit: cells, x = 0 at the contact node. Returns dict or None if there are not enough cells.
    """
    D = 5.0 / nc
    s = np.diff(q) / D
    cells = [c - 1 - i for i in range(ncell)] if side == "left" else [c + i for i in range(ncell)]
    if min(cells) < 0 or max(cells) > nc - 1:
        return None
    x = np.array([(j + 0.5) - c for j in cells])
    y = s[cells]
    b, a = np.polyfit(x, y, 1)
    x0 = -a / b if b != 0 else np.nan
    res = float(np.max(np.abs(np.polyval([b, a], x) - y)))
    return dict(cells=[int(j) for j in cells], slopes=[float(v) for v in y], a=float(a), b=float(b), x0=float(x0), fit_residual=res)


def contact_runs(q, M, m):
    out = []
    for bound, mask in (("M", q >= M - 1e-9), ("m", q <= m + 1e-9)):
        for (i0, i1) in E3.runs(mask):
            out.append((bound, i0, i1))
    return sorted(out, key=lambda r: r[1])


def solver_report(out, quick, log):
    """rho/rho0, stop reason and sup norm of the projected nodal gradient of the solutions used in part (a)/(b)."""
    N = 32 if quick else 64
    nest = (25, 50) if quick else NCS
    rep = []
    for kind, case in (("a", CASE_A), ("b", CASE_B)):
        for nc in nest:
            q = load_q(out, kind, nc, quick)
            if q is None:
                continue
            prob = E3.make_case(case, N, nc=nc, nz=4 * nc)
            _, grad, _ = prob.value_and_grad(q)
            from nematicon_oc.optim import _phi_direction
            res = _phi_direction(prob, q, grad)[1]
            row = dict(case=kind, nc=nc, rho_abs=2 * prob.cfg.kappa * res, pg_inf=C.proj_grad_norm(prob, q, grad))
            if kind == "b":
                j = json.loads((out / f"b_nc{nc}.json").read_text())
                row.update(rho_over_rho0_warm=j["rho"] / j["rho0"], stop=str(j["stop"]), grads=j["n_adjoint"])
            else:
                z = np.load(E3DIR() / f"refine_a_k{C.kappa_tag(CASE_A['kappa'])}_nc{nc}.npz")
                row.update(rho_over_rho0_warm=float(z["rho"] / z["rho0"]), stop="SPG-H1 (E3 refinement)", grads=int(z["n_grad"]))
            rep.append(row)
            log(f"E9 solution check case {kind} nc={nc}: rho (absolute) = {row['rho_abs']:.3e}, |projected nodal gradient|_inf = {row['pg_inf']:.3e}, rho/rho0 (vs warm start) = {row['rho_over_rho0_warm']:.2e}, "
                f"gradients {row['grads']}, stop: {row['stop']}")
    io.save_json(out / "solver_report.json", rep)
    return rep


def part_a(out, quick, log):
    rows, store = [], {}
    nest = (25, 50) if quick else NCS
    for kind, case in (("a", CASE_A), ("b", CASE_B)):
        for nc in nest:
            q = load_q(out, kind, nc, quick)
            if q is None:
                log(f"[part a] missing {kind} nc={nc}")
                continue
            N = 32 if quick else 64
            prob = E3.make_case(case, N, nc=nc, nz=4 * nc)
            D = 5.0 / nc
            for bound, i0, i1 in contact_runs(q, case["M"], case["m"]):
                for side, c in (("left", i0), ("right", i1)):
                    fit = end_fit(q, nc, c, side)
                    if fit is None:
                        rows.append(dict(case=kind, nc=nc, bound=bound, side=side, node=int(c), z=float(c * D), available=False))
                        log(f"E9(a) case {kind} nc={nc} {bound}-contact {side} end (node {c}, z={c * D:.3f}): fewer than 3 inactive cells before the Dirichlet end -> n/a")
                        continue
                    row = dict(case=kind, nc=nc, bound=bound, side=side, node=int(c), z=float(c * D), available=True, **fit, abs_a=abs(fit["a"]), max_abs_slope=float(np.abs(np.diff(q) / D).max()))
                    rows.append(row)
                    log(f"E9(a) case {kind} nc={nc} {bound}-contact {side} end (node {c}, z={c * D:.3f}): slopes {np.round(fit['slopes'], 4).tolist()} -> fit zero crossing x0={fit['x0']:+.3f} cells, "
                        f"|qdot| extrapolated at the contact node = {abs(fit['a']):.4e} (max|qdot| = {row['max_abs_slope']:.2f}; fit residual {fit['fit_residual']:.1e})")
            store[(kind, nc)] = q
    io.save_json(out / "part_a.json", rows)
    # tables
    tex = []
    for r in rows:
        if not r["available"]:
            tex.append([r["case"], f"${r['bound']}$", r["side"], f"${r['nc']}$", f"${r['z']:.3f}$", "--", "--", "--"])
        else:
            tex.append([r["case"], f"${r['bound']}$", r["side"], f"${r['nc']}$", f"${r['z']:.3f}$", f"${r['x0']:+.2f}$", io.sci(r["abs_a"], 2), f"${r['max_abs_slope']:.1f}$"])
    io.write_latex_table(io.TABLES / "e9_contacto_C1.tex",
                         ["case", "bound", "end", "$n_c$", "$z$ of contact node", "zero crossing (cells)", "$|\\dot q|$ extrapolated", "$\\max|\\dot q|$"], tex, align="lllrrrrr",
                         comment="E9(a): linear fit of the 3 cell slopes adjacent to each contact end (inactive side); zero crossing in cells relative to the contact node. Generated by exp_09_regularidad.py")
    # figure: q-dot near one end of each case
    import matplotlib.pyplot as plt
    pl.set_style()
    targets = [("a", "left", 0), ("b", "left", 1)]
    fig, axs = plt.subplots(1, 2, figsize=(pl.TEXTWIDTH_IN * 1.15, pl.TEXTWIDTH_IN * 0.5))
    for ax, (kind, side, idx) in zip(axs, targets):
        case = CASE_A if kind == "a" else CASE_B
        for i, nc in enumerate(nest):
            q = store.get((kind, nc))
            if q is None:
                continue
            D = 5.0 / nc
            runs_ = contact_runs(q, case["M"], case["m"])
            # choose: case a -> left end of the (single) M run; case b -> left end of the m run
            sel = [r for r in runs_ if (kind == "a") or r[0] == "m"]
            if not sel:
                continue
            c = sel[0][1]
            zc = c * D
            s = np.diff(q) / D
            zm = (np.arange(nc) + 0.5) * D
            m_ = np.abs(zm - zc) <= 0.5
            ax.plot(zm[m_] - zc, s[m_], marker=pl.MARKERS[i], markerfacecolor="none", ms=3.5, lw=0.9, color=pl.COLORS[i], ls=pl.LINESTYLES[i], label=rf"$n_c={nc}$")
            fit = end_fit(q, nc, c, "left")
            if fit:
                xx = np.linspace(-3.5, 0, 20)
                ax.plot(xx * D, fit["a"] + fit["b"] * xx, color=pl.COLORS[i], lw=0.5, ls=":")
        ax.axvline(0, color="0.5", lw=0.6)
        ax.set_xlabel(r"$z-z_c$ ($z_c$: first contact node)")
        ax.set_title(("case (a), contact with $M$" if kind == "a" else "case (b), contact with $m$"), fontsize=8)
    axs[0].set_ylabel(r"cell slope $\dot q$"); axs[0].legend(fontsize=6)
    fig.tight_layout()
    pl.save_fig(fig, "e9_qdot_contacto", io.FIGURES)
    return rows


def part_a_windows(out, quick, log):
    """Sensitivity of the zero crossing to the fit window (3, 4, 5, 6 inactive cells) and the resolution of the test (g*Delta/2, case (a))."""
    nest = (25, 50) if quick else NCS
    N = 32 if quick else 64
    res = {"windows": {}, "g_delta_half": []}
    for ncell in (3, 4, 5, 6):
        for kind, case in (("a", CASE_A), ("b", CASE_B)):
            for nc in nest:
                q = load_q(out, kind, nc, quick)
                if q is None:
                    continue
                runs_ = contact_runs(q, case["M"], case["m"])
                contact_nodes = set()
                for _, i0, i1 in runs_:
                    contact_nodes.update(range(i0, i1 + 1))
                xs, ends = [], []
                for bound, i0, i1 in runs_:
                    for side, c in (("left", i0), ("right", i1)):
                        nodes = range(c - ncell, c) if side == "left" else range(c + 1, c + ncell + 1)
                        if min(nodes) < 0 or max(nodes) > nc or any(n in contact_nodes for n in nodes):
                            continue
                        fit = end_fit(q, nc, c, side, ncell=ncell)
                        if fit is None:
                            continue
                        xs.append(fit["x0"])
                        ends.append(dict(bound=bound, side=side, node=int(c), x0=fit["x0"], abs_a=abs(fit["a"])))
                res["windows"][f"{ncell}|{kind}|{nc}"] = dict(window_cells=ncell, case=kind, nc=nc, n_ends=len(xs), max_abs_crossing=float(np.max(np.abs(xs))) if xs else None, ends=ends)
                log(f"E9(a) windows: {ncell} cells, case {kind}, nc={nc}: {len(xs)} ends enter, max |zero crossing| = {np.max(np.abs(xs)) if xs else float('nan'):.3f} cells")
    for nc in nest:
        q = load_q(out, "a", nc, quick)
        if q is None:
            continue
        prob = E3.make_case(CASE_A, N, nc=nc, nz=4 * nc)
        D = prob.mesh.Delta
        g = prob.adjoint_G(q)[:: 2 * prob.mesh.r] / prob.cfg.kappa
        for bound, i0, i1 in contact_runs(q, CASE_A["M"], CASE_A["m"]):
            for side, c, nb in (("left", i0, i0 - 1), ("right", i1, i1 + 1)):
                res["g_delta_half"].append(dict(case="a", nc=nc, side=side, contact_node=int(c), neighbour_node=int(nb), g=float(g[nb]), Delta=D, g_delta_over_2=float(abs(g[nb]) * D / 2)))
                log(f"E9(a) test sensitivity, case a nc={nc} {side} end: g at the neighbouring inactive node {nb} = {g[nb]:.2f}; g*Delta/2 = {abs(g[nb]) * D / 2:.3f} (units of qdot)")
    io.save_json(out / "part_a_ventanas.json", res)
    return res


def part_b(out, quick, log):
    rows = []
    nest = (25, 50) if quick else NCS
    N = 32 if quick else 64
    for nc in nest:
        q = load_q(out, "b", nc, quick)
        if q is None:
            continue
        prob = E3.make_case(CASE_B, N, nc=nc, nz=4 * nc)
        D = prob.mesh.Delta
        G = prob.adjoint_G(q)
        kap = prob.cfg.kappa
        runs_ = contact_runs(q, CASE_B["M"], CASE_B["m"])
        # interior inactive interval: between the end of the first run and the start of the next run (different or same bound)
        if len(runs_) < 2:
            continue
        a, b = runs_[0][2], runs_[1][1]
        ci = cell_integrals(G, nc, prob.mesh.r, prob.mesh.H) / kap
        ciabs = cell_integrals(np.abs(G), nc, prob.mesh.r, prob.mesh.H) / kap
        g = G[:: 2 * prob.mesh.r] / kap
        row = dict(nc=nc, Delta=D, z0=float(a * D), z1=float(b * D), int_g=float(ci[a:b].sum()), int_abs_g=float(ciabs[a:b].sum()), g_left=float(g[a]), g_right=float(g[b]),
                   bound_left=float(D * abs(g[a])), bound_right=float(D * abs(g[b])), bound_sum=float(D * (abs(g[a]) + abs(g[b]))))
        rows.append(row)
        log(f"E9(b) nc={nc}: interval [{row['z0']:.3f},{row['z1']:.3f}] ({runs_[0][0]} -> {runs_[1][0]}): int g = {row['int_g']:+.4e}, int|g| = {row['int_abs_g']:.4e}, "
            f"g at the ends {row['g_left']:+.3f}/{row['g_right']:+.3f}, resolution bound Delta*(|g_l|+|g_r|) = {row['bound_sum']:.4e}  (ratio |int g|/bound = {abs(row['int_g']) / row['bound_sum']:.3f})")
    io.save_json(out / "part_b.json", rows)
    tex = [[f"${r['nc']}$", f"$[{r['z0']:.2f},{r['z1']:.2f}]$", f"${r['int_g']:+.4f}$", f"${r['int_abs_g']:.3f}$", f"${r['bound_sum']:.3f}$", f"${abs(r['int_g']) / r['bound_sum']:.2f}$"] for r in rows]
    io.write_latex_table(io.TABLES / "e9_int_g.tex", ["$n_c$", "inactive interval", "$\\int g\\,dz$", "$\\int|g|\\,dz$", "bound $\\Delta(|g_{\\rm l}|+|g_{\\rm r}|)$", "$|\\int g|/$bound"], tex, align="rlrrrr",
                         comment="E9(b): integral of g over the interior inactive interval of case (b) (Simpson per cell, same quadrature as the load). Generated by exp_09_regularidad.py")
    return rows


def part_c(out, quick, log):
    rows = []
    nest = (25, 50) if quick else NCS
    N = 32 if quick else 64
    for t, k, which in (("e1", 1e-3, "c1"), ("e2a", 1e-2, "c2")):
        for bc in ("free", "fixed"):
            for nc in nest:
                if not quick and nc == 100 and bc == "free":
                    p = E8DIR() / f"solve_{E8.cid(t, k)}"
                    z = np.load(p.with_suffix(".npz")); q = z["q_" + json.loads(p.with_suffix(".json").read_text())["best"]]
                elif not quick and nc != 100 and bc == "free" and (E8DIR() / f"refine_{E8.cid(t, k)}_nc{nc}.npz").exists():
                    q = np.load(E8DIR() / f"refine_{E8.cid(t, k)}_nc{nc}.npz")["q"]
                elif not quick and nc == 100 and bc == "fixed":
                    p = (io.RESULTS / "exp_01_gemelo" / "solve_N64_k1e-03") if t == "e1" else (io.RESULTS / "exp_02_kappa" / f"solve_a_{C.kappa_tag(k)}")
                    z = np.load(p.with_suffix(".npz")); q = z["q_" + json.loads(p.with_suffix(".json").read_text())["best"]]
                else:
                    pth = out / f"{which}_{bc}_nc{nc}.npz"
                    if not pth.exists():
                        log(f"[part c] missing {pth.name}")
                        continue
                    q = np.load(pth)["q"]
                D = 5.0 / nc
                s = np.diff(q) / D
                cells = [nc - 5, nc - 4, nc - 3, nc - 2]  # the 4 cells before the last one (last cell: nc-1)
                x = np.array([(j + 0.5) - nc for j in cells])  # position relative to z = zeta, in cells
                lin = np.polyval(np.polyfit(x, s[cells], 1), 0.0)
                quad = np.polyval(np.polyfit(x, s[cells], 2), 0.0)
                row = dict(problem=t, kappa=k, bc=bc, nc=nc, Delta=D, qdot_lin=float(lin), qdot_quad=float(quad), last_cell_slope=float(s[-1]), max_abs_slope=float(np.abs(s).max()),
                           slopes_used=[float(v) for v in s[cells]], q_zeta=float(q[-1]))
                rows.append(row)
                log(f"E9(c) {t} kappa={k:g} {bc:5s} nc={nc}: qdot(zeta) extrapolated from cells {cells}: linear {lin:+.4e}, quadratic {quad:+.4e} (last-cell slope {s[-1]:+.4e}; max|qdot|={row['max_abs_slope']:.3f}; q(zeta)={q[-1]:.4f})")
    io.save_json(out / "part_c.json", rows)
    tex = []
    for t, k in (("e1", 1e-3), ("e2a", 1e-2)):
        for nc in nest:
            fr = [r for r in rows if r["problem"] == t and r["nc"] == nc and r["bc"] == "free"]
            fx = [r for r in rows if r["problem"] == t and r["nc"] == nc and r["bc"] == "fixed"]
            if not fr or not fx:
                continue
            fr, fx = fr[0], fx[0]
            tex.append([{"e1": "twin", "e2a": "target (a)"}[t], io.sci(k, 0), f"${nc}$", io.sci(fr["qdot_lin"], 2), io.sci(fr["qdot_quad"], 2), f"${fr['max_abs_slope']:.2f}$",
                        io.sci(fx["qdot_lin"], 2), io.sci(fx["qdot_quad"], 2), f"${fx['max_abs_slope']:.2f}$"])
    io.write_latex_table(io.TABLES / "e9_extremo_libre.tex",
                         ["problem", "$\\kappa$", "$n_c$", "free: lin.", "free: quad.", "free: $\\max|\\dot q|$", "fixed: lin.", "fixed: quad.", "fixed: $\\max|\\dot q|$"], tex, align="llrrrrrrr",
                         comment="E9(c): qdot(zeta) extrapolated from the 4 cell slopes before the last cell (linear / quadratic), free end vs fixed end of the same problem. Generated by exp_09_regularidad.py")
    return rows


def main(quick=False, stage="all", force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    f, log = C.open_log(out, append=(stage != "all"))
    log(f"=== E9 stage={stage} quick={quick} ===")
    if stage in ("solve_b", "all"):
        solve_b(out, quick, log, force)
    if stage in ("solve_c1", "all"):
        solve_c(out, "c1", quick, log, force)
    if stage in ("solve_c2", "all"):
        solve_c(out, "c2", quick, log, force)
    if stage in ("assemble", "all"):
        solver_report(out, quick, log)
        part_a(out, quick, log)
        part_a_windows(out, quick, log)
        part_b(out, quick, log)
        part_c(out, quick, log)
        io.save_params(out, dict(experiment=NAME, quick=quick, N=64, nz="4 nc", ncs=NCS, case_a=CASE_A, case_b=CASE_B, solver_b="lbfgsb warm-started from the previous mesh (rtol 1e-9, budget 800)",
                                 solver_c="lbfgsb warm-started (rtol 1e-8, budget 400) unless an E8/E1/E2 solution is reused", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.stage, a.force)
