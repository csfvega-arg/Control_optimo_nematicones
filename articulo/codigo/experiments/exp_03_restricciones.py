"""E3 -- Active constraints: contact sets, multiplier, regularity of q, optimality of g.

bc fixed (q(0) = q(zeta) = 5), box [4, 8] (or narrower, see below), N = 128 for the display cases.
  (a) u1 = u[q == 9](zeta)  (upper bound active);  (b) both bounds active (candidates are explored at N=64).
Stages: explore (N=64, SPG) -> solve_a / solve_b (N=128, production protocol) -> refine (nc = 100, 200, 400 at N=64,
SPG) -> assemble (tables, figures).

  python experiments/exp_03_restricciones.py --stage {explore,solve_a,solve_b,refine,assemble,all} [--quick]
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
from nematicon_oc.gradient import ControlProblem, cell_integrals
from nematicon_oc.grid import make_grid
from nematicon_oc.obstacle import phi_step
from nematicon_oc.optim import _phi_direction, lbfgsb, spg_H1
from nematicon_oc.problems import make_target, nodal, q_ref_E1, q_sine, vortex_beam

NAME = "exp_03_restricciones"
ACT_TOL = 1e-9


# ------------------------------------------------------------------ case definitions
def make_case(case: dict, N: int, nc: int = 100, nz: int | None = None):
    """``case``: dict(kind='const9'|'osc'|'narrow', kappa, A?, m, M)."""
    nz = 4 * nc if nz is None else nz
    cfg = Config(N=N, nz=nz, nc=nc, kappa=case["kappa"], bc="fixed", m=case["m"], M=case["M"])
    grid = make_grid(N, cfg.R)
    u0 = vortex_beam(grid)
    if case["kind"] == "const9":
        qt = np.full(nc + 1, 9.0)
    elif case["kind"] == "osc":
        qt = nodal(lambda z: q_sine(z, cfg.zeta, amp=case["A"]), cfg)
    elif case["kind"] == "narrow2":  # q_ref with doubled excursion (5 + 2 (q_ref - 5)): both lobes leave the narrow box
        qt = 5.0 + 2.0 * (nodal(q_ref_E1, cfg) - 5.0)
    else:
        qt = nodal(q_ref_E1, cfg)
    u1 = make_target(cfg, grid, u0, qt)
    return ControlProblem(cfg, u0, u1, grid=grid)


def runs(mask):
    """Maximal runs of True: list of (first, last) indices."""
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            out.append((i, j))
            i = j + 1
        else:
            i += 1
    return out


def analyse(prob: ControlProblem, q: np.ndarray) -> dict:
    """Contact sets, multiplier, g, slopes and interior integrals of g for the control ``q``."""
    cfg, mesh = prob.cfg, prob.mesh
    nc, D = cfg.nc, mesh.Delta
    J, grad, (tr, rg) = prob.value_and_grad(q)
    G = prob.adjoint_G(q)
    g = G[:: 2 * mesh.r] / cfg.kappa  # g = G/kappa at the control nodes
    lam = -grad / (2 * cfg.kappa)  # multiplier of the QP (= b/kappa - K q)
    lam_dens = lam / D  # approx g + qddot
    up = q >= cfg.M - ACT_TOL
    lo = q <= cfg.m + ACT_TOL
    slopes = np.diff(q) / D  # on cells
    Zc = mesh.Z
    cell_int = cell_integrals(G, nc, mesh.r, mesh.H) / cfg.kappa  # int of g over each cell
    contacts = []
    for bound, mask, sign in (("M", up, +1), ("m", lo, -1)):
        for (i0, i1) in runs(mask):
            left = abs(slopes[i0 - 1]) if i0 >= 1 else np.nan
            right = abs(slopes[i1]) if i1 < nc else np.nan
            gc = g[i0:i1 + 1]
            lc = lam[i0:i1 + 1]
            contacts.append(dict(bound=bound, i0=int(i0), i1=int(i1), z0=float(Zc[i0]), z1=float(Zc[i1]),
                                 length=float(Zc[i1] - Zc[i0]), slope_left=float(left), slope_right=float(right),
                                 g_min=float(gc.min()), g_max=float(gc.max()), lam_min=float(lc.min()), lam_max=float(lc.max()),
                                 sign_ok=bool(np.all(sign * lc >= -1e-8 * max(1, np.abs(lam).max())))))
    contacts.sort(key=lambda c: c["i0"])
    inact = ~(up | lo)
    inact[[0, nc]] = False
    g_inact_max = float(np.abs(g[inact]).max()) if inact.any() else float("nan")
    for c in contacts:  # theory: |qdot| just outside the contact set <= ||g||_inf(inactive) * Delta (qddot = -g there)
        c["slope_bound"] = g_inact_max * D
        c["ratio_left"] = c["slope_left"] / c["slope_bound"]
        c["ratio_right"] = c["slope_right"] / c["slope_bound"]
    # interior inactive intervals: between consecutive contact runs
    interior = []
    for c1, c2 in zip(contacts[:-1], contacts[1:]):
        a, b = c1["i1"], c2["i0"]
        if b > a:
            interior.append(dict(z0=float(Zc[a]), z1=float(Zc[b]), int_g=float(cell_int[a:b].sum()), bounds=c1["bound"] + c2["bound"],
                                 int_abs_g=float(np.abs(cell_int[a:b]).sum())))
    # Phi fixed-point check: number of PDAS iterations of the projection at q
    _, res, s = _phi_direction(prob, q, grad)
    from nematicon_oc.obstacle import project_H1
    p, info = project_H1(q - s / (2 * cfg.kappa), D, cfg.m, cfg.M, bc=cfg.bc)
    return dict(J=J, T=tr, reg=rg, rho=2 * cfg.kappa * res, res_K=res, n_up=int(up.sum()), n_lo=int(lo.sum()),
                meas_up=float(up.sum() * D), meas_lo=float(lo.sum() * D), contacts=contacts, interior=interior,
                pdas_iterations_at_q=int(info.iterations), q=q, g=g, lam_dens=lam_dens, slopes=slopes,
                lam_sign_violation=float(max(0.0, np.max(-lam[up]) if up.any() else 0.0, np.max(lam[lo]) if lo.any() else 0.0)),
                max_abs_slope=float(np.abs(slopes).max()), g_inact_max=g_inact_max)


# ------------------------------------------------------------------ stages
CANDIDATES_A = [dict(kind="const9", kappa=k, m=4.0, M=8.0) for k in (1e-3, 1e-2, 1e-4, 3e-2, 1e-1, 3e-1, 1.0)]
CANDIDATES_B = [dict(kind="osc", A=A, kappa=1e-3, m=4.0, M=8.0) for A in (3.0, 4.0)] + \
               [dict(kind="narrow", kappa=k, m=4.5, M=5.5) for k in (1e-3, 1e-2, 1e-1)] + \
               [dict(kind="narrow", kappa=1e-3, m=4.7, M=5.3), dict(kind="narrow", kappa=1e-3, m=4.8, M=5.2)] + \
               [dict(kind="narrow2", kappa=k, m=4.5, M=5.5) for k in (1e-3, 1e-2)] + \
               [dict(kind="narrow", kappa=1e-4, m=4.7, M=5.3), dict(kind="narrow", kappa=1e-4, m=4.8, M=5.2), dict(kind="narrow", kappa=3e-4, m=4.7, M=5.3)] + \
               [dict(kind="osc", A=A, kappa=k, m=4.0, M=8.0) for k in (1e-2, 1e-1) for A in (3.0, 4.0)]
# A = 5 is excluded a priori: q_osc(3 zeta/4) = 0 makes (-nu Lap + q) singular for the zero mode.


def label(c):
    return f"{c['kind']}" + (f"_A{c['A']:g}" if "A" in c else "") + f"_k{c['kappa']:g}_m{c['m']:g}_M{c['M']:g}"


def is_clear(group, runs, n_up, n_lo, nc):
    """A candidate is 'clear' when the required contact sets have measure > 0 (>= 5 nodes) and the contact runs are resolved:
    group a: layers >= 3 cells (from the Dirichlet ends); group b (two bounds, harder): >= 2 cells from the ends and >= 3 cells between runs."""
    k = 3 if group == "a" else 2
    cts = sorted(runs, key=lambda r: r[1])
    i0 = [round(r[1] / (5.0 / nc)) for r in cts]
    i1 = [round(r[2] / (5.0 / nc)) for r in cts]
    resolved = bool(cts) and all(a >= k and b <= nc - k for a, b in zip(i0, i1)) and all(i0[j + 1] - i1[j] >= 3 for j in range(len(cts) - 1))
    need = (n_up >= 5) if group == "a" else (n_up >= 5 and n_lo >= 5)
    return bool(resolved and need), bool(resolved)


def explore(out, quick, log, groups=("a", "b")):
    """Explore the candidates (N=64, SPG); each group is written to ``exploracion_<g>.json``; ``choose`` merges them."""
    N, budget = (32, 150) if quick else (64, 250)
    for group in groups:
        cands = CANDIDATES_A if group == "a" else CANDIDATES_B
        if quick:  # quick mode: only the candidates that win in the full exploration
            cands = [c for c in cands if (c["kind"] == "const9" and c["kappa"] == 3e-2) or (c["kind"] == "narrow" and c["kappa"] == 1e-4 and c["m"] == 4.7)]
        pf = out / f"exploracion_{group}.json"
        res = json.loads(pf.read_text()) if pf.exists() else {}
        for c in cands:
            if label(c) in res:  # already explored (same N, budget); re-evaluate the clear flag with the current rule
                v = res[label(c)]
                v["clear"], v["resolved"] = is_clear(group, v["runs"], v["n_up"], v["n_lo"], 100)
                if v["clear"]:
                    break
                continue
            prob = make_case(c, N)
            # group a: SPG-H1 (converges); group b: L-BFGS-B (SPG-H1 stalls with active constraints, see the log / notes)
            r = spg_H1(prob, None, max_iter=budget - 1, rtol=1e-6) if group == "a" else lbfgsb(prob, None, max_fun=budget, rtol=1e-6)
            a = analyse(prob, r.q)
            runs_ = [(x["bound"], x["z0"], x["z1"]) for x in a["contacts"]]
            ok, resolved = is_clear(group, runs_, a["n_up"], a["n_lo"], prob.cfg.nc)
            res[label(c)] = dict(case=c, group=group, n_up=a["n_up"], n_lo=a["n_lo"], J=r.J, rho_over_rho0=r.rho / r.history["rho"][0],
                                 n_grad=r.counters["adjoint"], clear=bool(ok), resolved=resolved, N=N, budget=budget,
                                 runs=[(x["bound"], x["z0"], x["z1"]) for x in a["contacts"]])
            log(f"explore [{group}] {label(c)}: N={N} {'SPG-H1' if group == 'a' else 'L-BFGS-B'} budget {budget}: nodes at M: {a['n_up']}, at m: {a['n_lo']}, "
                f"J={r.J:.4e}, rho/rho0={r.rho / r.history['rho'][0]:.1e}, contact runs: "
                f"{[(x['bound'], round(x['z0'], 2), round(x['z1'], 2)) for x in a['contacts']]} -> measure>0 and layers resolved (>=3 cells): {ok}")
            io.save_json(out / f"exploracion_{group}.json", res)
            if ok and group == "a":
                break  # first resolved candidate found (list ordered by preference)
            if ok and group == "b":
                break
    choose(out, log)


def choose(out, log):
    chosen, allres = {}, {}
    for group in ("a", "b"):
        p = out / f"exploracion_{group}.json"
        if not p.exists():
            chosen[group] = None
            continue
        res = json.loads(p.read_text())
        allres[group] = res
        chosen[group] = next((v["case"] for v in res.values() if v["clear"]), None)
    io.save_json(out / "exploracion.json", dict(candidates=allres, chosen=chosen))
    log(f"explore: chosen cases: {chosen}")
    return chosen


def chosen_case(out, group):
    d = json.loads((out / "exploracion.json").read_text())
    c = d["chosen"][group]
    if c is None:
        raise SystemExit(f"no clear candidate for group {group}; see exploracion.json")
    return c


def solve(out, group, quick, log, force=False):
    c = chosen_case(out, group)
    N = 32 if quick else 128
    prob = make_case(c, N)
    d = C.cached_production(out / f"solve_{group}_N{N}", prob, 60 if quick else 800, 1e-6, log, force=force)
    return prob, d


def refine_cases(out):
    """Case (a) as chosen plus the same target with kappa = 1e-2 (thicker boundary layers)."""
    c = chosen_case(out, "a")
    c2 = dict(c, kappa=1e-2)
    return [c] if abs(c["kappa"] - 1e-2) < 1e-15 else [c, c2]


def refine(out, quick, log, force=False):
    N = 32 if quick else 64
    budget = 60 if quick else 300
    meshes = ((25, 100), (50, 200)) if quick else ((100, 400), (200, 800), (400, 1600))
    for c in refine_cases(out):
        for nc, nz in meshes:
            base = out / f"refine_a_k{C.kappa_tag(c['kappa'])}_nc{nc}"
            if base.with_suffix(".npz").exists() and not force:
                log(f"[cache] {base.name}")
                continue
            prob = make_case(c, N, nc=nc, nz=nz)
            r = spg_H1(prob, None, max_iter=budget - 1, rtol=1e-6)
            np.savez(base.with_suffix(".npz"), q=r.q, J=r.J, rho=r.rho, rho0=r.history["rho"][0], n_grad=r.counters["adjoint"])
            log(f"refine a kappa={c['kappa']:g} nc={nc} nz={nz} N={N}: SPG J={r.J:.6e} rho/rho0={r.rho / r.history['rho'][0]:.1e} grads={r.counters['adjoint']} time={r.time:.0f}s")


def case_figure(a, cfg, fname, Zc):
    import matplotlib.pyplot as plt
    pl.set_style()
    fig, axs = plt.subplots(2, 2, figsize=(pl.TEXTWIDTH_IN, pl.TEXTWIDTH_IN * 0.8), sharex=True)
    zm = 0.5 * (Zc[1:] + Zc[:-1])
    axs[0, 0].plot(Zc, a["q"], **pl.style(0)); axs[0, 0].axhline(cfg.M, color="0.4", ls=":", lw=0.7); axs[0, 0].axhline(cfg.m, color="0.4", ls=":", lw=0.7)
    axs[0, 0].set_ylabel(r"$q(z)$")
    axs[0, 1].plot(zm, a["slopes"], **pl.style(1)); axs[0, 1].set_ylabel(r"$\dot q(z)$")
    axs[1, 0].plot(Zc[1:-1], a["lam_dens"][1:-1], **pl.style(2)); axs[1, 0].set_ylabel(r"$\vartheta/\Delta$")
    axs[1, 1].plot(Zc, a["g"], **pl.style(3)); axs[1, 1].set_ylabel(r"$g=G/\kappa$")
    for ax in axs[1]:
        ax.set_xlabel(r"$z$")
    for ax in axs.ravel():
        for c in a["contacts"]:
            ax.axvspan(c["z0"], c["z1"], color="0.88", zorder=0, lw=0)
    fig.tight_layout()
    pl.save_fig(fig, fname, io.FIGURES)


def assemble(out, quick, log):
    N = 32 if quick else 128
    rep, tex_rows = {}, []
    for group in ("a", "b"):
        try:
            c = chosen_case(out, group)
        except SystemExit:
            continue
        base = out / f"solve_{group}_N{N}"
        if not base.with_suffix(".json").exists():
            log(f"[assemble] missing {base.name}")
            continue
        prob = make_case(c, N)
        d = C.cached_production(base, prob, 0, 0, log)
        a = analyse(prob, d["q"])
        rep[group] = {k: v for k, v in a.items() if k not in ("q", "g", "lam_dens", "slopes")}
        rep[group].update(case=c, best=d["best"], solver_diff_inf=d["diff_inf"], solver_diff_K=d["diff_K"])
        np.savez(out / f"analysis_{group}.npz", q=a["q"], g=a["g"], lam_dens=a["lam_dens"], slopes=a["slopes"])
        log(f"E3 case {group} {label(c)} (N={N}): J={a['J']:.5e} T={a['T']:.4e} rho={a['rho']:.2e}; nodes at M/m: {a['n_up']}/{a['n_lo']}; "
            f"lambda sign violation {a['lam_sign_violation']:.2e}; PDAS its at q: {a['pdas_iterations_at_q']}; solvers differ by {d['diff_inf']:.2e} (inf)")
        for ct in a["contacts"]:
            log(f"   contact at {ct['bound']}: z in [{ct['z0']:.3f}, {ct['z1']:.3f}] (len {ct['length']:.3f}); |qdot| outside: left {ct['slope_left']:.3e}, "
                f"right {ct['slope_right']:.3e}; |qdot|/(max|g_inactive| Delta) = {ct['ratio_left']:.3f} / {ct['ratio_right']:.3f}; g in [{ct['g_min']:.3e}, {ct['g_max']:.3e}]; lambda in [{ct['lam_min']:.3e}, {ct['lam_max']:.3e}]; sign ok: {ct['sign_ok']}")
            tex_rows.append([group, f"${ct['bound']}$", f"$[{ct['z0']:.2f},{ct['z1']:.2f}]$", io.sci(ct["slope_left"], 1), io.sci(ct["slope_right"], 1),
                             "$\\geq 0$" if ct["bound"] == "M" else "$\\leq 0$", f"$[{io.sci_plain(ct['g_min'])},\\,{io.sci_plain(ct['g_max'])}]$",
                             "yes" if ct["sign_ok"] else "no"])
        for it in a["interior"]:
            log(f"   interior inactive interval [{it['z0']:.3f}, {it['z1']:.3f}] (between {it['bounds']}): int g = {it['int_g']:.3e} (int |g| over cells {it['int_abs_g']:.3e})")
        case_figure(a, prob.cfg, f"e3_case_{group}", prob.mesh.Z)
    io.write_latex_table(io.TABLES / "e3_contact.tex",
                         ["case", "bound", "contact interval", "$|\\dot q|$ left", "$|\\dot q|$ right", "expected sign of $g$", "$g$ range on contact", "multiplier sign ok"],
                         tex_rows, align="lllrrlll",
                         comment=f"E3: contact sets of the computed optimum; |qdot| = one-cell slope just outside the contact interval; N={N}. Generated by exp_03_restricciones.py")
    rows_int = []
    for group in rep:
        for it in rep[group]["interior"]:
            rows_int.append([group, f"${it['bounds'][0]}\\to {it['bounds'][1]}$", f"$[{it['z0']:.2f},{it['z1']:.2f}]$", io.sci(it["int_g"], 2), io.sci(it["int_abs_g"], 2)])
    if rows_int:
        io.write_latex_table(io.TABLES / "e3_interior_integral.tex",
                             ["case", "contacts", "inactive interval", "$\\int g\\,dz$", "$\\int |g|\\,dz$"], rows_int, align="llrrr",
                             comment="E3: integral of g over the inactive interior intervals (Theorem: zero). Generated by exp_03_restricciones.py")
    # refinement of case (a)
    ref_rep, rows_ref = [], []
    try:
        rcs = refine_cases(out)
    except SystemExit:
        rcs = []
    Nr = 32 if quick else 64
    meshes = ((25, 100), (50, 200)) if quick else ((100, 400), (200, 800), (400, 1600))
    for ca in rcs:
        for nc, nz in meshes:
            p = out / f"refine_a_k{C.kappa_tag(ca['kappa'])}_nc{nc}.npz"
            if not p.exists():
                continue
            z = np.load(p)
            prob = make_case(ca, Nr, nc=nc, nz=nz)
            a = analyse(prob, z["q"])
            ct = [c for c in a["contacts"] if c["bound"] == "M"]
            if not ct:
                continue
            c0 = ct[0]
            ref_rep.append(dict(kappa=ca["kappa"], nc=nc, Delta=5.0 / nc, slope_left=c0["slope_left"], slope_right=c0["slope_right"], bound=c0["slope_bound"], z0=c0["z0"], z1=c0["z1"],
                                max_abs_slope=a["max_abs_slope"], interior=a["interior"], J=float(z["J"]), rho_rel=float(z["rho"] / z["rho0"])))
            log(f"refine a kappa={ca['kappa']:g} nc={nc}: contact [{c0['z0']:.3f},{c0['z1']:.3f}] |qdot| outside left {c0['slope_left']:.3e} right {c0['slope_right']:.3e} (bound ||g||_inf,inactive*Delta = {c0['slope_bound']:.3e}) "
                f"(max|qdot|={a['max_abs_slope']:.3f}); J={float(z['J']):.6e}; rho/rho0 {float(z['rho'] / z['rho0']):.1e}")
            rows_ref.append([io.sci(ca["kappa"], 0), f"${nc}$", f"${5.0 / nc:.4f}$", f"$[{c0['z0']:.3f},{c0['z1']:.3f}]$", io.sci(c0["slope_left"], 2), io.sci(c0["slope_right"], 2), io.sci(c0["slope_bound"], 2),
                             io.sci(float(z["J"]), 5), io.sci(float(z["rho"] / z["rho0"]), 1)])
    io.write_latex_table(io.TABLES / "e3_refinement.tex",
                         ["$\\kappa$", "$n_c$", "$\\Delta$", "contact interval", "$|\\dot q|$ left", "$|\\dot q|$ right", "bound $\\|g\\|_{\\infty}\\Delta$", "$J_h$", "$\\rho/\\rho_0$"], rows_ref,
                         align="rrlrrrrrr", comment=f"E3 case (a): one-cell slopes at the contact boundary vs mesh (N={Nr}, SPG-H1). Generated by exp_03_restricciones.py")
    io.save_json(out / "summary.json", dict(cases=rep, refinement=ref_rep))


def main(quick=False, stage="all", force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    f, log = C.open_log(out, append=(stage != "all"))
    log(f"=== E3 stage={stage} quick={quick} ===")
    stages = ["explore", "solve_a", "solve_b", "refine", "assemble"] if stage == "all" else [stage]
    for s in stages:
        if s in ("explore", "explore_a", "explore_b"):
            groups = ("a", "b") if s == "explore" else (s[-1],)
            explore(out, quick, log, groups) if (force or not (out / "exploracion.json").exists() or s != "explore") else None
        elif s == "choose":
            choose(out, log)
        elif s in ("solve_a", "solve_b"):
            solve(out, s[-1], quick, log, force)
        elif s == "refine":
            refine(out, quick, log, force)
        elif s == "assemble":
            assemble(out, quick, log)
            io.save_params(out, dict(experiment=NAME, quick=quick, N_display=128, N_explore_refine=64, bc="fixed", start="q=5",
                                     production="spg_H1+lbfgsb, budget 800, rtol 1e-6", refinement="SPG-H1 N=64 budget 300, nc=100,200,400 (nz=4nc)",
                                     exploration="N=64 SPG budget 250", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.stage, a.force)
