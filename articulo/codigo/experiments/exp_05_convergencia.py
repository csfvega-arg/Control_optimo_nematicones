"""E5 -- Convergence studies.

 (i)   state vs N (vortex and the Gaussian beam of E4), reference N = 256;
 (ii)  gradient consistency vs nz (adjoint vs Richardson-extrapolated finite differences of J_h), nc = 25;
 (iii) optimal control and J* of the E1 problem (kappa = 1e-3, bc fixed) for 7 (N, nz, nc) triples against the finest run;
 (iv)  box size R in {20, 30, 40} with the same dx (N = 64, 96, 128);
 (v)   mesh independence: gradients needed to reach rho <= 1e-3 rho_0 vs nc (problem E2(b), kappa = 1e-2, nz = 800, N = 64).

  python experiments/exp_05_convergencia.py --part {i,ii,iii,iv,v,all} [--cfg k] [--quick]   (iii/iv/v accept --cfg/--item for parallel runs)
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
from nematicon_oc.diagnostics import rel_l2_diff
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.optim import fbsm_armijo, lbfgsb, pg_L2_armijo, spg_H1
from nematicon_oc.problems import gaussian_beam, make_target, nodal, q_ref_E1, vortex_beam

NAME = "exp_05_convergencia"
CONFIGS = [(64, 400, 100), (128, 400, 100), (64, 800, 100), (64, 800, 200), (64, 400, 50), (64, 200, 50), (64, 100, 25)]
REF_CFG = 3  # (64, 800, 200): finest nc
BOXES = [(20.0, 64), (30.0, 96), (40.0, 128)]
NCS = (25, 50, 100, 200)
V_METHODS = {
    "fbsm_armijo": lambda P, b: fbsm_armijo(P, None, max_iter=b - 1, rtol=1e-3, warm_start=True),
    "spg_H1": lambda P, b: spg_H1(P, None, max_iter=b - 1, rtol=1e-3),
    "lbfgsb": lambda P, b: lbfgsb(P, None, max_fun=b, rtol=1e-3),
    "pg_L2": lambda P, b: pg_L2_armijo(P, None, max_iter=b - 1, rtol=1e-3),
}


def e4_selection():
    p = io.RESULTS / "exp_04_fisico" / "seleccion.json"
    if p.exists():
        return json.loads(p.read_text())
    return dict(nu=200.0, a=6.0, reason="E4 selection not available: default")


# ---------------------------------------------------------------- (i)
def part_i(out, quick, log):
    Ns = (32, 64, 128) if quick else (32, 64, 128, 256)
    sel = e4_selection()
    res = {}
    for label, nu, ufun in (("vortex", 200.0, vortex_beam), ("gaussian", sel["nu"], lambda g: gaussian_beam(g, sel["a"], 3.0))):
        sols = {}
        for N in Ns:
            cfg = Config(N=N, nu=nu, nz=400, nc=100, kappa=0.0)
            g = make_grid(N, cfg.R)
            P = ControlProblem(cfg, ufun(g), ufun(g), grid=g)
            sols[N] = (g, P.solve_state(nodal(q_ref_E1, cfg), store=False))
        gr, ur = sols[Ns[-1]]
        res[label] = {str(N): rel_l2_diff(*sols[N], gr, ur) for N in Ns[:-1]}
        log(f"E5(i) {label} (nu={nu:g}): rel L2 diff of u(zeta) vs N={Ns[-1]}: " + ", ".join(f"N={N}: {res[label][str(N)]:.3e}" for N in Ns[:-1]))
    io.save_json(out / "part_i.json", dict(res=res, selection=sel, Ns=Ns))
    return res


# ---------------------------------------------------------------- (ii)
def part_ii(out, quick, log):
    N, nc = 64, 25
    nzs = (100, 200, 400) if quick else (100, 200, 400, 800)
    rows = []
    for nz in nzs:
        cfg = Config(N=N, nz=nz, nc=nc, kappa=0.0, bc="fixed")
        g = make_grid(N, cfg.R)
        u0 = vortex_beam(g)
        u1 = make_target(cfg, g, u0, nodal(q_ref_E1, cfg))
        P = ControlProblem(cfg, u0, u1, grid=g)
        s = np.linspace(0, 1, nc + 1)
        q = 5.0 + 0.8 * np.sin(2 * np.pi * s)
        d = np.sin(np.pi * s) * (1 + s)
        _, gr, _ = P.value_and_grad(q)
        ad = float(gr @ d)
        fd = lambda e: (P.value(q + e * d, store=False) - P.value(q - e * d, store=False)) / (2 * e)
        f1, f2 = fd(1e-3), fd(2e-3)
        rich = (4 * f1 - f2) / 3.0
        rows.append(dict(nz=nz, h=5.0 / nz, adjoint=ad, fd_rich=rich, rel_err=abs(ad - rich) / abs(rich), fd_plain_relchange=abs(f1 - rich) / abs(rich)))
        log(f"E5(ii) nz={nz}: adjoint {ad:+.12f}, FD-Richardson {rich:+.12f}: relative error {rows[-1]['rel_err']:.3e} (plain FD eps=1e-3 differs from Richardson by {rows[-1]['fd_plain_relchange']:.1e})")
    for i in range(1, len(rows)):
        rows[i]["order"] = float(np.log2(rows[i - 1]["rel_err"] / rows[i]["rel_err"]))
    log("E5(ii) observed orders: " + ", ".join(f"{r.get('order', float('nan')):.2f}" for r in rows[1:]))
    io.save_json(out / "part_ii.json", rows)
    return rows


# ---------------------------------------------------------------- (iii)
def run_iii(out, idx, quick, log, force=False):
    N, nz, nc = CONFIGS[idx]
    if quick:
        N, nz, nc = (32, 100, 25) if idx != 1 else (32, 200, 50)
    P = C.vortex_problem(N=N, nz=nz, nc=nc, kappa=1e-3, bc="fixed")
    return C.cached_opt(out / f"iii_{idx}", lambda: spg_H1(P, None, max_iter=(60 if quick else 800) - 1, rtol=1e-6), log, force), P


def assemble_iii(out, quick, log):
    rows, tex = [], []
    ref_q = None
    items = {}
    for idx in range(len(CONFIGS)):
        if not (out / f"iii_{idx}.json").exists():
            continue
        N, nz, nc = CONFIGS[idx] if not quick else ((32, 100, 25) if idx != 1 else (32, 200, 50))
        P = C.vortex_problem(N=N, nz=nz, nc=nc, kappa=1e-3, bc="fixed")
        items[idx] = (C.cached_opt(out / f"iii_{idx}", None, log), P, (N, nz, nc))
    if REF_CFG not in items:
        log("E5(iii): reference run missing")
        return
    rd, rP, rcfg = items[REF_CFG]
    Zf = np.linspace(0, 5, rcfg[2] + 1)
    for idx, (d, P, cfgt) in items.items():
        Zc = np.linspace(0, 5, cfgt[2] + 1)
        qi = np.interp(Zf, Zc, d["q"])
        dq = qi - rd["q"]
        row = dict(N=cfgt[0], nz=cfgt[1], nc=cfgt[2], J=d["row"]["J"], dJ=d["row"]["J"] - rd["row"]["J"], err_inf=float(np.max(np.abs(dq))), err_K=rP.K_norm(dq),
                   rho_rel=d["row"]["rho"] / d["row"]["rho0"], grads=d["row"]["n_adjoint"], stop=d["row"]["stop"][:20])
        rows.append(row)
        log(f"E5(iii) (N,nz,nc)=({cfgt[0]},{cfgt[1]},{cfgt[2]}): J*={row['J']:.8e} (J*-J*_fine={row['dJ']:+.2e}); |q*-q*_fine|_inf={row['err_inf']:.3e}, K-norm {row['err_K']:.3e}; rho/rho0={row['rho_rel']:.1e}; gradients {row['grads']}")
        tex.append([f"${cfgt[0]}$", f"${cfgt[1]}$", f"${cfgt[2]}$", io.sci(row["J"], 8), io.sci(abs(row["dJ"]), 2) if idx != REF_CFG else "--",
                    io.sci(row["err_inf"], 2) if idx != REF_CFG else "--", io.sci(row["err_K"], 2) if idx != REF_CFG else "--", io.sci(row["rho_rel"], 1), f"${row['grads']}$"])
    io.write_latex_table(io.TABLES / "e5_configs.tex", ["$N$", "$n_z$", "$n_c$", "$J^*_h$", "$|J^*_h-J^*_{\\rm fine}|$", "$\\|q^*-q^*_{\\rm fine}\\|_\\infty$",
                                                          "$\\|q^*-q^*_{\\rm fine}\\|_K$", "$\\rho/\\rho_0$", "gradients"], tex, align="rrrrrrrrr",
                         comment="E5(iii): E1 problem (kappa=1e-3, bc fixed), SPG-H1 (rho<=1e-6 rho0 or 800 gradients); fine = (64,800,200); q interpolated (P1) to the fine control mesh. Generated by exp_05_convergencia.py")
    io.save_json(out / "part_iii.json", rows)


# ---------------------------------------------------------------- (iv)
def part_iv_state(out, quick, log):
    boxes = [(20.0, 32), (30.0, 48), (40.0, 64)] if quick else BOXES
    sols = {}
    for R, N in boxes:
        cfg = Config(N=N, R=R, nz=400, nc=100, kappa=0.0)
        g = make_grid(N, R)
        u0 = vortex_beam(g)
        u1 = make_target(cfg, g, u0, nodal(q_ref_E1, cfg))
        P = ControlProblem(cfg, u0, u1, grid=g)
        u = P.solve_state(np.full(101, 5.0), store=False)
        sols[R] = (g, u, P.tracking(u))
    # common region [-20, 20): crop of each box
    res = {}
    Rr = boxes[-1][0]
    gr, ur, Tr = sols[Rr]
    def crop(R, g, u):
        j0 = int(round((R - 20.0) / g.dx))
        n = int(round(40.0 / g.dx))
        return u[j0:j0 + n, j0:j0 + n]
    cr = crop(Rr, gr, ur)
    for R, (g, u, T) in sols.items():
        c = crop(R, g, u)
        d = float(np.sqrt(np.sum(np.abs(c - cr) ** 2) / np.sum(np.abs(cr) ** 2)))
        res[str(R)] = dict(N=g.N, u_rel_diff_vs_R40=d, T=T, T_rel_diff=abs(T - Tr) / Tr)
        log(f"E5(iv) R={R:g} (N={g.N}): |u(zeta)-u_R40(zeta)|/|u_R40| on [-20,20)^2 = {d:.3e}; T(q=5)={T:.6f} (relative change vs R=40: {abs(T - Tr) / Tr:.2e})")
    io.save_json(out / "part_iv_state.json", res)
    return res


def run_iv(out, R, N, quick, log, force=False):
    if quick:
        N = N // 2
    P = C.vortex_problem(N=N, R=R, kappa=1e-3, bc="fixed")
    return C.cached_opt(out / f"iv_R{int(R)}", lambda: spg_H1(P, None, max_iter=(40 if quick else 400) - 1, rtol=1e-6), log, force)


def assemble_iv(out, quick, log):
    boxes = [(20.0, 32), (30.0, 48), (40.0, 64)] if quick else BOXES
    st = json.loads((out / "part_iv_state.json").read_text()) if (out / "part_iv_state.json").exists() else {}
    runs = {R: C.cached_opt(out / f"iv_R{int(R)}", None, log) for R, N in boxes if (out / f"iv_R{int(R)}.json").exists()}
    tex = []
    qr = runs.get(boxes[-1][0])
    for R, N in boxes:
        s = st.get(str(R), {})
        r = runs.get(R)
        row = [f"${R:g}$", f"${s.get('N', N)}$", io.sci(s.get("u_rel_diff_vs_R40", np.nan), 2), io.sci(s.get("T_rel_diff", np.nan), 2)]
        if r and qr:
            Jr, Jc = qr["row"]["J"], r["row"]["J"]
            dq = float(np.max(np.abs(r["q"] - qr["q"])))
            row += [io.sci(Jc, 6), io.sci(abs(Jc - Jr) / Jr, 2), io.sci(dq, 2), io.sci(r["row"]["rho"] / r["row"]["rho0"], 1)]
            log(f"E5(iv) R={R:g}: J*={Jc:.8e} (relative difference vs R=40: {abs(Jc - Jr) / Jr:.2e}); |q*-q*_R40|_inf={dq:.3e}; rho/rho0={r['row']['rho'] / r['row']['rho0']:.1e}")
        else:
            row += ["--"] * 4
        tex.append(row)
    io.write_latex_table(io.TABLES / "e5_box.tex", ["$R$", "$N$", "rel. diff. $u(\\zeta)$ ($q\\equiv5$)", "rel. diff. $T(q\\equiv5)$", "$J^*_h$", "rel. diff. $J^*_h$",
                                                      "$\\|q^*-q^*_{R=40}\\|_\\infty$", "$\\rho/\\rho_0$"], tex, align="rrrrrrrr",
                         comment="E5(iv): box size with the same dx=0.625; differences relative to R=40 (u compared on the common region [-20,20)^2). Generated by exp_05_convergencia.py")


# ---------------------------------------------------------------- (v)
def run_v(out, nc, quick, log, force=False):
    N = 32 if quick else 64
    nz = 4 * nc if quick else 800
    P = C.vortex_problem(N=N, nz=nz, nc=nc, kappa=1e-2, bc="fixed", target=C.target_scaled(0.9))
    b = 40 if quick else 300
    for m, fn in V_METHODS.items():
        C.cached_opt(out / f"v_{m}_nc{nc}", lambda fn=fn: fn(P, b), log, force)


def assemble_v(out, quick, log):
    ncs = (25, 50) if quick else NCS
    rows, tex = {}, []
    for m in V_METHODS:
        for nc in ncs:
            p = out / f"v_{m}_nc{nc}"
            if not p.with_suffix(".json").exists():
                continue
            row = C.cached_opt(p, None, log)["row"]
            hit = row["rho"] <= 1e-3 * row["rho0"] * (1 + 1e-12)
            rows.setdefault(m, {})[nc] = dict(grads=row["n_adjoint"], states=row["n_state"], solves=row["n_state"] + row["n_adjoint"], reached=bool(hit), rho_rel=row["rho"] / row["rho0"], J=row["J"])
    for m in rows:
        log(f"E5(v) {m}: " + "; ".join(f"nc={nc}: {r['grads']} grads / {r['solves']} solves{'' if r['reached'] else ' (NOT reached, rho/rho0=%.1e)' % r['rho_rel']}" for nc, r in rows[m].items()))
    names = {"fbsm_armijo": "FBSM-Armijo", "spg_H1": "SPG-$H^1$", "lbfgsb": "L-BFGS-B", "pg_L2": "PG-$L^2$ Armijo"}
    for m, r in rows.items():
        tex.append([names[m]] + [(f"${r[nc]['grads']}$" + ("" if r[nc]["reached"] else "$^*$")) if nc in r else "--" for nc in ncs]
                   + [(f"${r[nc]['solves']}$") if nc in r else "--" for nc in ncs])
    io.write_latex_table(io.TABLES / "e5_mesh_independence.tex", ["method"] + [f"grads, $n_c={n}$" for n in ncs] + [f"solves, $n_c={n}$" for n in ncs], tex,
                         align="l" + "r" * (2 * len(ncs)),
                         comment="E5(v): gradients (adjoint solves) and total PDE solves to reach rho<=1e-3 rho0, problem E2(b) kappa=1e-2, nz=800, N=64; * = not reached within 300 gradients. Generated by exp_05_convergencia.py")
    fig, ax = pl.new_fig(aspect=0.62)
    for i, (m, r) in enumerate(rows.items()):
        xs = [nc for nc in ncs if nc in r]
        ax.plot(xs, [r[nc]["grads"] for nc in xs], label=names[m], **pl.style(i, True))
    ax.set_xscale("log", base=2); ax.set_yscale("log")
    ax.set_xlabel(r"$n_c$"); ax.set_ylabel(r"gradients to reach $\rho\leq10^{-3}\rho_0$"); ax.legend(fontsize=7)
    pl.save_fig(fig, "e5_mesh_independence", io.FIGURES)
    io.save_json(out / "part_v.json", rows)


def part_vi(out, quick, log):
    """RMS width / peak of the E4 Gaussian output (nu, a from the E4 selection) for q = 4.2, 5, 7 and R = 20, 30, 40 (same dx)."""
    from nematicon_oc.diagnostics import peak_intensity, rms_width
    sel = e4_selection()
    boxes = [(20.0, 32), (30.0, 48), (40.0, 64)] if quick else BOXES
    res = {}
    for R, N in boxes:
        cfg = Config(N=N, R=R, nu=sel["nu"], nz=400, nc=100, kappa=0.0)
        g = make_grid(N, R)
        u0 = gaussian_beam(g, sel["a"], 3.0)
        P = ControlProblem(cfg, u0, u0, grid=g)
        for qv in (4.2, 5.0, 7.0):
            u = P.solve_state(np.full(101, qv), store=False)
            res[f"R{R:g}|q{qv:g}"] = dict(R=R, N=N, q=qv, w_rms=rms_width(g, u), peak=peak_intensity(u))
            log(f"E5(vi) Gaussian nu={sel['nu']:g} a={sel['a']:.4f}: R={R:g} (N={N}) q={qv}: w_rms(zeta)={res[f'R{R:g}|q{qv:g}']['w_rms']:.8f}, peak={res[f'R{R:g}|q{qv:g}']['peak']:.8f}")
    for qv in (4.2, 5.0, 7.0):
        w = [res[f"R{R:g}|q{qv:g}"]["w_rms"] for R, _ in boxes]
        log(f"E5(vi) q={qv}: max relative difference of w_rms among R = {(max(w) - min(w)) / w[-1]:.3e}")
    io.save_json(out / "part_vi.json", dict(selection=sel, results=res))
    return res


def figures(out, quick, log):
    pi = out / "part_i.json"
    if pi.exists():
        d = json.loads(pi.read_text())
        fig, ax = pl.new_fig(aspect=0.62)
        for i, (lab, name) in enumerate((("vortex", "vortex"), ("gaussian", "Gaussian"))):
            Ns = [int(k) for k in d["res"][lab]]
            ax.semilogy(Ns, [max(d["res"][lab][str(N)], 1e-17) for N in Ns], label=name, **pl.style(i, True))
        ax.set_xscale("log", base=2); ax.set_xlabel(r"$N$"); ax.set_ylabel(r"rel. $L^2$ difference of $u(\zeta)$ vs finest $N$"); ax.legend(fontsize=7)
        pl.save_fig(fig, "e5_state_N", io.FIGURES)
        tex = [[f"${N}$", io.sci(d["res"]["vortex"][str(N)], 2), io.sci(d["res"]["gaussian"][str(N)], 2)] for N in d["Ns"][:-1]]
        io.write_latex_table(io.TABLES / "e5_state_N.tex", ["$N$", "vortex", f"Gaussian ($\\nu={d['selection']['nu']:g}$, $a={d['selection']['a']:.2f}$)"], tex, align="rrr",
                             comment=f"E5(i): relative L2 difference of u(zeta) vs N={d['Ns'][-1]}, nz=400, nc=100, control q_ref. Generated by exp_05_convergencia.py")
    pii = out / "part_ii.json"
    if pii.exists():
        rows = json.loads(pii.read_text())
        tex = [[f"${r['nz']}$", f"${r['h']:.4f}$", io.sci(r["rel_err"], 2), "--" if "order" not in r else f"${r['order']:.2f}$", io.sci(r["fd_plain_relchange"], 1)] for r in rows]
        io.write_latex_table(io.TABLES / "e5_gradient_nz.tex", ["$n_z$", "$h$", "rel. error adjoint vs FD of $J_h$", "order", "FD ($\\varepsilon=10^{-3}$) vs Richardson"], tex, align="rrrrr",
                             comment="E5(ii): N=64, nc=25, kappa=0, bc fixed; FD = Richardson of centred differences (eps=1e-3, 2e-3). Generated by exp_05_convergencia.py")
        fig, ax = pl.new_fig(aspect=0.62)
        hs = np.array([r["h"] for r in rows])
        ax.loglog(hs, [r["rel_err"] for r in rows], label="adjoint vs FD", **pl.style(0, True))
        ax.loglog(hs, rows[0]["rel_err"] * (hs / hs[0]) ** 4 * 0.5, color="0.35", ls=":", label="slope 4")
        ax.set_xlabel(r"$h=\zeta/n_z$"); ax.set_ylabel("relative error of $J'(q)[\\delta q]$"); ax.legend(fontsize=7)
        pl.save_fig(fig, "e5_gradient_nz", io.FIGURES)


def main(quick=False, part="all", item=None, force=False):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    f, log = C.open_log(out, append=(part != "all"))
    log(f"=== E5 part={part} item={item} quick={quick} ===")
    parts = ["i", "ii", "iii", "iv", "v", "vi", "assemble"] if part == "all" else [part]
    for p in parts:
        if p == "i":
            part_i(out, quick, log)
        elif p == "ii":
            part_ii(out, quick, log)
        elif p == "iii":
            for idx in ([item] if item is not None else range(len(CONFIGS))):
                run_iii(out, idx, quick, log, force)
        elif p == "iv":
            part_iv_state(out, quick, log)
            for k, (R, N) in enumerate(BOXES):
                if item is None or item == k:
                    run_iv(out, R, N, quick, log, force)
        elif p == "v":
            for nc in ([NCS[item]] if item is not None else NCS):
                run_v(out, nc, quick, log, force)
        elif p == "vi":
            part_vi(out, quick, log)
        elif p == "assemble":
            figures(out, quick, log)
            assemble_iii(out, quick, log)
            if (out / "part_iv_state.json").exists():
                assemble_iv(out, quick, log)
            assemble_v(out, quick, log)
            io.save_params(out, dict(experiment=NAME, quick=quick, configs=CONFIGS, ref_config=CONFIGS[REF_CFG], boxes=BOXES, ncs=NCS, e4_selection=e4_selection(),
                                     solvers="iii: spg_H1 rtol 1e-6 budget 800; iv: spg_H1 budget 400; v: rtol 1e-3 budget 300", wall_s=time.perf_counter() - t0))
    f.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="all")
    ap.add_argument("--item", type=int, default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    main(a.quick, a.part, a.item, a.force)
