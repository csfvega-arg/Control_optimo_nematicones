"""E0 -- Verification of the discretisation, the (corrected) adjoint and the obstacle solver.

Outputs (all relative to the repository):
  articulo/resultados/exp_00_verificacion/{params.json, log.txt, *.csv, *.npz}
  articulo/resultados/tablas/e0_*.tex
  articulo/figuras/e0_*.pdf

Run:  python articulo/codigo/experiments/exp_00_verificacion.py [--quick]
"""
from __future__ import annotations

import argparse
import time

import _common  # noqa: F401  (sets sys.path)
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.config import Config
from nematicon_oc.diagnostics import rel_l2_diff
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.obstacle import (
    closed_form_obstacle, lie_trotter_obstacle, solve_obstacle_qp, solve_poisson_dst,
    solve_poisson_dst_spectral,
)
from nematicon_oc.problems import dilate, make_target, nodal, q_ref_E1, vortex_beam
from nematicon_oc.state import elliptic_residual

NAME = "exp_00_verificacion"
ZETA = 5.0


# ----------------------------------------------------------------------------------------
def _dir_table(P, q, dirs, log, tag):
    """FD vs adjoint variants for the given control ``q`` and directions; returns (tex rows, csv rows, data)."""
    rows_tex, rows_csv, data = [], [], {}
    for name, d in dirs.items():
        d = d.copy()
        d[0] = 0.0
        if P.cfg.bc == "fixed":
            d[-1] = 0.0
        eps_list = (1e-3, 1e-4)
        fds = [(P.value(q + e * d, store=False) - P.value(q - e * d, store=False)) / (2 * e) for e in eps_list]
        fd = fds[-1]
        res = {"fd": fd, "fd_eps1e-3": fds[0]}
        for var in ("corrected", "amop_44", "amop_38"):
            _, g, _ = P.value_and_grad(q, variant=var)
            res[var] = float(g @ d)
        for var in ("corrected", "amop_44", "amop_38"):
            res[var + "_relerr"] = abs(res[var] - fd) / abs(fd)
        res["fd_eps_relchange"] = abs(fds[0] - fds[1]) / abs(fds[1])
        data[f"{tag}|{name}"] = res
        log(f"[{tag}] direction {name}: FD(1e-4)={fd:+.10f}  FD(1e-3)={fds[0]:+.10f}  corrected={res['corrected']:+.10f} "
            f"(rel.err {res['corrected_relerr']:.2e})  AMOP44={res['amop_44']:+.8f} (rel.err {res['amop_44_relerr']:.2e})  "
            f"AMOP38={res['amop_38']:+.8f} (rel.err {res['amop_38_relerr']:.2e})")
        rows_tex.append([name, io.fixed(fd, 6, True), io.fixed(res["corrected"], 6, True), io.sci(res["corrected_relerr"]),
                         io.fixed(res["amop_44"], 6, True), io.fixed(res["amop_44_relerr"], 2),
                         io.fixed(res["amop_38"], 6, True), io.fixed(res["amop_38_relerr"], 2)])
        rows_csv.append([tag, name, fd, res["corrected"], res["corrected_relerr"], res["amop_44"], res["amop_44_relerr"],
                         res["amop_38"], res["amop_38_relerr"]])
    return rows_tex, rows_csv, data


def part_directional(cfg, grid, u0, log, out):
    """Table: finite differences vs corrected adjoint vs AMOP (44d,f) vs AMOP (38a,c); two (q, u1) pairs."""
    # pair 1: kappa = 0, free right end, target u[q_ref]
    cfg0 = cfg.replace(kappa=0.0, bc="free")
    u1 = make_target(cfg0, grid, u0, nodal(q_ref_E1, cfg0))
    P = ControlProblem(cfg0, u0, u1, grid=grid)
    Z = np.linspace(0, cfg.zeta, cfg.nc + 1)
    s = Z / cfg.zeta
    q = 5.0 + 0.8 * np.sin(2 * np.pi * s)  # test control (inside [m, M]); q(0) = q0
    rng = np.random.default_rng(20260101)
    rnd = np.convolve(rng.standard_normal(cfg.nc + 1), np.ones(9) / 9, "same")
    dirs = {
        r"$\sin(\pi z/\zeta)$": np.sin(np.pi * s),
        r"$(z/\zeta)^2$": s**2,
        "random smooth": rnd,
    }
    t1, c1, data = _dir_table(P, q, dirs, log, "pair1")
    # pair 2: kappa = 1e-2, fixed ends, widened copy of the uncontrolled output as target (factor 0.9)
    cfg2 = cfg.replace(kappa=1e-2, bc="fixed")
    P0 = ControlProblem(cfg2, u0, u0, grid=grid)
    u_sc = P0.solve_state(np.full(cfg.nc + 1, 5.0), store=False)
    u1b = dilate(grid, u_sc, 0.9)
    P2 = ControlProblem(cfg2, u0, u1b, grid=grid)
    q2 = np.clip(5.0 + 1.5 * s * (1 - s) * 4 * np.cos(3 * np.pi * s), cfg2.m, cfg2.M)
    dirs2 = {r"$\sin(\pi z/\zeta)$": np.sin(np.pi * s), r"$z(1-z/\zeta)\cos(2\pi z/\zeta)$": s * (1 - s) * np.cos(2 * np.pi * s)}
    t2, c2, data2 = _dir_table(P2, q2, dirs2, log, "pair2")
    data.update(data2)
    header = [r"$\delta q$", r"FD", r"adjoint (corrected)", "rel.\\ err.", r"AMOP (44d,f)", "rel.\\ err.",
              r"AMOP (38a,c)", "rel.\\ err."]
    io.write_latex_table(io.TABLES / "e0_directional_derivative.tex", header,
                         t1 + ["MIDRULE"] + t2, align="lrrrrrrr",
                         comment=f"E0: J'(q)[dq]. Upper block: kappa=0, free right end, N={cfg.N}, nz={cfg.nz}, nc={cfg.nc}. "
                                 "Lower block: kappa=1e-2, fixed ends, q=5+1.5 s(1-s)*4 cos(3 pi s) clipped to [4,8], "
                                 "target = widened (factor 0.9) uncontrolled output. FD = centred, eps=1e-4. "
                                 "Generated by exp_00_verificacion.py")
    io.save_csv(out / "directional_derivative.csv",
                ["pair", "direction", "fd", "adjoint_corrected", "relerr_corrected", "amop_44", "relerr_amop_44", "amop_38",
                 "relerr_amop_38"], c1 + c2)
    return P, q, data, (P2, q2)


def part_taylor(P, q, cfg, log, out, fname="e0_taylor", tag=""):
    """Taylor test: remainder vs eps for the corrected adjoint and the AMOP (44d,f) variant."""
    Z = np.linspace(0, cfg.zeta, cfg.nc + 1)
    s = Z / cfg.zeta
    d = np.sin(np.pi * s) * (1.0 + s)
    d[0] = 0.0
    if P.cfg.bc == "fixed":
        d[-1] = 0.0
    J0, g_cor, _ = P.value_and_grad(q, "corrected")
    _, g_44, _ = P.value_and_grad(q, "amop_44")
    eps = 10.0 ** np.arange(-1.0, -9.01, -0.5)
    Jp = np.array([P.value(q + e * d, store=False) for e in eps])
    R_cor = np.abs(Jp - J0 - eps * float(g_cor @ d))
    R_44 = np.abs(Jp - J0 - eps * float(g_44 @ d))
    # slopes over the range where the remainder is above round-off (>= 1e-10) and eps <= 1e-2
    mask = (eps <= 1e-2) & (R_cor > 1e-10)
    sl_cor = np.polyfit(np.log(eps[mask]), np.log(R_cor[mask]), 1)[0]
    mask44 = (eps <= 1e-2) & (R_44 > 1e-10)
    sl_44 = np.polyfit(np.log(eps[mask44]), np.log(R_44[mask44]), 1)[0]
    log(f"Taylor{tag} slope: corrected {sl_cor:.3f} (eps in [{eps[mask].min():.1e}, {eps[mask].max():.1e}]), "
        f"AMOP(44d,f) {sl_44:.3f}")
    for e, a, b in zip(eps, R_cor, R_44):
        log(f"   eps={e:.2e}  R_corrected={a:.3e}  R_amop44={b:.3e}")
    io.save_csv(out / f"taylor{tag}.csv", ["eps", "R_corrected", "R_amop_44"], zip(eps, R_cor, R_44))

    fig, ax = pl.new_fig(aspect=0.66)
    ax.loglog(eps, R_cor, label="corrected adjoint", **pl.style(0, True))
    ax.loglog(eps, R_44, label="AMOP (44d,f)", **pl.style(1, True))
    ref = eps[(eps <= 1e-1) & (eps >= 1e-6)]
    c2 = R_cor[mask][0] / eps[mask][0] ** 2
    c1 = R_44[mask44][0] / eps[mask44][0]
    ax.loglog(ref, 0.4 * c2 * ref**2, color="0.35", ls=":", lw=1.0, label=r"slope 2")
    ax.loglog(ref, 0.4 * c1 * ref, color="0.35", ls=(0, (6, 2)), lw=1.0, label=r"slope 1")
    ax.set_xlabel(r"$\varepsilon$")
    ax.set_ylabel(r"$|J(q+\varepsilon\,\delta q)-J(q)-\varepsilon\,J'(q)[\delta q]|$")
    ax.set_ylim(1e-14, 1e1)
    ax.legend(loc="lower right")
    pl.save_fig(fig, fname, io.FIGURES)
    return dict(slope_corrected=sl_cor, slope_amop44=sl_44, eps_range=[float(eps[mask].min()), float(eps[mask].max())])


def part_cross_group2(log, out):
    """Cross-check with the independent tools of Group 2 (read-only): same u0, u1, q, dq, nu, zeta, N, box.

    Their box is [-L/2, L/2)^2 (L = side), nodes x_j = (j - N/2) dx = -L/2 + j dx, i.e. my R = L/2.
    Their reported directional derivatives (rk4 scheme, nz=100 control intervals, sub=2, centred 5-point FD,
    q and dq evaluated exactly on the fine mesh): -1.776337930 (kappa=0) and -1.754059631 (kappa=0.05).
    Here q and dq are P1 interpolants on nc cells (nz = 4 nc fine steps, i.e. h = zeta/nz); the difference
    to their continuous-control value is the interpolation error O(Delta^2).
    """
    ref = {0.0: -1.776337930, 0.05: -1.754059631}
    nu, zeta, N, R = 0.8, 2.0, 32, 7.0
    q_fun = lambda z: 1.2 + 0.4 * np.cos(1.7 * z) + 0.15 * np.sin(0.9 * z + 0.3)
    dq_fun = lambda z: np.sin(np.pi * z / zeta) * (1.0 + 0.5 * np.cos(2.3 * z))
    grid = make_grid(N, R)

    def gauss(A, w, x0, y0, kx, ky):
        r2 = (grid.X - x0) ** 2 + (grid.Y - y0) ** 2
        return (A * np.exp(-r2 / (2 * w**2)) * np.exp(1j * (kx * grid.X + ky * grid.Y))).astype(complex)

    u0 = gauss(1.5, 1.0, 0.4, -0.3, 0.3, -0.2)
    u1 = gauss(0.9, 1.1, -0.3, 0.2, 0.5, 0.0)
    rows, report = [], {}
    for kappa in (0.0, 0.05):
        for nc in (100, 200, 400, 800):
            cfg = Config(N=N, R=R, zeta=zeta, nu=nu, nz=4 * nc, nc=nc, q0=q_fun(0.0), qzeta=q_fun(zeta), m=0.1, M=10.0,
                         kappa=kappa, bc="free")
            P = ControlProblem(cfg, u0, u1, grid=grid)
            Z = np.linspace(0, zeta, nc + 1)
            q, dq = q_fun(Z), dq_fun(Z)
            _, g, _ = P.value_and_grad(q)
            ad = float(g @ dq)
            e = 1e-3
            fd = (P.value(q + e * dq, store=False) - P.value(q - e * dq, store=False)) / (2 * e)
            e2 = 2e-3
            fd2 = (P.value(q + e2 * dq, store=False) - P.value(q - e2 * dq, store=False)) / (2 * e2)
            fd_rich = (4 * fd - fd2) / 3.0  # Richardson (O(eps^4))
            rows.append((kappa, nc, ad, fd_rich, abs(ad - fd_rich) / abs(fd_rich), abs(ad - ref[kappa]) / abs(ref[kappa])))
            log(f"cross G2 kappa={kappa}: nc={nc:4d} nz={4 * nc:5d}: adjoint dJ={ad:+.10f}  FD(Richardson) of J_h={fd_rich:+.10f} "
                f"(own consistency {rows[-1][4]:.1e});  Group-2 value {ref[kappa]:+.9f}: relative difference {rows[-1][5]:.2e}")
        # Richardson in Delta^2 over the last two meshes
        a1, a2 = [r[2] for r in rows if r[0] == kappa][-2:]
        extrap = (4 * a2 - a1) / 3.0
        report[str(kappa)] = dict(group2=ref[kappa], adjoint_by_nc={r[1]: r[2] for r in rows if r[0] == kappa},
                                  rel_diff_by_nc={r[1]: r[5] for r in rows if r[0] == kappa}, richardson_nc400_800=extrap,
                                  rel_diff_richardson=abs(extrap - ref[kappa]) / abs(ref[kappa]))
        log(f"cross G2 kappa={kappa}: Delta^2-Richardson (nc=400,800) = {extrap:+.10f}, relative difference to Group 2: "
            f"{report[str(kappa)]['rel_diff_richardson']:.2e}")
    report["setup"] = dict(N=N, R=R, L_side=2 * R, nu=nu, zeta=zeta, h=zeta / 1600, note="my nz=4*nc; Group 2 nz=100, sub=2 (state step zeta/400)")
    io.save_json(out / "cruce_grupo2.json", report)
    txt = ["Cross-check with Group 2 (revision/herramientas, read-only). Same u0, u1, q, dq, nu=0.8, zeta=2, N=32, L=14 (R=7).",
           "kappa  nc   nz   dJ[dq] adjoint (nematicon_oc)   FD (Richardson) of J_h   rel.diff to Group 2 (-1.776337930 / -1.754059631)"]
    txt += [f"{r[0]:<6g} {r[1]:<4d} {4 * r[1]:<5d} {r[2]:+.10f}   {r[3]:+.10f}   {r[5]:.2e}" for r in rows]
    for k in ("0.0", "0.05"):
        txt.append(f"kappa={k}: Richardson extrapolation (nc=400,800): {report[k]['richardson_nc400_800']:+.10f}; "
                   f"relative difference to Group 2: {report[k]['rel_diff_richardson']:.2e}")
    (out / "cruce_grupo2.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    return report



def part_state(cfg, grid, u0, nzs, nz_ref, log, out):
    """Mass conservation, elliptic residual and observed order vs nz (fixed control, nc=25)."""
    nc = 25
    c = cfg.replace(nc=nc, nz=nzs[0])
    qn = nodal(q_ref_E1, c)
    rows_tex, rows_csv = [], []
    uref = ControlProblem(cfg.replace(nc=nc, nz=nz_ref), u0, u0, grid=grid).solve_state(qn, store=False)
    log(f"reference solution nz={nz_ref}: mass drift {abs(grid.norm2(uref) / grid.norm2(u0) - 1):.3e}")
    # J_h(q) = ||u(zeta) - u1||^2 with u1 = u[q == 5](zeta) at nz_ref (kappa = 0): relative error vs nz_ref
    u1J = ControlProblem(cfg.replace(nc=nc, nz=nz_ref), u0, u0, grid=grid).solve_state(np.full(nc + 1, 5.0), store=False)
    J_ref = grid.norm2(uref - u1J)
    errs, drifts, Jerrs = [], [], []
    for nz in nzs:
        cz = cfg.replace(nc=nc, nz=nz)
        P = ControlProblem(cz, u0, u0, grid=grid)
        uend = P.solve_state(qn, store=True)
        m0 = grid.norm2(u0)
        mass_end = abs(grid.norm2(uend) / m0 - 1.0)
        mass_max = max(abs(grid.norm2(P.U[n]) / m0 - 1.0) for n in range(0, nz + 1, max(1, nz // 100)))
        qf = P.mesh.q_fine(qn)
        res = max(elliptic_residual(grid, cfg.nu, qf[n], P.TH[n], P.U[n].real ** 2 + P.U[n].imag ** 2)
                  for n in range(0, nz + 1, max(1, nz // 25)))
        err = rel_l2_diff(grid, uend, grid, uref)
        errs.append(err)
        drifts.append(mass_end)
        Jh = grid.norm2(uend - u1J)
        Jerrs.append(abs(Jh - J_ref) / J_ref)
        log(f"   J_h(nz={nz}) = {Jh:.10f} vs J_h(nz={nz_ref}) = {J_ref:.10f}: relative error {Jerrs[-1]:.3e}")
        log(f"nz={nz:5d} h={cz.zeta / nz:.5f}: mass drift(zeta)={mass_end:.3e} max_n={mass_max:.3e} "
            f"elliptic residual={res:.3e}  rel L2 err u(zeta) vs nz={nz_ref}: {err:.3e}")
        rows_csv.append([nz, cz.zeta / nz, mass_end, mass_max, res, err])
    io.save_json(out / "J_vs_nz.json", dict(nz=list(nzs), nz_ref=nz_ref, J_ref=J_ref, rel_err_J=Jerrs, control="P1 interpolant of q_ref on nc=25 cells (same as the order study)", target="u[q==5](zeta) at nz_ref"))
    log("J_h relative error vs nz_ref: " + ", ".join(f"nz={n}: {v:.2e}" for n, v in zip(nzs, Jerrs)))
    orders = [np.nan] + [np.log2(errs[i - 1] / errs[i]) if errs[i] > 0 else np.nan for i in range(1, len(errs))]
    rows_tex = [[f"{int(r[0])}", io.fixed(r[1], 4), io.sci(r[2]), io.sci(r[3]), io.sci(r[4]), io.sci(r[5]),
                 ("--" if np.isnan(o) else f"${o:.2f}$")] for r, o in zip(rows_csv, orders)]
    header = ["$n_z$", "$h$", "mass drift at $\\zeta$", "max drift over $z$", "elliptic residual",
              "rel.\\ $L^2$ error $u(\\zeta)$", "order"]
    io.write_latex_table(io.TABLES / "e0_mass_residual.tex", header, rows_tex, align="rrrrrrr",
                         comment=f"E0: state solver vs nz, N={cfg.N}, control = P1 interpolant of q_ref on nc={nc} cells; "
                                 f"error against nz={nz_ref}. Generated by exp_00_verificacion.py")
    io.save_csv(out / "state_vs_nz.csv", ["nz", "h", "mass_drift_zeta", "mass_drift_max", "elliptic_residual", "relerr_u_zeta",
                                          ], [r for r in rows_csv])
    fig, ax = pl.new_fig(aspect=0.66)
    hs = np.array([cfg.zeta / n for n in nzs])
    ax.loglog(hs, errs, label=r"error of $u(\zeta)$", **pl.style(0, True))
    ax.loglog(hs, drifts, label="mass drift", **pl.style(1, True))
    ax.loglog(hs, errs[0] * (hs / hs[0]) ** 4 * 0.5, color="0.35", ls=":", label=r"slope 4")
    ax.set_xlabel(r"step $h=\zeta/n_z$")
    ax.set_ylabel("relative error")
    ax.legend()
    pl.save_fig(fig, "e0_state_order", io.FIGURES)
    return dict(nz=list(nzs), err=errs, orders=[None if np.isnan(o) else float(o) for o in orders], mass_drift=drifts)


def _rate(ncs, errs):
    return -np.polyfit(np.log(ncs), np.log(errs), 1)[0]


def part_arrow4(ncs, log, out):
    """Arrow 4 (PDAS) against the closed forms: errors vs nc, observed orders, iterations, KKT."""
    q0, m, M = 5.0, 4.0, 8.0
    cases = [("no contact", 0.2), ("contact at $M$", 2.0), ("contact at $m$", -1.5)]
    rows_tex, results = [], {}
    fig, ax = pl.new_fig(aspect=0.66)
    sidx = 0
    for bc in ("fixed", "free"):
        for cname, c in cases:
            errs_inf, errs_2, its, kkts = [], [], [], []
            for nc in ncs:
                D = ZETA / nc
                b = np.full(nc + 1, c * D)
                b[0] = b[-1] = 0.5 * c * D
                pf = {0: q0}
                if bc == "fixed":
                    pf[nc] = q0
                p, info = solve_obstacle_qp(b, D, m, M, pf, bc)
                ex, ci = closed_form_obstacle(np.linspace(0, ZETA, nc + 1), c, q0, ZETA, m, M, bc)
                errs_inf.append(float(np.max(np.abs(p - ex))))
                errs_2.append(float(np.sqrt(D * np.sum((p - ex) ** 2))))
                its.append(info.iterations)
                kkts.append(info.kkt_residual)
            orders = [np.nan] + [float(np.log2(errs_2[i - 1] / errs_2[i])) if errs_2[i] > 1e-13 else np.nan
                                 for i in range(1, len(ncs))]
            fit = _rate(ncs, errs_2) if (cname != "no contact") else np.nan
            log(f"arrow4 bc={bc:5s} {cname:15s} c={c:+.2f}: L2 errors {['%.2e' % e for e in errs_2]}  fitted order {fit:.2f}  "
                f"PDAS its {its}  max KKT {max(kkts):.1e}")
            results[f"{bc}|{cname}"] = dict(c=c, errs_inf=errs_inf, errs_l2=errs_2, orders=orders, iterations=its,
                                            kkt=kkts, fitted_order=None if np.isnan(fit) else float(fit))
            rows_tex.append([bc, cname, f"${c:+.1f}$"] +
                            [io.sci(e, 1) for e in errs_2] + ["--" if np.isnan(fit) else f"${fit:.2f}$", io.sci(max(kkts), 1)])
            if cname != "no contact":
                ax.loglog(np.array(ncs), errs_2, label=f"{bc}, {cname.replace('$', '')}",
                          **pl.style(sidx, True))
                sidx += 1
    ref = np.array(ncs, float)
    ax.loglog(ref, 0.5 * results["fixed|contact at $M$"]["errs_l2"][0] * (ref / ref[0]) ** -2, color="0.35", ls=":",
              label=r"slope $-2$")
    ax.set_xlabel(r"$n_c$ (control cells)")
    ax.set_ylabel(r"discrete $L^2$ error vs closed form")
    ax.legend(ncol=2, fontsize=7)
    pl.save_fig(fig, "e0_arrow4_order", io.FIGURES)
    header = ["bc", "case", "$g\\equiv c$"] + [f"$n_c={n}$" for n in ncs] + ["fit", "compl.\\ residual"]
    io.write_latex_table(io.TABLES / "e0_arrow4_closed_form.tex", header, rows_tex,
                         align="llr" + "r" * (len(ncs) + 2),
                         comment="E0: arrow 4 (PDAS), discrete L2 error vs closed form; q0=5, m=4, M=8, zeta=5. "
                                 "Generated by exp_00_verificacion.py")
    # DST: discrete == tridiagonal, continuous eigenvalues (draft) O(Delta^2)
    dst_rows = []
    for nc in ncs:
        D = ZETA / nc
        rng = np.random.default_rng(nc)
        g = rng.standard_normal(nc + 1)
        p, _ = solve_obstacle_qp(D * g, D, -1e9, 1e9, {0: 5.0, nc: 6.0}, "fixed")
        d_disc = solve_poisson_dst(g[1:-1], 5.0, 6.0, ZETA, True)
        z = np.linspace(0, ZETA, nc + 1)
        ex, _ = closed_form_obstacle(z, 0.2, 5.0, ZETA, -1e9, 1e9, "fixed")
        d_cont = solve_poisson_dst_spectral(np.full(nc - 1, 0.2), 5.0, 5.0, ZETA)
        dst_rows.append((nc, float(np.max(np.abs(p - d_disc))), float(np.max(np.abs(d_cont - ex)))))
        log(f"DST nc={nc}: |tridiagonal - DST(discrete)|_inf={dst_rows[-1][1]:.2e}   |DST(continuous eigs) - closed form|_inf={dst_rows[-1][2]:.2e}")
    io.save_csv(out / "dst_vs_tridiagonal.csv", ["nc", "tridiag_minus_dst_discrete", "dst_continuous_minus_closed_form"], dst_rows)
    results["dst"] = dst_rows
    results["dst_continuous_order"] = float(_rate([r[0] for r in dst_rows], [r[2] for r in dst_rows]))
    log(f"DST with continuous eigenvalues (draft formula), fitted order vs closed form: {results['dst_continuous_order']:.2f}")
    return results


def part_lie_trotter(log, out, quick):
    """Lie-Trotter (draft) vs PDAS: stopping criterion and error vs dt, beta."""
    nc = 256
    D = ZETA / nc
    z = np.linspace(0, ZETA, nc + 1)
    q0, m, M = 5.0, 4.0, 8.0
    # (i) stopping criterion, no contact (g = const), notebook grid (257 points)
    c = 0.3
    g = np.full(nc + 1, c)
    spectral = solve_poisson_dst_spectral(np.full(nc - 1, c), q0, q0, ZETA)
    exact, _ = closed_form_obstacle(z, c, q0, ZETA, m, M, "fixed")
    tol = 1e-4
    rows, rows_csv = [], []
    dts = (0.002, 0.001, 0.0005)
    stop_res = {"diff": [], "diff_over_dt": []}
    for dt in dts:
        row = [f"${dt:g}$", io.sci(tol / dt, 1)]
        for stop in ("diff", "diff_over_dt"):
            qlt, inf = lie_trotter_obstacle(g, np.full(nc + 1, q0), ZETA, q0, q0, m, M, dt, 200.0, tol, 3 * 10**6, stop)
            # residual of -q'' = g with the (spectral) operator of the scheme, in the L-infinity norm
            from scipy.fft import dst as _dst
            n = nc - 1
            kk = np.arange(1, n + 1)
            lam = (kk * np.pi / ZETA) ** 2
            lift = q0 + 0 * z[1:-1]
            uh = _dst(qlt[1:-1] - lift, type=1, norm="ortho")
            resid = np.max(np.abs(_dst(lam * uh, type=1, norm="ortho") - c))
            err = np.max(np.abs(qlt - spectral))
            stop_res[stop].append(float(resid))
            row += [f"{inf['iterations']}", io.sci(resid, 2), io.sci(err, 2)]
            rows_csv.append([dt, stop, inf["iterations"], resid, err, float(np.max(np.abs(qlt - exact)))])
            log(f"LT stop={stop:13s} dt={dt}: iterations={inf['iterations']:7d}  residual max|-q''-g|={resid:.3e} "
                f"(tol/dt={tol / dt:.2e})  max|q-q_spectral|={err:.3e}  max|q-q_exact|={np.max(np.abs(qlt - exact)):.3e}")
        rows.append(row)
    header = ["$dt$", "$\\mathrm{tol}/dt$", "its", "residual", "$\\|q-q_\\infty\\|_\\infty$",
              "its", "residual", "$\\|q-q_\\infty\\|_\\infty$"]
    io.write_latex_table(io.TABLES / "e0_lie_trotter_stop.tex", header, rows, align="rrrrrrrr",
                         comment="E0: Lie-Trotter (draft) with stopping rule max|q_{n+1}-q_n| < tol (columns 3-5) "
                                 "vs max|q_{n+1}-q_n|/dt < tol (columns 6-8). g = 0.3, no contact, nc=256, tol=1e-4, beta=200. "
                                 "residual = max|-q''-g| (spectral operator), q_inf = spectral solution. Generated by exp_00_verificacion.py")
    io.save_csv(out / "lie_trotter_stopping.csv", ["dt", "stop", "iterations", "residual", "err_vs_spectral", "err_vs_exact"], rows_csv)

    # (ii) with contact: error vs dt and beta, against PDAS on the same mesh and the closed form
    c = 2.0
    g = np.full(nc + 1, c)
    b = np.full(nc + 1, c * D)
    b[0] = b[-1] = 0.5 * c * D
    pdas, info = solve_obstacle_qp(b, D, m, M, {0: q0, nc: q0}, "fixed")
    exact, ci = closed_form_obstacle(z, c, q0, ZETA, m, M, "fixed")
    err_pdas = float(np.max(np.abs(pdas - exact)))
    log(f"contact problem (c={c}, a={ci['a']:.4f}), nc={nc}: PDAS error vs closed form = {err_pdas:.3e} ({info.iterations} iterations)")
    spectral_lin = None
    betas = (200.0, 1000.0, 5000.0) if not quick else (200.0, 1000.0)
    dts2 = (0.004, 0.002, 0.001, 0.0005) if not quick else (0.004, 0.002)
    tol2 = 1e-6
    tab, csv_rows = {}, []
    for beta in betas:
        for dt in dts2:
            qlt, inf = lie_trotter_obstacle(g, np.full(nc + 1, q0), ZETA, q0, q0, m, M, dt, beta, tol2, 4 * 10**6, "diff_over_dt")
            e_ex = float(np.max(np.abs(qlt - exact)))
            e_pd = float(np.max(np.abs(qlt - pdas)))
            viol = float(max(0.0, np.max(qlt - M)))
            tab[(beta, dt)] = (e_ex, e_pd, viol, inf["iterations"], inf["converged"])
            csv_rows.append([beta, dt, e_ex, e_pd, viol, inf["iterations"], inf["converged"]])
            log(f"LT contact beta={beta:g} dt={dt}: its={inf['iterations']} conv={inf['converged']} err vs closed form={e_ex:.3e} "
                f"err vs PDAS={e_pd:.3e} bound violation={viol:.3e}")
    io.save_csv(out / "lie_trotter_contact.csv", ["beta", "dt", "err_exact", "err_vs_pdas", "violation", "iterations", "converged"], csv_rows)
    rows2 = []
    for beta in betas:
        for dt in dts2:
            e_ex, e_pd, viol, its, conv = tab[(beta, dt)]
            rows2.append([f"${beta:g}$", f"${dt:g}$", io.sci(e_ex, 2), io.sci(e_pd, 2), io.sci(viol, 2), f"{its}"])
    rows2.append("MIDRULE")
    rows2.append(["active set", "--", io.sci(err_pdas, 2), io.sci(0.0), io.sci(0.0), f"{info.iterations}"])
    io.write_latex_table(io.TABLES / "e0_lie_trotter_error.tex",
                         ["$\\beta$", "$\\delta t$", "$\\|q-q_{\\rm exact}\\|_\\infty$", "$\\|q-q_{\\rm AS}\\|_\\infty$",
                          "violation of $M$", "iterations"],
                         rows2, align="rrrrrr",
                         comment=f"E0: Lie-Trotter+penalty (stop: diff/dt<{tol2:g}) vs PDAS, g=2 (contact at M=8), nc=256, fixed bc. "
                                 "Generated by exp_00_verificacion.py")
    # figures
    fig, ax = pl.new_fig(aspect=0.62)
    dts_a = np.array(dts)
    ax.loglog(dts_a, stop_res["diff"], label=r"criterion $\max|q_{n+1}-q_n|<\mathrm{tol}$", **pl.style(1, True))
    ax.loglog(dts_a, stop_res["diff_over_dt"], label=r"criterion $\max|q_{n+1}-q_n|/dt<\mathrm{tol}$", **pl.style(0, True))
    ax.loglog(dts_a, tol / dts_a, color="0.35", ls=":", label=r"$\mathrm{tol}/dt$")
    ax.set_xlabel(r"$dt$")
    ax.set_ylabel(r"final residual $\max|-q''-g|$")
    ax.legend(fontsize=7)
    pl.save_fig(fig, "e0_lie_trotter_stop", io.FIGURES)
    fig, ax = pl.new_fig(aspect=0.62)
    for i, beta in enumerate(betas):
        ax.loglog(dts2, [tab[(beta, dt)][1] for dt in dts2], label=rf"Lie--Trotter, $\beta={beta:g}$", **pl.style(i, True))
    ax.axhline(max(err_pdas, 1e-16), color="0.35", ls=":", label="PDAS (vs closed form)")
    ax.set_xlabel(r"$dt$")
    ax.set_ylabel(r"$\|q-q_{\rm PDAS}\|_\infty$")
    ax.legend(fontsize=7)
    pl.save_fig(fig, "e0_lie_trotter_error", io.FIGURES)
    return dict(stop_residuals=stop_res, contact=csv_rows, err_pdas=err_pdas)


# ----------------------------------------------------------------------------------------
def main(quick: bool = False, workers: int = 1):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t_start = time.perf_counter()
    cfg = Config(N=64 if quick else 128, nz=400, nc=100, kappa=0.0, bc="free", workers=workers)
    grid = make_grid(cfg.N, cfg.R)
    u0 = vortex_beam(grid)
    with io.Logger(out) as log:
        log(f"E0 verification (quick={quick}); config: {cfg.to_dict()}")
        timings = {}
        t = time.perf_counter()
        P, q, dd, (P2, q2) = part_directional(cfg, grid, u0, log, out)
        timings["directional"] = time.perf_counter() - t
        t = time.perf_counter()
        taylor = part_taylor(P, q, cfg, log, out)
        taylor2 = part_taylor(P2, q2, cfg, log, out, fname="e0_taylor_kappa", tag="_pair2")
        cross = part_cross_group2(log, out)
        timings["taylor"] = time.perf_counter() - t
        t = time.perf_counter()
        nzs = (100, 200, 400, 800) if quick else (100, 200, 400, 800, 1600)
        state = part_state(cfg, grid, u0, nzs, 1600 if quick else 3200, log, out)
        timings["state"] = time.perf_counter() - t
        t = time.perf_counter()
        ncs = (25, 50, 100, 200, 400) if quick else (25, 50, 100, 200, 400, 800)
        arrow4 = part_arrow4(ncs, log, out)
        timings["arrow4"] = time.perf_counter() - t
        t = time.perf_counter()
        lt = part_lie_trotter(log, out, quick)
        timings["lie_trotter"] = time.perf_counter() - t
        timings["total"] = time.perf_counter() - t_start
        log("timings (s):", {k: round(v, 1) for k, v in timings.items()})
    io.save_params(out, dict(experiment=NAME, quick=quick, config=cfg, beam="vortex a1=2.5 beta1=3.5",
                             test_control="q=5+0.8 sin(2 pi z/zeta)", target="u[q_ref_E1](zeta) (discrete state map)",
                             seed=20260101, timings_s=timings, taylor=taylor,
                             directional=dd, taylor_pair2=taylor2, cross_group2=cross, state=state, arrow4_fitted_orders={k: v["fitted_order"] for k, v in arrow4.items()
                                                                                if isinstance(v, dict) and "fitted_order" in v},
                             arrow4_dst_continuous_order=arrow4["dst_continuous_order"]))
    return dict(directional=dd, taylor=taylor, state=state, arrow4=arrow4, lt=lt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="N=64 and shorter lists")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    main(a.quick, a.workers)
