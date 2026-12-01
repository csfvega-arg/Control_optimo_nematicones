"""Pilot runs to fix the parameters of the experiments (not part of the article's results).

  1. timings of one state solve / one full gradient for N in {64,128,256}
  2. scale of the tracking term for simple controls (to choose kappa)
  3. N- and nz-dependence of u(zeta)
  4. short E1 run (kappa=1e-3, N=64, free bc) with the five optimisers
  5. Gaussian beam: width / peak along z and at z=zeta for several amplitudes and controls

Outputs: articulo/resultados/piloto/{params.json, log.txt, *.csv, *.npz}, articulo/figuras/piloto_*.pdf
Run: python articulo/codigo/experiments/piloto.py [--quick] [--sections 1,2,3,4,5]
"""
from __future__ import annotations

import argparse
import time

import _common  # noqa: F401
import numpy as np

from nematicon_oc import io_utils as io
from nematicon_oc import plotting as pl
from nematicon_oc.config import Config
from nematicon_oc.diagnostics import edge_mass_fraction, peak_intensity, rel_l2_diff, rms_width
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.optim import fbsm_armijo, fbsm_relajado, lbfgsb, spg_H1
from nematicon_oc.problems import gaussian_beam, make_target, nodal, q_constant, q_ref_E1, q_sine, vortex_beam

NAME = "piloto"


def sec1_timings(log, out, quick, workers_list=(1, 4)):
    rows = []
    for N in ((64, 128) if quick else (64, 128, 256)):
        for w in workers_list:
            cfg = Config(N=N, nz=400, nc=100, kappa=1e-3, workers=w)
            grid = make_grid(N, cfg.R)
            u0 = vortex_beam(grid)
            u1 = make_target(cfg, grid, u0, nodal(q_ref_E1, cfg))
            P = ControlProblem(cfg, u0, u1, grid=grid)
            q = np.full(101, 5.0)
            q2 = q + 1e-3 * np.arange(101)  # different point to defeat the cache
            P.value(q)  # warm-up (allocates buffers)
            t_state = []
            for k in range(2):
                qq = q + 1e-6 * (k + 1) * np.arange(101)
                t = time.perf_counter(); P.solve_state(qq, store=False); t_state.append(time.perf_counter() - t)
            t_state_store = []
            for k in range(2):
                qq = q + 1e-5 * (k + 1) * np.arange(101)
                t = time.perf_counter(); P.solve_state(qq, store=True); t_state_store.append(time.perf_counter() - t)
            t_grad = []
            for k in range(2):
                qq = q2 + 1e-5 * k * np.arange(101)
                t = time.perf_counter(); P.value_and_grad(qq); t_grad.append(time.perf_counter() - t)
            r = [N, w, min(t_state), min(t_state_store), min(t_grad)]
            rows.append(r)
            log(f"N={N} workers={w}: state solve {r[2]:.2f} s (store {r[3]:.2f} s), full gradient (state+adjoint) {r[4]:.2f} s")
            del P
    io.save_csv(out / "timings.csv", ["N", "workers", "t_state_s", "t_state_store_s", "t_gradient_s"], rows)
    return rows


def _problem(N, nz=400, nc=100, kappa=1e-3, bc="free", u0fun=vortex_beam, workers=1):
    cfg = Config(N=N, nz=nz, nc=nc, kappa=kappa, bc=bc, workers=workers)
    grid = make_grid(N, cfg.R)
    return cfg, grid, u0fun(grid)


def sec2_tracking_scale(log, out, quick):
    N = 64 if quick else 128
    cfg, grid, u0 = _problem(N)
    qref = nodal(q_ref_E1, cfg)
    u1 = make_target(cfg, grid, u0, qref)
    P = ControlProblem(cfg, u0, u1, grid=grid)
    controls = {"q=5": np.full(101, 5.0), "q=4.2": np.full(101, 4.2), "q=6": np.full(101, 6.0),
                "q=7": np.full(101, 7.0), "q=8": np.full(101, 8.0), "q=9": np.full(101, 9.0),
                "q=5+sin(2 pi z/zeta)": nodal(lambda z: q_sine(z, cfg.zeta), cfg), "q_ref": qref}
    rows = []
    log(f"u0 mass ||u0||^2 = {grid.norm2(u0):.5f};  ||u1||^2 = {grid.norm2(u1):.5f}; N={N}")
    for name, q in controls.items():
        u = P.solve_state(q, store=False)
        T = grid.norm2(u - u1)
        n2 = grid.norm2(u)
        rows.append([name, T, n2, T / grid.norm2(u1)])
        log(f"{name:24s} T(q)=||u[q](zeta)-u[q_ref](zeta)||^2={T:.5e}   ||u[q](zeta)||^2={n2:.5f}   T/||u1||^2={T / grid.norm2(u1):.4e}"
            f"   regulariser int qdot^2={P.mesh.seminorm2(q):.4f}")
    io.save_csv(out / "tracking_scale.csv", ["control", "T", "norm2_u_zeta", "T_over_norm2_u1"], rows)
    return rows


def sec3_resolution(log, out, quick):
    res = {}
    # N dependence (nz=400, nc=100), two controls
    Ns = (32, 64, 128) if quick else (64, 128, 256)
    for cname in ("q_ref", "q=7"):
        sols = {}
        for N in Ns:
            cfg, grid, u0 = _problem(N)
            q = nodal(q_ref_E1, cfg) if cname == "q_ref" else np.full(101, 7.0)
            P = ControlProblem(cfg, u0, u0, grid=grid)
            sols[N] = (grid, P.solve_state(q, store=False))
            del P
        gref, uref = sols[Ns[-1]]
        for N in Ns[:-1]:
            g, u = sols[N]
            d = rel_l2_diff(g, u, gref, uref)
            res[f"N{N}_vs_N{Ns[-1]}|{cname}"] = d
            log(f"[{cname}] nz=400: rel L2 diff u(zeta), N={N} vs N={Ns[-1]}: {d:.3e}")
        if len(Ns) == 3:
            g, u = sols[Ns[1]]
            d = rel_l2_diff(g, u, gref, uref)
    # nz dependence (N=128 [64 quick]), nc=50 so that 4 nc | nz for nz in {200,400,800}
    N = 64 if quick else 128
    for cname in ("q_ref", "q=7"):
        sols = {}
        for nz in (200, 400, 800):
            cfg, grid, u0 = _problem(N, nz=nz, nc=50)
            q = nodal(q_ref_E1, cfg) if cname == "q_ref" else np.full(51, 7.0)
            P = ControlProblem(cfg, u0, u0, grid=grid)
            sols[nz] = P.solve_state(q, store=False)
            del P
        for nz in (200, 400):
            d = float(np.sqrt(grid.norm2(sols[nz] - sols[800]) / grid.norm2(sols[800])))
            res[f"nz{nz}_vs_nz800|{cname}"] = d
            log(f"[{cname}] N={N}, nc=50: rel L2 diff u(zeta), nz={nz} vs nz=800: {d:.3e}")
    io.save_json(out / "resolution.json", res)
    return res


def sec4_E1_short(log, out, quick):
    N = 32 if quick else 64
    budget = 20 if quick else 59
    cfg, grid, u0 = _problem(N, kappa=1e-3, bc="free")
    qref = nodal(q_ref_E1, cfg)
    u1 = make_target(cfg, grid, u0, qref)
    P = ControlProblem(cfg, u0, u1, grid=grid)
    Z = np.linspace(0, cfg.zeta, cfg.nc + 1)
    q_start = np.full(101, 5.0)
    runs = {
        "fbsm eta=1": lambda: fbsm_relajado(P, q_start, eta=1.0, n_iter=budget),
        "fbsm eta=0.1": lambda: fbsm_relajado(P, q_start, eta=0.1, n_iter=budget),
        "fbsm Armijo": lambda: fbsm_armijo(P, q_start, max_iter=budget),
        "SPG-H1": lambda: spg_H1(P, q_start, max_iter=budget),
        "L-BFGS-B": lambda: lbfgsb(P, q_start, max_fun=budget + 1),
    }
    Jstart = P.value(q_start)
    log(f"E1 short run: N={N}, kappa={cfg.kappa}, bc=free, start q=5: J(start)={Jstart:.5e}; J(q_ref)={P.value(qref):.5e} "
        f"(tracking 0, regulariser {P.regularization(qref):.5e})")
    summary, arrays = {}, {}
    for name, f in runs.items():
        P.counters.state = P.counters.adjoint = 0
        t = time.perf_counter()
        r = f()
        dq = r.q - qref
        e2 = float(np.sqrt(np.sum(np.r_[0.5, np.ones(len(dq) - 2), 0.5] * dq**2) * cfg.zeta / cfg.nc))
        einf = float(np.max(np.abs(dq)))
        h = r.history
        summary[name] = dict(J=r.J, tracking=r.tracking, reg=r.reg, residual=r.residual, err_L2=e2, err_inf=einf,
                             n_state=r.counters["state"], n_adjoint=r.counters["adjoint"], n_increase=int(h["increase"].sum()),
                             iterations=len(h["J"]) - 1, time_s=time.perf_counter() - t, stop=str(r.stop_reason))
        arrays[name] = dict(q=r.q, **{k: v for k, v in h.items()})
        log(f"{name:13s}: J_final={r.J:.5e} (track {r.tracking:.3e}, reg {r.reg:.3e}) residual={r.residual:.3e} "
            f"||q-q_ref||_L2={e2:.3f} inf={einf:.3f} state/adjoint solves={r.counters['state']}/{r.counters['adjoint']} "
            f"J-increases={int(h['increase'].sum())} iters={len(h['J']) - 1} time={time.perf_counter() - t:.0f}s")
        log("    J history (first 12): " + ", ".join(f"{x:.3e}" for x in h["J"][:12]))
        log("    J history (last 5): " + ", ".join(f"{x:.3e}" for x in h["J"][-5:]))
    np.savez(out / "E1_short.npz", Z=Z, q_ref=qref, **{f"{k.replace(' ', '_')}__{kk}": vv for k, v in arrays.items() for kk, vv in v.items()})
    io.save_json(out / "E1_short_summary.json", summary)
    # figures: J history vs gradient evaluations, controls
    fig, ax = pl.new_fig(aspect=0.62)
    for i, (name, a) in enumerate(arrays.items()):
        ng = a["n_adjoint"] if name != "L-BFGS-B" else a["n_adjoint"]
        ax.semilogy(ng, a["J"], label=name, **pl.style(i, True, markevery=max(1, len(ng) // 8)))
    ax.set_xlabel("gradient evaluations (adjoint solves)")
    ax.set_ylabel(r"$J_h(q)$")
    ax.legend(fontsize=7)
    pl.save_fig(fig, "piloto_E1_J", io.FIGURES)
    fig, ax = pl.new_fig(aspect=0.62)
    ax.plot(Z, qref, color="0.2", lw=2.2, label=r"$q_{\rm ref}$")
    ax.plot(Z, q_start, color="0.6", ls=":", label=r"start")
    for i, (name, a) in enumerate(arrays.items()):
        ax.plot(Z, a["q"], label=name, **pl.style(i))
    ax.set_xlabel(r"$z$")
    ax.set_ylabel(r"$q(z)$")
    ax.legend(fontsize=7, ncol=2)
    pl.save_fig(fig, "piloto_E1_q", io.FIGURES)
    return summary


def sec5_gaussian(log, out, quick):
    N = 64 if quick else 128
    w0 = 3.0
    rows_a, curves = [], {}
    amps = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0)  # 1-4 requested; 5-8 added (vortex beam has mass ~ a=7.2 Gaussian)
    for a in amps:
        cfg, grid, u0 = _problem(N, u0fun=lambda g, a=a: gaussian_beam(g, a, w0))
        P = ControlProblem(cfg, u0, u0, grid=grid)
        P.solve_state(np.full(101, 5.0), store=True)
        idx = np.arange(0, cfg.nz + 1, 10)
        zs = idx * cfg.zeta / cfg.nz
        w = np.array([rms_width(grid, P.U[n]) for n in idx])
        pk = np.array([peak_intensity(P.U[n]) for n in idx])
        edge = edge_mass_fraction(grid, P.U[cfg.nz])
        curves[a] = (zs, w, pk)
        imin = int(np.argmin(w))
        rows_a.append([a, w[0], w[-1], w.min(), zs[imin], pk[0], pk.max(), zs[int(np.argmax(pk))], pk[-1], edge])
        log(f"a={a}: w(0)={w[0]:.4f} w(zeta)={w[-1]:.4f} min w={w.min():.4f} at z={zs[imin]:.2f}; peak I(0)={pk[0]:.4f} "
            f"max I={pk.max():.4f} at z={zs[int(np.argmax(pk))]:.2f}, I(zeta)={pk[-1]:.4f}; edge-mass fraction at zeta={edge:.1e}; "
            f"mass={grid.norm2(u0):.4f}")
        log("   w(z): " + ", ".join(f"{z:.1f}:{x:.3f}" for z, x in zip(zs[::4], w[::4])))
        log("   I_peak(z): " + ", ".join(f"{z:.1f}:{x:.3f}" for z, x in zip(zs[::4], pk[::4])))
        del P
    io.save_csv(out / "gaussian_q5_along_z_summary.csv",
                ["a", "w0_rms", "w_zeta", "w_min", "z_wmin", "I0", "I_max", "z_Imax", "I_zeta", "edge_mass_zeta"], rows_a)
    np.savez(out / "gaussian_q5_curves.npz", **{f"a{a:g}_{k}": v for a, (z, w, p) in curves.items()
                                                for k, v in (("z", z), ("w", w), ("peak", p))})
    # output width/peak for q = 4.2, 5, 7
    rows_q = []
    for a in amps:
        cfg, grid, u0 = _problem(N, u0fun=lambda g, a=a: gaussian_beam(g, a, w0))
        P = ControlProblem(cfg, u0, u0, grid=grid)
        for qv in (4.2, 5.0, 7.0):
            u = P.solve_state(np.full(101, qv), store=False)
            rows_q.append([a, qv, rms_width(grid, u), peak_intensity(u)])
            log(f"a={a} q={qv}: w(zeta)={rows_q[-1][2]:.4f}  I_peak(zeta)={rows_q[-1][3]:.4f}")
        del P
    io.save_csv(out / "gaussian_output_vs_q.csv", ["a", "q", "w_zeta", "I_peak_zeta"], rows_q)
    # resolution check for the largest amplitudes (width/peak at zeta: nz=400 vs 800, N=128 vs N)
    for a in (6.0, 8.0):
        r = {}
        for tag, (NN, nz) in {"base": (N, 400), "nz800": (N, 800), "N2x": (2 * N, 400)}.items():
            cfg, grid, u0 = _problem(NN, nz=nz, u0fun=lambda g, a=a: gaussian_beam(g, a, w0))
            u = ControlProblem(cfg, u0, u0, grid=grid).solve_state(np.full(101, 5.0), store=False)
            r[tag] = (rms_width(grid, u), peak_intensity(u))
        log(f"resolution check a={a}, q=5: (w, I_peak) at zeta: " + "; ".join(f"{k}: ({v[0]:.5f}, {v[1]:.4f})" for k, v in r.items()))
    fig, axs = pl.new_fig(aspect=0.5, ncols=2)
    for i, a in enumerate(amps):
        z, w, p = curves[a]
        axs[0].plot(z, w, label=f"$a={a:g}$", **pl.style(i))
        axs[1].plot(z, p, **pl.style(i))
    axs[0].set_xlabel(r"$z$"); axs[0].set_ylabel(r"RMS width $w(z)$"); axs[0].legend(fontsize=7)
    axs[1].set_xlabel(r"$z$"); axs[1].set_ylabel(r"peak $|u|^2$")
    pl.save_fig(fig, "piloto_gaussian_q5", io.FIGURES)
    return rows_a, rows_q


def main(quick=False, sections=(1, 2, 3, 4, 5)):
    io.set_quick(quick)
    out = io.outdir(NAME)
    t0 = time.perf_counter()
    res = {}
    with io.Logger(out) as log:
        log(f"Pilot (quick={quick}), sections {sections}")
        for s, f in ((1, sec1_timings), (2, sec2_tracking_scale), (3, sec3_resolution), (4, sec4_E1_short), (5, sec5_gaussian)):
            if s in sections:
                log(f"\n===== section {s}: {f.__name__} =====")
                t = time.perf_counter()
                res[s] = f(log, out, quick)
                log(f"(section {s} took {time.perf_counter() - t:.0f} s)")
        log(f"total {time.perf_counter() - t0:.0f} s")
    io.save_params(out, dict(experiment=NAME, quick=quick, sections=list(sections), total_time_s=time.perf_counter() - t0,
                             defaults=Config().to_dict(), vortex="a1=2.5, beta1=3.5", gaussian="a exp(-r^2/w0^2), w0=3, a in {1..8}",
                             E1_short="kappa=1e-3, N=64, free bc, budget ~60 gradients"))
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--sections", default="1,2,3,4,5")
    a = ap.parse_args()
    main(a.quick, tuple(int(s) for s in a.sections.split(",")))
