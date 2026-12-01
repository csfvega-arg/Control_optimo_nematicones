"""Shared helpers of the experiment scripts (cached production solves, summaries, small utilities)."""
import json
import sys
import time
from pathlib import Path

CODE = Path(__file__).resolve().parents[1]
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))

import numpy as np  # noqa: E402

from nematicon_oc import io_utils as io  # noqa: E402
from nematicon_oc.config import Config  # noqa: E402
from nematicon_oc.gradient import ControlProblem  # noqa: E402
from nematicon_oc.grid import make_grid  # noqa: E402
from nematicon_oc.optim import production_solve  # noqa: E402
from nematicon_oc.problems import make_target, nodal, q_ref_E1, vortex_beam  # noqa: E402


def l2_P1(d: np.ndarray, Delta: float) -> float:
    """Exact L2 norm of the P1 function with nodal values ``d``."""
    a, b = d[:-1], d[1:]
    return float(np.sqrt(Delta / 3.0 * np.sum(a * a + a * b + b * b)))


def vortex_problem(N=64, nz=400, nc=100, kappa=1e-3, bc="fixed", nu=200.0, R=20.0, target=None):
    """Vortex-beam problem. ``target``: nodal control used to generate ``u1`` (default ``q_ref_E1``)
    or a callable ``(cfg, grid, u0) -> u1``."""
    cfg = Config(N=N, R=R, nu=nu, nz=nz, nc=nc, kappa=kappa, bc=bc)
    grid = make_grid(N, R)
    u0 = vortex_beam(grid)
    if callable(target):
        u1 = target(cfg, grid, u0)
    else:
        qt = nodal(q_ref_E1, cfg) if target is None else target
        u1 = make_target(cfg, grid, u0, qt)
    return ControlProblem(cfg, u0, u1, grid=grid)


def q_summary(prob: ControlProblem, q: np.ndarray, qref: np.ndarray | None = None) -> dict:
    """Objective parts, stationarity measures and (optionally) distance to a reference control."""
    from nematicon_oc.optim import _phi_direction

    J, grad, (tr, rg) = prob.value_and_grad(q)
    _, res, _ = _phi_direction(prob, q, grad)
    D = prob.mesh.Delta
    out = dict(J=J, T=tr, reg=rg, qdot_norm2=prob.mesh.seminorm2(q), res_K=res, rho=2 * prob.cfg.kappa * res)
    if qref is not None:
        out.update(err_L2=l2_P1(q - qref, D), err_inf=float(np.max(np.abs(q - qref))), err_K=prob.K_norm(q - qref))
    return out


def opt_row(r) -> dict:
    """Compact JSON-able summary of an ``OptResult``."""
    return dict(method=r.method, J=r.J, T=r.tracking, reg=r.reg, rho=r.rho, res_K=r.residual,
                rho0=float(r.history["rho"][0]), n_state=r.counters["state"], n_adjoint=r.counters["adjoint"],
                n_increase=int(np.sum(r.history["increase"])), iterations=len(r.history["J"]) - 1,
                time_s=r.time, stop=str(r.stop_reason))


def cached_production(base: Path, prob: ControlProblem, budget: int, rtol: float, log, force=False, q_ini=None) -> dict:
    """Run ``production_solve`` (spg_H1 + lbfgsb) or load the cached result ``base.{json,npz}``.

    Returns ``dict(q_spg, q_lbfgsb, q (best), best, summary={method: row}, diff_inf, diff_K, hist={...})``.
    """
    base = Path(base)
    jp, zp = base.with_suffix(".json"), base.with_suffix(".npz")
    if jp.exists() and zp.exists() and not force:
        d = json.loads(jp.read_text())
        z = np.load(zp)
        log(f"[cache] {base.name}: loaded")
        d["q_spg"], d["q_lbfgsb"] = z["q_spg_H1"], z["q_lbfgsb"]
        d["q"] = z["q_" + d["best"]]
        d["hist"] = {m: {k.split("__", 1)[1]: z[k] for k in z.files if k.startswith(m + "__")}
                     for m in ("spg_H1", "lbfgsb")}
        return d
    t = time.perf_counter()
    res = production_solve(prob, q_ini, budget=budget, rtol=rtol)
    summ = {m: opt_row(r) for m, r in res["results"].items()}
    d = dict(best=res["best"], J=res["J"], diff_inf=res["diff_inf"], diff_K=res["diff_K"], summary=summ,
             budget=budget, rtol=rtol, wall_s=time.perf_counter() - t, config=prob.cfg.to_dict())
    jp.write_text(json.dumps(d, indent=2, default=io._jsonable) + "\n")
    arrays = {}
    for m, r in res["results"].items():
        arrays["q_" + m] = r.q
        for k, v in r.history.items():
            arrays[f"{m}__{k}"] = v
    np.savez(zp, **arrays)
    for m, row in summ.items():
        log(f"{base.name} {m}: J={row['J']:.6e} T={row['T']:.3e} reg={row['reg']:.3e} rho={row['rho']:.3e} "
            f"(rho/rho0={row['rho'] / max(row['rho0'], 1e-300):.2e}) solves(state/adj)={row['n_state']}/{row['n_adjoint']} "
            f"time={row['time_s']:.0f}s stop={row['stop'][:40]}")
    log(f"{base.name}: best={res['best']}  ||q_spg-q_lbfgsb||_inf={res['diff_inf']:.3e}  K-norm={res['diff_K']:.3e}")
    d["q_spg"], d["q_lbfgsb"], d["q"] = res["results"]["spg_H1"].q, res["results"]["lbfgsb"].q, res["q"]
    d["hist"] = {m: r.history for m, r in res["results"].items()}
    return d


def kappa_tag(k: float) -> str:
    return f"{k:.0e}".replace("+", "")


def target_scaled(s: float):
    """Target factory: ``u1 = s u_sc(s x)`` with ``u_sc = u[q == 5](zeta)`` (widened by 1/s, mass preserved)."""
    from nematicon_oc.problems import dilate

    def f(cfg, grid, u0):
        P = ControlProblem(cfg, u0, u0, grid=grid)
        u_sc = P.solve_state(np.full(cfg.nc + 1, cfg.q0), store=False)
        return dilate(grid, u_sc, s)
    return f


def open_log(out: Path, append: bool):
    """Return ``(file, log)`` where ``log(*args)`` prints and appends to ``out/log.txt``."""
    f = open(out / "log.txt", "a" if append else "w", encoding="utf-8")

    def log(*a):
        msg = " ".join(str(x) for x in a)
        f.write(msg + "\n")
        f.flush()
        print(msg, flush=True)
    return f, log


def cached_opt(base: Path, runner, log, force=False) -> dict:
    """Run ``runner()`` (returns an ``OptResult``) or load the cached ``base.{json,npz}``. Returns ``dict(q, hist, row)``."""
    base = Path(base)
    jp, zp = base.with_suffix(".json"), base.with_suffix(".npz")
    if jp.exists() and zp.exists() and not force:
        z = np.load(zp)
        log(f"[cache] {base.name}")
        return dict(q=z["q"], hist={k.split("__", 1)[1]: z[k] for k in z.files if k.startswith("h__")}, row=json.loads(jp.read_text()))
    r = runner()
    row = opt_row(r)
    row["params"] = r.params
    jp.write_text(json.dumps(row, indent=2, default=io._jsonable) + "\n")
    np.savez(zp, q=r.q, **{f"h__{k}": v for k, v in r.history.items()})
    log(f"{base.name}: J={r.J:.6e} T={r.tracking:.3e} rho={r.rho:.3e} (rho/rho0={r.rho / max(r.history['rho'][0], 1e-300):.2e}) "
        f"solves={r.counters['state']}/{r.counters['adjoint']} increases={row['n_increase']} time={r.time:.0f}s stop={str(r.stop_reason)[:40]}")
    return dict(q=r.q, hist=r.history, row=row)


def proj_grad_norm(prob: ControlProblem, q: np.ndarray, grad: np.ndarray | None = None) -> float:
    """Sup norm of the Euclidean projected nodal gradient ``q - P_[m,M](q - grad)`` on the free nodes."""
    if grad is None:
        _, grad, _ = prob.value_and_grad(q)
    cfg = prob.cfg
    sl = prob.free
    return float(np.max(np.abs(q[sl] - np.clip(q[sl] - grad[sl], cfg.m, cfg.M))))
