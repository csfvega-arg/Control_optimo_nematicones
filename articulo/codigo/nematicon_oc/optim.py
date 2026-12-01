"""Optimisers for the reduced problem ``min_q J_h(q)`` over the box (all share ``ControlProblem``).

Every optimiser returns an ``OptResult`` whose ``history`` records, per iteration:
``J``, tracking term, ``kappa*int qdot^2``, stationarity residual ``||Phi(q)-q||_K``,
step length ``eta``, whether ``J`` increased w.r.t. the previous iterate, and the cumulative
numbers of state / adjoint solves.

The H1 stationarity residual ``||Phi(q) - q||_K`` (``K``-norm of the fourth-arrow step) is the
common yardstick; it vanishes iff ``q`` satisfies the first-order optimality conditions.
"""
from __future__ import annotations

import time
from collections import deque
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize

from .gradient import ControlProblem
from .obstacle import phi_step, project_H1


@dataclass
class OptResult:
    method: str
    q: np.ndarray
    J: float
    tracking: float
    reg: float
    residual: float
    rho: float
    stop_reason: str
    counters: dict
    time: float
    params: dict = field(default_factory=dict)
    history: dict = field(default_factory=dict)

    def summary(self) -> dict:
        d = dict(method=self.method, J=self.J, tracking=self.tracking, reg=self.reg,
                 residual=self.residual, rho=self.rho, stop_reason=self.stop_reason, time=self.time,
                 **{f"n_{k}": v for k, v in self.counters.items()}, params=self.params)
        d["n_iter"] = len(self.history.get("J", [])) - 1
        return d


class _Recorder:
    """Accumulates the per-iteration history."""

    KEYS = ("J", "tracking", "reg", "residual", "rho", "eta", "increase", "n_state", "n_adjoint", "time")

    def __init__(self, prob: ControlProblem):
        self.prob = prob
        self.base = prob.counters.snapshot()
        self.t0 = time.perf_counter()
        self.rho0 = None
        self.h = {k: [] for k in self.KEYS}

    def counts(self):
        c = self.prob.counters
        return c.state - self.base["state"], c.adjoint - self.base["adjoint"]

    def log(self, J, tr, rg, res, eta):
        """Record one iterate. ``res = ||Phi(q)-q||_K``; ``rho = 2 kappa res`` is the common stationarity measure."""
        ns, na = self.counts()
        prev = self.h["J"][-1] if self.h["J"] else None
        rho = 2.0 * self.prob.cfg.kappa * res
        if self.rho0 is None:
            self.rho0 = rho
        for k, v in zip(self.KEYS, (J, tr, rg, res, rho, eta, bool(prev is not None and J > prev * (1 + 1e-14)), ns, na,
                                    time.perf_counter() - self.t0)):
            self.h[k].append(v)

    def converged(self, rtol: float, tol: float = 0.0) -> bool:
        """Common stopping rule: ``rho <= rtol * rho(q_ini)`` (or absolute ``||Phi(q)-q||_K <= tol``)."""
        return self.h["residual"][-1] <= tol or self.h["rho"][-1] <= rtol * self.rho0

    def finish(self, method, q, stop, params) -> OptResult:
        ns, na = self.counts()
        return OptResult(method, q, self.h["J"][-1], self.h["tracking"][-1], self.h["reg"][-1],
                         self.h["residual"][-1], self.h["rho"][-1], stop, {"state": ns, "adjoint": na},
                         time.perf_counter() - self.t0, params,
                         {k: np.array(v) for k, v in self.h.items()})


def _clip_start(prob: ControlProblem, q_ini: np.ndarray | None) -> np.ndarray:
    cfg = prob.cfg
    q = prob.initial_control() if q_ini is None else prob.enforce_bc(q_ini)
    q[prob.free] = np.clip(q[prob.free], cfg.m, cfg.M)
    return q


def _phi_direction(prob: ControlProblem, q: np.ndarray, grad: np.ndarray):
    """``d = Phi(q) - q`` and ``||d||_K`` with ``Phi(q) = P_H1(q - s/(2 kappa))``."""
    cfg = prob.cfg
    s = prob.sobolev_gradient(grad)
    phi, _ = phi_step(q, s, cfg.kappa, prob.mesh.Delta, cfg.m, cfg.M, bc=cfg.bc)
    d = phi - q
    return d, prob.K_norm(d), s


def stationarity_residual(prob: ControlProblem, q: np.ndarray, grad: np.ndarray | None = None) -> float:
    """``||Phi(q) - q||_K`` (computes the gradient if not given)."""
    if grad is None:
        _, grad, _ = prob.value_and_grad(q)
    return _phi_direction(prob, q, grad)[1]


# ---------------------------------------------------------------------------
def fbsm_relajado(prob: ControlProblem, q_ini=None, eta: float = 1.0, n_iter: int = 50, tol: float = 0.0,
                  rtol: float = 1e-6) -> OptResult:
    """Relaxed forward-backward sweep: ``q <- q + eta (Phi(q) - q)`` with fixed ``eta`` (no line search).

    ``eta = 1`` is the pure sweep, ``eta = 0.1`` the relaxation of the notebooks. ``J`` may increase
    (recorded in ``history['increase']``). Performs ``n_iter`` updates and ``n_iter + 1`` gradient evaluations.
    """
    q = _clip_start(prob, q_ini)
    rec = _Recorder(prob)
    stop = "max_iter"
    for k in range(n_iter + 1):
        J, grad, (tr, rg) = prob.value_and_grad(q)
        d, res, _ = _phi_direction(prob, q, grad)
        rec.log(J, tr, rg, res, eta if k > 0 else np.nan)
        if rec.converged(rtol, tol):
            stop = "tol"
            break
        if k == n_iter:
            break
        q = q + eta * d
    return rec.finish("fbsm_relajado", q, stop, dict(eta=eta, n_iter=n_iter, tol=tol, rtol=rtol))


def fbsm_armijo(prob: ControlProblem, q_ini=None, sigma: float = 1e-4, max_iter: int = 50, tol: float = 0.0,
                eta_min: float = 1e-12, warm_start: bool = True, rtol: float = 1e-6) -> OptResult:
    """Same direction ``d = Phi(q) - q`` with Armijo backtracking ``eta in {1, 1/2, 1/4, ...}``.

    Accepts ``eta`` when ``J(q + eta d) <= J(q) + sigma eta grad^T d``; monotone descent guaranteed.
    With ``warm_start=True`` (default; the algorithm of the article) the first trial of each iteration is
    ``min(1, 2 eta_prev)`` (``eta_prev = 1`` at the start) instead of ``1``: fewer rejected trials when ``kappa``
    is small and the full step is almost never accepted. ``warm_start=False`` is the plain backtracking from 1.
    Stops when ``rho <= rtol * rho(q_ini)`` with ``rho = 2 kappa ||Phi(q) - q||_K``.
    """
    q = _clip_start(prob, q_ini)
    rec = _Recorder(prob)
    stop = "max_iter"
    eta_used = np.nan
    for k in range(max_iter + 1):
        J, grad, (tr, rg) = prob.value_and_grad(q)
        d, res, _ = _phi_direction(prob, q, grad)
        rec.log(J, tr, rg, res, eta_used)
        if rec.converged(rtol, tol):
            stop = "tol"
            break
        if k == max_iter:
            break
        slope = float(grad @ d)
        if not slope < 0.0:
            stop = "not_descent"
            break
        eta = min(1.0, 2.0 * eta_used) if (warm_start and eta_used == eta_used) else 1.0
        while True:
            qt = q + eta * d
            Jt = prob.value(qt)  # state solve; cached for the next gradient if accepted
            if Jt <= J + sigma * eta * slope:
                break
            eta *= 0.5
            if eta < eta_min:
                stop = "linesearch_failed"
                break
        if stop == "linesearch_failed":
            break
        q, eta_used = qt, eta
    return rec.finish("fbsm_armijo", q, stop, dict(sigma=sigma, max_iter=max_iter, tol=tol, rtol=rtol, warm_start=warm_start))


def spg_H1(prob: ControlProblem, q_ini=None, max_iter: int = 50, tol: float = 0.0, rtol: float = 1e-6, memory: int = 10,
           gamma: float = 1e-4, tau_min: float = 1e-10, tau_max: float = 1e10) -> OptResult:
    """Spectral projected gradient (Birgin-Martinez-Raydan) in the metric ``K``.

    ``d = P_H1(q - tau s) - q`` with ``s`` the Sobolev gradient, Barzilai-Borwein
    ``tau = (dq^T K dq)/(dq^T dgrad)`` clipped to ``[tau_min, tau_max]`` (first step ``tau = 1/(2 kappa)``)
    and non-monotone (Grippo-Lampariello-Lucidi) line search with the last ``memory`` values of ``J``.
    """
    cfg = prob.cfg
    Delta = prob.mesh.Delta
    q = _clip_start(prob, q_ini)
    rec = _Recorder(prob)
    tau = 1.0 / (2.0 * cfg.kappa)
    Jhist: deque = deque(maxlen=memory)
    J, grad, (tr, rg) = prob.value_and_grad(q)
    stop = "max_iter"
    lam_used = np.nan
    for k in range(max_iter + 1):
        _, res, s = _phi_direction(prob, q, grad)
        rec.log(J, tr, rg, res, lam_used)
        Jhist.append(J)
        if rec.converged(rtol, tol):
            stop = "tol"
            break
        if k == max_iter:
            break
        w = q - tau * s
        p, _ = project_H1(w, Delta, cfg.m, cfg.M, bc=cfg.bc)
        d = p - q
        slope = float(grad @ d)
        if not slope < 0.0:
            stop = "not_descent"
            break
        Jref = max(Jhist)
        lam = 1.0
        while True:
            qt = q + lam * d
            Jt = prob.value(qt)
            if Jt <= Jref + gamma * lam * slope:
                break
            # safeguarded quadratic interpolation
            den = 2.0 * (Jt - J - lam * slope)
            new = -slope * lam**2 / den if den > 0 else 0.5 * lam
            lam = min(max(new, 0.1 * lam), 0.9 * lam)
            if lam < 1e-14:
                stop = "linesearch_failed"
                break
        if stop == "linesearch_failed":
            break
        Jn, gn, (trn, rgn) = prob.value_and_grad(qt)
        dq = qt - q
        dg = gn - grad
        sy = float(dq @ dg)
        tau = tau_max if sy <= 0.0 else float(np.clip(prob.mesh.seminorm2(dq) / sy, tau_min, tau_max))
        q, J, grad, tr, rg, lam_used = qt, Jn, gn, trn, rgn, lam
    return rec.finish("spg_H1", q, stop, dict(max_iter=max_iter, tol=tol, rtol=rtol, memory=memory, gamma=gamma))


def lbfgsb(prob: ControlProblem, q_ini=None, max_fun: int = 60, max_iter: int = 10**6, ftol: float = 1e-16,
           gtol: float = 1e-14, maxcor: int = 20, rtol: float = 1e-6, tol: float = 0.0) -> OptResult:
    """``scipy`` L-BFGS-B on the free nodal values with the Euclidean gradient and bounds ``[m, M]``.

    ``max_fun`` bounds the number of function+gradient evaluations (each = 1 state + 1 adjoint solve).
    The history has one entry per *iteration* (accepted iterate).
    """
    cfg = prob.cfg
    q0 = _clip_start(prob, q_ini)
    rec = _Recorder(prob)
    sl = prob.free
    store: dict[bytes, tuple] = {}

    def full(x):
        q = q0.copy()
        q[sl] = x
        return q

    def fg(x):
        q = full(x)
        J, g, parts = prob.value_and_grad(q)
        store[prob._key(q)] = (J, g, parts, q)
        return J, g[sl]

    last_key = [None]

    def log_point(x, eta=np.nan):
        q = full(x)
        key = prob._key(q)
        last_key[0] = key
        if key not in store:
            fg(x)
        J, g, (tr, rg), _ = store[key]
        res = _phi_direction(prob, q, g)[1]
        rec.log(J, tr, rg, res, eta)

    x0 = q0[sl].copy()
    log_point(x0)

    def cb(xk):
        log_point(xk)
        if rec.converged(rtol, tol):  # common stopping rule (rho <= rtol rho0)
            raise StopIteration

    out = minimize(fg, x0, jac=True, method="L-BFGS-B", bounds=[(cfg.m, cfg.M)] * x0.size, callback=cb,
                   options=dict(maxfun=max_fun, maxiter=max_iter, ftol=ftol, gtol=gtol, maxcor=maxcor))
    qf = full(out.x)
    if prob._key(qf) != last_key[0]:  # make sure the last logged iterate is the returned one
        log_point(out.x)
    return rec.finish("lbfgsb", qf, out.message if isinstance(out.message, str) else str(out.message),
                      dict(max_fun=max_fun, ftol=ftol, gtol=gtol, maxcor=maxcor, rtol=rtol, nit=int(out.nit), nfev=int(out.nfev)))


def pg_L2_armijo(prob: ControlProblem, q_ini=None, sigma: float = 1e-4, max_iter: int = 50, tol: float = 0.0,
                 alpha0: float | None = None, rtol: float = 1e-6) -> OptResult:
    """Euclidean projected gradient with Armijo along the projection arc (mesh-dependent metric).

    ``q(alpha) = clip(q - alpha grad)``; accept when ``J(q(alpha)) <= J + sigma grad^T (q(alpha) - q)``.
    The trial step doubles after each acceptance (``alpha`` starts at ``Delta/(8 kappa)``).
    """
    cfg = prob.cfg
    q = _clip_start(prob, q_ini)
    rec = _Recorder(prob)
    alpha = prob.mesh.Delta / (8.0 * cfg.kappa) if alpha0 is None else alpha0
    stop = "max_iter"
    a_used = np.nan
    for k in range(max_iter + 1):
        J, grad, (tr, rg) = prob.value_and_grad(q)
        _, res, _ = _phi_direction(prob, q, grad)
        rec.log(J, tr, rg, res, a_used)
        if rec.converged(rtol, tol):
            stop = "tol"
            break
        if k == max_iter:
            break
        a = 2.0 * alpha
        while True:
            qt = q.copy()
            qt[prob.free] = np.clip(q[prob.free] - a * grad[prob.free], cfg.m, cfg.M)
            dq = qt - q
            slope = float(grad @ dq)
            if slope >= 0.0 and np.max(np.abs(dq)) == 0.0:
                stop = "stationary"
                break
            Jt = prob.value(qt)
            if Jt <= J + sigma * slope:
                break
            a *= 0.5
            if a < 1e-30:
                stop = "linesearch_failed"
                break
        if stop in ("stationary", "linesearch_failed"):
            break
        q, alpha, a_used = qt, a, a
    return rec.finish("pg_L2_armijo", q, stop, dict(sigma=sigma, max_iter=max_iter, tol=tol, rtol=rtol))


def production_solve(prob: ControlProblem, q_ini=None, budget: int = 800, rtol: float = 1e-6) -> dict:
    """Production protocol of the article: two independent solvers from the same start.

    Runs ``spg_H1`` and ``lbfgsb`` with a budget of ``budget`` gradient evaluations each and the common
    stopping rule ``rho <= rtol * rho(q_ini)``. The "computed optimum" is the control of lowest ``J``.
    Returns a dict with both ``OptResult`` objects, the name of the best one and the discrepancy between
    the two controls (``inf`` norm and ``K`` norm).
    """
    r_spg = spg_H1(prob, q_ini, max_iter=budget - 1, rtol=rtol)
    r_lbf = lbfgsb(prob, q_ini, max_fun=budget, rtol=rtol)
    res = {"spg_H1": r_spg, "lbfgsb": r_lbf}
    best = min(res, key=lambda k: res[k].J)
    d = r_spg.q - r_lbf.q
    return dict(results=res, best=best, q=res[best].q, J=res[best].J,
                diff_inf=float(np.max(np.abs(d))), diff_K=prob.K_norm(d))
