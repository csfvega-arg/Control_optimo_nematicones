"""Write ``resultados/parametros_optimizadores.json``: the effective constants of the optimisers, read from the code
(``inspect`` signatures of ``nematicon_oc.optim``) and the budgets stored in the ``params.json`` of each experiment.

  python experiments/parametros_optimizadores.py
"""
import inspect
import json

import _common as C  # noqa: F401

from nematicon_oc import io_utils as io
from nematicon_oc import optim


def defaults(fn):
    return {k: v.default for k, v in inspect.signature(fn).parameters.items() if v.default is not inspect._empty}


def main():
    d = {
        "common_stopping_rule": "rho = 2 kappa ||Phi(q) - q||_K <= rtol * rho(q_ini)  (rtol = 1e-6 unless stated; 1e-3 in E5(v)) or gradient budget",
        "spg_H1": dict(defaults(optim.spg_H1), first_step_tau="1/(2 kappa)", armijo_constant="gamma (nonmonotone, memory = `memory`)",
                       line_search="halving-safeguarded quadratic interpolation: lambda_new in [0.1, 0.9] lambda; lambda < 1e-14 -> failure",
                       spectral_step="Barzilai-Borwein tau = dq^T K dq / dq^T dgrad (euclidean gradient), clipped to [tau_min, tau_max]; tau_max if dq^T dgrad <= 0"),
        "lbfgsb": dict(defaults(optim.lbfgsb), implementation="scipy.optimize.minimize(method='L-BFGS-B'), euclidean gradient on free nodal values, bounds [m, M]",
                       stop="callback raises StopIteration when rho <= rtol*rho0; otherwise scipy criteria (ftol, gtol) or max_fun"),
        "fbsm_armijo": dict(defaults(optim.fbsm_armijo), backtracking_factor=0.5, first_trial="min(1, 2 eta_prev) (eta_prev = 1 at the start) if warm_start else 1",
                            accepted_if="J(q + eta d) <= J(q) + sigma eta grad^T d", stop="rho <= rtol * rho0, or not-a-descent-direction, or eta < eta_min, or max_iter"),
        "fbsm_relajado": defaults(optim.fbsm_relajado),
        "pg_L2_armijo": dict(defaults(optim.pg_L2_armijo), initial_alpha="Delta/(8 kappa); trial alpha = 2*alpha_prev, halved until Armijo"),
        "budgets_from_params_json": {},
    }
    for p in sorted(io.RESULTS.glob("exp_*/params.json")):
        pj = json.loads(p.read_text())
        keep = {k: v for k, v in pj.items() if any(t in k.lower() for t in ("budget", "solver", "production", "refinement", "iterations", "rtol", "solvers", "exploration"))}
        d["budgets_from_params_json"][p.parent.name] = keep
    d["environment"] = io.environment_info()
    (io.RESULTS / "parametros_optimizadores.json").write_text(json.dumps(d, indent=2, default=io._jsonable) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in d.items() if k != "budgets_from_params_json"}, indent=1, default=io._jsonable))


if __name__ == "__main__":
    main()
