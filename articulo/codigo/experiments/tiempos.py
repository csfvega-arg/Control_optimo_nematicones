"""Timing of one cost + gradient evaluation (state + adjoint), nz=400, nc=100, 1 thread, on an otherwise idle machine.

Median of 5 repetitions after one warm-up. Run it with NO other compute process running (the script records the load average).

  python experiments/tiempos.py
Output: resultados/tiempos_sin_carga.json
"""
import os
import platform
import statistics
import time

import _common as C
import numpy as np

from nematicon_oc import io_utils as io


def cpu_model():
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def main():
    out = {}
    load = os.getloadavg()
    for N in (64, 128):
        P = C.vortex_problem(N=N, nz=400, nc=100, kappa=1e-3, bc="fixed")
        q = np.full(101, 5.0)
        P.value_and_grad(q)  # warm-up (allocates the state buffers)
        ts, ts_state = [], []
        for k in range(5):
            qq = q + 1e-3 * (k + 1) * np.sin(np.linspace(0, np.pi, 101))  # different control each time (defeats the state cache)
            t = time.perf_counter()
            P.value_and_grad(qq)
            ts.append(time.perf_counter() - t)
        for k in range(5):
            qq = q + 2e-3 * (k + 1) * np.sin(np.linspace(0, np.pi, 101))
            t = time.perf_counter()
            P.solve_state(qq, store=False)
            ts_state.append(time.perf_counter() - t)
        out[f"N{N}"] = dict(median_cost_plus_gradient_s=statistics.median(ts), all_cost_plus_gradient_s=ts, median_state_only_s=statistics.median(ts_state), all_state_only_s=ts_state)
        print(f"N={N}: cost+gradient median {out[f'N{N}']['median_cost_plus_gradient_s']:.3f} s ({ts}); state only median {out[f'N{N}']['median_state_only_s']:.3f} s")
        del P
    d = dict(description="cost + gradient (1 state solve + 1 adjoint solve), nz=400, nc=100, workers=1, vortex beam, bc fixed; median of 5 after 1 warm-up",
             results=out, loadavg_1min_before=load[0], machine=dict(cpu_model=cpu_model(), logical_cores=os.cpu_count(), **io.environment_info()))
    io.save_json(io.RESULTS / "tiempos_sin_carga.json", d)


if __name__ == "__main__":
    main()
