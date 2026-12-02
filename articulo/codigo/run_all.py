#!/usr/bin/env python3
"""Run the test-suite and all experiments; regenerate tables and figures.

    python articulo/codigo/run_all.py             # tests + every experiments/exp_*.py (full resolution)
    python articulo/codigo/run_all.py --quick     # tests + experiments at low resolution (N=64 or less)
    python articulo/codigo/run_all.py --skip-tests --only exp_00
    python articulo/codigo/run_all.py --pilot     # also run experiments/piloto.py

Every experiment is run in its own process (``python experiments/exp_XX_*.py [--quick]``) and writes to
``articulo/resultados/<name>/``, ``articulo/resultados/tablas/`` and ``articulo/figuras/``.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(cmd: list[str]) -> int:
    print("\n$", " ".join(cmd), flush=True)
    return subprocess.call(cmd, cwd=HERE)


# experiments that read the cached results of others (E5 reads the E4 selection; E6/E8 reuse E1/E2 solves)
DEPS = {"exp_05_convergencia.py": ["exp_04_fisico.py"], "exp_06_metodos.py": ["exp_01_gemelo.py", "exp_02_kappa.py"],
        "exp_08_libre.py": ["exp_01_gemelo.py", "exp_02_kappa.py"],
        "exp_09_regularidad.py": ["exp_03_restricciones.py", "exp_08_libre.py"], "exp_10_continuacion.py": ["exp_01_gemelo.py"],
        "exp_07b_mumax.py": ["exp_07_barrido.py"]}


def run_parallel(scripts, jobs, quick):
    """Run the experiment scripts as concurrent processes (at most ``jobs``), after their dependencies."""
    pending = {s.name: s for s in scripts}
    running, done = {}, {}
    while pending or running:
        for name in list(pending):
            deps = [d for d in DEPS.get(name, []) if d in pending or d in running]
            if len(running) < jobs and not deps:
                cmd = [sys.executable, str(Path("experiments") / name)] + (["--quick"] if quick else [])
                print("\n$", " ".join(cmd), flush=True)
                running[name] = subprocess.Popen(cmd, cwd=HERE)
                del pending[name]
        time.sleep(2)
        for name, p in list(running.items()):
            if p.poll() is not None:
                done[name] = p.returncode
                del running[name]
    return done


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="low resolution (fast review run)")
    ap.add_argument("--skip-tests", action="store_true")
    ap.add_argument("--only", default="", help="substring: run only the experiments whose file name contains it")
    ap.add_argument("--pilot", action="store_true", help="also run the pilot study (experiments/piloto.py)")
    ap.add_argument("--jobs", type=int, default=1, help="experiments run concurrently (each single-threaded); dependencies are respected")
    a = ap.parse_args()

    t0 = time.perf_counter()
    status = {}
    if not a.skip_tests:
        status["pytest"] = run([sys.executable, "-m", "pytest", "tests", "-q"])
    scripts = sorted((HERE / "experiments").glob("exp_*.py"))
    if a.pilot:
        scripts.append(HERE / "experiments" / "piloto.py")
    scripts = [s for s in scripts if not a.only or a.only in s.name]
    if a.jobs <= 1:
        for s in scripts:
            cmd = [sys.executable, str(Path("experiments") / s.name)] + (["--quick"] if a.quick else [])
            status[s.name] = run(cmd)
    else:
        status.update(run_parallel(scripts, a.jobs, a.quick))
    if not a.quick and not a.only:
        # short versions of the tables used in the article (reads the saved results; no PDE solves)
        status["tablas_articulo.py"] = run([sys.executable, str(Path("experiments") / "tablas_articulo.py")])
    if not a.only and not a.quick:
        status["parametros_optimizadores.py"] = run([sys.executable, str(Path("experiments") / "parametros_optimizadores.py")])
    if a.pilot and not a.quick:  # timing on an idle machine: run it last and alone
        status["tiempos.py"] = run([sys.executable, str(Path("experiments") / "tiempos.py")])
    print("\n==== summary ====")
    for k, v in status.items():
        print(f"{k:35s} {'OK' if v == 0 else f'FAILED (exit {v})'}")
    print(f"total time: {time.perf_counter() - t0:.0f} s")
    return int(any(v != 0 for v in status.values()))


if __name__ == "__main__":
    sys.exit(main())
