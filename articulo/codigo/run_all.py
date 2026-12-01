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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="low resolution (fast review run)")
    ap.add_argument("--skip-tests", action="store_true")
    ap.add_argument("--only", default="", help="substring: run only the experiments whose file name contains it")
    ap.add_argument("--pilot", action="store_true", help="also run the pilot study (experiments/piloto.py)")
    a = ap.parse_args()

    t0 = time.perf_counter()
    status = {}
    if not a.skip_tests:
        status["pytest"] = run([sys.executable, "-m", "pytest", "tests", "-q"])
    scripts = sorted((HERE / "experiments").glob("exp_*.py"))
    if a.pilot:
        scripts.append(HERE / "experiments" / "piloto.py")
    for s in scripts:
        if a.only and a.only not in s.name:
            continue
        cmd = [sys.executable, str(Path("experiments") / s.name)]
        if a.quick:
            cmd.append("--quick")
        status[s.name] = run(cmd)
    print("\n==== summary ====")
    for k, v in status.items():
        print(f"{k:35s} {'OK' if v == 0 else f'FAILED (exit {v})'}")
    print(f"total time: {time.perf_counter() - t0:.0f} s")
    return int(any(v != 0 for v in status.values()))


if __name__ == "__main__":
    sys.exit(main())
