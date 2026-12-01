"""Cifras del texto (Sec. 7.5) que no estan en ninguna salida guardada: T(q=5) para los blancos (a) y (b) de E2 (N=64)."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "articulo/codigo/experiments"))
import _common as C
for name, tgt in (("(a) u1=u[q=7]", np.full(101, 7.0)), ("(b) u1=0.9 u_sc(0.9x)", C.target_scaled(0.9))):
    P = C.vortex_problem(N=64, kappa=1e-2, bc="fixed", target=tgt)
    print(name, "T(q=5) =", round(P.tracking(P.solve_state(np.full(101, 5.0), store=False)), 4), " ||u1||^2 =", round(P.grid.norm2(P.u1), 2))
