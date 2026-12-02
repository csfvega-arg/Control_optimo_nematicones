"""Sensibilidad del cruce por cero (E9a) al numero de celdas del ajuste (2..5) y poder del test: con MIS controles (q_indep_caja_*)."""
import numpy as np
from pathlib import Path
A = Path(__file__).resolve().parent; Z = 5.0
cases = {"a": (4.0, 8.0), "b": (4.7, 5.3)}
for nce in (3, 4, 5, 6):
    mx = []; 
    for case, (m, M) in cases.items():
        for nc in (100, 200, 400):
            q = np.loadtxt(A / f"q_indep_caja_{case}_N64_nc{nc}.csv", delimiter=',', skiprows=1)[:, 1]; sl = np.diff(q) / (Z / nc)
            for mask in (q >= M - 1e-9, q <= m + 1e-9):
                i = 0
                while i <= nc:
                    if mask[i]:
                        j = i
                        while j + 1 <= nc and mask[j + 1]: j += 1
                        for side, c in (("l", i), ("r", j)):
                            cells = [c - 1 - t for t in range(nce)] if side == "l" else [c + t for t in range(nce)]
                            if min(cells) < 0 or max(cells) > nc - 1: continue
                            x = np.array([(k + .5) - c for k in cells]); b, a = np.polyfit(x, sl[cells], 1); mx.append(abs(-a / b))
                        i = j + 1
                    else: i += 1
    print(f"ventana de {nce} celdas: {len(mx)} extremos, max |x0| = {max(mx):.3f} celdas, mediana {np.median(mx):.3f}")
