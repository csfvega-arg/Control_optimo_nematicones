"""Margen real de los tests del G1: replica test_gradient_vs_finite_differences e imprime 'worst' (el test exige < 1e-6)
y el error al usar un q RUGOSO; ademas mide cuanto del error es de la FD (eps) y cuanto del adjunto continuo."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "articulo/codigo/tests"))
from conftest import build_problem
from test_gradient import _directions, _fd
for bc in ("free", "fixed"):
    for kappa in (0.0, 1e-2):
        P = build_problem(N=64, nz=400, nc=100, bc=bc, kappa=kappa)
        rng = np.random.default_rng(7)
        q = P.enforce_bc(5.0 + 0.8 * np.sin(2*np.pi*np.linspace(0,1,101)) * np.linspace(0,1,101))
        J, grad, _ = P.value_and_grad(q)
        errs = []
        for d in _directions(100, bc, rng):
            fd = _fd(P, q, d); fd2 = _fd(P, q, d, eps=1e-3); ad = float(grad @ d)
            errs.append((abs(ad-fd)/abs(fd), abs(fd-fd2)/abs(fd)))
        print(f"bc={bc:5s} kappa={kappa:g}: error rel. adjunto vs FD(1e-4) por direccion = " + ", ".join(f"{e[0]:.1e}" for e in errs) + " | (FD(1e-4) vs FD(1e-3): " + ", ".join(f"{e[1]:.1e}" for e in errs) + ")  -> umbral del test 1e-6")
# q rugoso (ruido nodal) para ver el limite O(h^4) del gradiente 'optimizar-luego-discretizar'
P = build_problem(N=64, nz=400, nc=100, bc="fixed", kappa=1e-3)
rng = np.random.default_rng(3)
qr = P.enforce_bc(5.0 + 0.3*rng.standard_normal(101))
J, grad, _ = P.value_and_grad(qr)
d = np.zeros(101); d[1:100] = rng.standard_normal(99)
fd = _fd(P, qr, d, eps=1e-4); fd2 = _fd(P, qr, d, eps=2e-4)
fdr = (4*fd - fd2)/3
print(f"q rugoso (ruido 0.3), d rugoso: adjunto={float(grad@d):.9f} FD(Richardson)={fdr:.9f}  err.rel = {abs(float(grad@d)-fdr)/abs(fdr):.1e}  (los tests no cubren este regimen)")
