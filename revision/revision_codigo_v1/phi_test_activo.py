"""Explica por que la mutacion M7 (paso 1/kappa en vez de 1/(2 kappa)) sobrevive a test_phi_is_descent_direction:
fraccion de nodos activos (en las cotas) de Phi(q) en los casos del test (N=32, nz=100, nc=25, kappa=1e-3)."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo")); sys.path.insert(0, str(ROOT / "articulo/codigo/tests"))
from conftest import build_problem
from nematicon_oc.obstacle import phi_step
for bc in ("free", "fixed"):
    P = build_problem(N=32, nz=100, nc=25, bc=bc, kappa=1e-3)
    rng = np.random.default_rng(2)
    for scale in (0.2, 1.0, 3.0):
        q = P.enforce_bc(5.0 + scale * np.cumsum(rng.standard_normal(26)) / 5.0)
        q[P.free] = np.clip(q[P.free], P.cfg.m, P.cfg.M)
        J, grad, _ = P.value_and_grad(q)
        s = P.sobolev_gradient(grad)
        phi, info = phi_step(q, s, P.cfg.kappa, P.mesh.Delta, P.cfg.m, P.cfg.M, bc=bc)
        nact = int(info.active_up.sum() + info.active_lo.sum()); nfree = len(P.free) if hasattr(P.free, '__len__') else (P.free.stop - P.free.start)
        print(f"bc={bc} scale={scale}: nodos libres={nfree}, activos en Phi(q) (en las cotas)={nact}  ({100*nact/nfree:.0f} %)")
