"""E4 (haz gaussiano, nu=20, a=1.9916, w0=3): sensibilidad de las cifras de ancho al tamano de la caja periodica R (mismo dx=0.3125)."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "articulo/codigo"))
from nematicon_oc.config import Config
from nematicon_oc.gradient import ControlProblem
from nematicon_oc.grid import make_grid
from nematicon_oc.problems import gaussian_beam
from nematicon_oc.diagnostics import rms_width, edge_mass_fraction
a = 1.9916
for R, N in ((20.0, 128), (30.0, 192), (40.0, 256)):
    cfg = Config(N=N, R=R, nu=20.0, nz=400, nc=100, kappa=1e-3, bc="fixed")
    grid = make_grid(N, R); u0 = gaussian_beam(grid, a, 3.0)
    P = ControlProblem(cfg, u0, u0, grid=grid)
    out = {}
    for qv in (4.2, 5.0, 7.0):
        u = P.solve_state(np.full(101, qv), store=False); out[qv] = rms_width(grid, u)
    w0 = rms_width(grid, u0)
    print(f"R={R:4.0f} N={N}: w(0)={w0:.5f}  w(zeta;q=4.2/5/7)={out[4.2]:.5f}/{out[5.0]:.5f}/{out[7.0]:.5f}  "
          f"cambio vs q=5: {100*(out[4.2]/out[5.0]-1):+.2f}% / {100*(out[7.0]/out[5.0]-1):+.2f}%  fraccion de masa en banda de borde (5 pts): {edge_mass_fraction(grid, u):.2e}")
