"""pytest configuration: make ``nematicon_oc`` importable and share small problems."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from nematicon_oc.config import Config  # noqa: E402
from nematicon_oc.gradient import ControlProblem  # noqa: E402
from nematicon_oc.grid import make_grid  # noqa: E402
from nematicon_oc.problems import make_target, nodal, q_ref_E1, vortex_beam  # noqa: E402


def build_problem(N=64, nz=400, nc=100, bc="free", kappa=1e-3, target="ref"):
    """Vortex-beam problem. ``target='ref'`` -> ``u1 = u[q_ref_E1](zeta)``; ``'const7'`` -> ``u[q=7]``."""
    cfg = Config(N=N, nz=nz, nc=nc, bc=bc, kappa=kappa)
    grid = make_grid(N, cfg.R)
    u0 = vortex_beam(grid)
    if target == "ref":
        u1 = make_target(cfg, grid, u0, nodal(q_ref_E1, cfg))
    else:
        u1 = make_target(cfg, grid, u0, np.full(nc + 1, 7.0))
    return ControlProblem(cfg, u0, u1, grid=grid)


@pytest.fixture(scope="session")
def make_problem():
    return build_problem


@pytest.fixture(scope="session")
def default_problem():
    """Default physical parameters (nz=400, nc=100) on a 64x64 transverse grid."""
    return build_problem(N=64, nz=400, nc=100, bc="free", kappa=1e-3)
