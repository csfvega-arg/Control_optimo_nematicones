"""Serializable configuration of the optimal control problem.

All physical and discretisation parameters live in one frozen dataclass that
can be dumped to / loaded from JSON, so that every experiment stores exactly
what it ran.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, replace


@dataclass(frozen=True)
class Config:
    """Physical + numerical parameters (defaults = those of the original notebooks).

    Attributes
    ----------
    N : transverse grid points per direction (periodic box ``[-R, R)^2``).
    R : half-width of the transverse box.
    zeta : propagation length.
    nu : elliptic coefficient (``-nu*Lap + q``).
    nz : number of fine RK4 steps for the state (``h = zeta/nz``).
    nc : number of control cells (``Delta = zeta/nc``); ``nz`` must be a multiple
        of ``4*nc`` (see ``ControlMesh``).
    q0, qzeta : boundary values of the control (``qzeta`` used only if ``bc == "fixed"``).
    m, M : box constraints ``m <= q <= M``.
    kappa : weight of the regularisation ``kappa * int qdot^2``.
    bc : ``"free"`` (q(zeta) free) or ``"fixed"`` (q(zeta) = qzeta).
    workers : threads handed to ``scipy.fft``.
    """

    N: int = 128
    R: float = 20.0
    zeta: float = 5.0
    nu: float = 200.0
    nz: int = 400
    nc: int = 100
    q0: float = 5.0
    qzeta: float = 5.0
    m: float = 4.0
    M: float = 8.0
    kappa: float = 1e-3
    bc: str = "free"
    workers: int = 1

    def __post_init__(self) -> None:
        if self.bc not in ("free", "fixed"):
            raise ValueError(f"bc must be 'free' or 'fixed', got {self.bc!r}")
        if self.nz % (4 * self.nc) != 0:
            raise ValueError(
                f"nz={self.nz} must be a multiple of 4*nc={4 * self.nc} "
                "(each control cell needs an even number of H=2h intervals for Simpson)"
            )

    # ------------------------------------------------------------------
    def replace(self, **kw) -> "Config":
        """Return a copy with some fields changed."""
        return replace(self, **kw)

    def to_dict(self) -> dict:
        return asdict(self)

    def to_json(self, **kw) -> str:
        return json.dumps(self.to_dict(), indent=2, **kw)

    @classmethod
    def from_dict(cls, d: dict) -> "Config":
        return cls(**d)

    @classmethod
    def from_json(cls, s: str) -> "Config":
        return cls.from_dict(json.loads(s))
