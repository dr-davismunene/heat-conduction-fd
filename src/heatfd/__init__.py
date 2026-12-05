"""Finite-difference solvers for heat conduction, with analytic checks."""
from .solver import (
    StabilityError,
    ftcs,
    crank_nicolson,
    composite_wall_steady,
    sine_mode_exact,
)

__all__ = ["StabilityError", "ftcs", "crank_nicolson", "composite_wall_steady", "sine_mode_exact"]
