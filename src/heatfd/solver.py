"""One-dimensional heat conduction by finite differences.

Equation: du/dt = alpha * d2u/dx2 on [0, L], with Dirichlet boundaries.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded


class StabilityError(ValueError):
    """Raised when an explicit time step violates the stability limit."""


def ftcs(u0, alpha, dx, dt, nsteps, left=0.0, right=0.0):
    """Explicit forward-time, centred-space scheme.

    Stable only for r = alpha*dt/dx**2 <= 0.5. The scheme refuses to run
    outside that limit instead of returning a silently wrong answer.
    """
    r = alpha * dt / dx**2
    if r > 0.5:
        raise StabilityError(f"r = {r:.3f} exceeds the FTCS limit 0.5; reduce dt")
    u = np.array(u0, dtype=float)
    u[0], u[-1] = left, right
    for _ in range(nsteps):
        u[1:-1] = u[1:-1] + r * (u[2:] - 2 * u[1:-1] + u[:-2])
    return u


def crank_nicolson(u0, alpha, dx, dt, nsteps, left=0.0, right=0.0):
    """Crank-Nicolson scheme: unconditionally stable, second order in dx and dt."""
    u = np.array(u0, dtype=float)
    n = u.size - 2  # interior points
    r = alpha * dt / dx**2
    ab = np.zeros((3, n))
    ab[0, 1:] = -r / 2
    ab[1, :] = 1 + r
    ab[2, :-1] = -r / 2
    for _ in range(nsteps):
        rhs = (r / 2) * u[:-2] + (1 - r) * u[1:-1] + (r / 2) * u[2:]
        rhs[0] += (r / 2) * left
        rhs[-1] += (r / 2) * right
        u[1:-1] = solve_banded((1, 1), ab, rhs)
        u[0], u[-1] = left, right
    return u


def sine_mode_exact(x, t, alpha, length):
    """Exact solution for u(x,0) = sin(pi x / L) with zero boundaries."""
    return np.sin(np.pi * x / length) * np.exp(-alpha * (np.pi / length) ** 2 * t)


def composite_wall_steady(thicknesses, conductivities, t_left, t_right, points_per_layer=50):
    """Steady temperature through a multi-layer wall.

    Solves d/dx(k dT/dx) = 0 with face conductances from the harmonic mean,
    which is exact at layer interfaces. Returns (x, T, heat_flux).
    """
    thicknesses = np.asarray(thicknesses, float)
    conductivities = np.asarray(conductivities, float)
    edges = [0.0]
    k_cells = []
    for L, k in zip(thicknesses, conductivities):
        cells = np.linspace(edges[-1], edges[-1] + L, points_per_layer + 1)[1:]
        edges.extend(cells)
        k_cells.extend([k] * points_per_layer)
    x = np.array(edges)
    k_cells = np.array(k_cells)
    h = np.diff(x)
    g = k_cells / h  # conductance of each cell
    n = x.size
    a = np.zeros((n, n))
    b = np.zeros(n)
    a[0, 0] = a[-1, -1] = 1.0
    b[0], b[-1] = t_left, t_right
    for i in range(1, n - 1):
        a[i, i - 1] = g[i - 1]
        a[i, i] = -(g[i - 1] + g[i])
        a[i, i + 1] = g[i]
    temp = np.linalg.solve(a, b)
    flux = g[0] * (temp[0] - temp[1])
    return x, temp, flux
