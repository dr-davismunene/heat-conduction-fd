import numpy as np
import pytest

from heatfd import StabilityError, composite_wall_steady, crank_nicolson, ftcs, sine_mode_exact

ALPHA, L, T_END = 1.0e-4, 0.1, 20.0


def grid(n):
    x = np.linspace(0, L, n)
    return x, x[1] - x[0]


def test_ftcs_refuses_unstable_step():
    x, dx = grid(51)
    with pytest.raises(StabilityError):
        ftcs(np.sin(np.pi * x / L), ALPHA, dx, dt=0.6 * dx**2 / ALPHA, nsteps=1)


def test_ftcs_matches_exact_sine_mode():
    x, dx = grid(101)
    dt = 0.4 * dx**2 / ALPHA
    n = int(round(T_END / dt))
    u = ftcs(np.sin(np.pi * x / L), ALPHA, dx, dt, n)
    exact = sine_mode_exact(x, n * dt, ALPHA, L)
    assert np.max(np.abs(u - exact)) < 1e-3


def test_crank_nicolson_stable_at_large_step():
    x, dx = grid(51)
    dt = 50 * dx**2 / ALPHA  # far beyond the explicit limit
    u = crank_nicolson(np.sin(np.pi * x / L), ALPHA, dx, dt, nsteps=10)
    assert np.all(np.isfinite(u))
    assert np.max(np.abs(u)) <= 1.0


def cn_error(n):
    x, dx = grid(n)
    dt = 100.0 * dx  # time step shrinks with dx, so both errors halve together
    steps = int(round(T_END / dt))
    u = crank_nicolson(np.sin(np.pi * x / L), ALPHA, dx, dt, steps)
    return np.max(np.abs(u - sine_mode_exact(x, steps * dt, ALPHA, L)))


def test_crank_nicolson_is_second_order():
    e1, e2 = cn_error(21), cn_error(41)
    order = np.log2(e1 / e2)
    assert 1.7 < order < 2.3, f"observed order {order:.2f}"


def test_composite_wall_matches_series_resistance():
    thick, k = [0.1, 0.05, 0.02], [0.8, 0.04, 1.2]  # brick, insulation, plaster (W/m K)
    _, temp, flux = composite_wall_steady(thick, k, 20.0, 5.0)
    expected = (20.0 - 5.0) / sum(t / c for t, c in zip(thick, k))
    assert flux == pytest.approx(expected, rel=1e-10)
    assert temp[0] == pytest.approx(20.0) and temp[-1] == pytest.approx(5.0)
    assert np.all(np.diff(temp) <= 0)
