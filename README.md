# Heat Conduction by Finite Differences

![tests](https://github.com/dr-davismunene/heat-conduction-fd/actions/workflows/tests.yml/badge.svg)

Finite-difference solvers for one-dimensional heat conduction, each checked against an exact solution.

**Origin.** This is an open reference implementation of the methods from my BSc final-year project at Kenyatta University (2013–2017), *finite-difference modelling of heat conduction in building materials*. The code here was written in 2026 as a clean, tested version of that work.

![Transient decay and composite wall](docs/heat_demo.png)

## What it does

| Function | Method | Checked against |
|---|---|---|
| `ftcs` | Explicit forward-time, centred-space | Exact sine-mode decay; refuses to run when `r = αΔt/Δx² > 0.5` |
| `crank_nicolson` | Implicit, second order in Δx and Δt | Exact sine-mode decay; observed convergence order ≈ 2 |
| `composite_wall_steady` | Steady conduction through layered walls, harmonic-mean interface conductance | Series thermal-resistance formula, to machine precision |

## Why the tests matter

A solver that produces a smooth curve is not necessarily correct. The tests check:

- **Stability:** the explicit scheme raises `StabilityError` instead of returning a silently wrong answer.
- **Accuracy:** both schemes stay within a stated tolerance of the exact solution.
- **Convergence order:** halving the grid spacing reduces the Crank–Nicolson error by about four times, as second-order theory predicts.
- **Physics:** the composite-wall heat flux equals `ΔT / Σ(Lᵢ/kᵢ)`, and the temperature falls monotonically through the wall.

## Run it

```bash
pip install -r requirements.txt
pytest -q                                  # run the tests
PYTHONPATH=src python examples/demo.py     # regenerate docs/heat_demo.png
```

## Example

```python
import numpy as np
from heatfd import composite_wall_steady

# brick 10 cm, insulation 5 cm, plaster 2 cm; conductivities in W/(m K)
x, T, q = composite_wall_steady([0.10, 0.05, 0.02], [0.8, 0.04, 1.2], 20.0, 5.0)
print(f"heat flux {q:.2f} W/m^2")
```

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
