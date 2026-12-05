# Heat Conduction by Finite Differences

[![tests](https://github.com/dr-davismunene/heat-conduction-fd/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/heat-conduction-fd/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863424.svg)](https://doi.org/10.5281/zenodo.24863424)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Code style: ruff](https://img.shields.io/badge/lint-ruff-informational)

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

## Installation

```bash
git clone https://github.com/dr-davismunene/heat-conduction-fd.git
cd heat-conduction-fd
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
import numpy as np
from heatfd import composite_wall_steady

# brick 10 cm, insulation 5 cm, plaster 2 cm; conductivities in W/(m K)
x, T, q = composite_wall_steady([0.10, 0.05, 0.02], [0.8, 0.04, 1.2], 20.0, 5.0)
print(f"heat flux {q:.2f} W/m^2")
```

## Project structure

```
heat-conduction-fd/
├── src/heatfd/solver.py     FTCS, Crank–Nicolson and composite-wall solvers
├── tests/test_solver.py     stability, accuracy, convergence-order and physics checks
├── examples/demo.py         regenerates docs/heat_demo.png
├── docs/heat_demo.png
└── .github/workflows/       runs lint and tests on every push
```

## Scope and limitations

- One-dimensional conduction with constant material properties in each layer.
- Dirichlet (fixed-temperature) boundaries only; convection and radiation boundaries are not modelled.
- Contact resistance between layers is neglected.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
