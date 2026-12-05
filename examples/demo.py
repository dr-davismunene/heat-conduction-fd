"""Produce docs/heat_demo.png: transient decay and a composite wall profile."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from heatfd import composite_wall_steady, crank_nicolson, sine_mode_exact

alpha, L = 1.0e-4, 0.1
x = np.linspace(0, L, 51)
dx = x[1] - x[0]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
for t in (0, 10, 30, 90):
    dt = 0.5
    u = crank_nicolson(np.sin(np.pi * x / L), alpha, dx, dt, int(t / dt))
    ax1.plot(x * 100, u, "o", ms=3, label=f"Crank-Nicolson, t = {t} s")
    ax1.plot(x * 100, sine_mode_exact(x, t, alpha, L), "k-", lw=0.8)
ax1.set(xlabel="x (cm)", ylabel="u (normalised)", title="Transient decay vs exact (lines)")
ax1.legend(fontsize=8)

xw, tw, q = composite_wall_steady([0.1, 0.05, 0.02], [0.8, 0.04, 1.2], 20.0, 5.0)
ax2.plot(xw * 100, tw, color="#2f5fb3")
for edge in (10, 15):
    ax2.axvline(edge, color="grey", ls=":", lw=0.8)
ax2.set(xlabel="x (cm)", ylabel="T (°C)", title=f"Brick / insulation / plaster, q = {q:.1f} W/m²")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "heat_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
