"""Generate and plot a hydrodynamic Fishbone-Moncrief torus."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kerrgrmhd.spacetime.kerr import KerrMetric
from kerrgrmhd.torus import build_fishbone_moncrief_torus

torus = build_fishbone_moncrief_torus(
    KerrMetric(mass=1.0, spin=0.9),
    r_inner=6.0,
    r_pressure_max=12.0,
    r_outer=35.0,
    n_r=320,
    n_theta=160,
    kappa=1e-3,
    gamma_ad=4 / 3,
)

R, TH = np.meshgrid(torus.r, torus.theta)
fig, ax = plt.subplots(figsize=(9, 4.8), constrained_layout=True)
levels = np.geomspace(max(torus.rho.max() * 1e-5, 1e-14), torus.rho.max(), 24)
filled = ax.contourf(R * np.sin(TH), R * np.cos(TH), torus.rho,
                     levels=levels, norm="log")
ax.set(xlabel="cylindrical radius / M", ylabel="z / M",
       title="Fishbone-Moncrief equilibrium: rest-mass density")
ax.set_aspect("equal")
fig.colorbar(filled, ax=ax, label="rho (geometrized units)")
out = Path("fishbone_moncrief_torus.png")
fig.savefig(out, dpi=180)
print(f"Saved {out.resolve()}")
print(f"Grid: {torus.shape}; l={torus.angular_momentum:.8g}; "
      f"rho_max={torus.rho.max():.8g}")
