"""Fishbone-Moncrief constant-angular-momentum equilibrium torus.

The returned fields are an axisymmetric hydrodynamic equilibrium in Kerr
spacetime. Magnetic-loop seeding and evolution are deliberately separate:
this module does not pretend to evolve GRMHD.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .spacetime.kerr import KerrMetric

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class FishboneMoncriefTorus:
    """Axisymmetric torus sampled on a (theta, r) coordinate grid.

    Coordinates and thermodynamic quantities are in geometrized units.
    rho is rest-mass density; internal_energy is internal energy density.
    Cells outside the equilibrium torus are exactly zero.
    """
    r: FloatArray
    theta: FloatArray
    angular_momentum: float
    potential_surface: float
    potential: FloatArray
    rho: FloatArray
    pressure: FloatArray
    internal_energy: FloatArray
    enthalpy: FloatArray

    @property
    def shape(self) -> tuple[int, int]:
        return self.rho.shape

    @property
    def mass_proxy(self) -> float:
        """Coordinate-grid integral of rho; diagnostic only, not proper mass."""
        radial_integral = np.sum(
            0.5 * (self.rho[:, 1:] + self.rho[:, :-1]) * np.diff(self.r)[None, :],
            axis=1,
        )
        return float(np.sum(
            0.5 * (radial_integral[1:] + radial_integral[:-1]) * np.diff(self.theta)
        ))


def specific_angular_momentum_circular(
    metric: KerrMetric, r: float, theta: float = np.pi / 2
) -> float:
    """Return l=-u_phi/u_t for a prograde equatorial circular geodesic."""
    if abs(theta - np.pi / 2) > 1e-10:
        raise ValueError("Circular-geodesic angular momentum is defined here at the equator.")
    if r <= metric.isco_prograde():
        raise ValueError("Pressure maximum must lie outside the prograde ISCO.")
    g = metric.metric(r, theta)
    omega = np.sqrt(metric.mass) / (r**1.5 + metric.spin * np.sqrt(metric.mass))
    denominator = g[0, 0] + omega * g[0, 3]
    if abs(denominator) < 1e-14:
        raise ValueError("Degenerate circular orbit.")
    return float(-(g[0, 3] + omega * g[3, 3]) / denominator)


def circular_ut(
    metric: KerrMetric,
    r: float,
    theta: float = np.pi / 2,
    angular_momentum: float | None = None,
) -> float:
    """Compute covariant u_t for circular motion with constant l=-u_phi/u_t."""
    if r <= 0 or not 0 < theta < np.pi:
        raise ValueError("Require r>0 and 0<theta<pi.")
    g = metric.metric(r, theta)
    ell = (specific_angular_momentum_circular(metric, r, theta)
           if angular_momentum is None else float(angular_momentum))
    denominator = g[0, 0] + 2 * ell * g[0, 3] + ell**2 * g[3, 3]
    numerator = g[0, 3]**2 - g[0, 0] * g[3, 3]
    ratio = numerator / denominator if denominator != 0 else np.nan
    if not np.isfinite(ratio) or ratio <= 0 or denominator >= 0 or numerator <= 0:
        raise ValueError("No physical circular timelike orbit at this point.")
    return float(-np.sqrt(ratio))


def constant_l_effective_potential(
    metric: KerrMetric, r: float, theta: float, angular_momentum: float
) -> float:
    """Fishbone-Moncrief potential W=ln(-u_t) for constant specific l."""
    ut = circular_ut(metric, r, theta, angular_momentum)
    return float(np.log(-ut))


def polytropic_density_from_potential(
    potential: float, potential_surface: float, kappa: float, gamma_ad: float
) -> float:
    """Invert the relativistic polytropic enthalpy relation inside the torus."""
    if kappa <= 0 or gamma_ad <= 1:
        raise ValueError("Require kappa>0 and gamma_ad>1.")
    h_minus_one = np.expm1(potential_surface - potential)
    if h_minus_one <= 0:
        return 0.0
    return float(
        ((h_minus_one * (gamma_ad - 1) / (gamma_ad * kappa))
         ** (1 / (gamma_ad - 1)))
    )


def build_fishbone_moncrief_torus(
    metric: KerrMetric,
    *,
    r_inner: float,
    r_pressure_max: float,
    r_outer: float,
    n_r: int = 256,
    n_theta: int = 128,
    kappa: float = 1e-3,
    gamma_ad: float = 4 / 3,
    theta_min: float = 0.05,
) -> FishboneMoncriefTorus:
    """Build a 2-D, unmagnetized Fishbone-Moncrief equilibrium torus.

    r_inner sets the zero-pressure inner surface; r_pressure_max fixes the
    constant angular momentum through the circular-geodesic condition.
    The domain is [r_inner,r_outer] x [theta_min,pi-theta_min].
    This is initial data, not a time-dependent GRMHD solver.
    """
    if not (metric.horizon_outer < r_inner < r_pressure_max < r_outer):
        raise ValueError("Require r_H < r_inner < r_pressure_max < r_outer.")
    if n_r < 8 or n_theta < 8:
        raise ValueError("Use at least 8 cells in each coordinate direction.")
    if kappa <= 0 or gamma_ad <= 1:
        raise ValueError("Require kappa>0 and gamma_ad>1.")
    if not 0 < theta_min < np.pi / 2:
        raise ValueError("theta_min must lie in (0,pi/2).")

    ell = specific_angular_momentum_circular(metric, r_pressure_max)
    w_surface = constant_l_effective_potential(metric, r_inner, np.pi / 2, ell)
    r = np.linspace(r_inner, r_outer, n_r, dtype=float)
    theta = np.linspace(theta_min, np.pi - theta_min, n_theta, dtype=float)
    theta[n_theta // 2] = np.pi / 2

    shape = (n_theta, n_r)
    potential = np.full(shape, np.nan, dtype=float)
    rho = np.zeros(shape, dtype=float)
    pressure = np.zeros(shape, dtype=float)
    internal_energy = np.zeros(shape, dtype=float)
    enthalpy = np.ones(shape, dtype=float)

    for j, th in enumerate(theta):
        for i, radius in enumerate(r):
            try:
                w = constant_l_effective_potential(metric, float(radius), float(th), ell)
            except ValueError:
                continue
            potential[j, i] = w
            density = polytropic_density_from_potential(w, w_surface, kappa, gamma_ad)
            if density <= 0:
                continue
            p = kappa * density**gamma_ad
            rho[j, i] = density
            pressure[j, i] = p
            internal_energy[j, i] = p / (gamma_ad - 1)
            enthalpy[j, i] = 1 + (internal_energy[j, i] + p) / density

    if not np.any(rho > 0):
        raise ValueError("No torus cells generated; check radii and EOS parameters.")

    return FishboneMoncriefTorus(
        r, theta, ell, w_surface, potential, rho, pressure, internal_energy, enthalpy
    )
