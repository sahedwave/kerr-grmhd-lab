"""Analytic ingredients for a constant-specific-angular-momentum Kerr torus.

The potential helper computes circular equatorial u_t. Full Fishbone-Moncrief
2-D equilibrium construction, atmosphere treatment and magnetic seeding are
left explicitly marked as research work; this is not a complete torus generator.
"""
from __future__ import annotations
import numpy as np
from .spacetime.kerr import KerrMetric

def circular_ut(metric: KerrMetric, r: float, theta: float = np.pi/2,
                angular_momentum: float | None = None) -> float:
    """Compute u_t for circular motion with constant l=-u_phi/u_t."""
    g = metric.metric(r, theta)
    if angular_momentum is None:
        # Prograde equatorial geodesic angular velocity; circular only at equator.
        if abs(theta-np.pi/2) > 1e-8:
            raise ValueError("Automatic angular momentum is available only at the equator.")
        a, m = metric.spin, metric.mass
        omega = np.sqrt(m)/(r**1.5+a*np.sqrt(m))
        l = -(g[0,3]+omega*g[3,3])/(g[0,0]+omega*g[0,3])
    else:
        l = float(angular_momentum)
    den = g[0,0]+2*l*g[0,3]+l*l*g[3,3]
    numerator = g[0,3]**2-g[0,0]*g[3,3]
    if den >= 0 or numerator <= 0:
        raise ValueError("No physical circular timelike orbit at this point.")
    return -np.sqrt(numerator/den)

def constant_l_effective_potential(metric: KerrMetric, r: float, theta: float,
                                   angular_momentum: float) -> float:
    ut = circular_ut(metric, r, theta, angular_momentum)
    return float(np.log(abs(ut)))

def polytropic_density_from_potential(potential: float, potential_surface: float,
                                      kappa: float, gamma_ad: float) -> float:
    """Return rho from relativistic polytrope enthalpy relation (inside torus only)."""
    if kappa <= 0 or gamma_ad <= 1:
        raise ValueError("Require kappa>0 and gamma_ad>1.")
    h_minus_one = np.exp(potential_surface-potential)-1
    if h_minus_one <= 0:
        return 0.0
    return ((h_minus_one*(gamma_ad-1)/(gamma_ad*kappa))**(1/(gamma_ad-1)))
