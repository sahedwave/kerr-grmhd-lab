"""Relativistic ideal-GRMHD algebraic state and stress-energy tensor.

Conventions: metric (-,+,+,+), u.u=-1, b.u=0. Magnetic four-vector b^mu
is in the usual 4-pi-absorbed convention; b^2=b_mu b^mu.
"""
from __future__ import annotations
import numpy as np

def four_velocity_from_spatial(metric_cov: np.ndarray, v_spatial: np.ndarray) -> np.ndarray:
    """Construct normalized u^mu from coordinate three-velocity v^i=dx^i/dt."""
    v = np.asarray(v_spatial, float)
    g = np.asarray(metric_cov, float)
    q = g[0,0] + 2*g[0,1:]@v + v@g[1:,1:]@v
    if q >= 0:
        raise ValueError("Supplied coordinate velocity is not timelike.")
    return np.r_[1.0, v]/np.sqrt(-q)

def magnetic_four_vector(u: np.ndarray, b_spatial_comoving: np.ndarray,
                         metric_cov: np.ndarray) -> np.ndarray:
    """Build b^mu from spatial comoving components and enforce b.u=0."""
    u = np.asarray(u, float)
    b = np.zeros(4)
    b[1:] = np.asarray(b_spatial_comoving, float)
    # Orthogonality fixes b^t from the covariant time component of u.
    ucov = metric_cov @ u
    if abs(ucov[0]) < 1e-14:
        raise ValueError("Degenerate u_t while constructing magnetic four-vector.")
    b[0] = -(ucov[1:] @ b[1:])/ucov[0]
    return b

def stress_energy(metric_cov: np.ndarray, rho: float, internal_energy: float,
                  u: np.ndarray, b: np.ndarray, gamma_ad: float = 4/3) -> np.ndarray:
    """Ideal-GRMHD T^mu nu for a gamma-law EOS."""
    if rho <= 0 or internal_energy < 0 or gamma_ad <= 1:
        raise ValueError("Require rho>0, internal_energy>=0 and gamma_ad>1.")
    p = (gamma_ad-1)*internal_energy
    enthalpy = 1 + (internal_energy+p)/rho
    b_cov = metric_cov @ b
    b2 = float(b_cov @ b)
    if b2 < -1e-10:
        raise ValueError("Magnetic four-vector is not spacelike.")
    wtot = rho*enthalpy + b2
    return wtot*np.outer(u,u) + (p+0.5*b2)*np.linalg.inv(metric_cov) - np.outer(b,b_cov)

def mass_current(rho: float, u: np.ndarray) -> np.ndarray:
    return rho*np.asarray(u, float)
