"""Grey M1 radiation moment closure in a local orthonormal frame.

This module supplies the algebraic closure only. It does not yet solve the
frequency-dependent transfer equation or the coupled radiation-GRMHD PDEs.
"""
from __future__ import annotations
import numpy as np

def m1_eddington_tensor(energy_density: float, flux: np.ndarray,
                        reduced_flux_limit: float = 1-1e-10) -> np.ndarray:
    """Return P_ij for Levermore M1 closure from E and F_i in a local frame."""
    F = np.asarray(flux, float)
    if energy_density <= 0 or F.shape != (3,):
        raise ValueError("Require positive radiation energy and a 3-vector flux.")
    fvec = F/energy_density
    f = float(np.linalg.norm(fvec))
    if f > 1 + 1e-10:
        raise ValueError("Radiation flux violates |F| <= E.")
    f = min(f, reduced_flux_limit)
    chi = (3+4*f*f)/(5+2*np.sqrt(4-3*f*f))
    n = F/np.linalg.norm(F) if np.linalg.norm(F) > 0 else np.zeros(3)
    return energy_density*((1-chi)/2*np.eye(3)+(3*chi-1)/2*np.outer(n,n))

def radiation_four_force_grey(rho: float, kappa_abs: float, kappa_scat: float,
                              temperature: float, radiation_energy: float,
                              radiation_flux: np.ndarray, a_rad: float = 1.0):
    """Simple grey comoving-frame source estimate; not a covariant four-force."""
    if min(rho, kappa_abs, kappa_scat, temperature, radiation_energy) < 0:
        raise ValueError("Grey source inputs must be non-negative.")
    c_light = 1.0
    absorption = rho*kappa_abs*(a_rad*temperature**4-radiation_energy)
    momentum = rho*(kappa_abs+kappa_scat)*np.asarray(radiation_flux, float)/c_light
    return absorption, momentum
