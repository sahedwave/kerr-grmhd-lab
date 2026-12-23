"""Hamiltonian geodesic integrator in a fixed Kerr spacetime.

Integrates x^mu and covariant momentum p_mu using H=1/2 g^mu_nu p_mu p_nu.
Affine parameter is dimensionless. This is a general numerical integrator, not
a substitute for specialized separated Kerr geodesic solvers near turning points.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from .spacetime.kerr import KerrMetric

def hamiltonian(metric: KerrMetric, y: np.ndarray) -> float:
    x, p = y[:4], y[4:]
    gi = metric.inverse_metric(x[1], x[2])
    return float(0.5*p @ gi @ p)

def _rhs(metric: KerrMetric, _lam: float, y: np.ndarray) -> np.ndarray:
    x, p = y[:4], y[4:]
    gi = metric.inverse_metric(x[1], x[2])
    dx = gi @ p
    # Stationarity and axisymmetry make derivatives in t and phi exactly zero.
    dp = np.zeros(4)
    eps = 2e-6*max(1.0, abs(x[1]))
    for idx in (1, 2):
        xp, xm = x.copy(), x.copy()
        xp[idx] += eps
        xm[idx] -= eps
        gip = metric.inverse_metric(xp[1], xp[2])
        gim = metric.inverse_metric(xm[1], xm[2])
        dgi = (gip-gim)/(2*eps)
        dp[idx] = -0.5*p @ dgi @ p
    return np.concatenate((dx, dp))

def integrate_geodesic(metric: KerrMetric, x0: np.ndarray, p0: np.ndarray,
                        affine_end: float = 100.0, n_samples: int = 2000,
                        rtol: float = 1e-9, atol: float = 1e-11):
    """Integrate a geodesic; returns scipy OdeResult sampled at uniform affine values."""
    x0, p0 = np.asarray(x0, float), np.asarray(p0, float)
    if x0.shape != (4,) or p0.shape != (4,):
        raise ValueError("x0 and p0 must each have shape (4,).")
    if x0[1] <= metric.horizon_outer:
        raise ValueError("Initial point must lie outside the outer horizon.")
    lam = np.linspace(0.0, affine_end, n_samples)
    return solve_ivp(_rhs, (0.0, affine_end), np.r_[x0, p0], args=(metric,),
                     t_eval=lam, rtol=rtol, atol=atol, method="DOP853")

def null_momentum_from_local(metric: KerrMetric, r: float, theta: float,
                              p_r: float = -1.0, p_theta: float = 0.0,
                              p_phi: float = 0.0, inward: bool = True) -> np.ndarray:
    """Solve the null constraint for p_t; select positive-energy branch at infinity."""
    gi = metric.inverse_metric(r, theta)
    q = np.array([0.0, p_r, p_theta, p_phi])
    A, B, C = gi[0,0], 2*gi[0,1:]@q[1:], q[1:]@gi[1:,1:]@q[1:]
    disc = B*B-4*A*C
    if disc < 0:
        raise ValueError("No real null p_t for the supplied spatial momentum.")
    roots = [(-B+np.sqrt(disc))/(2*A), (-B-np.sqrt(disc))/(2*A)]
    candidates = [v for v in roots if v < 0]
    if not candidates:
        raise ValueError("Could not select a future-directed positive-energy null branch.")
    return np.array([max(candidates), p_r, p_theta, p_phi])
