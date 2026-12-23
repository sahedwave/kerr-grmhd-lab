"""Analytic Kerr geometry in Boyer-Lindquist coordinates.

Signature (-,+,+,+); coordinates are (t,r,theta,phi); G=c=M=1 by default.
Boyer-Lindquist coordinates are not horizon-penetrating.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class KerrMetric:
    mass: float = 1.0
    spin: float = 0.9

    def __post_init__(self):
        if self.mass <= 0 or abs(self.spin) > self.mass:
            raise ValueError("Require mass > 0 and |spin| <= mass (black-hole Kerr bound).")

    @property
    def a_star(self) -> float:
        return self.spin / self.mass

    @property
    def horizon_outer(self) -> float:
        return self.mass + np.sqrt(self.mass**2 - self.spin**2)

    @property
    def horizon_inner(self) -> float:
        return self.mass - np.sqrt(self.mass**2 - self.spin**2)

    def sigma(self, r: float, theta: float) -> float:
        return r*r + self.spin**2*np.cos(theta)**2

    def delta(self, r: float) -> float:
        return r*r - 2*self.mass*r + self.spin**2

    def metric(self, r: float, theta: float) -> np.ndarray:
        """Return covariant g_mu_nu in Boyer-Lindquist coordinates."""
        a, m = self.spin, self.mass
        s, st = self.sigma(r, theta), np.sin(theta)
        d = self.delta(r)
        if abs(d) < 1e-14:
            raise ValueError("Boyer-Lindquist metric is singular at the horizon.")
        g = np.zeros((4, 4), dtype=float)
        g[0, 0] = -(1 - 2*m*r/s)
        g[0, 3] = g[3, 0] = -2*m*a*r*st**2/s
        g[1, 1] = s/d
        g[2, 2] = s
        g[3, 3] = st**2*(r*r + a*a + 2*m*a*a*r*st**2/s)
        return g

    def inverse_metric(self, r: float, theta: float) -> np.ndarray:
        """Return contravariant metric; solve rather than hand-code near coordinate limits."""
        return np.linalg.inv(self.metric(r, theta))

    def determinant(self, r: float, theta: float) -> float:
        return float(-self.sigma(r, theta)**2*np.sin(theta)**2)

    def ergosphere_outer(self, theta: float) -> float:
        return self.mass + np.sqrt(self.mass**2 - self.spin**2*np.cos(theta)**2)

    def isco_prograde(self) -> float:
        """Prograde equatorial ISCO radius in units of M (Bardeen et al. expression)."""
        a = self.a_star
        z1 = 1 + (1-a*a)**(1/3)*((1+a)**(1/3)+(1-a)**(1/3))
        z2 = np.sqrt(3*a*a+z1*z1)
        sign = 1.0 if a >= 0 else -1.0
        return self.mass*(3+z2-sign*np.sqrt((3-z1)*(3+z1+2*z2)))

def reference_black_hole() -> KerrMetric:
    """10-solar-mass reference hole, dimensionless spin 0.9, in geometrized units."""
    return KerrMetric(mass=1.0, spin=0.9)

def geometric_scales(mass_solar: float = 10.0) -> dict[str, float]:
    """Return gravitational length/time scales in SI for a physical mass."""
    G, c, M_sun = 6.67430e-11, 299792458.0, 1.98847e30
    rg = G*mass_solar*M_sun/c**2
    tg = G*mass_solar*M_sun/c**3
    return {"mass_kg": mass_solar*M_sun, "r_g_m": rg, "t_g_s": tg}
