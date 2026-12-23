import numpy as np
import pytest

from kerrgrmhd.spacetime.kerr import KerrMetric
from kerrgrmhd.torus import (
    build_fishbone_moncrief_torus,
    circular_ut,
    specific_angular_momentum_circular,
)


def test_circular_geodesic_angular_momentum_and_ut_are_physical():
    metric = KerrMetric(mass=1.0, spin=0.9)
    ell = specific_angular_momentum_circular(metric, 12.0)
    ut = circular_ut(metric, 12.0, angular_momentum=ell)
    assert ell > 0
    assert -1.0 < ut < 0.0


def test_fishbone_moncrief_torus_has_pressure_maximum_near_requested_radius():
    torus = build_fishbone_moncrief_torus(
        KerrMetric(mass=1.0, spin=0.9),
        r_inner=6.0,
        r_pressure_max=12.0,
        r_outer=30.0,
        n_r=160,
        n_theta=80,
        kappa=1e-3,
        gamma_ad=4 / 3,
    )
    assert torus.shape == (80, 160)
    assert np.all(torus.rho >= 0)
    assert np.all(torus.pressure >= 0)
    assert np.all(torus.enthalpy >= 1)
    equator = int(np.argmin(np.abs(torus.theta - np.pi / 2)))
    peak_r = torus.r[np.argmax(torus.pressure[equator])]
    assert abs(peak_r - 12.0) < 0.3
    assert torus.rho[equator, 0] == 0.0
    assert torus.mass_proxy > 0


def test_torus_rejects_invalid_radial_ordering():
    with pytest.raises(ValueError):
        build_fishbone_moncrief_torus(
            KerrMetric(), r_inner=3.0, r_pressure_max=2.0, r_outer=20.0
        )
