import numpy as np
import pytest
from kerrgrmhd.spacetime.kerr import KerrMetric
from kerrgrmhd.grmhd import four_velocity_from_spatial, stress_energy
from kerrgrmhd.radiation import m1_eddington_tensor
from kerrgrmhd.diagnostics import relative_drift

def test_four_velocity_normalization():
    g = KerrMetric().metric(20,np.pi/2)
    u = four_velocity_from_spatial(g, np.array([0.0,0.0,0.0]))
    assert np.isclose(u@g@u, -1.0)

def test_grmhd_stress_energy_finite():
    g = KerrMetric().metric(20,np.pi/2)
    u = four_velocity_from_spatial(g, np.zeros(3))
    b = np.zeros(4)
    T = stress_energy(g, 1.0, 0.1, u, b)
    assert T.shape == (4,4) and np.all(np.isfinite(T))
    assert np.allclose(T,T.T)

def test_m1_closure_limits():
    P = m1_eddington_tensor(2.0,np.zeros(3))
    assert np.allclose(P,2/3*np.eye(3))
    Pbeam = m1_eddington_tensor(1.0,np.array([1.0,0,0]))
    assert Pbeam[0,0] > 0.99

def test_drift():
    assert relative_drift(np.array([2.,2.01,1.99])) < 0.006
    with pytest.raises(ValueError):
        relative_drift(np.array([1.]))
