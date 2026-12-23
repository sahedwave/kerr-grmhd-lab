import numpy as np
from kerrgrmhd.spacetime.kerr import KerrMetric, geometric_scales

def test_horizon_and_reference_scales():
    k = KerrMetric(1.0, 0.9)
    assert np.isclose(k.horizon_outer, 1+np.sqrt(0.19))
    s = geometric_scales(10)
    assert 14_000 < s["r_g_m"] < 15_000
    assert 4.8e-5 < s["t_g_s"] < 5.0e-5

def test_metric_inverse_and_determinant():
    k = KerrMetric(1.0, 0.9)
    g = k.metric(10.0, 1.1)
    gi = k.inverse_metric(10.0, 1.1)
    assert np.max(np.abs(g@gi-np.eye(4))) < 1e-12
    assert np.isclose(np.linalg.det(g), k.determinant(10,1.1), rtol=1e-12)

def test_equatorial_ergosphere():
    k = KerrMetric(1.0, 0.9)
    assert np.isclose(k.ergosphere_outer(np.pi/2), 2.0)
