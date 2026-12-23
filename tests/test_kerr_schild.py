import numpy as np
from kerrgrmhd.spacetime.kerr import KerrMetric

def test_kerr_schild_regular_at_horizon():
    k = KerrMetric(1.0, 0.9)
    g = k.kerr_schild_metric(k.horizon_outer, 1.0)
    assert np.all(np.isfinite(g))
    assert abs(np.linalg.det(g)) > 0
    alpha, beta, gamma = k.kerr_schild_3p1(k.horizon_outer, 1.0)
    assert alpha > 0
    assert np.all(np.isfinite(beta))
    assert np.all(np.linalg.eigvalsh(gamma) > 0)
