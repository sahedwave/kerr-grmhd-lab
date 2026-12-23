"""Conservation and numerical-health diagnostics."""
from __future__ import annotations
import numpy as np

def relative_drift(values: np.ndarray) -> float:
    """Maximum relative departure from the initial diagnostic value."""
    x = np.asarray(values, float)
    if x.ndim != 1 or len(x) < 2 or not np.all(np.isfinite(x)):
        raise ValueError("Expected at least two finite scalar samples.")
    scale = max(abs(x[0]), np.finfo(float).tiny)
    return float(np.max(np.abs(x-x[0]))/scale)

def normalized_divergence_error(div_b: np.ndarray, b: np.ndarray, length_scale: float) -> float:
    """Dimensionless max |div B| L / max |B|, for supplied grid diagnostics."""
    d, field = np.asarray(div_b, float), np.asarray(b, float)
    if length_scale <= 0:
        raise ValueError("length_scale must be positive.")
    denom = max(float(np.max(np.linalg.norm(field, axis=-1))), np.finfo(float).tiny)
    return float(np.max(np.abs(d))*length_scale/denom)
