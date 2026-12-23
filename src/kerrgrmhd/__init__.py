"""Kerr GRMHD Lab: reproducible relativistic accretion research tools."""
from .spacetime.kerr import KerrMetric, reference_black_hole

__all__ = ["KerrMetric", "reference_black_hole"]
__version__ = "0.1.0"
