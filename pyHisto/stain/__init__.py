"""Stain-vector calibration core (QuPath-compatible).

Importing this package is light: NumPy only (no histomicstk, no QuPath).
"""
from .estimate import available_methods, estimate, register_backend
from .matrix import StainMatrix, angle_deg

__all__ = ["StainMatrix", "angle_deg", "estimate", "available_methods", "register_backend"]
