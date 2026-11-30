"""Stain-vector calibration core (QuPath-compatible).

Importing this package is light: NumPy only (no histomicstk, no QuPath).
"""
from .matrix import StainMatrix, angle_deg

__all__ = ["StainMatrix", "angle_deg"]
