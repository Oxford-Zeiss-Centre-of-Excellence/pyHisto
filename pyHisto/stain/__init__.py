"""Stain-vector calibration core (QuPath-compatible).

Importing this package is light: NumPy only (no histomicstk, no QuPath).
"""
from .calibrate import Calibration, calibrate
from .candidates import bootstrap, candidates, select_stains, separation, slerp
from .estimate import available_methods, estimate, register_backend
from .matrix import StainMatrix, angle_deg
from .protocols import protocol_info, protocols, reference
from .regions import Region, RegionSet, propose_regions
from . import qc

__all__ = ["StainMatrix", "angle_deg", "estimate", "available_methods", "register_backend",
           "Region", "RegionSet", "propose_regions", "calibrate", "Calibration", "qc",
           "protocols", "reference", "protocol_info",
           "candidates", "separation", "bootstrap", "slerp", "select_stains"]
