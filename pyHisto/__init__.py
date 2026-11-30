"""pyHisto package public interface.

Use as ``import pyHisto as histo``::

    slide = histo.open_slide("slide.ome.zarr")
    regions = histo.stain.propose_regions([slide], n_per_slide=12, size_px=512)
    cal = histo.stain.calibrate([slide], regions)

Importing ``pyHisto`` is light (NumPy only; no histomicstk / geopandas /
rasterio): the legacy modules (``pyHisto.decon``, ``pyHisto.io``, ...) are
imported only when used explicitly.
"""

from importlib import metadata as _metadata

try:
    __version__ = _metadata.version("pyHisto")
except _metadata.PackageNotFoundError:
    # Package is not installed; fallback for local usage without build metadata.
    __version__ = "0.dev0"

from . import stain
from .slide import Slide, open_slide
from .stain import StainMatrix

__all__ = ["__version__", "open_slide", "Slide", "StainMatrix", "stain"]
