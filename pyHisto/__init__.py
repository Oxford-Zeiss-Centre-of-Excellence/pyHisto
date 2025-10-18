"""pyHisto package public interface."""

from importlib import metadata as _metadata

try:
    __version__ = _metadata.version("pyHisto")
except _metadata.PackageNotFoundError:
    # Package is not installed; fallback for local usage without build metadata.
    __version__ = "0.dev0"

__all__ = ["__version__"]
