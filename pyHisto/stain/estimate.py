"""``estimate()`` and the stain-estimation backend registry."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from .matrix import StainMatrix

__all__ = ["estimate", "available_methods", "register_backend"]


@dataclass(frozen=True)
class _Backend:
    name: str
    load: Callable[[], Callable]           # lazy import -> estimator function
    available: Callable[[], bool]          # cheap probe, evaluated on every call


def _load_numpy():
    from .backends.numpy_backend import estimate_numpy, mode_rgb, smooth_image

    def run(rgb, *, background, reference, smooth, **params):
        if smooth:
            rgb = smooth_image(rgb)
        px = np.asarray(rgb).reshape(-1, 3)
        bg = mode_rgb(px) if background is None else background
        return estimate_numpy(px, background=bg, reference=reference, **params)

    return run


def _load_qupath():
    from .backends.qupath_backend import estimate_qupath

    return estimate_qupath


def _qupath_available():
    from .backends.qupath_backend import find_qupath

    return find_qupath() is not None


_BACKENDS: dict[str, _Backend] = {
    "numpy": _Backend("numpy", _load_numpy, lambda: True),
    "qupath": _Backend("qupath", _load_qupath, _qupath_available),
    # "rust": RESERVED for a future Rust/PyO3 backend (feature 7 of the
    # roadmap).  Register with register_backend("rust", loader, probe) once
    # the extension exists; until then it must not appear in available_methods().
}


def register_backend(name: str, load: Callable[[], Callable],
                     available: Callable[[], bool] = lambda: True) -> None:
    """Register (or replace) a backend: ``load()`` returns the estimator."""
    _BACKENDS[name] = _Backend(name, load, available)


def available_methods() -> list[str]:
    """Names of the backends usable right now (QuPath probed on every call)."""
    return [n for n, b in _BACKENDS.items() if b.available()]


def _as_rgb(rgb_pixels, smooth):
    a = np.asarray(rgb_pixels)
    if a.ndim == 3 and a.shape[-1] == 3:
        pass
    elif a.ndim == 2 and a.shape[-1] == 3:
        if smooth:
            raise ValueError("smooth=True needs an (H, W, 3) image, not an (N, 3) pixel list")
    else:
        raise ValueError(f"expected (H, W, 3) or (N, 3) RGB pixels, got shape {a.shape}")
    if a.dtype != np.uint8:
        if not np.issubdtype(a.dtype, np.integer) or (a.size and (a.min() < 0 or a.max() > 255)):
            raise ValueError("only 8-bit RGB (values 0..255) is supported")
        a = a.astype(np.uint8)
    return a


def estimate(rgb_pixels, *, method="numpy", background=None, reference=None,
             smooth=False, min_stain=0.05, max_stain=1.0, ignore_percentage=1.0,
             **params) -> StainMatrix:
    """Estimate two stain vectors (+ residual) with QuPath's algorithm.

    Parameters
    ----------
    rgb_pixels : uint8 array, (H, W, 3) image or (N, 3) pixel list (true RGB).
    method : backend name, see :func:`available_methods`.
    background : (R, G, B) white level; ``None`` = per-channel mode of the
        (possibly smoothed) pixels, ties -> higher value (QuPath GUI).
    reference : StainMatrix whose first two stains name and order the result
        (QuPath's swap rule); ``None`` -> "Stain 1"/"Stain 2".
    smooth : apply QuPath GUI's 2x 3x3 mean filter first (image input only).
    min_stain, max_stain, ignore_percentage : QuPath "Auto" defaults.
    """
    backend = _BACKENDS.get(method)
    if backend is None:
        raise ValueError(f"unknown stain-estimation method {method!r}; "
                         f"known: {sorted(_BACKENDS)}")
    if not backend.available():
        raise RuntimeError(f"stain-estimation method {method!r} is not available here")
    rgb = _as_rgb(rgb_pixels, smooth)
    fn = backend.load()
    return fn(rgb, background=background, reference=reference, smooth=smooth,
              min_stain=min_stain, max_stain=max_stain,
              ignore_percentage=ignore_percentage, **params)
