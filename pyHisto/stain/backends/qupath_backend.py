"""Reference backend: run real QuPath headless on the pixels.

The pixels are written to a temporary 8-bit RGB PNG and passed to
``tools/qupath/estimate_stains.groovy`` (QuPath's own
``EstimateStainVectors`` with the GUI "Auto" defaults) via
``QuPath script``.  The launcher is found through ``$PYHISTO_QUPATH`` or
``QuPath`` on ``PATH``.

Limitations (by design -- this is a reference, not a production path):
the script hard-codes min_stain=0.05, max_stain=1.0, ignore_percentage=1.0,
and QuPath downsamples inputs larger than 4000x4000 pixels.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from ..matrix import StainMatrix
from .numpy_backend import order_like_reference

__all__ = ["find_qupath", "find_script", "estimate_qupath"]

_DEFAULTS = {"min_stain": 0.05, "max_stain": 1.0, "ignore_percentage": 1.0}
_SCRIPT_ENV = "PYHISTO_QUPATH_SCRIPT"


def find_qupath() -> str | None:
    """QuPath launcher from ``$PYHISTO_QUPATH`` (if an executable file), else PATH."""
    env = os.environ.get("PYHISTO_QUPATH")
    if env and Path(env).is_file() and os.access(env, os.X_OK):
        return env
    return shutil.which("QuPath")


def find_script() -> Path:
    """Locate estimate_stains.groovy (``$PYHISTO_QUPATH_SCRIPT`` or the repo's tools/)."""
    env = os.environ.get(_SCRIPT_ENV)
    candidates = [Path(env)] if env else []
    here = Path(__file__).resolve()
    candidates.append(here.parents[3] / "tools" / "qupath" / "estimate_stains.groovy")
    for c in candidates:
        if c.is_file():
            return c
    raise RuntimeError(
        "estimate_stains.groovy not found; set $PYHISTO_QUPATH_SCRIPT "
        f"(looked in {[str(c) for c in candidates]})")


def _as_image(rgb) -> np.ndarray:
    """(H,W,3) stays; (N,3) becomes a row-major block whose width is the
    largest divisor of N <= 4096 (pixel order preserved, no padding)."""
    a = np.asarray(rgb)
    if a.ndim == 3:
        return a
    n = a.shape[0]
    width = 1
    for w in range(min(n, 4096), 0, -1):
        if n % w == 0:
            width = w
            break
    return a.reshape(n // width, width, 3)


def estimate_qupath(rgb, *, background=None, reference=None, smooth=False,
                    timeout=600, **params) -> StainMatrix:
    for k, v in params.items():
        if k not in _DEFAULTS:
            raise TypeError(f"unexpected parameter {k!r}")
        if float(v) != _DEFAULTS[k]:
            raise ValueError(f"qupath backend only supports {k}={_DEFAULTS[k]} (got {v})")
    qupath = find_qupath()
    if qupath is None:
        raise RuntimeError("QuPath not found (set PYHISTO_QUPATH or put QuPath on PATH)")
    script = find_script()

    from PIL import Image

    img = _as_image(rgb).astype(np.uint8)
    h, w = img.shape[:2]
    if background is None:
        bg_arg = "mode"
    else:
        bg = [float(b) for b in background]
        if any(b != round(b) for b in bg):
            raise ValueError("qupath backend needs an integer background")
        bg_arg = ",".join(str(int(round(b))) for b in bg)

    with tempfile.TemporaryDirectory(prefix="pyhisto-qupath-") as td:
        png = Path(td) / "pixels.png"
        out = Path(td) / "out.json"
        Image.fromarray(img, mode="RGB").save(png)
        cmd = [str(qupath), "script", "-i", str(png), "-a", str(out),
               "-a", f"0,0,{w},{h}", "-a", "smooth" if smooth else "raw",
               "-a", bg_arg, str(script)]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0 or not out.is_file():
            raise RuntimeError(
                f"QuPath failed (exit {proc.returncode}):\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}")
        result = json.loads(out.read_text())

    stains = [s for s in result["stains"] if not s.get("residual")]
    s1, s2 = (np.asarray(s["rgb"], dtype=np.float64) for s in stains[:2])
    # The script orders against a fixed PSR/FG reference; re-apply QuPath's
    # ordering rule against the caller's reference (or default names).
    return order_like_reference(s1, s2, reference)
