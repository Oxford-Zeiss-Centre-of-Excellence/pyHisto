"""Stain-estimation backends.

Each backend is ``fn(rgb, *, background, reference, smooth, **params) ->
StainMatrix`` where ``rgb`` is uint8 (H,W,3) or (N,3) and ``background`` is
an (R,G,B) tuple or ``None`` (per-channel mode, as QuPath's GUI).

Registry (see :mod:`pyHisto.stain.estimate`):

* ``"numpy"``  -- always available; exact port of QuPath 0.7.0.
* ``"qupath"`` -- reference; available only when the QuPath launcher is found.
* ``"rust"``   -- RESERVED slot for a future Rust/PyO3 port (not implemented;
  register it in ``estimate._BACKENDS`` with an availability probe once the
  extension module exists).  Until then it is never listed.
"""
