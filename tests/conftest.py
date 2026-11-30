"""Shared pytest fixtures/helpers for the pyHisto test-suite.

Stain-calibration helpers:

* ``write_tanoa_zarr`` builds a tiny OME-Zarr store that mimics tanoa's output
  EXACTLY (zarr v3, NGFF 0.5 ``ome`` attributes, axes t,c,z,y,x, physical
  scale [1,1,1,0.1725,0.1725] doubling per level, omero channel labels
  Blue,Green,Red, uint8, sharded (1,1,1,S,S)).  A legacy 4D c,z,y,x variant and
  an unlabelled variant are available for the adapter tests.
* ``render_od`` / ``two_stain_tissue`` synthesise Beer-Lambert two-stain RGB.
* the ``requires_qupath`` marker auto-skips tests when QuPath cannot be found
  (env var ``PYHISTO_QUPATH`` pointing at the QuPath launcher, or ``QuPath``
  on ``PATH``).
"""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "stain"

# Ground truth used by the synthetic fixtures / datasets.
PSR_TRUTH = np.array([0.2007, 0.8530, 0.4817]) / np.linalg.norm([0.2007, 0.8530, 0.4817])
FG_TRUTH = np.array([0.8991, 0.2497, 0.3596]) / np.linalg.norm([0.8991, 0.2497, 0.3596])
BG_TRUTH = (245, 243, 248)

# The reference the golden QuPath runs used (tools/qupath/estimate_stains.groovy):
# names + rough vectors, used only to order/name stain 1 and stain 2.
QUPATH_REFERENCE = {"PSR": (0.20, 0.85, 0.48), "FG": (0.90, 0.25, 0.36)}

TANOA_MPP = 0.1725


# --------------------------------------------------------------------------- #
# QuPath discovery / marker
# --------------------------------------------------------------------------- #
def rotate_towards(v, w, deg):
    """Unit vector v rotated by ``deg`` degrees in the plane of (v, w), towards w."""
    v, w = unit(v), unit(w)
    perp = unit(w - np.dot(w, v) * v)
    t = np.radians(deg)
    return np.cos(t) * v + np.sin(t) * perp


def find_qupath():
    """Return the QuPath launcher path or None (env PYHISTO_QUPATH, then PATH)."""
    env = os.environ.get("PYHISTO_QUPATH")
    if env and Path(env).is_file() and os.access(env, os.X_OK):
        return env
    return shutil.which("QuPath")


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "requires_qupath: test runs real QuPath headless; skipped when QuPath "
        "is not found via $PYHISTO_QUPATH or PATH",
    )


def pytest_collection_modifyitems(config, items):
    if find_qupath():
        return
    skip = pytest.mark.skip(reason="QuPath not found (set PYHISTO_QUPATH or put QuPath on PATH)")
    for item in items:
        if "requires_qupath" in item.keywords:
            item.add_marker(skip)


# --------------------------------------------------------------------------- #
# Small numeric helpers
# --------------------------------------------------------------------------- #
def unit(v):
    v = np.asarray(v, dtype=np.float64)
    return v / np.linalg.norm(v)


def angle(u, v):
    """Angle in degrees between two vectors (no sign folding)."""
    c = float(np.clip(np.dot(unit(u), unit(v)), -1.0, 1.0))
    return float(np.degrees(np.arccos(c)))


def render_od(od, background, noise=0.0, rng=None):
    """OD (..., 3) -> uint8 RGB via Beer-Lambert, optional Gaussian noise."""
    bg = np.asarray(background, dtype=np.float64)
    rgb = bg * np.power(10.0, -np.asarray(od, dtype=np.float64))
    if noise:
        rgb = rgb + (rng or np.random.default_rng(0)).normal(0.0, noise, rgb.shape)
    return np.clip(np.rint(rgb), 0, 255).astype(np.uint8)


def two_stain_tissue(shape, *, seed, s1=PSR_TRUTH, s2=FG_TRUTH, block=8,
                     pure_frac=0.03, mode="mix"):
    """Blocky two-stain OD field (H, W, 3) — same recipe as the golden fixtures.

    mode: "mix" (mixtures + ~pure_frac pure s1 and pure s2 tiles),
          "s1_only" (only stain 1, varying concentration),
          "s2_only" (only stain 2).
    """
    rng = np.random.default_rng(seed)
    h, w = shape
    nb_y, nb_x = -(-h // block), -(-w // block)
    kind = rng.random((nb_y, nb_x))
    c1 = rng.uniform(0.15, 0.45, (nb_y, nb_x))
    c2 = rng.uniform(0.15, 0.45, (nb_y, nb_x))
    if mode == "mix":
        p1 = kind < pure_frac
        p2 = (kind >= pure_frac) & (kind < 2 * pure_frac)
        c1[p1] = rng.uniform(0.55, 0.85, p1.sum())
        c2[p1] = 0.0
        c2[p2] = rng.uniform(0.55, 0.85, p2.sum())
        c1[p2] = 0.0
    elif mode == "s1_only":
        c1 = rng.uniform(0.3, 0.85, (nb_y, nb_x))
        c2[:] = 0.0
    elif mode == "s2_only":
        c2 = rng.uniform(0.3, 0.85, (nb_y, nb_x))
        c1[:] = 0.0
    else:  # pragma: no cover - helper misuse
        raise ValueError(mode)
    c1 = np.kron(c1, np.ones((block, block)))[:h, :w]
    c2 = np.kron(c2, np.ones((block, block)))[:h, :w]
    return c1[..., None] * unit(s1) + c2[..., None] * unit(s2)


def make_slide_rgb(shape=(512, 512), *, seed=0, background=BG_TRUTH, noise=0.6,
                   tissue_boxes=None, nodata_cols=64, stains=(PSR_TRUTH, FG_TRUTH)):
    """Synthetic slide RGB (Y, X, 3) uint8 plus its ground-truth tissue mask.

    tissue_boxes: sequence of (mode, (y0, x0, y1, x1)) painted with
    ``two_stain_tissue``; default: one "mix" square spanning 3/16..13/16 of
    each axis (96..416 for 512x512); the left ``nodata_cols`` columns are no-data (0,0,0)
    like tanoa's uncovered mosaic canvas.  ``stains`` = (s1, s2) OD vectors
    used for painting (default: the PSR/FG truth).
    """
    rng = np.random.default_rng(seed)
    if tissue_boxes is None:
        h, w = shape
        tissue_boxes = (("mix", (3 * h // 16, 3 * w // 16, 13 * h // 16, 13 * w // 16)),)
    od = np.zeros(tuple(shape) + (3,), dtype=np.float64)
    tissue = np.zeros(tuple(shape), dtype=bool)
    for k, (mode, (y0, x0, y1, x1)) in enumerate(tissue_boxes):
        od[y0:y1, x0:x1] = two_stain_tissue((y1 - y0, x1 - x0), seed=seed * 100 + k, mode=mode,
                                                    s1=stains[0], s2=stains[1])
        tissue[y0:y1, x0:x1] = True
    rgb = render_od(od, background, noise, rng)
    # Guarantee no real pixel is accidentally all-zero (that means no-data).
    rgb[(rgb == 0).all(axis=-1)] = 1
    if nodata_cols:
        rgb[:, :nodata_cols] = 0
        tissue[:, :nodata_cols] = False
    return rgb, tissue


# --------------------------------------------------------------------------- #
# tanoa-like OME-Zarr writer
# --------------------------------------------------------------------------- #
def _pyramid(rgb, n_levels):
    levels = [rgb]
    for _ in range(1, n_levels):
        levels.append(levels[-1][::2, ::2])
    return levels


def write_tanoa_zarr(path, rgb, *, n_levels=3, mpp=TANOA_MPP,
                     labels=("Blue", "Green", "Red"), layout="tczyx",
                     shard=128, chunk=64, omero=True):
    """Write true-RGB ``rgb`` (Y, X, 3) as a tanoa-style OME-Zarr store.

    Channels are STORED in ``labels`` order (tanoa: Blue, Green, Red), i.e.
    stored channel k holds the RGB plane named labels[k].  With
    ``omero=False`` no channel labels are written and channels are stored in
    ``labels`` order anyway (the caller must then tell the adapter).
    layout: "tczyx" (tanoa, NGFF 0.5) or "czyx" (legacy pyHisto 4D).
    Returns the store path.
    """
    import zarr

    path = Path(path)
    rgb_index = {"Red": 0, "Green": 1, "Blue": 2}
    order = [rgb_index[l] for l in labels]
    root = zarr.open_group(str(path), mode="w", zarr_format=3)
    datasets = []
    for lvl, img in enumerate(_pyramid(np.asarray(rgb, dtype=np.uint8), n_levels)):
        cyx = np.moveaxis(img[..., order], -1, 0)  # (C, Y, X) in stored order
        # Fixed shard/inner-chunk shape like tanoa (shard may exceed the
        # array extent; zarr requires shard % chunk == 0).
        sy = sx = shard
        cy = cx = chunk
        if layout == "tczyx":
            data = cyx[None, :, None]
            chunks, shards = (1, 1, 1, cy, cx), (1, 1, 1, sy, sx)
            scale = [1.0, 1.0, 1.0, mpp * 2 ** lvl, mpp * 2 ** lvl]
        elif layout == "czyx":
            data = cyx[:, None]
            chunks, shards = (1, 1, cy, cx), (1, 1, sy, sx)
            scale = [1.0, 1.0, mpp * 2 ** lvl, mpp * 2 ** lvl]
        else:  # pragma: no cover
            raise ValueError(layout)
        arr = root.create_array(str(lvl), shape=data.shape, dtype="uint8",
                                chunks=chunks, shards=shards, fill_value=0)
        arr[...] = data
        datasets.append({"path": str(lvl),
                         "coordinateTransformations": [{"type": "scale", "scale": scale}]})
    space = lambda n: {"name": n, "type": "space", "unit": "micrometer"}  # noqa: E731
    axes = [{"name": "c", "type": "channel"}, space("y"), space("x")]
    axes.insert(1, space("z"))
    if layout == "tczyx":
        axes.insert(0, {"name": "t", "type": "time", "unit": "second"})
    ome = {"version": "0.5",
           "multiscales": [{"name": path.name, "axes": axes, "datasets": datasets}]}
    if omero:
        colors = {"Red": "FF0000", "Green": "00FF00", "Blue": "0000FF"}
        ome["omero"] = {"channels": [{"label": l, "color": colors[l]} for l in labels]}
    root.attrs["ome"] = ome
    return path


# --------------------------------------------------------------------------- #
# Fixtures
# --------------------------------------------------------------------------- #
@pytest.fixture
def psr_fg_reference():
    from pyHisto.stain import StainMatrix

    return StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))


@pytest.fixture
def tanoa_store(tmp_path):
    """Factory: tanoa_store(rgb, name="s.ome.zarr", **write_tanoa_zarr kwargs)."""
    def _make(rgb, name="slide.ome.zarr", **kw):
        return write_tanoa_zarr(tmp_path / name, rgb, **kw)
    return _make


def load_golden(name, suffix="qupath"):
    return json.loads((FIXTURES / f"{name}.{suffix}.json").read_text())


def fixture_background(name):
    for suffix in ("truth", "meta"):
        p = FIXTURES / f"{name}.{suffix}.json"
        if p.exists():
            return tuple(json.loads(p.read_text())["background"])
    raise KeyError(name)


def fixture_image_path(name):
    """``<name>.png`` (synthetic) or ``<name>.jpg`` (open-data tile, unmodified)."""
    for ext in (".png", ".jpg"):
        p = FIXTURES / f"{name}{ext}"
        if p.exists():
            return p
    raise FileNotFoundError(name)


def load_png(name):
    """True-RGB uint8 pixels of a stain fixture (PNG or the open-data JPEG)."""
    from PIL import Image

    return np.asarray(Image.open(fixture_image_path(name)).convert("RGB"))
