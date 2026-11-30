"""``Slide`` adapter: uniform, lazy true-RGB access to OME-Zarr slides and arrays.

``open_slide`` normalises the inputs accepted by the stain-calibration code:

* tanoa NGFF 0.5 stores (zarr v3, ``ome`` group attribute, axes ``t,c,z,y,x``,
  physical-µm ``scale`` transforms, omero channel labels such as
  ``Blue,Green,Red`` for Zeiss Bgr24);
* legacy pyHisto 4D ``c,z,y,x`` stores (NGFF 0.4 style top-level attributes are
  accepted too);
* in-memory NumPy / dask arrays shaped ``(Y, X, C)`` or ``(C, Y, X)`` with an
  explicit ``channel_order`` and ``mpp``.

Channel order is resolved in exactly one place, :func:`_resolve_channel_order`,
from the omero labels (or the explicit ``channel_order``).  Unlabelled or
unrecognisably labelled 3-channel data without ``channel_order`` raises
``ValueError`` -- there is no silent RGB/BGR guess (see the BGR defect of the
legacy CZI->zarr path).

All reads are lazy: :meth:`Slide.read_region` indexes only the requested window
of one level, so only the chunks overlapping it are fetched.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence, Tuple, Union

import numpy as np

__all__ = ["Slide", "open_slide"]

_RGB = "RGB"
_LABEL_ALIASES = {
    "r": "R", "red": "R",
    "g": "G", "green": "G",
    "b": "B", "blue": "B",
}
_UNIT_TO_UM = {
    None: 1.0, "": 1.0,
    "micrometer": 1.0, "micron": 1.0, "um": 1.0, "µm": 1.0,
    "nanometer": 1e-3, "nm": 1e-3,
    "millimeter": 1e3, "mm": 1e3,
    "centimeter": 1e4, "meter": 1e6, "m": 1e6,
}


# --------------------------------------------------------------------------- #
# Channel order -- the ONLY place stored channels are mapped to RGB
# --------------------------------------------------------------------------- #
def _normalise_order(order) -> Optional[str]:
    """Map a label sequence / order string to e.g. ``"BGR"``; None if unknown."""
    if order is None:
        return None
    if isinstance(order, str):
        items = list(order) if order.upper() in _ALL_PERMS else [order]
    else:
        items = list(order)
    out = []
    for it in items:
        key = _LABEL_ALIASES.get(str(it).strip().lower())
        if key is None:
            return None
        out.append(key)
    return "".join(out)


_ALL_PERMS = {"RGB", "RBG", "GRB", "GBR", "BRG", "BGR"}


def _resolve_channel_order(labels: Optional[Sequence[str]], channel_order,
                           n_channels: int) -> Tuple[str, Tuple[int, int, int]]:
    """Return (stored order string, stored index of R, G, B).

    ``labels`` are the omero channel labels (None if absent); ``channel_order``
    the caller's explicit order (``"RGB"``, ``"BGR"`` or a label sequence).
    """
    explicit = None
    if channel_order is not None:
        explicit = _normalise_order(channel_order)
        if explicit is None or len(explicit) != n_channels or set(explicit) != set(_RGB):
            raise ValueError(
                f"channel_order={channel_order!r} is not a permutation of R,G,B "
                f"matching {n_channels} stored channels")
    from_labels = None
    if labels is not None:
        cand = _normalise_order(labels)
        if cand is not None and len(cand) == n_channels and sorted(cand) == sorted(set(cand)) \
                and set(cand) >= set(_RGB):
            from_labels = cand
    if from_labels is not None and explicit is not None and from_labels != explicit:
        raise ValueError(
            f"channel_order={channel_order!r} contradicts omero channel labels {list(labels)!r}")
    order = from_labels or explicit
    if order is None:
        if labels is not None:
            raise ValueError(
                f"omero channel labels {list(labels)!r} do not identify Red/Green/Blue; "
                "pass channel_order= explicitly (e.g. 'RGB' or 'BGR')")
        raise ValueError(
            "channel order unknown: the input has no omero channel labels; pass "
            "channel_order= explicitly (e.g. 'RGB' or 'BGR') -- refusing to guess")
    perm = tuple(order.index(c) for c in _RGB)
    return order, perm


# --------------------------------------------------------------------------- #
# Level accessor
# --------------------------------------------------------------------------- #
class _Level:
    """One pyramid level: array + axis positions (c, y, x); other axes at 0."""

    def __init__(self, arr, c_ax: int, y_ax: int, x_ax: int):
        self.arr = arr
        self.c_ax, self.y_ax, self.x_ax = c_ax, y_ax, x_ax
        self.shape = (int(arr.shape[y_ax]), int(arr.shape[x_ax]))
        self.n_channels = int(arr.shape[c_ax])

    def read_cyx(self, y0, y1, x0, x1, channels) -> np.ndarray:
        """Read the window as (len(channels), h, w) numpy, fetching only those chunks."""
        idx = [0] * self.arr.ndim
        idx[self.y_ax] = slice(y0, y1)
        idx[self.x_ax] = slice(x0, x1)
        planes = []
        for c in channels:
            idx[self.c_ax] = c
            p = self.arr[tuple(idx)]
            if hasattr(p, "compute"):
                p = p.compute()
            planes.append(np.asarray(p))
        # After integer-indexing the other axes, remaining axes are (y, x) in
        # stored order; transpose if x came first.
        out = np.stack(planes, axis=0)
        if self.x_ax < self.y_ax:
            out = out.transpose(0, 2, 1)
        return out


# --------------------------------------------------------------------------- #
# Slide
# --------------------------------------------------------------------------- #
class Slide:
    """Lazy, true-RGB multi-resolution slide."""

    def __init__(self, levels, downsamples, mpp, channel_order, perm, slide_id):
        self._levels = list(levels)
        self._downsamples = [float(d) for d in downsamples]
        self._mpp = None if mpp is None else float(mpp)
        self.channel_order = channel_order  # stored order, e.g. "BGR" (provenance)
        self._perm = perm                   # stored channel index of R, G, B
        self.slide_id = slide_id

    def __repr__(self):  # pragma: no cover - cosmetic
        return (f"Slide({self.slide_id!r}, levels={self.n_levels}, "
                f"shape0={self.level_shape(0)}, mpp={self._mpp}, stored={self.channel_order})")

    # geometry ------------------------------------------------------------- #
    @property
    def n_levels(self) -> int:
        return len(self._levels)

    @property
    def mpp(self) -> Optional[float]:
        """Level-0 pixel size in µm."""
        return self._mpp

    def level_shape(self, level: int) -> Tuple[int, int]:
        return self._level(level).shape

    def downsample(self, level: int) -> float:
        self._level(level)
        return self._downsamples[level]

    def level_mpp(self, level: int) -> Optional[float]:
        return None if self._mpp is None else self._mpp * self.downsample(level)

    def _level(self, level: int) -> _Level:
        if not isinstance(level, (int, np.integer)) or not 0 <= level < len(self._levels):
            raise IndexError(f"level {level!r} out of range [0, {len(self._levels)})")
        return self._levels[int(level)]

    # pixel access --------------------------------------------------------- #
    def read_region(self, level: int, x: int, y: int, w: int, h: int) -> np.ndarray:
        """Return the (h, w, 3) uint8 true-RGB window at ``level`` coordinates."""
        lv = self._level(level)
        x, y, w, h = int(x), int(y), int(w), int(h)
        H, W = lv.shape
        if w <= 0 or h <= 0 or x < 0 or y < 0 or x + w > W or y + h > H:
            raise ValueError(
                f"region x={x} y={y} w={w} h={h} outside level {level} of shape (H={H}, W={W})")
        cyx = lv.read_cyx(y, y + h, x, x + w, self._perm)
        return np.ascontiguousarray(np.moveaxis(cyx, 0, -1)).astype(np.uint8, copy=False)

    def nodata_mask(self, level: int, region=None) -> np.ndarray:
        """Boolean mask of no-data pixels (all channels == 0) at ``level``.

        ``region=(x, y, w, h)`` restricts it to a window; otherwise the level is
        processed in row strips (bounded memory, bool output only).
        """
        lv = self._level(level)
        H, W = lv.shape
        if region is not None:
            x, y, w, h = region
            return (self.read_region(level, x, y, w, h) == 0).all(axis=-1)
        out = np.empty((H, W), dtype=bool)
        for y0, y1 in _strips(H, W):
            out[y0:y1] = (self.read_region(level, 0, y0, W, y1 - y0) == 0).all(axis=-1)
        return out

    def thumbnail(self, max_px: int = 1024) -> np.ndarray:
        """RGB thumbnail with longest side <= ``max_px``.

        Read from the coarsest level whose longest side is still >= ``max_px``
        (or level 0 if every level is smaller), then box-averaged down.
        """
        max_px = int(max_px)
        if max_px <= 0:
            raise ValueError("max_px must be positive")
        level = 0
        for l in range(self.n_levels):
            if max(self.level_shape(l)) >= max_px:
                level = l
        H, W = self.level_shape(level)
        f = max(1, -(-max(H, W) // max_px))
        if f == 1:
            return self.read_region(level, 0, 0, W, H)
        oh, ow = -(-H // f), -(-W // f)
        out = np.empty((oh, ow, 3), dtype=np.uint8)
        rows = max(1, _strip_rows(W) // f)
        for oy0 in range(0, oh, rows):
            oy1 = min(oh, oy0 + rows)
            y0, y1 = oy0 * f, min(H, oy1 * f)
            block = self.read_region(level, 0, y0, W, y1 - y0)
            out[oy0:oy1] = _box_mean(block, f, oy1 - oy0, ow)
        return out


def _strip_rows(width: int, budget: int = 64 * 1024 * 1024) -> int:
    return max(1, budget // max(1, 3 * width))


def _strips(H, W):
    step = _strip_rows(W)
    for y0 in range(0, H, step):
        yield y0, min(H, y0 + step)


def _box_mean(block: np.ndarray, f: int, oh: int, ow: int) -> np.ndarray:
    h, w = block.shape[:2]
    ph, pw = oh * f - h, ow * f - w
    if ph or pw:
        block = np.pad(block, ((0, ph), (0, pw), (0, 0)), mode="edge")
    m = block.reshape(oh, f, ow, f, 3).mean(axis=(1, 3))
    return np.clip(np.rint(m), 0, 255).astype(np.uint8)


# --------------------------------------------------------------------------- #
# Constructors
# --------------------------------------------------------------------------- #
def open_slide(path_or_array, *, channel_order=None, mpp=None, slide_id=None) -> Slide:
    """Open an OME-Zarr store (path / zarr group) or a NumPy/dask array as a :class:`Slide`.

    channel_order: stored channel order (``"RGB"``, ``"BGR"`` or label sequence);
        required when the input carries no recognisable omero channel labels.
    mpp: level-0 pixel size in µm; overrides the store's physical scale and is
        required for array input.
    """
    if isinstance(path_or_array, (str, Path)):
        return _open_zarr(Path(path_or_array), channel_order, mpp, slide_id)
    if _is_zarr_group(path_or_array):
        return _open_zarr_group(path_or_array, channel_order, mpp,
                                slide_id or _group_name(path_or_array))
    if hasattr(path_or_array, "shape") and hasattr(path_or_array, "ndim"):
        return _open_array(path_or_array, channel_order, mpp, slide_id)
    raise TypeError(f"cannot open {type(path_or_array).__name__} as a slide")


def _is_zarr_group(obj) -> bool:
    try:
        import zarr
    except ImportError:  # pragma: no cover
        return False
    return isinstance(obj, zarr.Group)


def _group_name(group) -> str:
    try:
        return Path(str(group.store.root)).name
    except Exception:  # pragma: no cover
        return "slide"


def _open_array(arr, channel_order, mpp, slide_id) -> Slide:
    if arr.ndim != 3:
        raise ValueError(f"array input must be (Y, X, C) or (C, Y, X); got shape {arr.shape}")
    if mpp is None:
        raise ValueError("array input requires mpp= (level-0 pixel size in µm)")
    if channel_order is None:
        raise ValueError("array input requires channel_order= (e.g. 'RGB' or 'BGR')")
    first_c, last_c = arr.shape[0] in (3, 4), arr.shape[-1] in (3, 4)
    if last_c and not first_c:
        c_ax, y_ax, x_ax = 2, 0, 1
    elif first_c and not last_c:
        c_ax, y_ax, x_ax = 0, 1, 2
    else:
        raise ValueError(f"cannot tell channel axis of array with shape {arr.shape}; "
                         "pass a (Y, X, C) or (C, Y, X) array with C=3")
    _check_dtype(arr.dtype)
    lv = _Level(arr, c_ax, y_ax, x_ax)
    order, perm = _resolve_channel_order(None, channel_order, lv.n_channels)
    return Slide([lv], [1.0], mpp, order, perm, slide_id or "array")


def _check_dtype(dtype):
    if np.dtype(dtype) != np.uint8:
        raise ValueError(f"only uint8 RGB slides are supported; got dtype {dtype}")


def _open_zarr(path: Path, channel_order, mpp, slide_id) -> Slide:
    import zarr

    if not path.exists():
        raise FileNotFoundError(path)
    group = zarr.open_group(str(path), mode="r")
    return _open_zarr_group(group, channel_order, mpp, slide_id or path.name)


def _open_zarr_group(group, channel_order, mpp, slide_id) -> Slide:
    attrs = dict(group.attrs)
    ome = attrs.get("ome") if isinstance(attrs.get("ome"), dict) else attrs  # 0.5 vs 0.4
    multiscales = ome.get("multiscales")
    if not multiscales:
        raise ValueError(f"{slide_id}: no OME-NGFF 'multiscales' metadata")
    ms = multiscales[0]
    datasets = ms.get("datasets") or []
    if not datasets:
        raise ValueError(f"{slide_id}: multiscales has no datasets")

    arrays = [group[d["path"]] for d in datasets]
    ndim = arrays[0].ndim
    axes = ms.get("axes")
    if axes:
        names = [a["name"] if isinstance(a, dict) else str(a) for a in axes]
    else:
        names = {5: list("tczyx"), 4: list("czyx"), 3: list("cyx")}.get(ndim)
        if names is None:
            raise ValueError(f"{slide_id}: cannot infer axes of {ndim}D data")
    names = [n.lower() for n in names]
    if len(names) != ndim or not {"c", "y", "x"} <= set(names):
        raise ValueError(f"{slide_id}: unsupported axes {names} for {ndim}D data")
    c_ax, y_ax, x_ax = names.index("c"), names.index("y"), names.index("x")

    _check_dtype(arrays[0].dtype)
    levels = [_Level(a, c_ax, y_ax, x_ax) for a in arrays]

    # physical scale -> downsample factors + mpp
    scales = [_scale_of(d, ndim) for d in datasets]
    x_unit = axes[x_ax].get("unit") if axes and isinstance(axes[x_ax], dict) else None
    to_um = _UNIT_TO_UM.get(x_unit.lower() if isinstance(x_unit, str) else x_unit)
    if all(s is not None for s in scales):
        sx0 = scales[0][x_ax]
        downsamples = [s[x_ax] / sx0 for s in scales]
        store_mpp = sx0 * to_um if to_um is not None else None
    else:
        W0 = levels[0].shape[1]
        downsamples = [W0 / lv.shape[1] for lv in levels]
        store_mpp = None

    omero = ome.get("omero") or attrs.get("omero")
    labels = None
    if isinstance(omero, dict) and omero.get("channels"):
        labels = [ch.get("label") for ch in omero["channels"]]
    order, perm = _resolve_channel_order(labels, channel_order, levels[0].n_channels)
    return Slide(levels, downsamples, mpp if mpp is not None else store_mpp,
                 order, perm, slide_id)


def _scale_of(dataset, ndim) -> Optional[list]:
    scale = None
    for t in dataset.get("coordinateTransformations") or []:
        if t.get("type") == "scale" and "scale" in t:
            scale = [float(v) for v in t["scale"]]
    if scale is None or len(scale) != ndim:
        return None
    return scale
