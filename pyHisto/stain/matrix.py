"""Named, unit-normalised RGB optical-density stain vectors."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np

__all__ = ["StainMatrix", "angle_deg"]


def _unit(v, what="vector"):
    v = np.asarray(v, dtype=np.float64).reshape(-1)
    if v.shape != (3,):
        raise ValueError(f"{what} must have 3 components, got shape {v.shape}")
    n = float(np.linalg.norm(v))
    if not np.isfinite(n) or n == 0.0:
        raise ValueError(f"{what} must be a finite non-zero vector, got {v.tolist()}")
    return v / n


def angle_deg(u, v) -> float:
    """Angle between two vectors in degrees (no sign folding, 0..180)."""
    a, b = _unit(u, "u"), _unit(v, "v")
    c = float(np.clip(np.dot(a, b), -1.0, 1.0))
    return float(np.degrees(np.arccos(c)))


class StainMatrix:
    """Three named stain vectors (rows), each unit-normalised.

    Given two stains, a third ``"Residual"`` = normalise(cross(s1, s2)) is
    appended (QuPath convention, no sign fix).  Given three, the third is kept
    as is (including a hand-edited sign).
    """

    RESIDUAL_NAME = "Residual"

    def __init__(self, names, vectors):
        names = [str(n) for n in names]
        vecs = [np.asarray(v, dtype=np.float64) for v in vectors]
        if len(names) != len(vecs):
            raise ValueError(f"{len(names)} names but {len(vecs)} vectors")
        if len(names) not in (2, 3):
            raise ValueError(f"need 2 or 3 stains, got {len(names)}")
        rows = [_unit(v, f"stain {n!r}") for n, v in zip(names, vecs)]
        if len(rows) == 2:
            rows.append(_unit(np.cross(rows[0], rows[1]), "residual (stains are parallel)"))
            names.append(self.RESIDUAL_NAME)
        self._names = tuple(names)
        self._vectors = np.vstack(rows)
        self._vectors.setflags(write=False)

    # ------------------------------------------------------------------ #
    @property
    def names(self):
        return self._names

    @property
    def vectors(self) -> np.ndarray:
        """(3, 3) array, one unit stain vector per row."""
        return self._vectors

    def residual(self) -> np.ndarray:
        """normalise(cross(stain1, stain2)) -- QuPath convention, no sign fix."""
        return _unit(np.cross(self._vectors[0], self._vectors[1]), "residual")

    def as_matrix(self) -> np.ndarray:
        """(3, 3) matrix with the stain vectors as COLUMNS (for deconvolution)."""
        return self._vectors.T.copy()

    # ------------------------------------------------------------------ #
    def to_dict(self) -> dict:
        return {n: [float(x) for x in v] for n, v in zip(self._names, self._vectors)}

    def to_json(self, indent=4) -> str:
        """``{"PSR":[r,g,b],"FG":[r,g,b],"Residual":[r,g,b]}`` (key order kept)."""
        return json.dumps(self.to_dict(), indent=indent)

    @classmethod
    def from_dict(cls, d: dict) -> "StainMatrix":
        return cls(list(d), list(d.values()))

    @classmethod
    def from_json(cls, src) -> "StainMatrix":
        """Load from a JSON string or a path to a JSON file."""
        if isinstance(src, (os.PathLike, Path)):
            text = Path(src).read_text()
        else:
            s = str(src)
            text = s if s.lstrip().startswith("{") else Path(s).read_text()
        return cls.from_dict(json.loads(text))

    # ------------------------------------------------------------------ #
    def __eq__(self, other):
        if not isinstance(other, StainMatrix):
            return NotImplemented
        return self._names == other._names and np.array_equal(self._vectors, other._vectors)

    def __repr__(self):
        body = ", ".join(f"{n}={np.round(v, 5).tolist()}" for n, v in zip(self._names, self._vectors))
        return f"StainMatrix({body})"
