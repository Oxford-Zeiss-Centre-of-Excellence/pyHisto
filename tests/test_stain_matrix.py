"""
Spec item 1: ``pyHisto.stain.StainMatrix`` and ``angle_deg``.

Named, unit-normalised RGB optical-density stain vectors; residual follows the
QuPath convention (normalise(cross(s1, s2)), NO sign fix); JSON is the
existing ``stain_color_map/*.json`` format
``{"PSR":[r,g,b],"FG":[r,g,b],"Residual":[r,g,b]}`` with key order preserved.
"""
import json

import numpy as np
import pytest

from pyHisto.stain import StainMatrix, angle_deg

# Verbatim content of the collagen repo's stain_color_map/human_lung_2023_reused_from_notebook.json
EXISTING_FILE = """{
    "PSR": [0.376,0.787,0.489],
    "FG": [0.943,0.217,0.254],
    "Residual": [0.123,0.480,-0.868]
}
"""
# stain_vector_map.20250731.json: a hand-edited residual with the OPPOSITE sign
# of cross(PSR, FG) -- must be preserved, not recomputed.
FLIPPED_RESIDUAL_FILE = """{
    "PSR": [0.394,0.751,0.53],
    "FG": [0.896,0.205,0.395],
    "Residual": [-0.269,-0.457,0.848]
}
"""


def _unit(v):
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v)


class TestConstruction:
    def test_vectors_are_unit_normalised(self):
        sm = StainMatrix(["A", "B", "C"], [[2, 0, 0], [0, 3, 0], [0, 0, 4]])
        np.testing.assert_allclose(sm.vectors, np.eye(3), atol=1e-12)

    def test_names_preserved_in_order(self):
        sm = StainMatrix(["PSR", "FG", "Residual"], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36], [0.1, 0.5, -0.8]])
        assert list(sm.names) == ["PSR", "FG", "Residual"]

    def test_vectors_shape_is_3x3(self):
        sm = StainMatrix(["PSR", "FG", "Residual"], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36], [0.1, 0.5, -0.8]])
        assert np.asarray(sm.vectors).shape == (3, 3)

    def test_two_stains_get_residual_appended(self):
        psr, fg = [0.376, 0.787, 0.489], [0.943, 0.217, 0.254]
        sm = StainMatrix(["PSR", "FG"], [psr, fg])
        assert list(sm.names) == ["PSR", "FG", "Residual"]
        np.testing.assert_allclose(sm.vectors[2], _unit(np.cross(_unit(psr), _unit(fg))), atol=1e-12)

    def test_mismatched_names_and_vectors_raise(self):
        with pytest.raises(ValueError):
            StainMatrix(["PSR", "FG", "Residual"], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36]])

    def test_zero_vector_raises(self):
        with pytest.raises(ValueError):
            StainMatrix(["PSR", "FG"], [[0, 0, 0], [0.9, 0.25, 0.36]])


class TestResidual:
    def test_residual_is_normalised_cross_product(self):
        sm = StainMatrix(["PSR", "FG"], [[0.376, 0.787, 0.489], [0.943, 0.217, 0.254]])
        # Matches the hand-written existing file to its 3 decimals.
        np.testing.assert_allclose(sm.residual(), [0.123, 0.480, -0.868], atol=1.5e-3)
        assert np.linalg.norm(sm.residual()) == pytest.approx(1.0)

    def test_residual_has_no_sign_fix(self):
        # cross(PSR, FG) has a negative blue component; QuPath keeps it.
        sm = StainMatrix(["PSR", "FG"], [[0.376, 0.787, 0.489], [0.943, 0.217, 0.254]])
        assert sm.residual()[2] < 0
        # Swapping the stain order flips the residual -- still no sign fix.
        sw = StainMatrix(["FG", "PSR"], [[0.943, 0.217, 0.254], [0.376, 0.787, 0.489]])
        np.testing.assert_allclose(sw.residual(), -sm.residual(), atol=1e-12)

    def test_residual_is_orthogonal_to_both_stains(self):
        sm = StainMatrix(["PSR", "FG"], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36]])
        r = sm.residual()
        assert np.dot(r, sm.vectors[0]) == pytest.approx(0.0, abs=1e-12)
        assert np.dot(r, sm.vectors[1]) == pytest.approx(0.0, abs=1e-12)


class TestJson:
    def test_from_json_string_reads_existing_format(self):
        sm = StainMatrix.from_json(EXISTING_FILE)
        assert list(sm.names) == ["PSR", "FG", "Residual"]
        np.testing.assert_allclose(sm.vectors[0], _unit([0.376, 0.787, 0.489]), atol=1e-12)

    def test_from_json_path(self, tmp_path):
        p = tmp_path / "stain_map.json"
        p.write_text(EXISTING_FILE)
        for arg in (p, str(p)):
            sm = StainMatrix.from_json(arg)
            np.testing.assert_allclose(sm.vectors[1], _unit([0.943, 0.217, 0.254]), atol=1e-12)

    def test_from_json_keeps_given_residual_sign(self):
        sm = StainMatrix.from_json(FLIPPED_RESIDUAL_FILE)
        np.testing.assert_allclose(sm.vectors[2], _unit([-0.269, -0.457, 0.848]), atol=1e-12)

    def test_to_json_is_existing_format(self):
        sm = StainMatrix.from_json(EXISTING_FILE)
        d = json.loads(sm.to_json())
        assert isinstance(d, dict)
        assert list(d) == ["PSR", "FG", "Residual"]  # key order preserved
        for name, expected in zip(d, ([0.376, 0.787, 0.489], [0.943, 0.217, 0.254], [0.123, 0.480, -0.868])):
            assert isinstance(d[name], list) and len(d[name]) == 3
            assert all(isinstance(x, float) for x in d[name])
            np.testing.assert_allclose(d[name], expected, atol=1.5e-3)

    def test_to_json_has_no_extra_keys(self):
        d = json.loads(StainMatrix(["PSR", "FG"], [[0.2, 0.85, 0.48], [0.9, 0.25, 0.36]]).to_json())
        assert set(d) == {"PSR", "FG", "Residual"}

    def test_round_trip(self):
        sm = StainMatrix(["FG", "PSR"], [[0.9, 0.25, 0.36], [0.2, 0.85, 0.48]])
        back = StainMatrix.from_json(sm.to_json())
        assert list(back.names) == list(sm.names)
        np.testing.assert_allclose(back.vectors, sm.vectors, atol=1e-9)

    def test_to_json_loadable_like_collagen_decon(self, tmp_path):
        # python/decon.py does json.load(...) and indexes by stain name.
        p = tmp_path / "vectors.json"
        p.write_text(StainMatrix.from_json(EXISTING_FILE).to_json())
        d = json.load(open(p))
        np.testing.assert_allclose(np.array([d["PSR"], d["FG"], d["Residual"]]).shape, (3, 3))


class TestAsMatrix:
    def test_columns_are_stains(self):
        sm = StainMatrix.from_json(EXISTING_FILE)
        m = np.asarray(sm.as_matrix())
        assert m.shape == (3, 3)
        for k in range(3):
            np.testing.assert_allclose(m[:, k], sm.vectors[k], atol=1e-12)


class TestAngleDeg:
    @pytest.mark.parametrize(
        "u,v,expected",
        [
            ([1, 0, 0], [0, 1, 0], 90.0),
            ([1, 0, 0], [5, 0, 0], 0.0),
            ([1, 0, 0], [-1, 0, 0], 180.0),
            ([1, 1, 0], [1, 0, 0], 45.0),
        ],
    )
    def test_known_angles(self, u, v, expected):
        assert angle_deg(u, v) == pytest.approx(expected, abs=1e-9)

    def test_nearly_parallel_is_finite(self):
        v = np.array([0.2007, 0.8530, 0.4817])
        assert angle_deg(v, v * (1 + 1e-15)) == pytest.approx(0.0, abs=1e-6)
