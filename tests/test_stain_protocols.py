"""
Built-in named stain PROTOCOLS (``pyHisto.stain.protocols/reference/protocol_info``).

A protocol's reference StainMatrix is used ONLY to name and order the two
estimated stain vectors (QuPath EstimateStainVectors step 7, see
.kaizen/qupath-reference.md); the estimated values always come from the slide.
"""
import json
import subprocess
import sys

import numpy as np
import pytest

import pyHisto as histo
from pyHisto.stain import StainMatrix, angle_deg, estimate, protocol_info, protocols, reference

from .conftest import BG_TRUTH, make_slide_rgb, render_od, two_stain_tissue, unit, write_tanoa_zarr

CANONICAL = {"alcian-blue-h", "azan-mallory", "h-dab", "he", "masson-trichrome", "psr", "psr-fg"}

# Published vectors (raw, before normalisation) -- see pyHisto/stain/protocols.py for sources.
QUPATH_H = (0.65, 0.70, 0.29)
QUPATH_E = (0.2159, 0.8012, 0.5581)
QUPATH_DAB = (0.27, 0.57, 0.78)
FIJI_METHYL_BLUE = (0.799510700, 0.591352100, 0.105286670)
FIJI_PONCEAU_FUCHSIN = (0.09997159, 0.73738605, 0.66803260)


# --------------------------------------------------------------------------- #
# Registry
# --------------------------------------------------------------------------- #
class TestRegistry:
    def test_protocols_sorted_and_complete(self):
        names = protocols()
        assert names == sorted(names)
        assert set(names) == CANONICAL

    @pytest.mark.parametrize("name", sorted(CANONICAL))
    def test_reference_is_stainmatrix_with_two_stains_plus_residual(self, name):
        sm = reference(name)
        assert isinstance(sm, StainMatrix)
        assert len(sm.names) == 3 and sm.names[2] == "Residual"
        v = np.asarray(sm.vectors)
        assert np.allclose(np.linalg.norm(v, axis=1), 1.0)
        assert np.allclose(v[2], unit(np.cross(v[0], v[1])))
        # the two named stains are clearly distinguishable
        assert angle_deg(v[0], v[1]) > 10

    @pytest.mark.parametrize("alias, canonical", [
        ("PSR-FG", "psr-fg"), ("psr/fg", "psr-fg"), ("psr_fg", "psr-fg"), (" Psr FG ", "psr-fg"),
        ("PSR", "psr"), ("picrosirius", "psr"),
        ("masson", "masson-trichrome"), ("Masson Trichrome", "masson-trichrome"),
        ("trichrome", "masson-trichrome"),
        ("h&e", "he"), ("H&E", "he"), ("h-e", "he"), ("HE", "he"),
        ("hdab", "h-dab"), ("H-DAB", "h-dab"), ("h dab", "h-dab"),
        ("azan", "azan-mallory"), ("alcian blue & h", "alcian-blue-h"),
    ])
    def test_aliases_case_insensitive(self, alias, canonical):
        assert reference(alias) == reference(canonical)
        assert protocol_info(alias)["name"] == canonical

    def test_unknown_name_keyerror_lists_available(self):
        with pytest.raises(KeyError) as ei:
            reference("van-gieson-xyz")
        msg = str(ei.value)
        for n in CANONICAL:
            assert n in msg
        with pytest.raises(KeyError):
            protocol_info("nope")

    def test_reference_returns_fresh_equal_objects(self):
        assert reference("he") == reference("he")

    def test_exported_via_histo_namespace(self):
        for name in ("protocols", "reference", "protocol_info"):
            assert hasattr(histo.stain, name), name
        assert histo.stain.reference("psr-fg") == reference("psr-fg")


# --------------------------------------------------------------------------- #
# Vectors and provenance
# --------------------------------------------------------------------------- #
class TestVectors:
    def test_psr_fg_equals_old_cli_default_exactly(self):
        old = StainMatrix(["PSR", "FG"], [(0.20, 0.85, 0.48), (0.90, 0.25, 0.36)])
        assert reference("psr-fg") == old
        assert reference("psr-fg").to_json() == old.to_json()

    def test_main_default_reference_unchanged(self):
        from pyHisto.main import DEFAULT_REFERENCE

        assert DEFAULT_REFERENCE == {"PSR": (0.20, 0.85, 0.48), "FG": (0.90, 0.25, 0.36)}

    def test_he_is_qupath_default(self):
        sm = reference("he")
        assert sm.names[:2] == ("Hematoxylin", "Eosin")
        assert np.allclose(sm.vectors[0], unit(QUPATH_H))
        assert np.allclose(sm.vectors[1], unit(QUPATH_E))

    def test_hdab_is_qupath_default(self):
        sm = reference("h-dab")
        assert sm.names[:2] == ("Hematoxylin", "DAB")
        assert np.allclose(sm.vectors[0], unit(QUPATH_H))
        assert np.allclose(sm.vectors[1], unit(QUPATH_DAB))

    def test_masson_trichrome_names_and_vectors(self):
        sm = reference("masson-trichrome")
        assert sm.names[:2] == ("Collagen (aniline/methyl blue)",
                                "Cytoplasm (Biebrich scarlet/ponceau-fuchsin)")
        assert np.allclose(sm.vectors[0], unit(FIJI_METHYL_BLUE))
        assert np.allclose(sm.vectors[1], unit(FIJI_PONCEAU_FUCHSIN))

    def test_psr_only_names(self):
        sm = reference("psr")
        assert sm.names[:2] == ("PSR", "Background (picric acid)")
        assert np.allclose(sm.vectors[0], reference("psr-fg").vectors[0])
        # picric acid is yellow: absorbs mostly blue
        assert int(np.argmax(sm.vectors[1])) == 2

    @pytest.mark.parametrize("name", sorted(CANONICAL))
    def test_info_fields(self, name):
        info = protocol_info(name)
        assert set(info) >= {"name", "title", "stains", "description", "third_dye_note", "source"}
        assert info["name"] == name
        assert list(info["stains"]) == list(reference(name).names[:2])
        for k in ("title", "description", "source"):
            assert isinstance(info[k], str) and info[k].strip(), k
        assert isinstance(info["third_dye_note"], str)
        json.dumps(info)  # JSON-serialisable

    def test_trichrome_hematoxylin_in_residual_note(self):
        note = protocol_info("masson-trichrome")["third_dye_note"].lower()
        assert "hematoxylin" in note and "residual" in note

    def test_approximate_vectors_say_so(self):
        assert "approximate" in protocol_info("psr")["source"].lower()

    def test_info_is_a_copy(self):
        info = protocol_info("he")
        info["title"] = "mutated"
        assert protocol_info("he")["title"] != "mutated"


# --------------------------------------------------------------------------- #
# Naming / ordering behaviour on synthetic slides
# --------------------------------------------------------------------------- #
def _synthetic(s1, s2, seed=0):
    od = two_stain_tissue((256, 256), seed=seed, s1=s1, s2=s2)
    return render_od(od, BG_TRUTH, noise=0.3, rng=np.random.default_rng(seed))


@pytest.mark.parametrize("name", ["he", "h-dab", "masson-trichrome", "psr-fg"])
@pytest.mark.parametrize("swap", [False, True])
def test_estimate_names_follow_protocol_regardless_of_paint_order(name, swap):
    ref = reference(name)
    # Truth = protocol vectors rotated a little (the slide, not the reference, decides values).
    a = unit(ref.vectors[0] + np.array([0.03, -0.02, 0.01]))
    b = unit(ref.vectors[1] + np.array([-0.02, 0.01, 0.03]))
    rgb = _synthetic(*((b, a) if swap else (a, b)))
    sm = estimate(rgb, background=BG_TRUTH, reference=ref)
    assert sm.names == ref.names
    assert angle_deg(sm.vectors[0], a) < 2.0
    assert angle_deg(sm.vectors[1], b) < 2.0
    # values come from the slide, not copied from the reference
    assert not np.allclose(sm.vectors[0], ref.vectors[0])


def test_he_ordering_uses_qupath_red_rule():
    """QuPath ESV L222-228: for an H&E reference (names Hematoxylin/Eosin + residual)
    stain 1 is the vector with the larger red OD, not the angle rule."""
    from pyHisto.stain.backends.numpy_backend import order_like_reference

    ref = reference("he")
    # Constructed so the angle rule and the red rule disagree.
    s1 = unit([0.35, 0.75, 0.55])   # slightly more red than s2, but angularly E-like
    s2 = unit([0.30, 0.80, 0.10])
    angle_swap = (min(angle_deg(s1, ref.vectors[1]), angle_deg(s2, ref.vectors[0]))
                  < min(angle_deg(s1, ref.vectors[0]), angle_deg(s2, ref.vectors[1])))
    red_swap = s1[0] < s2[0]
    assert angle_swap != red_swap  # the scenario really discriminates
    out = order_like_reference(s2, s1, ref)
    assert np.allclose(out.vectors[0], s1)  # larger red first
    out = order_like_reference(s1, s2, ref)
    assert np.allclose(out.vectors[0], s1)
    # Non-H&E names keep the angle rule.
    renamed = StainMatrix(["A", "B"], ref.vectors[:2])
    out = order_like_reference(s1, s2, renamed)
    assert np.allclose(out.vectors[0], s2 if angle_swap else s1)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _histo(*args):
    return subprocess.run([sys.executable, "-m", "pyHisto.main", *map(str, args)],
                          capture_output=True, text=True, timeout=600)


@pytest.fixture
def stores(tmp_path):
    paths = []
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        paths.append(write_tanoa_zarr(tmp_path / f"p{seed}.ome.zarr", rgb, n_levels=2))
    return paths


@pytest.fixture
def he_stores(tmp_path):
    h, e = reference("he").vectors[:2]
    paths = []
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed, stains=(e, h))  # painted E first
        paths.append(write_tanoa_zarr(tmp_path / f"he{seed}.ome.zarr", rgb, n_levels=2))
    return paths


_COMMON = ("--n-per-slide", 2, "--size", 96, "--seed", 0, "--method", "numpy")


class TestCli:
    def test_list_protocols(self):
        res = _histo("calibrate", "--list-protocols")
        assert res.returncode == 0, res.stderr
        for n in CANONICAL:
            assert n in res.stdout
        assert "Hematoxylin" in res.stdout and "Eosin" in res.stdout

    def test_default_protocol_is_psr_fg_and_recorded(self, stores, tmp_path):
        out = tmp_path / "d"
        res = _histo("calibrate", *stores, *_COMMON, "--out", out)
        assert res.returncode == 0, res.stderr
        assert list(json.loads((out / "stain_map.json").read_text())) == ["PSR", "FG", "Residual"]
        cal = json.loads((out / "calibration.json").read_text())
        assert cal["params"]["protocol"] == "psr-fg"
        assert cal["params"]["reference"] == reference("psr-fg").to_dict()

    def test_explicit_psr_fg_identical_to_default(self, stores, tmp_path):
        a, b = tmp_path / "a", tmp_path / "b"
        assert _histo("calibrate", *stores, *_COMMON, "--out", a).returncode == 0
        assert _histo("calibrate", *stores, *_COMMON, "--protocol", "psr-fg",
                      "--out", b).returncode == 0
        assert (a / "stain_map.json").read_bytes() == (b / "stain_map.json").read_bytes()

    def test_protocol_he_names_stains(self, he_stores, tmp_path):
        out = tmp_path / "he"
        res = _histo("calibrate", *he_stores, *_COMMON, "--protocol", "H&E", "--out", out)
        assert res.returncode == 0, res.stderr
        d = json.loads((out / "stain_map.json").read_text())
        assert list(d) == ["Hematoxylin", "Eosin", "Residual"]
        h, e = reference("he").vectors[:2]
        assert angle_deg(d["Hematoxylin"], h) < 2.0
        assert angle_deg(d["Eosin"], e) < 2.0
        cal = json.loads((out / "calibration.json").read_text())
        assert cal["params"]["protocol"] == "he"
        assert "Hematoxylin" in res.stdout

    def test_reference_file_overrides_protocol(self, stores, tmp_path):
        ref = tmp_path / "ref.json"
        ref.write_text(json.dumps({"Collagen": [0.20, 0.85, 0.48], "Counter": [0.90, 0.25, 0.36]}))
        out = tmp_path / "r"
        res = _histo("calibrate", *stores, *_COMMON, "--protocol", "he", "--reference", ref,
                     "--out", out)
        assert res.returncode == 0, res.stderr
        assert list(json.loads((out / "stain_map.json").read_text())) == [
            "Collagen", "Counter", "Residual"]
        cal = json.loads((out / "calibration.json").read_text())
        assert cal["params"]["protocol"] is None
        assert cal["params"]["cli"]["reference_file"] == str(ref)

    def test_unknown_protocol_nonzero_exit_lists_names(self, stores, tmp_path):
        res = _histo("calibrate", *stores, *_COMMON, "--protocol", "bogus", "--out", tmp_path / "x")
        assert res.returncode != 0
        assert "psr-fg" in res.stderr and "masson-trichrome" in res.stderr
        assert not (tmp_path / "x").exists()

    def test_stores_required_without_list_protocols(self, tmp_path):
        res = _histo("calibrate", "--out", tmp_path / "x")
        assert res.returncode != 0
