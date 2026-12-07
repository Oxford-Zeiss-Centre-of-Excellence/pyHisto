"""Stain-vector candidates, separation numbers, bootstrap and selection.

``histo.stain.candidates`` builds alternative stain matrices (calibrated,
protocol reference, mixed, slerped towards the reference, measured extreme
directions); ``histo.stain.separation`` reports numbers only; ``qc`` draws them
side by side; ``histo select-stains`` records the choice in calibration.json.

Synthetic data only, plus the open CoCoMASLD (CC BY 4.0) PSR tiles.
"""
import json
import subprocess
import sys

import numpy as np
import pytest

import pyHisto as histo
from pyHisto.slide import open_slide
from pyHisto.stain import Region, RegionSet, StainMatrix, angle_deg, calibrate, qc

from .conftest import (BG_TRUTH, FG_TRUTH, PSR_TRUTH, QUPATH_REFERENCE, fixture_background,
                       load_png, make_slide_rgb, unit, write_tanoa_zarr)

YELLOW = np.array([0.0, 0.0, 1.0])
FAN_BG = (240, 238, 236)
_JUDGEMENT_WORDS = ("PASS", "FAIL", "WARN", "verdict", "outlier", "good", "bad", "best", "worst")


def overstained_fan(n=120_000, *, seed=0, green_clip=False):
    """PSR-only, overstained: every pixel mixes PSR and picric (yellow) with the
    yellow share in a narrow band (one red fan, no separate yellow cloud); the
    darkest pixels sit in the middle of the fan.  Returns (rgb (n, 3), od_true)."""
    rng = np.random.default_rng(seed)
    tot = rng.gamma(4, 0.1, n) + 0.15
    p = rng.uniform(0.18, 0.42, n)
    dark = rng.random(n) < 0.06
    tot[dark] = rng.uniform(0.9, 1.3, dark.sum())
    p[dark] = rng.uniform(0.26, 0.34, dark.sum())
    od = (tot * (1 - p))[:, None] * PSR_TRUTH + (tot * p)[:, None] * YELLOW
    rgb = np.asarray(FAN_BG) * 10.0 ** -od + rng.normal(0, 1.0, od.shape)
    rgb = np.clip(np.rint(rgb), 1, 255)
    if green_clip:
        rgb[:, 1] = np.maximum(rgb[:, 1], 60)     # 8-bit green floor: green OD <= ~0.6
    return rgb.astype(np.uint8), od


@pytest.fixture(scope="module")
def fan():
    rgb, _ = overstained_fan()
    ref = histo.stain.reference("psr")
    est = histo.stain.estimate(rgb, background=FAN_BG, reference=ref)
    return rgb, est, ref


# --------------------------------------------------------------------------- #
# slerp
# --------------------------------------------------------------------------- #
class TestSlerp:
    def test_endpoints_and_midpoint(self):
        u, v = unit([1, 0, 0]), unit([0, 1, 0])
        np.testing.assert_allclose(histo.stain.slerp(u, v, 0.0), u, atol=1e-12)
        np.testing.assert_allclose(histo.stain.slerp(u, v, 1.0), v, atol=1e-12)
        m = histo.stain.slerp(u, v, 0.5)
        assert abs(np.linalg.norm(m) - 1) < 1e-12
        assert angle_deg(m, u) == pytest.approx(45.0) and angle_deg(m, v) == pytest.approx(45.0)

    def test_angle_is_linear_in_t(self):
        u, v = PSR_TRUTH, FG_TRUTH
        total = angle_deg(u, v)
        for t in (0.1, 0.25, 0.7):
            assert angle_deg(u, histo.stain.slerp(u, v, t)) == pytest.approx(t * total, abs=1e-9)

    def test_normalises_inputs_and_identical_vectors(self):
        np.testing.assert_allclose(histo.stain.slerp([2, 0, 0], [0, 0, 5], 1.0), [0, 0, 1], atol=1e-12)
        np.testing.assert_allclose(histo.stain.slerp([1, 1, 0], [2, 2, 0], 0.3), unit([1, 1, 0]))

    def test_antipodal_raises(self):
        with pytest.raises(ValueError):
            histo.stain.slerp([1, 0, 0], [-1, 0, 0], 0.5)


# --------------------------------------------------------------------------- #
# candidates
# --------------------------------------------------------------------------- #
class TestCandidates:
    def test_namespace(self):
        for name in ("candidates", "separation", "bootstrap", "slerp", "select_stains"):
            assert hasattr(histo.stain, name), name
        for name in ("compare_candidates", "candidate_vector_plots", "separation_boxplot"):
            assert hasattr(qc, name), name

    def test_full_name_list(self, fan):
        rgb, est, ref = fan
        c = histo.stain.candidates(est, reference=ref, pixels=rgb, background=FAN_BG)
        assert list(c) == ["est-est", "ref-ref", "est-ref", "ref-est", "est-mid50", "mid50-est",
                           "ext-ref", "ext-est", "est-ext", "ref-ext", "ext-ext"]

    def test_basic_names_and_order(self, fan):
        _, est, _ = fan
        c = histo.stain.candidates(est, protocol="psr")
        assert list(c)[:6] == ["est-est", "ref-ref", "est-ref",
                               "ref-est",
                               "est-mid50",
                               "mid50-est"]
        assert all(isinstance(m, StainMatrix) for m in c.values())

    def test_vectors_are_what_names_say(self, fan):
        _, est, ref = fan
        c = histo.stain.candidates(est, reference=ref, steps=(0.25, 0.5))
        np.testing.assert_allclose(c["est-est"].vectors, est.vectors)
        np.testing.assert_allclose(c["ref-ref"].vectors[:2], ref.vectors[:2])
        np.testing.assert_allclose(c["est-ref"].vectors[0], est.vectors[0])
        np.testing.assert_allclose(c["est-ref"].vectors[1], ref.vectors[1])
        np.testing.assert_allclose(c["ref-est"].vectors[0], ref.vectors[0])
        s = c["est-mid25"].vectors[1]
        total = angle_deg(est.vectors[1], ref.vectors[1])
        assert angle_deg(est.vectors[1], s) == pytest.approx(0.25 * total, abs=1e-6)
        assert "est-mid50" in c

    def test_residual_is_cross_product(self, fan):
        _, est, ref = fan
        for m in histo.stain.candidates(est, reference=ref).values():
            np.testing.assert_allclose(m.vectors[2], unit(np.cross(m.vectors[0], m.vectors[1])),
                                       atol=1e-12)

    def test_names_follow_reference(self):
        est = StainMatrix(["Stain 1", "Stain 2"], [PSR_TRUTH, FG_TRUTH])
        c = histo.stain.candidates(est, protocol="psr-fg")
        for m in c.values():
            assert m.names == ("PSR", "FG", "Residual")

    def test_calibration_input_uses_its_reference(self, tmp_path):
        rgb, _ = make_slide_rgb((256, 256), seed=1)
        s = open_slide(write_tanoa_zarr(tmp_path / "c.ome.zarr", rgb, n_levels=2))
        ref = StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))
        regs = RegionSet([Region(s.slide_id, 0, 60, 60, 128, 128, "user", True)])
        cal = calibrate([s], regs, reference=ref, background=BG_TRUTH)
        c = histo.stain.candidates(cal)
        np.testing.assert_allclose(c["est-est"].vectors, cal.stains.vectors)
        np.testing.assert_allclose(c["ref-ref"].vectors, ref.vectors)

    def test_without_reference_only_est_est(self):
        est = StainMatrix(["A", "B"], [PSR_TRUTH, FG_TRUTH])
        c = histo.stain.candidates(est)
        assert list(c) == ["est-est"]

    def test_extreme_candidates_with_pixels(self, fan):
        rgb, est, ref = fan
        c = histo.stain.candidates(est, reference=ref, pixels=rgb, background=FAN_BG)
        for name in ("ext-ref", "ext-est",
                     "est-ext", "ref-ext", "ext-ext"):
            assert name in c, name
        # names list: base candidates first, extremes after them
        names = list(c)
        assert names.index("ref-ref") < names.index("ext-ref")

    def test_extreme_rules_on_two_clouds(self):
        # Two well separated stains (generic, e.g. psr-fg): pure stain-1 pixels
        # are the darkest, pure stain-2 pixels exist -> the extreme directions
        # land on the true stains.
        rng = np.random.default_rng(1)
        n = 40000
        kind = rng.integers(0, 3, n)                       # 0 pure s1, 1 pure s2, 2 mixture
        c1 = np.where(kind == 0, rng.uniform(0.2, 1.0, n), rng.uniform(0.05, 0.3, n) * (kind == 2))
        c2 = np.where(kind == 1, rng.uniform(0.2, 0.8, n), rng.uniform(0.05, 0.3, n) * (kind == 2))
        od = c1[:, None] * PSR_TRUTH + c2[:, None] * FG_TRUTH
        rgb = np.clip(np.rint(np.asarray(BG_TRUTH) * 10 ** -od), 1, 255).astype(np.uint8)
        est = StainMatrix(["PSR", "FG"], [unit(PSR_TRUTH + 0.15 * FG_TRUTH),
                                          unit(FG_TRUTH + 0.15 * PSR_TRUTH)])
        c = histo.stain.candidates(est, protocol="psr-fg", pixels=rgb, background=BG_TRUTH)
        e = c["ext-ext"]
        assert angle_deg(e.vectors[0], PSR_TRUTH) < 4.0
        assert angle_deg(e.vectors[1], FG_TRUTH) < 4.0

    def test_extra_appended_and_clash_raises(self, fan):
        _, est, ref = fan
        mine = StainMatrix(["PSR", "Background (picric acid)"], [PSR_TRUTH, unit([0.05, 0.2, 1])])
        c = histo.stain.candidates(est, reference=ref, extra={"mine": mine,
                                                              "dict": {"PSR": PSR_TRUTH,
                                                                       "X": [0, 0.1, 1]}})
        assert list(c)[-2:] == ["mine", "dict"]
        assert c["mine"] == mine
        with pytest.raises(ValueError):
            histo.stain.candidates(est, reference=ref, extra={"ref-ref": mine})

    def test_parallel_combinations_skipped(self):
        ref = histo.stain.reference("psr")
        # calibrated stain 1 ~ parallel to the reference stain 2:
        # "est-ref" cannot be a stain matrix and is skipped
        bad = StainMatrix(["PSR", "Background (picric acid)"], [YELLOW + [0.001, 0, 0], ref.vectors[0]])
        c = histo.stain.candidates(bad, reference=ref)
        assert "est-est" in c and "ref-ref" in c
        assert "est-ref" not in c
        for m in c.values():
            assert angle_deg(m.vectors[0], m.vectors[1]) > 0.5


# --------------------------------------------------------------------------- #
# separation
# --------------------------------------------------------------------------- #
class TestSeparation:
    def test_numbers_without_pixels(self):
        sm = StainMatrix(["PSR", "FG"], [PSR_TRUTH, FG_TRUTH])
        s = histo.stain.separation(sm)
        assert s["angle_deg"] == pytest.approx(angle_deg(PSR_TRUTH, FG_TRUTH))
        assert s["condition_number"] == pytest.approx(np.linalg.cond(sm.vectors))
        assert "leakage" not in s

    def test_numbers_only_no_verdict(self, fan):
        rgb, est, _ = fan
        s = histo.stain.separation(est, rgb, FAN_BG)
        for k in ("angle_deg", "condition_number", "leakage", "residual_fraction",
                  "negative_fraction", "n_pixels", "n_dark"):
            assert k in s, k
        for k, v in s.items():
            assert isinstance(v, (int, float)), (k, v)
        txt = json.dumps(s)
        for w in _JUDGEMENT_WORDS:
            assert w not in txt

    def test_ranges(self, fan):
        rgb, est, _ = fan
        s = histo.stain.separation(est, rgb, FAN_BG)
        assert 0.0 <= s["leakage"] <= 1.0
        assert 0.0 <= s["residual_fraction"] <= 1.0
        assert 0.0 <= s["negative_fraction"] <= 1.0
        assert s["n_dark"] == pytest.approx(0.05 * s["n_pixels"], abs=1)

    def test_true_stains_on_clean_two_stain_data(self):
        rgb, _ = make_slide_rgb((256, 256), seed=2, noise=0.0, nodata_cols=0)
        sm = StainMatrix(["PSR", "FG"], [PSR_TRUTH, FG_TRUTH])
        s = histo.stain.separation(sm, rgb, BG_TRUTH)
        assert s["residual_fraction"] < 0.02
        assert s["negative_fraction"] < 0.05

    def test_overstained_single_fan_fitted_leaks_more(self, fan):
        """The failure mode: the estimator fits both vectors inside one narrow
        fan; the darkest (mid-fan) pixels then get a larger stain-2 share than
        with vectors that enclose the cloud (the protocol reference / truth)."""
        rgb, est, ref = fan
        truth = StainMatrix(list(ref.names[:2]), [PSR_TRUTH, YELLOW])
        assert angle_deg(*est.vectors[:2]) < 25.0          # fitted inside the fan
        assert angle_deg(PSR_TRUTH, YELLOW) > 55.0
        c = histo.stain.candidates(est, protocol="psr", pixels=rgb, background=FAN_BG)
        assert "ref-ref" in c
        s_fit = histo.stain.separation(c["est-est"], rgb, FAN_BG)
        s_ref = histo.stain.separation(c["ref-ref"], rgb, FAN_BG)
        s_true = histo.stain.separation(truth, rgb, FAN_BG)
        assert s_fit["leakage"] > s_ref["leakage"] + 0.05
        assert s_fit["leakage"] > s_true["leakage"] + 0.05
        assert s_fit["condition_number"] > s_ref["condition_number"]
        assert s_fit["negative_fraction"] > s_ref["negative_fraction"]

    def test_green_clipping_also_reproduces(self):
        rgb, _ = overstained_fan(seed=3, green_clip=True)
        ref = histo.stain.reference("psr")
        est = histo.stain.estimate(rgb, background=FAN_BG, reference=ref)
        assert (histo.stain.separation(est, rgb, FAN_BG)["leakage"]
                > histo.stain.separation(ref, rgb, FAN_BG)["leakage"])

    def test_per_pixel_background(self, fan):
        rgb, est, _ = fan
        a = histo.stain.separation(est, rgb, FAN_BG)
        b = histo.stain.separation(est, rgb, np.broadcast_to(np.asarray(FAN_BG, float), rgb.shape))
        assert a == pytest.approx(b)

    def test_open_cocomasld_tile(self):
        name = "open_cocomasld_000103"
        rgb = load_png(name)
        bg = fixture_background(name)
        ref = histo.stain.reference("psr")
        est = histo.stain.estimate(rgb, background=bg, reference=ref)
        c = histo.stain.candidates(est, reference=ref, pixels=rgb, background=bg)
        for m in c.values():
            s = histo.stain.separation(m, rgb, bg)
            assert np.isfinite(s["leakage"]) and s["n_pixels"] > 1000


# --------------------------------------------------------------------------- #
# bootstrap
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def two_slides(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("cand")
    out = {}
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        s = open_slide(write_tanoa_zarr(tmp / f"cand{seed}.ome.zarr", rgb, n_levels=3))
        out[s.slide_id] = s
    return out


@pytest.fixture(scope="module")
def cal2(two_slides):
    a, b = list(two_slides)
    mk = lambda sid, x, y: Region(slide_id=sid, level=0, x=x, y=y, w=128, h=128,  # noqa: E731
                                  source="user", enabled=True)
    regions = RegionSet([mk(a, 100, 100), mk(a, 250, 250), mk(b, 280, 150), mk(b, 96, 288)])
    ref = StainMatrix(list(QUPATH_REFERENCE), list(QUPATH_REFERENCE.values()))
    return calibrate(two_slides, regions, reference=ref, background=BG_TRUTH)


class TestBootstrap:
    def test_structure_and_determinism(self, cal2):
        a = histo.stain.bootstrap(cal2, n=50, seed=1)
        b = histo.stain.bootstrap(cal2, n=50, seed=1)
        assert a == b
        assert set(a) == {"PSR", "FG"}
        for v in a.values():
            assert set(v) >= {"median", "p95", "max", "n_regions", "n_boot"}
            assert v["n_boot"] == 50 and v["n_regions"] == 4
            assert 0 <= v["median"] <= v["p95"] <= v["max"] < 5.0

    def test_dict_input(self, cal2):
        d = json.loads(cal2.to_json())
        assert histo.stain.bootstrap(d, n=30, seed=0) == histo.stain.bootstrap(cal2, n=30, seed=0)

    def test_identical_regions_zero_spread(self, cal2):
        d = json.loads(cal2.to_json())
        d["per_region"] = [d["per_region"][0]] * len(d["per_region"])
        d["stains"] = d["per_region"][0]
        res = histo.stain.bootstrap(d, n=20)
        assert all(v["max"] < 1e-6 for v in res.values())


# --------------------------------------------------------------------------- #
# QC drawings
# --------------------------------------------------------------------------- #
class TestCompareCandidates:
    def test_layout(self, fan):
        _, est, ref = fan
        c = histo.stain.candidates(est, reference=ref)
        crops = [make_slide_rgb((96, 128), seed=k, nodata_cols=0)[0] for k in (1, 2)]
        img = qc.compare_candidates(crops, c, BG_TRUTH, panel_px=64)
        assert img.dtype == np.uint8 and img.ndim == 3 and img.shape[2] == 3
        # 3 columns of 64 px plus gaps, one row per candidate per crop
        assert img.shape[1] >= 3 * 64
        assert img.shape[0] >= 2 * len(c) * 64

    def test_single_crop_labels_and_scale(self):
        sm = StainMatrix(["PSR", "FG"], [PSR_TRUTH, FG_TRUTH])
        crop = make_slide_rgb((64, 64), seed=1, nodata_cols=0)[0]
        img = qc.compare_candidates(crop, {"a": sm, "b": sm}, [BG_TRUTH], labels=["tile"],
                                    um_per_px=0.5, panel_px=48)
        assert img.shape[0] >= 2 * 48

    def test_rows_differ_between_candidates(self, fan):
        _, est, ref = fan
        crop = make_slide_rgb((64, 64), seed=1, nodata_cols=0)[0]
        img = qc.compare_candidates(crop, {"est-est": est, "ref-ref": ref}, BG_TRUTH, panel_px=48)
        h = img.shape[0]
        top, bottom = img[: h // 2], img[h // 2:]
        assert not np.array_equal(top[:, -48:], bottom[:, -48:])

    def test_vector_plots_to_the_right_of_each_row(self, fan):
        _, est, ref = fan
        crop = make_slide_rgb((64, 64), seed=1, nodata_cols=0)[0]
        cands = {"est-est": est, "ref-ref": ref}
        plain = qc.compare_candidates(crop, cands, BG_TRUTH, panel_px=48, show_vectors=False)
        with_v = qc.compare_candidates(crop, cands, BG_TRUTH, panel_px=48)
        # default: three OD-plane plots (each about one panel wide) added on the right
        assert with_v.shape[1] >= plain.shape[1] + 3 * 48
        assert with_v.shape[0] == plain.shape[0]
        # the vector column differs between the two candidates (different vectors)
        h = with_v.shape[0]
        right = with_v[:, plain.shape[1]:]
        assert not np.array_equal(right[: h // 2], right[h // 2: h // 2 * 2])

    def test_bad_inputs(self):
        sm = StainMatrix(["PSR", "FG"], [PSR_TRUTH, FG_TRUTH])
        crop = np.zeros((8, 8, 3), np.uint8) + 200
        with pytest.raises(ValueError):
            qc.compare_candidates(crop, {}, BG_TRUTH)
        with pytest.raises(ValueError):
            qc.compare_candidates([crop, crop], {"a": sm}, BG_TRUTH, labels=["only one"])


class TestCandidateVectorPlots:
    def test_one_row_per_candidate(self, fan):
        rgb, est, ref = fan
        c = {"est-est": est, "ref-ref": ref}
        one = qc.vector_plots(rgb, est, FAN_BG, size_in=(6, 2), dpi=50)
        img = qc.candidate_vector_plots(rgb, c, FAN_BG, size_in=(6, 2), dpi=50)
        assert img.shape[1] == one.shape[1]
        assert img.shape[0] > 2 * one.shape[0]


class TestSeparationBoxplot:
    def test_image_4x4(self):
        img = qc.separation_boxplot({"est-est": [0.4, 0.5, 0.45], "ref-ref": [0.1, 0.2, 0.15]},
                                    ylabel="leakage", dpi=50)
        assert img.shape == (200, 200, 3) and img.dtype == np.uint8


# --------------------------------------------------------------------------- #
# report + CLI
# --------------------------------------------------------------------------- #
def _histo(*args):
    return subprocess.run([sys.executable, "-m", "pyHisto.main", *map(str, args)],
                          capture_output=True, text=True, timeout=600)


class TestReportCandidates:
    def test_report_writes_candidates_bundle(self, cal2, two_slides, tmp_path):
        qc.report(cal2, two_slides, tmp_path, candidates=True)
        d = tmp_path / "candidates"
        assert (d / "candidates.json").is_file()
        info = json.loads((d / "candidates.json").read_text())
        names = list(info["candidates"])
        assert names[0] == "est-est" and "ref-ref" in names
        for name in names:
            sm = StainMatrix.from_json(d / f"stain_map_{name}.json")
            assert sm.names[:2] == ("PSR", "FG")
            sep = info["candidates"][name]["separation"]
            assert {"angle_deg", "condition_number", "leakage"} <= set(sep)
        assert "bootstrap" in info
        compares = sorted(f.name for f in d.glob("compare_*.png"))
        assert compares
        # region index only: slide ids (possibly specimen IDs) stay out of file names
        import re
        assert all(re.fullmatch(r"compare_\d{3}\.png", f) for f in compares), compares
        assert all(sid not in " ".join(compares) for sid in two_slides)
        assert set(info["compare_regions"]) == {int(f[8:11]) for f in compares}
        assert (d / "candidate_vectors.png").is_file()
        assert (d / "leakage_by_region.png").is_file()
        html = (tmp_path / "report.html").read_text()
        assert "<h2>Candidates</h2>" in html
        assert "candidates/candidates.json" in html
        txt = (d / "candidates.json").read_text()
        for w in ("PASS", "FAIL", "WARN", "verdict", "outlier"):
            assert w not in txt and w not in html

    def test_report_without_candidates_unchanged(self, cal2, two_slides, tmp_path):
        qc.report(cal2, two_slides, tmp_path)
        assert not (tmp_path / "candidates").exists()
        assert "<h2>Candidates</h2>" not in (tmp_path / "report.html").read_text()


@pytest.fixture(scope="module")
def stores(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("candcli")
    paths = []
    for seed in (1, 2):
        rgb, _ = make_slide_rgb((512, 512), seed=seed)
        paths.append(write_tanoa_zarr(tmp / f"cli{seed}.ome.zarr", rgb, n_levels=3))
    return paths


class TestCli:
    def test_calibrate_candidates_then_select(self, stores, tmp_path):
        out = tmp_path / "cal"
        res = _histo("calibrate", *stores, "--n-per-slide", 2, "--size", 128, "--seed", 0,
                     "--sampling", "random", "--out", out, "--candidates")
        assert res.returncode == 0, res.stderr
        assert (out / "candidates" / "candidates.json").is_file()
        assert "candidates" in res.stdout
        before = json.loads((out / "calibration.json").read_text())

        res = _histo("select-stains", out / "calibration.json", "ref-ref",
                     "--note", "encloses the cloud in the vector plots")
        assert res.returncode == 0, res.stderr
        after = json.loads((out / "calibration.json").read_text())
        ref = StainMatrix.from_json(out / "candidates" / "stain_map_ref-ref.json")
        np.testing.assert_allclose(StainMatrix.from_dict(after["stains"]).vectors, ref.vectors)
        assert after["estimated_stains"] == before["stains"]
        sel = after["params"]["selection"]
        assert sel["name"] == "ref-ref" and sel["from"] == "candidates"
        assert sel["note"] == "encloses the cloud in the vector plots"
        # stain_map.json follows the selection
        np.testing.assert_allclose(StainMatrix.from_json(out / "stain_map.json").vectors, ref.vectors)
        # everything else is kept
        for k in ("per_region", "variance", "regions", "pooled"):
            assert after[k] == before[k]

    def test_reselect_keeps_first_estimate(self, stores, tmp_path):
        out = tmp_path / "cal"
        assert _histo("calibrate", *stores, "--n-per-slide", 2, "--size", 128, "--sampling",
                      "random", "--out", out, "--candidates").returncode == 0
        est = json.loads((out / "calibration.json").read_text())["stains"]
        from pyHisto.main import main
        assert main(["select-stains", str(out / "calibration.json"), "ref-ref"]) == 0
        assert main(["select-stains", str(out / "calibration.json"), "est-est"]) == 0
        after = json.loads((out / "calibration.json").read_text())
        assert after["estimated_stains"] == est
        assert after["params"]["selection"]["name"] == "est-est"
        assert after["params"]["selection"]["note"] is None

    def test_unknown_name_lists_available(self, stores, tmp_path):
        out = tmp_path / "cal"
        assert _histo("calibrate", *stores, "--n-per-slide", 2, "--size", 128, "--sampling",
                      "random", "--out", out, "--candidates").returncode == 0
        res = _histo("select-stains", out / "calibration.json", "nope")
        assert res.returncode != 0
        assert "ref-ref" in res.stderr

    def test_python_select_stains(self, cal2, two_slides, tmp_path):
        qc.report(cal2, two_slides, tmp_path, candidates=True)
        d = histo.stain.select_stains(tmp_path / "calibration.json", "ref-ref", note="n")
        assert d["params"]["selection"]["name"] == "ref-ref"
        assert d["params"]["selection"]["file"] == "candidates/stain_map_ref-ref.json"
        assert json.loads((tmp_path / "calibration.json").read_text()) == d
