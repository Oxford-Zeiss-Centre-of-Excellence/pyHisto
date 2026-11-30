"""
Spec item 4: ``pyHisto.stain.propose_regions`` / ``RegionSet`` / ``Region``.

Stratified random fixed-size boxes inside tissue across several slides,
deterministic per seed, never on no-data; RegionSet is the JSON file the
future review web app edits.
"""
import json
import warnings

import numpy as np
import pytest

from pyHisto.slide import open_slide
from pyHisto.stain import Region, RegionSet, propose_regions

from .conftest import make_slide_rgb, write_tanoa_zarr

SIZE = 64


@pytest.fixture
def two_slides(tmp_path):
    """Two 512x512 tanoa stores with a 320x320 tissue square + no-data strip.

    Returns ({slide_id: Slide}, {slide_id: (rgb, tissue_mask)}).
    """
    slides, truth = {}, {}
    for k in range(2):
        rgb, tissue = make_slide_rgb((512, 512), seed=10 + k)
        s = open_slide(write_tanoa_zarr(tmp_path / f"s{k}.ome.zarr", rgb, n_levels=3))
        slides[s.slide_id] = s
        truth[s.slide_id] = (rgb, tissue)
    return slides, truth


@pytest.fixture
def sparse_slide(tmp_path):
    """A slide with only a small 80x80 tissue island (room for ~1 box of 64)."""
    rgb, tissue = make_slide_rgb((512, 512), seed=20, tissue_boxes=(("mix", (200, 200, 280, 280)),))
    s = open_slide(write_tanoa_zarr(tmp_path / "sparse.ome.zarr", rgb, n_levels=3))
    return s, rgb, tissue


def _fields(r):
    return (r.slide_id, r.level, r.x, r.y, r.w, r.h, r.source, r.enabled)


def _check_box(r, rgb, tissue, *, min_frac):
    level_shape = rgb.shape[:2]
    assert 0 <= r.x and 0 <= r.y
    assert r.x + r.w <= level_shape[1] and r.y + r.h <= level_shape[0]
    box_rgb = rgb[r.y:r.y + r.h, r.x:r.x + r.w]
    assert not (box_rgb == 0).all(axis=-1).any(), "region touches no-data"
    frac = tissue[r.y:r.y + r.h, r.x:r.x + r.w].mean()
    # tissue mask is computed at a coarse level -> allow a small boundary slack
    assert frac >= min_frac - 0.1, f"tissue fraction {frac:.2f}"


class TestRegionDataclasses:
    def test_region_fields(self):
        r = Region(slide_id="a.ome.zarr", level=1, x=10, y=20, w=64, h=64, source="user", enabled=True)
        assert (r.slide_id, r.level, r.x, r.y, r.w, r.h, r.source, r.enabled) == (
            "a.ome.zarr", 1, 10, 20, 64, 64, "user", True)

    def test_regionset_json_round_trip(self, tmp_path):
        rs = RegionSet([
            Region(slide_id="a", level=0, x=1, y=2, w=3, h=4, source="auto", enabled=True),
            Region(slide_id="b", level=1, x=5, y=6, w=7, h=8, source="user", enabled=False),
        ])
        text = rs.to_json()
        assert isinstance(json.loads(text), (dict, list))
        back = RegionSet.from_json(text)
        assert [_fields(r) for r in back] == [_fields(r) for r in rs]
        p = tmp_path / "regions.json"
        p.write_text(text)
        assert RegionSet.from_json(p).to_json() == text
        assert RegionSet.from_json(str(p)).to_json() == text

    def test_enabled_filter(self):
        rs = RegionSet([
            Region(slide_id="a", level=0, x=0, y=0, w=8, h=8, source="auto", enabled=True),
            Region(slide_id="a", level=0, x=8, y=0, w=8, h=8, source="auto", enabled=False),
            Region(slide_id="b", level=0, x=0, y=8, w=8, h=8, source="user", enabled=True),
        ])
        en = list(rs.enabled())
        assert len(rs) == 3 and len(en) == 2
        assert all(r.enabled for r in en)

    def test_json_mentions_every_field(self):
        rs = RegionSet([Region(slide_id="a", level=2, x=3, y=4, w=5, h=6, source="user", enabled=False)])
        text = rs.to_json()
        for key in ("slide_id", "level", "x", "y", "w", "h", "source", "enabled"):
            assert f'"{key}"' in text


class TestProposeRegions:
    def test_count_size_and_fields(self, two_slides):
        slides, _ = two_slides
        rs = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=0)
        assert isinstance(rs, RegionSet)
        assert len(rs) == 8
        for r in rs:
            assert (r.w, r.h) == (SIZE, SIZE)
            assert r.level == 0 and r.source == "auto" and r.enabled is True

    def test_spread_across_slides(self, two_slides):
        slides, _ = two_slides
        rs = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=0)
        counts = {sid: sum(r.slide_id == sid for r in rs) for sid in slides}
        assert counts == {sid: 4 for sid in slides}

    def test_boxes_inside_tissue_and_not_on_nodata(self, two_slides):
        slides, truth = two_slides
        rs = propose_regions(slides, n_per_slide=6, size_px=SIZE, seed=1, min_tissue_frac=0.5)
        for r in rs:
            rgb, tissue = truth[r.slide_id]
            _check_box(r, rgb, tissue, min_frac=0.5)

    def test_high_min_tissue_frac_respected(self, two_slides):
        slides, truth = two_slides
        rs = propose_regions(slides, n_per_slide=5, size_px=SIZE, seed=2, min_tissue_frac=0.95)
        for r in rs:
            rgb, tissue = truth[r.slide_id]
            _check_box(r, rgb, tissue, min_frac=0.95)

    def test_deterministic_for_seed(self, two_slides):
        slides, _ = two_slides
        a = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=7)
        b = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=7)
        assert a.to_json() == b.to_json()

    def test_different_seed_gives_different_boxes(self, two_slides):
        slides, _ = two_slides
        a = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=7)
        b = propose_regions(slides, n_per_slide=4, size_px=SIZE, seed=8)
        assert [(r.slide_id, r.x, r.y) for r in a] != [(r.slide_id, r.x, r.y) for r in b]

    def test_level1_coordinates(self, two_slides):
        slides, truth = two_slides
        rs = propose_regions(slides, n_per_slide=3, size_px=32, level=1, seed=3)
        assert len(rs) == 6
        for r in rs:
            assert r.level == 1 and (r.w, r.h) == (32, 32)
            rgb, tissue = truth[r.slide_id]
            _check_box(r, rgb[::2, ::2], tissue[::2, ::2], min_frac=0.5)

    def test_explicit_tissue_level(self, two_slides):
        slides, truth = two_slides
        rs = propose_regions(slides, n_per_slide=3, size_px=SIZE, seed=4, tissue_level=2)
        for r in rs:
            rgb, tissue = truth[r.slide_id]
            _check_box(r, rgb, tissue, min_frac=0.5)

    def test_list_of_slides_uses_slide_id(self, two_slides):
        slides, _ = two_slides
        rs = propose_regions(list(slides.values()), n_per_slide=2, size_px=SIZE, seed=0)
        assert {r.slide_id for r in rs} == set(slides)

    def test_sparse_slide_gets_fewer_with_warning(self, two_slides, sparse_slide):
        slides, truth = two_slides
        sparse, rgb, tissue = sparse_slide
        all_slides = dict(slides)
        all_slides[sparse.slide_id] = sparse
        with pytest.warns(UserWarning):
            rs = propose_regions(all_slides, n_per_slide=4, size_px=SIZE, seed=0, min_tissue_frac=0.9)
        n_sparse = sum(r.slide_id == sparse.slide_id for r in rs)
        assert n_sparse < 4
        for sid in slides:
            assert sum(r.slide_id == sid for r in rs) == 4
        for r in rs:
            if r.slide_id == sparse.slide_id:
                _check_box(r, rgb, tissue, min_frac=0.9)

    def test_no_warning_when_enough_tissue(self, two_slides):
        slides, _ = two_slides
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            propose_regions(slides, n_per_slide=3, size_px=SIZE, seed=0)

    def test_boxes_on_same_slide_do_not_overlap(self, two_slides):
        # "enough tissue" is a capacity notion: boxes are distinct samples.
        slides, _ = two_slides
        rs = list(propose_regions(slides, n_per_slide=6, size_px=SIZE, seed=6))
        for i, a in enumerate(rs):
            for b in rs[i + 1:]:
                if a.slide_id != b.slide_id:
                    continue
                overlap = (a.x < b.x + b.w and b.x < a.x + a.w and a.y < b.y + b.h and b.y < a.y + a.h)
                assert not overlap, (a, b)

    def test_regions_do_not_cover_only_one_corner(self, two_slides):
        # "stratified": with 6 boxes per slide in a 320x320 tissue square the
        # box centres should not all fall in one quadrant of the tissue.
        slides, _ = two_slides
        rs = propose_regions(slides, n_per_slide=6, size_px=SIZE, seed=5)
        for sid in slides:
            cx = [r.x + r.w / 2 for r in rs if r.slide_id == sid]
            cy = [r.y + r.h / 2 for r in rs if r.slide_id == sid]
            quadrants = {(x >= 256, y >= 256) for x, y in zip(cx, cy)}
            assert len(quadrants) >= 2
