"""
Unit tests for spatial tile ordering used by pyHisto.io.czi_read.

These are pure-function tests: no CZI file or image data is needed.
"""
from pyHisto.io import sort_tile_items_spatially


def _bbox(x, y, w=100, h=100):
    return {"x": x, "y": y, "w": w, "h": h}


class TestSortTileItemsSpatially:
    def test_sorts_by_row_then_column(self):
        # Scrambled 2x2 grid of tiles
        tile_items = [
            (3, _bbox(x=100, y=100)),  # row 1, col 1
            (0, _bbox(x=0, y=0)),      # row 0, col 0
            (2, _bbox(x=0, y=100)),    # row 1, col 0
            (1, _bbox(x=100, y=0)),    # row 0, col 1
        ]

        sorted_items = sort_tile_items_spatially(tile_items)

        assert [idx for idx, _ in sorted_items] == [0, 1, 2, 3]

    def test_stable_for_ties_on_same_row(self):
        # Same y, x already ascending: order among ties should be preserved
        tile_items = [
            (0, _bbox(x=0, y=0)),
            (1, _bbox(x=50, y=0)),
            (2, _bbox(x=100, y=0)),
        ]

        sorted_items = sort_tile_items_spatially(tile_items)

        assert [idx for idx, _ in sorted_items] == [0, 1, 2]

    def test_does_not_mutate_input_order(self):
        tile_items = [
            (1, _bbox(x=100, y=0)),
            (0, _bbox(x=0, y=0)),
        ]
        original = list(tile_items)

        sort_tile_items_spatially(tile_items)

        assert tile_items == original

    def test_empty_input_returns_empty_list(self):
        assert sort_tile_items_spatially([]) == []

    def test_single_item_returns_single_item(self):
        item = (0, _bbox(x=0, y=0))
        assert sort_tile_items_spatially([item]) == [item]
