"""
Test reading CZI files using pyHisto.io module (legacy reader).

No CZI is shipped with the tests: set ``PYHISTO_TEST_CZI`` to a local
multi-scene RGB CZI to run them; otherwise they are skipped.
"""
import os

import pytest
import numpy as np
from pathlib import Path
from pyHisto import io


class TestCZIRead:
    """Test class for CZI file reading functionality"""

    @pytest.fixture
    def test_czi_path(self):
        """Fixture providing the path to the test CZI file"""
        return Path(os.environ.get("PYHISTO_TEST_CZI", "PYHISTO_TEST_CZI-not-set.czi"))

    def test_czi_file_exists(self, test_czi_path):
        """Test that the CZI file exists"""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")
        assert test_czi_path.exists(), f"Test file not found at {test_czi_path}"

    def test_czi_read_all_channels(self, test_czi_path):
        """Test reading CZI file with all channels (channel=-1)"""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")

        # Read all channels
        image_data = io.czi_read(str(test_czi_path), channel=-1, scene=0)

        # Assertions
        assert image_data is not None, "Image data should not be None"
        assert isinstance(image_data, np.ndarray), "Image data should be a numpy array"
        assert image_data.dtype == np.uint16, "Image data should be uint16"
        assert len(image_data.shape) == 3, "Image should be 3D (X, Y, C)"
        assert image_data.shape[0] > 0, "Width should be greater than 0"
        assert image_data.shape[1] > 0, "Height should be greater than 0"
        assert image_data.shape[2] > 0, "Number of channels should be greater than 0"

        print(f"\nImage successfully read:")
        print(f"  Shape: {image_data.shape} (X, Y, C)")
        print(f"  Data type: {image_data.dtype}")
        print(f"  Min value: {image_data.min()}")
        print(f"  Max value: {image_data.max()}")
        print(f"  Mean value: {image_data.mean():.2f}")

    def test_czi_read_single_channel(self, test_czi_path):
        """Test reading CZI file with a single channel (channel=0)"""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")

        # Read first channel only
        image_data = io.czi_read(str(test_czi_path), channel=0, scene=0)

        # Assertions
        assert image_data is not None, "Image data should not be None"
        assert isinstance(image_data, np.ndarray), "Image data should be a numpy array"
        assert image_data.dtype == np.uint16, "Image data should be uint16"
        assert len(image_data.shape) == 3, "Image should be 3D (X, Y, 1)"
        assert image_data.shape[2] == 1, "Should have exactly 1 channel"

        print(f"\nSingle channel image successfully read:")
        print(f"  Shape: {image_data.shape} (X, Y, C)")
        print(f"  Data type: {image_data.dtype}")

    @pytest.mark.parametrize("parallel_mode", ["thread", "process"])
    def test_czi_parallel_subset(self, test_czi_path, parallel_mode):
        """Ensure threaded and multiprocess tile loading both succeed."""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")

        image_data = io.czi_read(
            str(test_czi_path),
            channel=-1,
            scene=0,
            parallel=True,
            n_workers=2,
            batch_size=2,
            parallel_mode=parallel_mode,
            max_tiles=4
        )

        assert image_data is not None
        assert image_data.dtype == np.uint16
        assert image_data.ndim == 3
        assert image_data.shape[0] > 0 and image_data.shape[1] > 0
        assert image_data.shape[2] > 0
        assert np.any(image_data), "Parallel-loaded tiles should contain signal"

    def test_get_physical_pixel_size(self, test_czi_path):
        """Test getting physical pixel size from CZI file"""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")

        # Get physical pixel sizes
        pixel_sizes = io.get_czi_physical_pixel_size(str(test_czi_path))

        # Assertions
        assert pixel_sizes is not None, "Pixel sizes should not be None"
        print(f"\nPhysical pixel sizes:")
        print(f"  X: {pixel_sizes.X}")
        print(f"  Y: {pixel_sizes.Y}")
        print(f"  Z: {pixel_sizes.Z}")

    def test_czi_read_invalid_scene(self, test_czi_path):
        """Test reading CZI file with invalid scene number"""
        if not test_czi_path.exists():
            pytest.skip(f"Test file not found at {test_czi_path}")

        # Try to read with an invalid scene number (999)
        # Should raise either AssertionError or IndexError depending on where validation happens
        with pytest.raises((AssertionError, IndexError)):
            io.czi_read(str(test_czi_path), channel=-1, scene=999)


if __name__ == "__main__":
    # Allow running this test file directly
    pytest.main([__file__, "-v"])
