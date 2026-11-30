"""Spec 8b: `import pyHisto as histo` exposes the public API at the top level, and stays light."""
import subprocess
import sys


def test_top_level_names():
    import pyHisto as histo

    for name in ("open_slide", "Slide", "StainMatrix", "stain"):
        assert hasattr(histo, name), name
    for name in ("estimate", "propose_regions", "RegionSet", "Region", "calibrate",
                 "Calibration", "qc", "available_methods", "angle_deg"):
        assert hasattr(histo.stain, name), name
    assert histo.StainMatrix is histo.stain.StainMatrix


def test_import_is_light():
    code = "import sys, pyHisto; assert 'histomicstk' not in sys.modules, 'histomicstk imported'"
    subprocess.run([sys.executable, "-c", code], check=True)
