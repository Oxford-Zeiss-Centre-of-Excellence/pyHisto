"""Generate the golden stain-estimation fixtures in this directory.

Three kinds of fixture are produced, each as a plain 8-bit RGB PNG:

* synthetic two-stain Beer-Lambert mixtures with a known ground truth
  (``<name>.png`` + ``<name>.truth.json``), deterministic for a fixed seed;
* tiny hand-computable inputs used to pin the index-rounding / stable-sort rule;
* open-data PSR tiles (``open_cocomasld_<id>.jpg`` + expert collagen mask
  ``open_cocomasld_<id>_mask.png``), copied UNMODIFIED from the CoCoMASLD
  collagen-segmentation tile set (Wojciechowska M., Zenodo,
  doi:10.5281/zenodo.20929332, CC BY 4.0; see CREDITS.md).  Pass
  ``--cocomasld DIR`` pointing at the extracted
  ``collagen_segmentation_tiles_cocomasld_v1`` folder (only the tiles listed in
  ``OPEN_TILES`` are needed).  The explicit background is the per-channel mode
  of the tile (ties -> higher), as QuPath's GUI.

Only synthetic data and open data live here: no in-house slide is used.

With ``--qupath`` every fixture is then run through real QuPath (0.7.0) using
``tools/qupath/estimate_stains.groovy`` in ``raw`` mode with an explicit
background, and the result is stored as ``<name>.qupath.json`` (plus
``<name>.qupath-smooth.json`` for the smooth/mode run and
``<name>.qupath-rawmode.json`` for the raw/mode run of the PSR/FG case), and
``commons_math3_eigen.json`` (QuPath's eigen solver on seeded 3x3 covariances).

Usage (from the pyHisto repo root)::

    python tests/fixtures/stain/make_fixtures.py \
        [--cocomasld DIR] [--qupath /path/to/QuPath/bin/QuPath]

The generated files are committed; regenerate only deliberately.
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
GROOVY = REPO / "tools" / "qupath" / "estimate_stains.groovy"

PSR = (0.2007, 0.8530, 0.4817)
FG = (0.8991, 0.2497, 0.3596)
BG_PSR_FG = (245, 243, 248)

# Hematoxylin / eosin defaults (QuPath "H&E default"), used as a second,
# differently-oriented stain pair.
HEMA = (0.651, 0.701, 0.290)
EOSIN = (0.216, 0.801, 0.558)


def _unit(v):
    v = np.asarray(v, dtype=np.float64)
    return v / np.linalg.norm(v)


def _render(od, bg, noise, rng):
    """OD (H,W,3) -> uint8 RGB via Beer-Lambert with additive Gaussian noise."""
    bg = np.asarray(bg, dtype=np.float64)
    rgb = bg * np.power(10.0, -od)
    if noise:
        rgb = rgb + rng.normal(0.0, noise, rgb.shape)
    return np.clip(np.rint(rgb), 0, 255).astype(np.uint8)


def synth_two_stain(s1, s2, bg, *, seed, size=256, block=8, bg_rows=32,
                    noise=0.6, pure_frac=0.03):
    """Blocky two-stain mixture with a background strip on top.

    Concentrations are piecewise constant on ``block``x``block`` tiles (so the
    3x3 smoothing used by QuPath's GUI path preserves tile interiors).
    A small fraction of tiles is pure stain 1 / pure stain 2; the rest are
    mixtures.  Pure-tile fraction ~ 2x the 1 % ignore percentile so the
    selected percentile pixel lands inside the pure cluster.
    """
    rng = np.random.default_rng(seed)
    s1, s2 = _unit(s1), _unit(s2)
    nb = size // block
    kind = rng.random((nb, nb))
    c1 = rng.uniform(0.15, 0.45, (nb, nb))
    c2 = rng.uniform(0.15, 0.45, (nb, nb))
    pure1 = kind < pure_frac
    pure2 = (kind >= pure_frac) & (kind < 2 * pure_frac)
    c1[pure1] = rng.uniform(0.55, 0.85, pure1.sum())
    c2[pure1] = 0.0
    c2[pure2] = rng.uniform(0.55, 0.85, pure2.sum())
    c1[pure2] = 0.0
    c1 = np.kron(c1, np.ones((block, block)))
    c2 = np.kron(c2, np.ones((block, block)))
    od = c1[..., None] * s1 + c2[..., None] * s2
    od[:bg_rows] = 0.0
    return _render(od, bg, noise, rng)


def synth_phi_wrap(s1, s2, bg, *, seed, size=128, noise=0.4):
    """Constant total concentration, mixing fraction sweeps 0..1.

    Variance ACROSS the stain cone dominates the radial (intensity) variance,
    so the first eigenvector e1 lies across the cone and e2 along the mean OD
    direction.  phi = atan2(OD.e1, OD.e2) then sits near 0 when e2 points
    along +mean but near +-pi (and wraps) when the solver returns -e2 — the
    eigenvector-sign caveat in qupath-reference.md.  No background strip.
    """
    rng = np.random.default_rng(seed)
    s1, s2 = _unit(s1), _unit(s2)
    t = np.linspace(0.0, 1.0, size)[None, :].repeat(size, axis=0)
    total = 0.75 + rng.uniform(-0.02, 0.02, (size, size))
    od = (total * (1 - t))[..., None] * s1 + (total * t)[..., None] * s2
    return _render(od, bg, noise, rng)


def tiny_wrap():
    """50x1 image: a noise-free mixture sweep from pure PSR to pure FG.

    Pixel i has OD = 0.6*((49-i)/49 * PSR + i/49 * FG) (before 8-bit rounding).
    Constant magnitude => the across-cone variance dominates, e2 lies along the
    mean OD and QuPath's commons-math3 eigen solver returns it pointing to -mean,
    so phi wraps at +-pi and QuPath selects two near-50/50 mixture pixels
    (the eigenvector-sign caveat).  The golden QuPath output pins that.
    """
    s1, s2 = _unit(PSR), _unit(FG)
    t = np.arange(50) / 49.0
    od = 0.6 * ((1 - t)[:, None] * s1 + t[:, None] * s2)
    return _render(od[None], (240, 240, 240), 0.0, None)


def tiny_rounding():
    """50x1 image for the stable-sort / percentile-index rounding rule.

    Pixel i has OD = m_i * ((1-t_i) * PSR + t_i * FG) with t_i = 0.1 + 0.8*i/49
    (monotone mixing, so phi order == pixel order up to direction) and
    m_i = 0.35 (even i) / 0.9 (odd i): radial variance dominates, so e1 is along
    the mean OD, OD.e1 never changes sign and phi cannot wrap.
    With the default ignore_percentage=1 and n=50 valid pixels the QuPath rule
    picks sorted positions int(0.01*50+.5)=1 and min(49, int(0.99*50+.5))=49;
    naive int(alpha*n)=0 or banker's round(0.5)=0 would pick position 0.
    """
    s1, s2 = _unit(PSR), _unit(FG)
    i = np.arange(50)
    t = 0.1 + 0.8 * i / 49.0
    m = np.where(i % 2 == 0, 0.35, 0.9)
    od = m[:, None] * ((1 - t)[:, None] * s1 + t[:, None] * s2)
    return _render(od[None], (240, 240, 240), 0.0, None)


SYNTHETIC = {
    # name: (builder, truth dict, background)
    "synth_psr_fg": (lambda: synth_two_stain(PSR, FG, BG_PSR_FG, seed=1),
                     {"PSR": PSR, "FG": FG}, BG_PSR_FG),
    "synth_he": (lambda: synth_two_stain(HEMA, EOSIN, (238, 236, 242), seed=2),
                 {"PSR": EOSIN, "FG": HEMA}, (238, 236, 242)),
    "synth_phi_wrap": (lambda: synth_phi_wrap(PSR, FG, BG_PSR_FG, seed=3),
                       {"PSR": PSR, "FG": FG}, BG_PSR_FG),
}


def write_png(path, rgb):
    Image.fromarray(rgb, mode="RGB").save(path, optimize=True)


def make_synthetic():
    for name, (builder, truth, bg) in SYNTHETIC.items():
        write_png(HERE / f"{name}.png", builder())
        t = {k: [round(float(x), 6) for x in _unit(v)] for k, v in truth.items()}
        t["background"] = list(bg)
        (HERE / f"{name}.truth.json").write_text(json.dumps(t, indent=1) + "\n")
    for name, builder in (("tiny_rounding", tiny_rounding), ("tiny_wrap", tiny_wrap)):
        write_png(HERE / f"{name}.png", builder())
        (HERE / f"{name}.meta.json").write_text(json.dumps(
            {"background": [240, 240, 240], "ignore_percentage": 1.0}, indent=1) + "\n")


# Open-data tiles (512x512 JPEG + binary PNG mask), chosen for a mix of
# PSR-stained collagen and glass background (expert collagen fraction ~15-17 %): a dense
# fibrous band, fine pericellular fibres and a vessel wall.
OPEN_TILES = ("000103", "000386", "000487")
OPEN_SOURCE = {
    "dataset": "Decoding Fibrosis: Histology Test Data, Collagen Segmentation "
               "Annotations, and CDP Clustering Tile Pool",
    "author": "Wojciechowska, Marta",
    "doi": "10.5281/zenodo.20929332",
    "zenodo_record": "https://zenodo.org/records/20929332",
    "licence": "CC BY 4.0",
    "archive": "collagen_segmentation_tiles_cocomasld_v1.zip",
    "modified": False,
}


def _mode_rgb(rgb):
    """Per-channel mode, ties -> higher value (QuPath GUI)."""
    px = rgb.reshape(-1, 3)
    return [int(255 - np.bincount(255 - px[:, c], minlength=256).argmax()) for c in range(3)]


def make_open(src_dir):
    """Copy the OPEN_TILES byte-for-byte and write their .meta.json.

    The recorded SHA-256 sums equal those in the archive's ``manifest.csv``.
    """
    import hashlib
    import shutil

    src_dir = Path(src_dir)
    for tid in OPEN_TILES:
        name = f"open_cocomasld_{tid}"
        img_src = f"collagen_segmentation_tiles_cocomasld_v1/images/collagen_tile_{tid}.jpg"
        mask_src = f"collagen_segmentation_tiles_cocomasld_v1/masks/collagen_tile_{tid}.png"
        shutil.copyfile(src_dir / "images" / f"collagen_tile_{tid}.jpg", HERE / f"{name}.jpg")
        shutil.copyfile(src_dir / "masks" / f"collagen_tile_{tid}.png", HERE / f"{name}_mask.png")
        rgb = np.asarray(Image.open(HERE / f"{name}.jpg").convert("RGB"))
        mask = np.asarray(Image.open(HERE / f"{name}_mask.png")) > 0
        meta = dict(OPEN_SOURCE, image_in_zip=img_src, mask_in_zip=mask_src,
                    image_sha256=hashlib.sha256((HERE / f"{name}.jpg").read_bytes()).hexdigest(),
                    mask_sha256=hashlib.sha256((HERE / f"{name}_mask.png").read_bytes()).hexdigest(),
                    w=rgb.shape[1], h=rgb.shape[0],
                    collagen_fraction=round(float(mask.mean()), 4),
                    background=_mode_rgb(rgb),
                    background_source="per-channel mode of the tile (ties -> higher)")
        (HERE / f"{name}.meta.json").write_text(json.dumps(meta, indent=1) + "\n")


def _stain_inputs():
    """Images QuPath is run on: every *.png / *.jpg except the masks."""
    files = sorted(HERE.glob("*.png")) + sorted(HERE.glob("*.jpg"))
    return [f for f in files if not f.stem.endswith("_mask")]


def run_qupath(qupath, png, out_json, background, smooth=False):
    w, h = Image.open(png).size
    bg = "mode" if background is None else ",".join(str(int(v)) for v in background)
    cmd = [str(qupath), "script", "-i", str(png),
           "-a", str(out_json), "-a", f"0,0,{w},{h}",
           "-a", "smooth" if smooth else "raw", "-a", bg, str(GROOVY)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)


def make_eigen_table(qupath, n=100, seed=0):
    """commons-math3 eigen decomposition of seeded random 3x3 covariances.

    QuPath's percentile pick is asymmetric (sorted positions int(a*n+.5) and
    min(n-1, int((1-a)*n+.5))) and phi can wrap at +-pi, so the eigenvector
    SIGNS change the selected pixels.  This table lets a port check its
    eigen solver against QuPath's exactly.
    """
    import tempfile

    rng = np.random.default_rng(seed)
    mats = []
    for _ in range(n):
        a = rng.normal(size=(3, 3)) * rng.uniform(0.01, 0.3)
        mats.append((a @ a.T).tolist())
    with tempfile.TemporaryDirectory() as td:
        mpath = Path(td) / "matrices.json"
        mpath.write_text(json.dumps(mats))
        out = HERE / "commons_math3_eigen.json"
        subprocess.run([str(qupath), "script", "-a", str(mpath), "-a", str(out),
                        str(HERE / "commons_math3_eigen.groovy")],
                       check=True, capture_output=True, text=True)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--cocomasld", type=Path,
                   help="extracted collagen_segmentation_tiles_cocomasld_v1 folder")
    p.add_argument("--qupath", type=Path)
    a = p.parse_args(argv)
    make_synthetic()
    if a.cocomasld:
        make_open(a.cocomasld)
    if a.qupath:
        for png in _stain_inputs():
            name = png.stem
            truth = HERE / f"{name}.truth.json"
            meta = HERE / f"{name}.meta.json"
            bg = None
            if truth.exists():
                bg = json.loads(truth.read_text())["background"]
            elif meta.exists() and "background" in json.loads(meta.read_text()):
                bg = json.loads(meta.read_text())["background"]
            if bg is None:
                raise SystemExit(f"{name}: no explicit background recorded")
            run_qupath(a.qupath, png, HERE / f"{name}.qupath.json", bg)
        run_qupath(a.qupath, HERE / "synth_psr_fg.png",
                   HERE / "synth_psr_fg.qupath-smooth.json", None, smooth=True)
        run_qupath(a.qupath, HERE / "synth_psr_fg.png",
                   HERE / "synth_psr_fg.qupath-rawmode.json", None, smooth=False)
        make_eigen_table(a.qupath)


if __name__ == "__main__":
    main()
