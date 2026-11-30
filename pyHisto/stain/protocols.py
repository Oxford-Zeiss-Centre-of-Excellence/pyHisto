"""Built-in named stain protocols.

A protocol is a named *reference* :class:`StainMatrix` (two named stains +
``Residual`` = normalise(cross)).  The reference is used ONLY to name and order
the two estimated stain vectors (QuPath EstimateStainVectors step 7, see
``.kaizen/qupath-reference.md``); the estimated vector values always come from
the slide.  So reference vectors need only point roughly the right way.

Sources of the reference vectors (unit RGB optical density after normalising):

* QuPath 0.7.0 ``qupath.lib.color.StainVector`` defaults
  (github.com/qupath/qupath @ v0.7.0, qupath-core/.../color/StainVector.java):
  ``STAIN_HEMATOXYLIN_DEFAULT = {0.65, 0.70, 0.29}`` and
  ``STAIN_DAB_DEFAULT = {0.27, 0.57, 0.78}`` ("From Ruifrok & Johnston's
  original paper"), ``STAIN_EOSIN_DEFAULT = {0.2159, 0.8012, 0.5581}``
  ("From http://amida13.isi.uu.nl/?q=node/69").
* Fiji Colour Deconvolution plugin, G. Landini
  (github.com/fiji/Colour_Deconvolution @ 1efff8c,
  src/main/resources/sc/fiji/colourDeconvolution/colourdeconvolution.txt),
  method of Ruifrok AC, Johnston DA, Anal Quant Cytol Histol 2001;23:291-299:
  "Masson Trichrome" (added in plugin v1.5, 2010: methyl blue & ponceau
  fuchsin only, no iron haematoxylin vector), "Azan-Mallory",
  "Alcian blue & H", "CMY".
"""
from __future__ import annotations

import copy
import re

from .matrix import StainMatrix

__all__ = ["protocols", "reference", "protocol_info"]

_FIJI = ("Fiji Colour Deconvolution plugin (G. Landini; github.com/fiji/Colour_Deconvolution "
         "@ 1efff8c, colourdeconvolution.txt), implementing Ruifrok & Johnston, Anal Quant "
         "Cytol Histol 2001;23:291-299")
_QUPATH = "QuPath 0.7.0 qupath.lib.color.StainVector defaults"

# QuPath 0.7.0 StainVector.java
_QP_HEMATOXYLIN = (0.65, 0.70, 0.29)
_QP_EOSIN = (0.2159, 0.8012, 0.5581)
_QP_DAB = (0.27, 0.57, 0.78)

# pyHisto's historical ``histo calibrate`` default (rough PSR / Fast Green OD).
_PSR = (0.20, 0.85, 0.48)
_FG = (0.90, 0.25, 0.36)

_PROTOCOLS: dict[str, dict] = {
    "psr-fg": {
        "title": "Picrosirius Red + Fast Green",
        "stains": [("PSR", _PSR), ("FG", _FG)],
        "aliases": ["psr/fg", "psrfg", "sirius-red-fast-green", "picrosirius-fast-green"],
        "description": "Collagen (red, PSR) with Fast Green FCF counterstain for non-collagenous "
                       "protein. pyHisto's default.",
        "third_dye_note": "Picric acid (yellow) and any nuclear stain are not modelled; they "
                          "fall into the residual.",
        "source": "pyHisto's original histo calibrate default reference (rough PSR / Fast Green "
                  "OD directions, consistent with the synthetic truth PSR 0.2007,0.8530,0.4817 / "
                  "FG 0.8991,0.2497,0.3596 validated against QuPath 0.7.0, see "
                  ".kaizen/qupath-reference.md). Approximate; only the ordering matters.",
    },
    "psr": {
        "title": "Picrosirius Red only (no counterstain)",
        "stains": [("PSR", _PSR), ("Background (picric acid)", (0.0, 0.0, 1.0))],
        "aliases": ["picrosirius", "picrosirius-red", "sirius-red", "psr-only"],
        "description": "Picrosirius Red without a counterstain: collagen (red) against the "
                       "yellow picric-acid background of the tissue.",
        "third_dye_note": "Any nuclear stain (e.g. Weigert's haematoxylin) falls into the residual.",
        "source": "PSR: same as psr-fg. Picric acid: APPROXIMATE direction, not measured - the "
                  "ideal yellow (pure blue absorber, OD 0,0,1) of the 'CMY' entry of the "
                  + _FIJI + "; picric acid is yellow and absorbs mostly blue. Used only to name "
                  "and order the estimated vectors.",
    },
    "masson-trichrome": {
        "title": "Masson's trichrome",
        "stains": [("Collagen (aniline/methyl blue)", (0.799510700, 0.591352100, 0.105286670)),
                   ("Cytoplasm (Biebrich scarlet/ponceau-fuchsin)",
                    (0.09997159, 0.73738605, 0.66803260))],
        "aliases": ["masson", "trichrome", "masson's-trichrome", "massons-trichrome", "mt"],
        "description": "Collagen blue (aniline/methyl blue), cytoplasm and muscle red "
                       "(Biebrich scarlet / ponceau-acid fuchsin), nuclei dark (iron hematoxylin).",
        "third_dye_note": "The third dye, (Weigert's iron) hematoxylin for nuclei, is not one of "
                          "the two estimated stains: it lands in the residual channel.",
        "source": "'Masson Trichrome' vectors (methyl blue 0.7995,0.5914,0.1053; ponceau-fuchsin "
                  "0.1000,0.7374,0.6680) of the " + _FIJI + "; added in plugin v1.5 (2010), "
                  "methyl blue & ponceau fuchsin only (no iron haematoxylin vector).",
    },
    "he": {
        "title": "Hematoxylin & Eosin",
        "stains": [("Hematoxylin", _QP_HEMATOXYLIN), ("Eosin", _QP_EOSIN)],
        "aliases": ["h&e", "h-e", "h-and-e", "hematoxylin-eosin", "haematoxylin-eosin"],
        "description": "Nuclei blue/purple (hematoxylin), cytoplasm and ECM pink (eosin). "
                       "Ordering follows QuPath's H&E rule (stain 1 = larger red OD).",
        "third_dye_note": "",
        "source": _QUPATH + ": Hematoxylin 0.65,0.70,0.29 (Ruifrok & Johnston), Eosin "
                  "0.2159,0.8012,0.5581 (amida13.isi.uu.nl/?q=node/69).",
    },
    "h-dab": {
        "title": "Hematoxylin & DAB (IHC)",
        "stains": [("Hematoxylin", _QP_HEMATOXYLIN), ("DAB", _QP_DAB)],
        "aliases": ["hdab", "h-dab", "hematoxylin-dab", "haematoxylin-dab", "ihc"],
        "description": "Brightfield immunohistochemistry: DAB chromogen (brown) with hematoxylin "
                       "counterstain.",
        "third_dye_note": "",
        "source": _QUPATH + ": Hematoxylin 0.65,0.70,0.29 and DAB 0.27,0.57,0.78 "
                  "(Ruifrok & Johnston's original paper).",
    },
    "azan-mallory": {
        "title": "Azan (Heidenhain) / Mallory trichrome",
        "stains": [("Collagen (aniline blue)", (0.853033000, 0.508733000, 0.112656000)),
                   ("Nuclei/cytoplasm (azocarmine)", (0.09289875, 0.86620080, 0.49098468))],
        "aliases": ["azan", "mallory", "azan-trichrome", "mallory-trichrome"],
        "description": "Collagen blue (aniline blue), nuclei and cytoplasm red (azocarmine), "
                       "erythrocytes orange (orange G).",
        "third_dye_note": "The third dye, orange G (Fiji vector 0.1073,0.3677,0.9237), is not "
                          "one of the two estimated stains: it lands in the residual channel.",
        "source": "'Azan-Mallory' vectors (aniline blue 0.8530,0.5087,0.1127; azocarmine "
                  "0.0929,0.8662,0.4910) of the " + _FIJI + ".",
    },
    "alcian-blue-h": {
        "title": "Alcian blue & hematoxylin",
        "stains": [("Alcian blue", (0.874622000, 0.457711000, 0.158256000)),
                   ("Hematoxylin", (0.55255600, 0.75440000, 0.35374400))],
        "aliases": ["alcian-blue", "alcian blue & h", "alcian-blue-hematoxylin", "ab-h"],
        "description": "Acidic mucins / GAGs (alcian blue) with hematoxylin nuclear counterstain.",
        "third_dye_note": "A nuclear-fast-red counterstain, if used instead, is not modelled.",
        "source": "'Alcian blue & H' vectors (alcian blue 0.8746,0.4577,0.1583; hematoxylin "
                  "0.5526,0.7544,0.3537) of the " + _FIJI + ".",
    },
}


def _key(name: str) -> str:
    s = str(name).strip().lower()
    s = re.sub(r"\s*&\s*", "&", s)
    return re.sub(r"[\s_]+", "-", s)


_ALIASES: dict[str, str] = {}
for _name, _p in _PROTOCOLS.items():
    for _a in [_name, *_p["aliases"]]:
        for _k in (_key(_a), _key(_a).replace("-", "")):
            assert _ALIASES.setdefault(_k, _name) == _name, f"alias clash: {_k!r}"


def _resolve(name: str) -> str:
    k = _key(name)
    hit = _ALIASES.get(k) or _ALIASES.get(k.replace("-", ""))
    if hit is None:
        raise KeyError(f"unknown stain protocol {name!r}; available: {', '.join(protocols())}")
    return hit


def protocols() -> list[str]:
    """Sorted canonical names of the built-in stain protocols."""
    return sorted(_PROTOCOLS)


def reference(name: str) -> StainMatrix:
    """Reference :class:`StainMatrix` of a protocol (case-insensitive, aliases accepted).

    Two named stains + ``Residual``; used only to name and order estimated
    vectors.  Raises ``KeyError`` (listing the available names) if unknown.
    """
    p = _PROTOCOLS[_resolve(name)]
    return StainMatrix([n for n, _ in p["stains"]], [v for _, v in p["stains"]])


def protocol_info(name: str) -> dict:
    """``{name, title, stains, description, third_dye_note, source}`` of a protocol."""
    canonical = _resolve(name)
    p = _PROTOCOLS[canonical]
    return copy.deepcopy({
        "name": canonical,
        "title": p["title"],
        "stains": [n for n, _ in p["stains"]],
        "description": p["description"],
        "third_dye_note": p["third_dye_note"],
        "source": p["source"],
    })
