"""``histo`` command-line entry point (``histo = pyHisto.main:main``).

Heavy dependencies are imported inside the subcommands so that ``histo --help``
and ``import pyHisto`` stay light.
"""
import argparse
import sys

#: Default stain reference used to name/order/sign the estimated stains
#: (rough PSR / Fast Green OD directions; only the ordering matters).
DEFAULT_REFERENCE = {"PSR": (0.20, 0.85, 0.48), "FG": (0.90, 0.25, 0.36)}
#: Default built-in stain protocol (its reference == DEFAULT_REFERENCE).
DEFAULT_PROTOCOL = "psr-fg"


def analyze_command(args):
    print(f"Analyzing histology: {args.input_file}")
    if getattr(args, "verbose", False):
        print("Verbose mode activated")


def visualize_command(args):
    print(f"Visualizing histology: {args.input_file}")
    if getattr(args, "threshold", None):
        print(f"Using threshold: {args.threshold}")


def report_command(args):
    print("Generating histology report")


def list_protocols():
    """Print the built-in stain protocols as a table."""
    from pyHisto.stain import protocol_info, protocols, reference

    rows = []
    for name in protocols():
        info, ref = protocol_info(name), reference(name)
        for k, (stain, vec) in enumerate(zip(info["stains"], ref.vectors[:2])):
            rows.append((name if k == 0 else "", info["title"] if k == 0 else "", stain,
                         "[" + ", ".join(f"{v:.4f}" for v in vec) + "]"))
    heads = ("protocol", "title", "stain", "reference OD (unit RGB)")
    widths = [max(len(h), *(len(r[i]) for r in rows)) for i, h in enumerate(heads)]
    line = lambda r: "  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip()  # noqa: E731
    print(line(heads))
    print(line(["-" * w for w in widths]))
    for r in rows:
        print(line(r))
    print("\nReference vectors only name and order the estimated stains; values come from "
          "the slide.\nDetails and sources: pyHisto.stain.protocol_info(NAME).")
    return 0


def calibrate_command(args):
    """Propose regions on every store, calibrate stain vectors, write the QC report."""
    if args.list_protocols:
        return list_protocols()
    if not args.stores or not args.out:
        print("histo calibrate: STORES and --out are required (unless --list-protocols)",
              file=sys.stderr)
        return 2

    from pyHisto.slide import open_slide
    from pyHisto.stain import StainMatrix, available_methods, calibrate, propose_regions, qc
    from pyHisto.stain import protocol_info, reference as protocol_reference

    methods = available_methods()
    if args.method not in methods:
        print(f"histo calibrate: unknown --method {args.method!r}; available: {', '.join(methods)}",
              file=sys.stderr)
        return 2

    if args.reference:  # an explicit stain-map file overrides --protocol
        reference = StainMatrix.from_json(args.reference)
        protocol = None
    else:
        try:
            protocol = protocol_info(args.protocol)["name"]
        except KeyError as e:
            print(f"histo calibrate: {e.args[0]}", file=sys.stderr)
            return 2
        reference = protocol_reference(protocol)

    slides = {}
    for path in args.stores:
        s = open_slide(path, channel_order=args.channel_order)
        if s.slide_id in slides:
            print(f"histo calibrate: duplicate slide id {s.slide_id!r} ({path})", file=sys.stderr)
            return 2
        slides[s.slide_id] = s

    background = tuple(args.background) if args.background else None
    try:
        regions = propose_regions(slides, n_per_slide=args.n_per_slide, size_px=args.size,
                                  level=args.level, seed=args.seed,
                                  min_tissue_frac=args.min_tissue_frac, strategy=args.sampling,
                                  reference=reference, background=background,
                                  min_glass_px=args.min_glass_px)
        cal = calibrate(slides, regions, method=args.method, reference=reference,
                        background=background, min_glass_px=args.min_glass_px)
    except ValueError as e:
        print(f"histo calibrate: {e}", file=sys.stderr)
        return 1
    cal.params.update({
        "cli": {
            "stores": [str(p) for p in args.stores],
            "n_per_slide": int(args.n_per_slide),
            "size": int(args.size),
            "level": int(args.level),
            "min_tissue_frac": float(args.min_tissue_frac),
            "sampling": args.sampling,
            "min_glass_px": int(args.min_glass_px),
            "channel_order": args.channel_order,
            "reference_file": args.reference,
            "protocol": args.protocol,
        },
        "protocol": protocol,
        "seed": int(args.seed),
        "sampling": args.sampling,
    })
    html = qc.report(cal, slides, args.out, candidates=True if args.candidates else None)
    print("stain vectors:")
    for name, vec in cal.stains.to_dict().items():
        print(f"  {name}: [{', '.join(f'{v:.4f}' for v in vec)}]")
    print("stain variance across regions (deg):")
    keys = ("median", "mean", "sd", "p95", "max")
    print(f"  {'stain':<10}" + "".join(f"{k:>8}" for k in keys) + f"{'n_used':>8}")
    for name, v in cal.variance.items():
        print(f"  {name:<10}" + "".join(f"{v[k]:8.2f}" for k in keys) + f"{v['n_used']:8d}")
    if cal.excluded:
        print(f"  regions not used: {dict(sorted(cal.excluded.items()))}")
    if args.candidates:
        print(f"candidates: {html.parent / 'candidates'} (select one with: "
              f"histo select-stains {html.parent / 'calibration.json'} NAME)")
    print(f"report: {html}")
    return 0


def select_stains_command(args):
    """Write a candidate stain matrix into calibration.json, keeping provenance."""
    from pyHisto.stain import select_stains

    try:
        cal = select_stains(args.calibration, args.name, candidates_dir=args.candidates_dir,
                            note=args.note, out=args.out)
    except (KeyError, FileNotFoundError) as e:
        msg = e.args[0] if isinstance(e, KeyError) else str(e)
        print(f"histo select-stains: {msg}", file=sys.stderr)
        return 2
    print(f"selected {args.name!r} -> {args.out or args.calibration}")
    for name, vec in cal["stains"].items():
        print(f"  {name}: [{', '.join(f'{v:.4f}' for v in vec)}]")
    print("first estimate kept under 'estimated_stains'; choice recorded in params.selection")
    return 0


def get_parser():
    parser = argparse.ArgumentParser(prog="histo", description="PyHisto - Histology Analysis Tool")
    subparsers = parser.add_subparsers(title="Subcommands", dest="subcommand")

    analyze_parser = subparsers.add_parser("analyze", help="Analyze histology")
    analyze_parser.add_argument("input_file", help="Path to histology file")
    analyze_parser.set_defaults(func=analyze_command)

    visualize_parser = subparsers.add_parser("visualize", help="Visualize histology")
    visualize_parser.add_argument("input_file", help="Path to histology file")
    visualize_parser.set_defaults(func=visualize_command)

    report_parser = subparsers.add_parser("report", help="Generate histology report")
    report_parser.set_defaults(func=report_command)

    cal = subparsers.add_parser(
        "calibrate", help="Calibrate stain vectors over OME-Zarr slides and write a QC report",
        description="Sample regions inside tissue on every OME-Zarr store, estimate stain "
                    "vectors per region (QuPath-compatible), aggregate them robustly and write "
                    "calibration.json, stain_map.json, PNGs and report.html into --out.")
    cal.add_argument("stores", nargs="*", help="OME-Zarr stores (e.g. tanoa output)")
    cal.add_argument("--out", default=None, help="output directory for the QC bundle (required)")
    cal.add_argument("--protocol", default=DEFAULT_PROTOCOL,
                     help="built-in stain protocol naming/ordering the stains "
                          f"(default {DEFAULT_PROTOCOL}); see --list-protocols")
    cal.add_argument("--list-protocols", action="store_true",
                     help="print the built-in stain protocols and exit")
    cal.add_argument("--n-per-slide", type=int, default=10, help="regions per slide (default 10)")
    cal.add_argument("--size", type=int, default=512, help="region side in pixels (default 512)")
    cal.add_argument("--level", type=int, default=0, help="pyramid level of the regions (default 0)")
    cal.add_argument("--seed", type=int, default=0,
                     help="sampling seed for --sampling random (default 0)")
    cal.add_argument("--sampling", choices=("stain", "random"), default="stain",
                     help="region sampling: 'stain' = boxes where both stains are abundant and "
                          "mixed (scored on a coarse amount map from the reference vectors); "
                          "'random' = stratified random boxes in tissue (default stain)")
    cal.add_argument("--min-glass-px", type=int, default=50_000,
                     help="minimum number of glass pixels to measure a slide's background; "
                          "finer pyramid levels are read until it is met (default 50000)")
    cal.add_argument("--method", default="numpy",
                     help="estimator backend: numpy (default) or qupath")
    cal.add_argument("--min-tissue-frac", type=float, default=0.8,
                     help="minimum tissue fraction of a region (default 0.8)")
    cal.add_argument("--reference", default=None,
                     help="stain-map JSON naming/ordering the stains; overrides --protocol")
    cal.add_argument("--background", type=float, nargs=3, metavar=("R", "G", "B"), default=None,
                     help="glass colour (I0) for every slide; default: measured per slide from "
                          "bright, near-neutral, non-saturated glass pixels")
    cal.add_argument("--channel-order", default=None,
                     help="stored channel order for unlabelled stores (RGB or BGR)")
    cal.add_argument("--candidates", action="store_true",
                     help="also write candidates/: alternative stain matrices (est-est, ref-ref, "
                          "mixtures, midNN, measured extremes) with separation "
                          "numbers, comparison sheets and vector plots; pick one with "
                          "'histo select-stains'")
    cal.set_defaults(func=calibrate_command)

    sel = subparsers.add_parser(
        "select-stains", help="Use a candidate stain matrix in calibration.json (keeps provenance)",
        description="Write candidates/stain_map_NAME.json as 'stains' of CALIBRATION "
                    "(and stain_map.json next to it). The first estimate is kept under "
                    "'estimated_stains' and the choice is recorded in params.selection.")
    sel.add_argument("calibration", help="calibration.json written by 'histo calibrate'")
    sel.add_argument("name", help="candidate name, <source of stain 1>-<source of stain 2> with "
                                  "est (estimated), ref (protocol reference), midNN, ext "
                                  "(extreme pixels), e.g. ref-ref or est-mid50; see "
                                  "candidates/candidates.json")
    sel.add_argument("--note", default=None, help="free text stored with the selection")
    sel.add_argument("--candidates-dir", default=None,
                     help="folder of the candidate stain maps (default: candidates/ next to "
                          "CALIBRATION)")
    sel.add_argument("--out", default=None,
                     help="write the updated calibration here instead of in place")
    sel.set_defaults(func=select_stains_command)
    return parser


def main(argv=None):
    parser = get_parser()
    args = parser.parse_args(argv)
    if not hasattr(args, "func"):
        parser.print_help()
        return 0
    rc = args.func(args)
    return 0 if rc is None else int(rc)


if __name__ == "__main__":
    sys.exit(main())
