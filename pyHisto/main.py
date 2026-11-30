"""``histo`` command-line entry point (``histo = pyHisto.main:main``).

Heavy dependencies are imported inside the subcommands so that ``histo --help``
and ``import pyHisto`` stay light.
"""
import argparse
import sys

#: Default stain reference used to name/order/sign the estimated stains
#: (rough PSR / Fast Green OD directions; only the ordering matters).
DEFAULT_REFERENCE = {"PSR": (0.20, 0.85, 0.48), "FG": (0.90, 0.25, 0.36)}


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


def calibrate_command(args):
    """Propose regions on every store, calibrate stain vectors, write the QC report."""
    from pyHisto.slide import open_slide
    from pyHisto.stain import StainMatrix, available_methods, calibrate, propose_regions, qc

    methods = available_methods()
    if args.method not in methods:
        print(f"histo calibrate: unknown --method {args.method!r}; available: {', '.join(methods)}",
              file=sys.stderr)
        return 2

    if args.reference:
        reference = StainMatrix.from_json(args.reference)
    else:
        reference = StainMatrix(list(DEFAULT_REFERENCE), list(DEFAULT_REFERENCE.values()))

    slides = {}
    for path in args.stores:
        s = open_slide(path, channel_order=args.channel_order)
        if s.slide_id in slides:
            print(f"histo calibrate: duplicate slide id {s.slide_id!r} ({path})", file=sys.stderr)
            return 2
        slides[s.slide_id] = s

    regions = propose_regions(slides, n_per_slide=args.n_per_slide, size_px=args.size,
                              level=args.level, seed=args.seed,
                              min_tissue_frac=args.min_tissue_frac)
    background = tuple(args.background) if args.background else None
    cal = calibrate(slides, regions, method=args.method, reference=reference,
                    background=background)
    cal.params.update({
        "cli": {
            "stores": [str(p) for p in args.stores],
            "n_per_slide": int(args.n_per_slide),
            "size": int(args.size),
            "level": int(args.level),
            "min_tissue_frac": float(args.min_tissue_frac),
            "channel_order": args.channel_order,
            "reference_file": args.reference,
        },
        "seed": int(args.seed),
    })
    html = qc.report(cal, slides, args.out)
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
    print(f"report: {html}")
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
    cal.add_argument("stores", nargs="+", help="OME-Zarr stores (e.g. tanoa output)")
    cal.add_argument("--out", required=True, help="output directory for the QC bundle")
    cal.add_argument("--n-per-slide", type=int, default=10, help="regions per slide (default 10)")
    cal.add_argument("--size", type=int, default=512, help="region side in pixels (default 512)")
    cal.add_argument("--level", type=int, default=0, help="pyramid level of the regions (default 0)")
    cal.add_argument("--seed", type=int, default=0, help="sampling seed (default 0)")
    cal.add_argument("--method", default="numpy",
                     help="estimator backend: numpy (default) or qupath")
    cal.add_argument("--min-tissue-frac", type=float, default=0.8,
                     help="minimum tissue fraction of a region (default 0.8)")
    cal.add_argument("--reference", default=None,
                     help="stain-map JSON naming/ordering the stains (default PSR/FG)")
    cal.add_argument("--background", type=float, nargs=3, metavar=("R", "G", "B"), default=None,
                     help="white level; default: per-slide mode")
    cal.add_argument("--channel-order", default=None,
                     help="stored channel order for unlabelled stores (RGB or BGR)")
    cal.set_defaults(func=calibrate_command)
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
