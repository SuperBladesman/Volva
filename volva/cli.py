"""
Command-line interface.

  python -m volva                         launch the GUI
  python -m volva calibrate LaB6.xy -o profile.json [--note "instrument, Cu, 1/4° divergence slit"]
  python -m volva analyse sample.xy --profile profile.json -o results/
  python -m volva analyse *.xy --profile profile.json -o results/     (batch)
"""

from __future__ import annotations

import argparse
import glob
import re
import os
import sys
import warnings

from . import __version__
from . import constants as C


def _wl(args, pattern=None):
    from .pipeline import AnalysisSettings, resolve_wavelength
    s = AnalysisSettings(wavelength=args.wavelength)
    if args.wavelength == "Custom":
        s.custom_ka1 = args.ka1
        s.custom_ka2 = args.ka2 or args.ka1
        s.custom_ratio = args.ratio if args.ka2 else 0.0
    return resolve_wavelength(s, pattern)


def cmd_calibrate(args):
    from .instrument import calibrate_from_standard
    from .io import load_pattern
    pat = load_pattern(args.standard)
    wl = _wl(args, pat)
    prof, log, fits, bg = calibrate_from_standard(
        pat, wl, doublet=not args.no_doublet, standard=args.standard_type, name=args.name or "",
        note=args.note or "", bg_half_width=args.bg_width)
    print("\n".join(log))
    if prof is None:
        print("Calibration failed.", file=sys.stderr)
        return 2
    out = args.output or os.path.splitext(args.standard)[0] + "_profile.json"
    prof.save(out)
    print(f"\nSaved instrument profile: {out}")
    if args.figure:
        from matplotlib.figure import Figure
        from . import plots
        fig = Figure(figsize=(9, 5.5))
        plots.plot_instrument(fig, prof)
        fp = os.path.splitext(out)[0] + ".png"
        fig.savefig(fp, dpi=300, facecolor="white")
        print(f"Saved figure: {fp}")
    return 0


class _PhaseOrder(argparse.Action):
    """Record --cif and --cell in the order given, so that the first named is the phase analysed."""

    def __call__(self, parser, namespace, values, option_string=None):
        order = list(getattr(namespace, "phase_order", None) or [])
        order.append((self.dest, values))
        namespace.phase_order = order
        setattr(namespace, self.dest, values)


def _phases(args):
    order = getattr(args, "phase_order", None) or []
    cells = [v for k, v in order if k == "cell"]
    if len(cells) > 1:
        raise SystemExit("Give --cell once; for more phases, use a CIF for each.")
    if (args.space_group or args.phase_name) and not cells:
        raise SystemExit("--space-group and --phase-name go with --cell.")
    out = []
    for kind, value in order:
        if kind == "cif":
            out.append({"cif": value})
        else:
            vals = [float(v) for v in value.replace(",", " ").split()]
            if len(vals) != 6 or not args.space_group:
                raise SystemExit("--cell needs six numbers (a b c alpha beta gamma) and --space-group.")
            out.append({"cell": vals, "space_group": args.space_group, "name": args.phase_name})
    return out


def _range(text):
    m = re.fullmatch(r"\s*(\d+(?:\.\d*)?)\s*[-–]\s*(\d+(?:\.\d*)?)\s*", text)
    if not m:
        raise SystemExit(f"--exclude takes a range of 2θ such as 40.5-42 (got '{text}').")
    return [float(m.group(1)), float(m.group(2))]


def cmd_analyse(args):
    from .instrument import InstrumentProfile
    from .io import LoadError, load_pattern
    from .pipeline import AnalysisSettings, run_analysis
    from .report import write_bundle
    prof = InstrumentProfile.load(args.profile) if args.profile else None
    if prof is None:
        print("WARNING: no instrument profile (--profile); sizes will be lower bounds.", file=sys.stderr)
    phases = _phases(args)
    if phases:
        from .cif import CifError, phase_from_spec
        try:
            for spec in phases:
                phase_from_spec(spec)
        except CifError as e:
            print(f"Phase not read: {e}", file=sys.stderr)
            return 2
    files = []
    for pat in args.samples:
        files.extend(sorted(glob.glob(pat)) or [pat])
    status = 0
    for fpath in files:
        try:
            pat = load_pattern(fpath)
        except LoadError as e:
            print(f"{fpath}: {e}", file=sys.stderr)
            status = 1
            continue
        s = AnalysisSettings(
            wavelength=args.wavelength, doublet=not args.no_doublet,
            size_convention=args.size, k_custom=args.k, bg_half_width=args.bg_width,
            prominence_sigma=args.prominence, min_r2=args.min_r2,
            two_theta_min=args.tt_min, two_theta_max=args.tt_max,
            phases=phases, excluded_ranges=[_range(r) for r in (args.exclude or [])],
            guided=not args.no_guided, stacking=args.stacking)
        if args.wavelength == "Custom":
            s.custom_ka1 = args.ka1
            s.custom_ka2 = args.ka2 or args.ka1
            s.custom_ratio = args.ratio if args.ka2 else 0.0
        res = run_analysis(pat, prof, s)
        paths = write_bundle(res, args.output, figures=not args.no_figures)
        print(f"{pat.name}: {res.interpretation.headline}")
        for w in res.warnings:
            print(f"   ⚠ {w}")
        print(f"   → {len(paths)} files in {args.output}")
    return status


def build_parser():
    p = argparse.ArgumentParser(prog="volva-cli", description=f"Völva {__version__}: XRD crystallite size and strain")
    p.add_argument("--version", action="version", version=f"Völva {__version__}")
    sub = p.add_subparsers(dest="cmd")

    def common(sp):
        sp.add_argument("--wavelength", default="Cu Ka",
                        choices=list(C.WAVELENGTHS) + ["From file", "Custom"])
        sp.add_argument("--ka1", type=float, help="custom Kα1 (nm)")
        sp.add_argument("--ka2", type=float, help="custom Kα2 (nm)")
        sp.add_argument("--ratio", type=float, default=0.5, help="custom Kα2/Kα1 ratio")
        sp.add_argument("--no-doublet", action="store_true", help="do not fit Kα2 (monochromatic source)")
        sp.add_argument("--bg-width", type=float, default=None, help="SNIP half-width in degrees (default: auto)")

    c = sub.add_parser("calibrate", help="build an instrument profile from a standard")
    c.add_argument("standard")
    c.add_argument("-o", "--output")
    c.add_argument("--standard-type", default=C.DEFAULT_STANDARD, choices=list(C.STANDARDS))
    c.add_argument("--name")
    c.add_argument("--note", help="optics / configuration description stored in the profile")
    c.add_argument("--figure", action="store_true")
    common(c)

    a = sub.add_parser("analyse", aliases=["analyze"], help="analyse one or more sample patterns")
    a.add_argument("samples", nargs="+")
    a.add_argument("--profile", help="instrument profile JSON from 'calibrate'")
    a.add_argument("-o", "--output", default="volva_results")
    a.add_argument("--size", default=C.DEFAULT_SIZE_CONVENTION, choices=list(C.SIZE_CONVENTIONS))
    a.add_argument("--k", type=float, default=None, help="custom shape constant (overrides --size)")
    a.add_argument("--prominence", type=float, default=C.DEFAULT_PROMINENCE_SIGMA)
    a.add_argument("--min-r2", type=float, default=C.DEFAULT_MIN_R2)
    a.add_argument("--tt-min", type=float)
    a.add_argument("--tt-max", type=float)
    a.add_argument("--no-figures", action="store_true")
    a.add_argument("--cif", action=_PhaseOrder, metavar="FILE",
                   help="index against the phase in this CIF; repeat for more phases. The first phase given, "
                        "by --cif or --cell, is the one analysed")
    a.add_argument("--cell", action=_PhaseOrder, help="index against this cell, 'a b c alpha beta gamma' (Å, degrees)")
    a.add_argument("--space-group", help="space group for --cell, e.g. 'R 3 m' or 160")
    a.add_argument("--phase-name", help="name for the --cell phase")
    a.add_argument("--exclude", action="append", metavar="LO-HI",
                   help="leave out peaks between these 2θ values; repeat for more ranges")
    a.add_argument("--stacking", choices=["auto", "abc", "two-layer", "none"], default="none",
                   help="stacking-fault analysis of the first phase (off unless asked for): model from its "
                        "space group (auto), or as given")
    a.add_argument("--no-guided", action="store_true",
                   help="with a phase, do not fit missed lines at their calculated positions")
    common(a)
    return p


def _safe_streams():
    """Never crash on a character the output cannot encode.

    On Windows, output sent to a pipe or a file is encoded as cp1252 by default,
    which has no →, ≈ or η. Files and pipes get UTF-8; a console keeps its own
    encoding and shows anything it cannot encode as "?".
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            if stream.isatty():
                stream.reconfigure(errors="replace")
            else:
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


def main(argv=None):
    _safe_streams()
    warnings.filterwarnings("ignore", category=UserWarning, module="uncertainties")
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        from .gui.app import main as gui_main
        return gui_main()
    args = build_parser().parse_args(argv)
    if args.cmd == "calibrate":
        return cmd_calibrate(args)
    if args.cmd in ("analyse", "analyze"):
        return cmd_analyse(args)
    build_parser().print_help()
    return 0
