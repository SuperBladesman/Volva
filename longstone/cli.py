"""
Command-line interface.

  python -m longstone                         launch the GUI
  python -m longstone calibrate LaB6.xy -o profile.json [--note "instrument, Cu, 1/4° divergence slit"]
  python -m longstone analyse sample.xy --profile profile.json -o results/
  python -m longstone analyse *.xy --profile profile.json -o results/     (batch)
"""

from __future__ import annotations

import argparse
import glob
import re
import os
import sys
import traceback
import warnings
from collections import Counter

from .figures import FORMATS, SPECS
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


def _fail(message):
    print(message, file=sys.stderr)
    return 2


def _result_names(files):
    """The base name of each sample's results: its file name, with its folder or extension where names repeat."""
    path = {f: os.path.splitext(os.path.abspath(f)) for f in files}
    parts = {f: (os.path.basename(os.path.dirname(p)), os.path.basename(p), e.lstrip(".")) for f, (p, e) in path.items()}
    names = {f: stem for f, (_, stem, _) in parts.items()}
    for longer in (lambda d, s, e: f"{d}_{s}", lambda d, s, e: f"{d}_{s}_{e}"):
        seen = Counter(n.lower() for n in names.values())          # Windows and macOS ignore case in file names
        names = {f: longer(*parts[f]) if seen[n.lower()] > 1 else n for f, n in names.items()}
    used, out = set(), {}
    for f, n in names.items():
        k, name = 2, n
        while name.lower() in used:
            name, k = f"{n}_{k}", k + 1
        used.add(name.lower())
        out[f] = name
    return out


def cmd_calibrate(args):
    from .instrument import calibrate_from_standard
    from .io import LoadError, load_pattern
    try:
        pat = load_pattern(args.standard)
    except LoadError as e:
        return _fail(str(e))
    if args.wavelength == "From file" and not pat.wavelength:
        return _fail(f"{pat.name} records no wavelength, and a profile must not rest on a guessed one: give "
                     "--wavelength.")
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
    try:
        prof = InstrumentProfile.load(args.profile) if args.profile else None
    except (OSError, ValueError, TypeError) as e:
        return _fail(f"Instrument profile not read ({args.profile}): {e}")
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
    once = {}
    for f in files:                                       # each file once, in the order given
        once.setdefault(os.path.normcase(os.path.abspath(f)), f)
    files = list(once.values())
    names = _result_names(files)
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
        try:
            res = run_analysis(pat, prof, s)
            paths = write_bundle(res, args.output, base=names[fpath], figures=not args.no_figures,
                                 journal=args.journal, formats=args.figure_formats)
        except LoadError as e:
            print(f"{fpath}: {e}", file=sys.stderr)
            status = 1
            continue
        except Exception:                       # a fault in Longstone: show it in full, and go on to the next sample
            print(f"{fpath}: the analysis failed.\n{traceback.format_exc()}", file=sys.stderr)
            status = 1
            continue
        print(f"{pat.name}: {res.interpretation.headline}")
        for w in res.warnings:
            print(f"   ⚠ {w}")
        print(f"   → {len(paths)} files in {args.output}")
    return status


def build_parser():
    p = argparse.ArgumentParser(prog="longstone-cli", description=f"Longstone {__version__}: XRD crystallite size and strain")
    p.add_argument("--version", action="version", version=f"Longstone {__version__}")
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
    a.add_argument("-o", "--output", default="longstone_results")
    a.add_argument("--size", default=C.DEFAULT_SIZE_CONVENTION, choices=list(C.SIZE_CONVENTIONS))
    a.add_argument("--k", type=float, default=None, help="custom shape constant (overrides --size)")
    a.add_argument("--prominence", type=float, default=C.DEFAULT_PROMINENCE_SIGMA)
    a.add_argument("--min-r2", type=float, default=C.DEFAULT_MIN_R2)
    a.add_argument("--tt-min", type=float)
    a.add_argument("--tt-max", type=float)
    a.add_argument("--no-figures", action="store_true")
    a.add_argument("--journal", default="general", choices=list(SPECS),
                   help="size and text of the figures for this publisher (default: 90 and 180 mm, 8 pt)")
    a.add_argument("--figure-formats", nargs="+", default=["pdf", "png"], choices=list(FORMATS), metavar="FORMAT",
                   help="one or more of " + ", ".join(FORMATS) + " (default: pdf png)")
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

    u = sub.add_parser("check-updates", help="ask GitHub whether there is a newer version")
    u.add_argument("-o", "--output", help="also write the answer to this file")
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


def cmd_check_updates(args):
    from . import updates
    lines, code = [f"Longstone {__version__}, installed as: {updates.installed_as()}"], 0
    try:
        rel = updates.check()
        if rel is None:
            lines.append("GitHub lists no release of Longstone yet.")
        elif updates.is_newer(rel):
            lines.append(f"Longstone {rel.version} is available: {rel.page}")
            if updates.installed_as() == "pip":
                lines.append(f"To update: {updates.pip_command(rel)}")
        else:
            lines.append("This is the latest version.")
    except updates.UpdateError as e:
        lines.append(str(e))
        code = 2
    text = "\n".join(lines)
    print(text)
    if args.output:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    return code


def main(argv=None):
    _safe_streams()
    warnings.filterwarnings("ignore", category=UserWarning, module="uncertainties")
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        from .gui.app import main as gui_main
        return gui_main()
    args = build_parser().parse_args(argv)
    if getattr(args, "wavelength", None) == "Custom" and not (args.ka1 or 0) > 0:
        return _fail("--wavelength Custom needs --ka1, the wavelength in nm.")
    if args.cmd == "calibrate":
        return cmd_calibrate(args)
    if args.cmd in ("analyse", "analyze"):
        return cmd_analyse(args)
    if args.cmd == "check-updates":
        return cmd_check_updates(args)
    build_parser().print_help()
    return 0
