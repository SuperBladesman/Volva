"""
Generate the 4.2 validation patterns with GSAS-II's DIFFaX routines (Treacy, Newsam & Deem, 1991).

Each case is a P3-like stack of MO2 slabs (M = Mn, O at +-0.18 d, Na0.67 half-way between slabs;
an illustrative model, not a refined structure), a = 2.89 Å, d = 5.6 Å, with N slabs per crystal,
a lateral width W, and twin or isolated-inversion faults with probability p (volva.forward's fault
models). DIFFaX gives the sample's own pattern; this script then
  1. convolves it with Völva's instrument model, the pseudo-Voigt whose Gaussian and Lorentzian
     FWHMs the shipped profile (examples/SYNTHETIC_LaB6_profile.json) gives at each angle,
  2. adds Cu Kα2 at half the Kα1 intensity,
  3. scales the strongest point to PEAK counts over a background, resamples to the step of the
     typical laboratory scans (0.0217°, 10–100°) and adds Poisson noise with a fixed seed.

It writes one .xy file per case and draw, a JSON file of the true values, and the noise-free
DIFFaX output (validation/sample/*.npz). The .xy files are not committed (the repository ignores
*.xy); `rebuild()`, which validation/run.py calls when they are missing, remakes them exactly from
the .npz files, so the analysis can be rerun without GSAS-II.

Needs GSAS-II with its DIFFaX binary, and Völva, in the same Python:
    python validation/generate.py [--full] [--draws N]
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from volva.forward import GSASIIDiffax  # noqa: E402
sys.path.insert(0, HERE)
from volva.instrument import InstrumentProfile  # noqa: E402
from volva.profiles import compose  # noqa: E402

LAM1, LAM2, RATIO = 1.5405929, 1.5444274, 0.5      # Å, Cu Kα (Völva's WAVELENGTHS)
A, D = 2.89, 5.6                                    # Å
FINE = np.arange(8.0, 102.0, 0.005)
STEP = 0.0217
GRID = np.arange(10.0, 100.0 + STEP / 2, STEP)
PEAK, BG = 8000.0, 200.0

SMALL = dict(model=[("ABC", "twin"), ("ABC", "inversion")], p=[0.0, 0.01, 0.02, 0.05, 0.10, 0.20],
             N=[40], W_nm=[20.0])
FULL = dict(model=[("ABC", "twin"), ("ABC", "inversion")], p=[0.0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30],
            N=[20, 40, 100], W_nm=[10.0, 20.0, 50.0])


def _pv(x, fwhm, eta):
    g = np.exp(-4 * np.log(2) * (x / fwhm) ** 2) * 2 * np.sqrt(np.log(2) / np.pi) / fwhm
    lo = 2 / (np.pi * fwhm) / (1 + 4 * (x / fwhm) ** 2)
    return eta * lo + (1 - eta) * g


def instrument(y, tt, prof: InstrumentProfile, seg=2.0):
    """Convolve with the instrument pseudo-Voigt, its width taken at the centre of each 2° segment."""
    from scipy.signal import fftconvolve
    step = tt[1] - tt[0]
    out = np.zeros_like(y)
    for lo in np.arange(tt[0], tt[-1], seg):
        c = lo + seg / 2
        G, L = float(prof.G_at(c)), float(prof.L_at(c))
        fwhm, eta = compose(G, L)
        k = np.arange(-int(20 * fwhm / step), int(20 * fwhm / step) + 1) * step
        ker = _pv(k, fwhm, eta) * step
        conv = fftconvolve(y, ker / ker.sum(), mode="same")
        m = (tt >= lo) & (tt < lo + seg)
        out[m] = conv[m]
    return out


def add_ka2(y, tt):
    s = np.sin(np.radians(tt / 2)) * LAM1 / LAM2
    tt1 = 2 * np.degrees(np.arcsin(np.clip(s, -1, 1)))
    return y + RATIO * np.interp(tt1, tt, y, left=0.0, right=0.0)


def counts(y, tt, seed):
    rng = np.random.default_rng(seed)
    yy = np.interp(GRID, tt, y)
    yy = yy / yy.max() * PEAK + BG * (1 + 0.3 * np.exp(-(GRID - 10) / 25))
    return rng.poisson(yy).astype(float)


def case_name(kind, fault, p, N, W):
    return f"P3_{fault}_p{p:.2f}_N{N}_W{W:g}nm"


def write_patterns(name, sample_tt, sample_y, prof, draws, out, seed_name=None):
    """Instrument, Kα2, resampling and noise for one case: the same whatever made the sample pattern.
    The noise is seeded by seed_name (default: name), so that a variant of a case can share its noise."""
    y = add_ka2(instrument(sample_y, sample_tt, prof), sample_tt)
    files = []
    for k in range(draws):
        yy = counts(y, sample_tt, seed=1000 * k + zlib.crc32((seed_name or name).encode()) % 997)
        fn = f"{name}_d{k + 1}.xy"
        np.savetxt(os.path.join(out, fn), np.column_stack([GRID, yy]), fmt="%.4f %.0f",
                   header=f"Völva 4.2 validation pattern {name}, draw {k + 1}; see validation/")
        files.append(fn)
    return files


def rebuild(out=os.path.join(HERE, "patterns"), draws=3):
    """Remake the noisy patterns from the committed noise-free DIFFaX output (no GSAS-II needed)."""
    prof = InstrumentProfile.load(os.path.join(os.path.dirname(HERE), "examples", "SYNTHETIC_LaB6_profile.json"))
    os.makedirs(out, exist_ok=True)
    for f in sorted(os.listdir(os.path.join(HERE, "sample"))):
        if f.endswith(".npz"):
            d = np.load(os.path.join(HERE, "sample", f))
            write_patterns(f[:-4], d["tt"].astype(float), d["y"].astype(float), prof, draws, out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="the full grid of the 4.2 design note")
    ap.add_argument("--draws", type=int, default=3, help="noise draws per case")
    ap.add_argument("--out", default=os.path.join(HERE, "patterns"))
    ap.add_argument("--generator", choices=["explicit", "diffax"], default="explicit",
                    help="explicit stacks (validation/explicit.py, the default) or GSAS-II's DIFFaX")
    ap.add_argument("--models", default="twin,inversion", help="fault models to run, comma-separated")
    ap.add_argument("--p", default="", help="fault probabilities to run, comma-separated (default: the grid's)")
    a = ap.parse_args(argv)
    grid = dict(FULL if a.full else SMALL)
    if a.p:
        grid["p"] = [float(v) for v in a.p.split(",")]
    prof = InstrumentProfile.load(os.path.join(os.path.dirname(HERE), "examples", "SYNTHETIC_LaB6_profile.json"))
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(os.path.join(HERE, "sample"), exist_ok=True)
    g = GSASIIDiffax() if a.generator == "diffax" else None
    if g is None:
        import explicit
    models = [m for m in grid["model"] if m[1] in a.models.split(",")]
    truth = {}
    for (kind, fault), p, N, W in itertools.product(models, grid["p"], grid["N"], grid["W_nm"]):
        if p == 0.0 and fault != models[0][1]:
            continue                                       # p = 0 is the same crystal for every model
        name = case_name(kind, fault, p, N, W)
        if g is not None:
            lay = g.layers(kind, fault, p, A, D, M="Mn", O="O", A="Na", n_layers=N, width_um=W / 1000.0)
            sample = g.powder(lay, FINE, LAM1)
        else:
            sample, true_Lc, true_Lab = explicit.powder(kind, fault, p, N, W, a=A, d=D, tt=FINE, lam=LAM1,
                                                        n_seq=400, n_pts=3_000_000, seed=zlib.crc32(name.encode()))
        np.savez_compressed(os.path.join(HERE, "sample", name + ".npz"), tt=FINE.astype(np.float32),
                            y=sample.astype(np.float32))
        # the committed noise-free output is float32 on FINE; rebuild() remakes the patterns from it
        for k, fn in enumerate(write_patterns(name, FINE.astype(np.float32).astype(float),
                                              sample.astype(np.float32).astype(float), prof, a.draws, a.out)):
            truth[fn] = dict(kind=kind, fault=fault if p > 0 else "none", p=p, N=N,
                             L_c_nm=true_Lc if g is None else N * D / 10.0, W_nm=W,
                             L_ab_nm=true_Lab if g is None else 8 * W / (3 * np.pi), a=A, c=3 * D, draw=k + 1,
                             generator=a.generator)
        print(name, flush=True)
    with open(os.path.join(HERE, "truth.json"), "w", encoding="utf-8") as f:
        json.dump(truth, f, indent=1)


if __name__ == "__main__":
    main()
