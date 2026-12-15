"""
Forward models of stacking faults (4.2).

Völva ships one model of its own, a numpy Hendricks–Teller recursion for an infinite crystal
(Hendricks & Teller, 1942; in the matrix form of Treacy, Newsam & Deem, 1991). It gives the
intensity along a reciprocal-lattice rod (hk) for slabs that stack with fault probability p, and
from it the integral breadth and peak shift of each line. Völva uses it to convert a measured
rod breadth into a fault probability beyond the first-order range, and to predict the sign of
the peak shifts for the shift test.

Two further kinds of model can be used when present:
- GSAS-II's DIFFaX routines (Treacy, Newsam & Deem, 1991), when GSAS-II is installed, for a
  full-structure powder pattern (`GSASIIDiffax`);
- any package that registers a model under the entry-point group ``volva.forward_models``. The
  entry point names a callable that returns an object with a ``name`` and either a ``rod`` method
  (with the signature of ``BuiltinRecursion.rod``) or a ``powder`` method (with the signature of
  ``GSASIIDiffax.powder``), or both.

Layer models. A layer is one MO2 slab with its reference at M; its two orientations (sigma = +1,
-1) put the oxygens on the B and C sites or the reverse. The lateral step from one M to the next
is (2 sigma_n - sigma_{n+1}) mod 3 units of (2/3, 1/3): ++ gives +1, -- gives -1, and +-, -+ give
0 (an eclipsed, P2-type interlayer). L is in units of 1/d, d being the interlayer spacing, so a
line hkl of a hexagonal cell with n layers per c has L = l / n.

- ABC stacking (P3, O3), "twin": the orientation persists and reverses with probability p, with a
  P2-type step at the boundary (Warren's twin fault, beta).
- ABC stacking, "inversion": each slab is independently inverted with probability p (Warren's
  deformation fault in this structure, alpha).
- two-layer stacking (P2), "persistent": the alternation +-+- skips a flip with probability p (a
  P3-type interlayer; Warren's growth fault in hcp).
- two-layer stacking, "isolated": one slab has the wrong orientation with probability p and the
  alternation resumes (Warren's deformation fault in hcp).

To first order the rod's integral breadth in L is coeff * p / 2, with coeff 1 (twin), 1.5
(inversion), 1.5 for l even and 0.5 for l odd (persistent) and 1.5 (isolated) (Warren, 1969).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import constants as C

ABC, TWO_LAYER = "ABC", "two-layer"
FAULTS = {ABC: ("twin", "inversion"), TWO_LAYER: ("persistent", "isolated")}
LAYERS = {ABC: 3, TWO_LAYER: 2}


def first_order_coeff(kind: str, fault: str, l: int = 0) -> float:
    """Warren's coefficient (constants.FAULT_COEFF_*): the rod's integral breadth in L is coeff * p / 2."""
    if kind == ABC:
        return C.FAULT_COEFF_TWIN if fault == "twin" else C.FAULT_COEFF_INVERSION
    if fault == "persistent":
        return C.FAULT_COEFF_PERSISTENT_EVEN if l % 2 == 0 else C.FAULT_COEFF_PERSISTENT_ODD
    return C.FAULT_COEFF_ISOLATED


# ------------------------------------------------------------------ the built-in recursion
def _slab_factor(h, k, L, sigma, z=0.18, fM=25.0, fO=8.0):
    """Structure factor of an MO2 slab, reference at M, oxygens at +-z (in units of d)."""
    w = np.exp(2j * np.pi * (2 * h + k) / 3)
    th = 2 * np.pi * L * z
    return fM + fO * (w ** sigma * np.exp(-1j * th) + w ** (-sigma) * np.exp(1j * th))


def _chain(kind: str, fault: str, p: float):
    """(transition matrix, orientation of each state) for the four fault models."""
    q = 1.0 - p
    if kind == ABC:
        sig = np.array([1, -1])
        if fault == "twin":
            P = np.array([[q, p], [p, q]])
        elif fault == "inversion":
            P = np.array([[q, p], [q, p]])
        else:
            raise ValueError(f"unknown ABC fault '{fault}'")
        return P, sig
    if fault == "persistent":
        return np.array([[p, q], [q, p]]), np.array([1, -1])
    if fault == "isolated":
        states = [(1, 1), (1, -1), (-1, -1), (-1, 1)]          # (expected orientation, actual)
        P = np.zeros((4, 4))
        for i, (e, _) in enumerate(states):
            for j, (e2, s2) in enumerate(states):
                if e2 == -e:
                    P[i, j] = q if s2 == e2 else p
        return P, np.array([s for _, s in states])
    raise ValueError(f"unknown two-layer fault '{fault}'")


def _stationary(P):
    w, v = np.linalg.eig(P.T)
    s = np.real(v[:, np.argmin(np.abs(w - 1))])
    return s / s.sum()


class BuiltinRecursion:
    """Hendricks–Teller recursion for an infinite crystal of MO2 slabs (numpy only)."""
    name = "built-in Hendricks–Teller recursion"

    def rod(self, kind: str, fault: str, p: float, h: int, k: int, L) -> np.ndarray:
        """Diffracted intensity per layer along the (hk) rod at the L values given (units of 1/d)."""
        L = np.atleast_1d(np.asarray(L, float))
        P, sig = _chain(kind, fault, p)
        pi = _stationary(P)
        w = np.exp(2j * np.pi * (2 * h + k) / 3)
        step = (2 * sig[:, None] - sig[None, :]) % 3
        F = np.stack([_slab_factor(h, k, L, s) for s in sig], axis=-1)                  # (n, S)
        T = P[None] * (w ** step)[None] * np.exp(2j * np.pi * L)[:, None, None]       # (n, S, S)
        M = np.eye(len(sig))[None] - T
        u = np.einsum("nij,nj->ni", T, np.linalg.solve(M, F[..., None])[..., 0])
        corr = np.einsum("i,ni,ni->n", pi, np.conj(F), u)
        return np.einsum("i,ni->n", pi, np.abs(F) ** 2) + 2 * corr.real

    def line(self, kind: str, fault: str, p: float, h: int, k: int, l: int) -> Tuple[float, float]:
        """(integral breadth, peak shift) of line hkl along its rod, both in L units (1/d)."""
        return _line_cached(kind, fault, round(float(p), 6), int(h), int(k), int(l))


def _lorentz(x, A, x0, hw, c):
    return A * hw / np.pi / ((x - x0) ** 2 + hw ** 2) + c


@lru_cache(maxsize=4096)
def _line_cached(kind, fault, p, h, k, l):
    from scipy.optimize import curve_fit
    n = LAYERS[kind]
    L0 = l / n
    # Half the spacing of possible maxima along one rod: in ABC stacking a twin domain puts its own
    # maxima at the l positions of the other class, 1/3 apart; in two-layer stacking they are 1/2 apart.
    half = 1.0 / 6.0 if kind == ABC else 0.25
    b1 = first_order_coeff(kind, fault, l) * p / 2           # first-order breadth in L
    win = min(half, max(12 * b1, 0.02))
    L = np.linspace(L0 - win, L0 + win, 4001)
    I = BuiltinRecursion().rod(kind, fault, p, h, k, L)
    hw0 = max(b1 / np.pi, 1e-4)
    i0 = int(np.argmax(I))
    try:
        lo = [0.0, L0 - win / 2, 1e-6, -np.inf]
        hi = [np.inf, L0 + win / 2, win, np.inf]
        p0 = [I[i0] * np.pi * hw0, min(max(L[i0], lo[1]), hi[1]), min(hw0, 0.5 * win), float(I.min())]
        (A, x0, hw, c), _ = curve_fit(_lorentz, L, I, p0=p0, bounds=(lo, hi), maxfev=20000)
        return float(np.pi * abs(hw)), float(x0 - L0)
    except Exception:
        return np.nan, np.nan


# ------------------------------------------------------------------ calibration
@dataclass
class Calibration:
    kind: str
    fault: str
    p: np.ndarray                    # grid of probabilities
    b_L: np.ndarray                  # effective rod breadth in L units (1/d) at each p
    shift_ratio: Dict[int, np.ndarray] = field(default_factory=dict)   # mean shift / breadth per l class
    model: str = BuiltinRecursion.name

    def probability(self, b_L: float) -> float:
        """Invert the curve; NaN outside its range."""
        if not np.isfinite(b_L) or b_L <= 0:
            return 0.0 if b_L == 0 else np.nan
        ok = np.isfinite(self.b_L)
        x, y = self.b_L[ok], self.p[ok]
        # invert only where the curve rises with p (#62): beyond the first point where it does not,
        # a breadth could belong to more than one probability
        bad = np.flatnonzero(np.diff(x) <= 0)
        if len(bad):
            x, y = x[:bad[0] + 1], y[:bad[0] + 1]
        if len(x) == 0 or b_L > x.max():
            return np.nan
        if b_L < x.min():
            return float(b_L / x.min() * y[0])
        return float(np.interp(b_L, x, y))


P_GRID = np.array([0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.13, 0.16, 0.20, 0.25, 0.30, 0.40])


def calibration(kind: str, fault: str, lines: Sequence[Tuple[Tuple[int, int, int], float, float]],
                model=None, p_grid=P_GRID) -> Calibration:
    """Effective rod breadth against p for the lines given, each as ((h, k, l), F, weight).

    The family fit estimates B_rod as a weighted slope through the origin of excess breadth against
    F, so the effective model breadth is sum(w F^2 b_i) / sum(w F^2), b_i being each line's own rod
    breadth. The shift ratio (peak shift over rod breadth) is averaged per l class (l mod 3 for
    ABC, l mod 2 for two-layer)."""
    model = model or BuiltinRecursion()
    n = LAYERS[kind]
    bL, shifts = [], {}
    for p in p_grid:
        num = den = 0.0
        per = {}
        for (h, k, l), F, w in lines:
            b, s = model.line(kind, fault, p, h, k, l)
            b1 = first_order_coeff(kind, fault, l) * p / 2
            # a line whose rod maximum is swamped by diffuse scattering (seen above p ~ 0.15 for some
            # lines) gives no usable breadth at that p and is left out of the average there
            if not np.isfinite(b) or not (0.5 * b1 <= b <= 2.0 * b1):
                continue
            num += w * F * F * b
            den += w * F * F
            per.setdefault(l % n, []).append(s / b if b > 0 else np.nan)
        bL.append(num / den if den > 0 else np.nan)
        for c, v in per.items():
            shifts.setdefault(c, []).append(float(np.nanmean(v)))
    return Calibration(kind=kind, fault=fault, p=np.asarray(p_grid, float), b_L=np.array(bL),
                       shift_ratio={c: np.array(v) for c, v in shifts.items()}, model=model.name)


# ------------------------------------------------------------------ GSAS-II
class GSASIIDiffax:
    """GSAS-II's DIFFaX routines, when GSAS-II is installed (Toby & Von Dreele, 2013; Treacy et al., 1991).

    ``powder`` returns the sample's own powder pattern (no instrument broadening) for MO2 slabs with
    an interlayer cation, on the 2theta grid given. The intensity is in arbitrary units."""
    name = "GSAS-II DIFFaX"

    def __init__(self, pwd_module=None):
        self._pwd = pwd_module

    def _module(self):
        if self._pwd is None:
            import GSASII.GSASIIpwd as G2pwd       # noqa: N813
            self._pwd = G2pwd
        if getattr(self._pwd, "pyx", None) is None:
            raise ImportError("GSAS-II is installed but its DIFFaX binary (pydiffax) is not available")
        return self._pwd

    @staticmethod
    def available() -> bool:
        try:
            GSASIIDiffax()._module()
            return True
        except Exception:
            return False

    @staticmethod
    def layers(kind: str, fault: str, p: float, a: float, d: float, M="Ni", O="O", A="Na", z_O=0.18,
               occ_A=0.67, uiso=0.01, n_layers=None, width_um=None) -> dict:
        """GSAS-II Layers dictionary: two layer types (the two slab orientations), the interlayer
        cation half-way between slabs, and the transitions of the fault model (as in BuiltinRecursion).
        a in Å; d, the interlayer spacing, in Å and used as the layer cell's c."""
        def slab(sigma, name):
            # bottom oxygen at sigma * (2/3, 1/3), top oxygen at -sigma * (2/3, 1/3), as in _slab_factor, so
            # that a ++ step of (2/3, 1/3) eclipses the oxygens across the interlayer (a prismatic, P3 site)
            bx, by = (2 / 3, 1 / 3) if sigma > 0 else (1 / 3, 2 / 3)
            # the interlayer cation half-way to the next slab, above this slab's M (about 2.4 Å from the
            # top oxygens for a = 2.89 Å, d = 5.6 Å): an illustrative position, not a refined one
            return {"SameAs": "", "Name": name, "Symm": "None",
                    "Atoms": [["M", M, 0.0, 0.0, 0.0, 1.0, uiso],
                              ["O1", O, bx, by, -z_O, 1.0, uiso],
                              ["O2", O, by, bx, z_O, 1.0, uiso],
                              ["A", A, 0.0, 0.0, 0.5, occ_A, uiso]]}
        P, sig = _chain(kind, fault, p)
        if len(sig) != 2:
            # The four-state form of the isolated two-layer fault runs, but in GSAS-II's DIFFaX it gave the
            # unaffected 00l lines a quarter of the intensity the two-state models give (tested with
            # GSAS-II from GitHub, December 2026), so it is not offered until that is understood.
            raise ValueError("the GSAS-II adapter covers the two-state models (twin, inversion, persistent)")
        step = {0: (0.0, 0.0), 1: (2 / 3, 1 / 3), 2: (1 / 3, 2 / 3)}
        # one DIFFaX layer type per state; states with the same orientation share its atoms (SameAs)
        names = [f"s{i + 1}" for i in range(len(sig))]
        first = {}
        layers = []
        for i, s in enumerate(sig):
            if int(s) in first:
                layers.append({"SameAs": first[int(s)], "Name": names[i], "Symm": "None", "Atoms": []})
            else:
                first[int(s)] = names[i]
                layers.append(slab(int(s), names[i]))
        trans = []
        for i, s in enumerate(sig):
            row = []
            for j, s2 in enumerate(sig):
                dx, dy = step[int((2 * s - s2) % 3)]
                row.append([float(P[i, j]), dx, dy, 1.0, "", False])
            trans.append(row)
        info = {el: {"Symbol": el} for el in dict.fromkeys([M, O, A])}
        vol = a * a * np.sin(np.radians(120)) * d
        return {"Layers": layers, "AtInfo": info,
                "allowedTrans": [[str(i + 1), str(j + 1)] for i in range(len(sig)) for j in range(len(sig))],
                "seqCodes": ("TransP;0;0", [0.0, 1.0], 10), "SymTrans": False,
                "Stacking": ["recursive", "infinite" if not n_layers else str(int(n_layers)), ""],
                # -3 for ABC stacking: isolated inversions break the mirrors of -3m, and DIFFaX integrates the
                # powder pattern over the Laue class it is given
                "Laue": "-3" if kind == ABC else "6/mmm",
                "Cell": [False, a, a, d, 90.0, 90.0, 120.0, vol],
                "Width": [[width_um or 1.0, width_um or 1.0], [width_um is None, width_um is None]],
                "Sadp": {}, "seqResults": [], "Toler": 0.01, "Transitions": trans, "selInst": "None"}

    def powder(self, layers: dict, two_theta, wavelength_A: float = 1.5405929) -> np.ndarray:
        G2pwd = self._module()
        tt = np.asarray(two_theta, float)
        prof = [tt.copy()] + [np.zeros_like(tt) for _ in range(5)]
        inst = {"I(L2)/I(L1)": [0.0, 0.0, False], "SH/L": [0.002, 0.002, False], "V": [0.0, 0.0, False],
                "Lam": [wavelength_A, wavelength_A, False], "Source": ["CuKa", "?"],
                "Zero": [0.0, 0.0, False], "Lam1": [wavelength_A, wavelength_A, False],
                "Lam2": [wavelength_A, wavelength_A, False],
                "U": [0.0, 0.0, False], "W": [0.0, 0.0, False], "Azimuth": [0.0, 0.0, False],
                "Y": [0.0, 0.0, False], "X": [0.0, 0.0, False], "Type": ["PXC", "PXC", False],
                "Bank": [1.0, 1.0, False], "Polariz.": [0.7, 0.7, False]}
        bkg = [["chebyschev", False, 1, 0.0], {"peaksList": [], "debyeTerms": [], "nPeaks": 0,
                                               "background PWDR": ["", -1.0], "nDebye": 0}]
        G2pwd.CalcStackingPWDR(layers, 1.0, bkg, [float(tt[0]), float(tt[-1])], inst, prof, False)
        return prof[3] - prof[4]


# ------------------------------------------------------------------ registry
def registry() -> Dict[str, object]:
    """Forward models available here: the built-in one, GSAS-II's if installed, and registered ones."""
    out = {"builtin": BuiltinRecursion()}
    if GSASIIDiffax.available():
        out["gsas2"] = GSASIIDiffax()
    try:
        from importlib.metadata import entry_points
        for ep in entry_points(group="volva.forward_models"):
            try:
                obj = ep.load()()
                if hasattr(obj, "rod") or hasattr(obj, "powder"):
                    out[ep.name] = obj
            except Exception:
                continue
    except Exception:  # pragma: no cover
        pass
    return out
