"""
Stacking faults in layered structures (4.2): reflection families and the family fit.

A phase has a stacking model when its space group is that of slab stacking along c:
ABC stacking (R-3m, R3m: P3, O3) or two-layer stacking (P6_3/mmc, P6_3mc: P2, hcp, wurtzite).
Indices are hexagonal, with c along the stacking direction; a rhombohedral cell is converted.

Any fault that only shifts or turns whole layers sideways leaves every reflection with
h - k = 3n sharp, and spreads the others along c* into rods of one breadth B_rod (to first
order the same at every l). A powder line samples the rod radially, so its breadth gains
F * B_rod, where F = |l| / (c d*) = cos(phi) and phi is the angle between d* and c*.

Families
- 00l: size along c (L_c), and strain along c.
- hk0: in-plane size (L_ab). In R-3m every hk0 reflection has h - k = 3n.
- control: h - k = 3n with l != 0 (113, 116, ...). They feel cross strain but not faults, so
  they test the fit; they are not used in it unless no hk0 line is available.
- affected: h - k != 3n with |l| >= FAULT_MIN_L (ABC); in two-layer stacking split by the parity
  of l into "affected, l even" and "affected, l odd", which carry different fault slopes.
- l = 1 (ABC only): 101, 021; reported, not fitted.

The family fit models the Lorentzian part of every used single line as
    beta*_L = K * sqrt((cos(phi) / L_c)^2 + (sin(phi) / L_ab)^2) + F * B_rod   (affected lines only)
(an ellipsoid of revolution about c, the uniaxial size model GSAS-II also uses), with one B_rod
per affected family. Uncertainties come from refitting the model to FAMILY_MC_DRAWS draws of
every line's Monte Carlo breadths. The Gaussian parts give a strain for each family.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Tuple

import numpy as np

from . import constants as C

ABC, TWO_LAYER = "ABC", "two-layer"
STACKING_BY_SG = {166: ABC, 160: ABC, 194: TWO_LAYER, 186: TWO_LAYER}
LAYERS_PER_CELL = {ABC: 3, TWO_LAYER: 2}

F00L, FHK0, FCONTROL, FAFFECTED, FL1 = "00l", "hk0", "control", "affected", "l = 1"
FHK0T = "hk0, h − k ≠ 3n"     # two-layer stacking only: a second-order fault tail (#62)
FEVEN, FODD = "affected, l even", "affected, l odd"
UNAFFECTED = (F00L, FHK0, FCONTROL)


@dataclass
class LineRecord:
    """One single peak of the analysed phase, placed in its family."""
    two_theta: float
    hkl: Tuple[int, int, int]            # hexagonal indices, l > 0 where possible
    label: str
    family: str
    F: float                             # |l| / (c d*) = cos(phi)
    phi_deg: float
    dstar: float                         # 1/nm
    used: bool                           # used for size and strain (p.use)
    in_fit: bool = False
    beta_L: float = np.nan               # 1/nm, Lorentzian part
    beta_L_err: float = np.nan
    beta_G: float = np.nan               # 1/nm, Gaussian part
    beta_G_err: float = np.nan
    model_size: float = np.nan           # 1/nm, the size term of the fitted model at phi
    excess: float = np.nan               # Lorentzian breadth added to the fault-free profile (lorentzian_increment)
    excess_err: float = np.nan
    model_size_err: float = np.nan       # 1/nm, spread of the size term over the Monte Carlo refits
    beta_s_err: float = np.nan           # 1/nm
    strain: float = np.nan               # beta_G / (2 d*)
    strain_err: float = np.nan
    lclass: int = 0                      # ABC: l mod 3 of the l > 0 representative; two-layer: l mod 2
    guided: bool = False
    L_resolved: bool = True              # the Lorentzian part was resolved (4.1's component split)
    beta_s: float = np.nan               # 1/nm, total sample breadth (an upper bound on beta_L)
    snr: float = np.nan                  # fitted area over its standard error
    beta_Lpart: float = np.nan           # 1/nm, 4.1's Lorentzian part (kept when beta_L holds the total)
    excess_sigma: float = np.nan         # 1/nm, the excess's standard deviation in the tests
    cross: float = 0.0                   # 1/nm, the a–c cross-strain term s X when it is in the model (#59)

    @property
    def fault_excess(self) -> float:
        """The excess that the fault term explains: the excess less the cross-strain term."""
        return self.excess - self.cross


@dataclass
class FamilySummary:
    family: str
    lines: List[str]
    size_nm: float = np.nan
    size_err: float = np.nan
    size_what: str = ""
    strain: float = np.nan
    strain_err: float = np.nan
    method: str = ""
    wh_text: str = ""        # the Williamson–Hall fit within the family, for the tables


@dataclass
class StackingResult:
    model: str                           # ABC or two-layer
    phase: str
    a_nm: float
    c_nm: float
    layer_nm: float                      # interlayer spacing d = c / layers per cell
    size_label: str
    K: float
    breadth: str = "Lorentzian parts"        # or "total sample breadths" (see analyse)
    lines: List[LineRecord] = field(default_factory=list)
    families: List[FamilySummary] = field(default_factory=list)
    fit_ok: bool = False
    fit_note: str = ""
    isotropic: bool = False              # L_c = L_ab was imposed
    controls_in_fit: bool = False
    L_c: float = np.nan
    L_c_err: float = np.nan
    L_ab: float = np.nan
    L_ab_err: float = np.nan
    shape: str = "ellipsoid"             # crystallite shape of the size term: ellipsoid or cylinder
    shape_aic: Dict[str, float] = field(default_factory=dict)
    # isotropic strain term S d* (S = 2 e, Williamson–Hall apparent strain e), kept when it is significant
    strain_tested: bool = False
    strain_in_fit: bool = False
    strain_S: float = 0.0
    strain_S_err: float = np.nan
    strain_p: float = np.nan             # p of the F-test that kept or dropped it
    # total-breadth mode: the Lorentzian share of the fault-free breadth (a Voigt), so that fault
    # broadening, which is Lorentzian, is added to the Lorentzian part and not to the total breadth
    base_rho: float = np.nan
    base_g: float = np.nan               # its Gaussian share (gaussian_share(base_rho))
    # a–c cross strain s X (Stephens's S202 term), in the model when the joint fit separated it (#59)
    cross_in_fit: bool = False
    cross_s: float = 0.0
    cross_s_err: float = np.nan
    B_rod: Dict[str, float] = field(default_factory=dict)       # per affected family, 1/nm
    B_rod_err: Dict[str, float] = field(default_factory=dict)
    B_rod_draws: Dict[str, np.ndarray] = field(default_factory=dict, repr=False)
    chi2: float = np.nan
    dof: int = 0
    notes: List[str] = field(default_factory=list)
    # every line of the phase in the scan: (hkl, two_theta, family, F, phi, dstar)
    all_lines: List[tuple] = field(default_factory=list, repr=False)
    # filled in by the fault analysis (faults.py)
    faults: Optional[object] = None

    def family_fit_text(self, f: "FamilySummary") -> str:
        """What the family fit gives for a family: its size, or its fault breadth."""
        if np.isfinite(f.size_nm):
            return f"{self.size_label} {f.size_nm:.1f} ± {f.size_err:.1f} nm"
        if f.family in self.B_rod:
            return f"B_rod {1000 * self.B_rod[f.family]:.1f} ± {1000 * self.B_rod_err[f.family]:.1f} × 10⁻³ nm⁻¹"
        return "—"

    def family_role(self, f: "FamilySummary") -> str:
        in_fit = {r.label: r.in_fit for r in self.lines}
        if any(in_fit.get(x) for x in f.lines):
            return "in the fit"
        return "tests the fit" if f.family == FCONTROL else "reported only"

    def lines_in(self, fam) -> List[LineRecord]:
        return [r for r in self.lines if r.family == fam]

    @property
    def cylinder_D(self):
        """Cylinder diameter (nm) from the in-plane <L>vol, when the cylinder model was chosen."""
        return 3 * np.pi * self.L_ab / 8 if self.shape == "cylinder" and np.isfinite(self.L_ab) else None

    def size_term(self, phi_deg):
        """The fitted size term K / <L>vol (1/nm) in direction phi."""
        return self.K * size_term(self.shape, phi_deg, 1.0 / self.L_c, 1.0 / self.L_ab)

    def add_lorentzian(self, base, inc):
        """Breadth of a line whose fault-free breadth is `base`, with a Lorentzian `inc` added."""
        return add_lorentzian(base, inc, self.base_rho, self.base_g)

    def predict(self, r: "LineRecord") -> float:
        """The family model's breadth for a line: fault-free term plus its family's fault term."""
        return float(self.add_lorentzian(r.model_size, r.F * self.B_rod.get(r.family, 0.0) + r.cross))

    def to_dict(self) -> dict:
        return dict(model=self.model, phase=self.phase, a_nm=self.a_nm, c_nm=self.c_nm, layer_nm=self.layer_nm,
                    breadth=self.breadth,
                    size_label=self.size_label, K=self.K, fit_ok=self.fit_ok, fit_note=self.fit_note,
                    isotropic=self.isotropic, controls_in_fit=self.controls_in_fit,
                    L_c_nm=self.L_c, L_c_err_nm=self.L_c_err, L_ab_nm=self.L_ab, L_ab_err_nm=self.L_ab_err,
                    shape=self.shape, shape_aic=dict(self.shape_aic),
                    cylinder_D_nm=self.cylinder_D, cylinder_H_nm=self.L_c if self.shape == "cylinder" else None,
                    strain_tested=self.strain_tested, strain_in_fit=self.strain_in_fit,
                    strain_e=self.strain_S / 2, strain_e_err=self.strain_S_err / 2, strain_p=self.strain_p,
                    base_lorentzian_share=self.base_rho,
                    cross_in_fit=self.cross_in_fit, cross_s_per_nm=self.cross_s, cross_s_err_per_nm=self.cross_s_err,
                    B_rod_per_nm={k: float(v) for k, v in self.B_rod.items()},
                    B_rod_err_per_nm={k: float(v) for k, v in self.B_rod_err.items()},
                    chi2=self.chi2, dof=self.dof, notes=list(self.notes),
                    families=[f.__dict__ for f in self.families],
                    lines=[{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.__dict__.items()}
                           for r in self.lines],
                    faults=self.faults.to_dict() if self.faults is not None else None)


# ------------------------------------------------------------------ geometry
def stacking_kind(phase) -> Optional[str]:
    try:
        return STACKING_BY_SG.get(int(phase.spacegroup.number))
    except Exception:
        return None


def _rhombohedral_axes(cell) -> bool:
    a, b, c, al, be, ga = cell
    return abs(a - b) < 1e-6 and abs(b - c) < 1e-6 and abs(al - 90) > 1e-3 and abs(al - be) < 1e-6


def hexagonal_cell(cell) -> Tuple[float, float]:
    """(a, c) in Å of the hexagonal cell, from a hexagonal or a rhombohedral (obverse) cell."""
    a, b, c, al, be, ga = cell
    if _rhombohedral_axes(cell):
        ca = np.cos(np.radians(al))
        a_h = a * np.sqrt(2 * (1 - ca))
        c_h = a * np.sqrt(3 * (1 + 2 * ca))
        return float(a_h), float(c_h)
    return float(a), float(c)


def hexagonal_hkl(hkl, cell) -> Tuple[int, int, int]:
    h, k, l = hkl
    if _rhombohedral_axes(cell):
        return (h - k, k - l, h + k + l)
    return (int(h), int(k), int(l))


def _positive_l(hkl) -> Tuple[int, int, int]:
    h, k, l = hkl
    return (-h, -k, -l) if l < 0 else (h, k, l)


def classify(hkl, kind: str) -> str:
    h, k, l = hkl
    if h == 0 and k == 0:
        return F00L
    if l == 0:
        # In two-layer stacking the (hk) rods with h - k != 3n pass through l = 0, so these lines are
        # broadened along c* like the affected ones; F = 0 removes this to first order only. The powder
        # average of the rod puts a tail on the high-angle side: on the built-in recursion the integral
        # breadth of 100 grows by about 8 % at B_rod = 0.15 nm^-1 (p = 0.05) over a 0.04 nm^-1 size breadth.
        if kind == TWO_LAYER and (h - k) % 3 != 0:
            return FHK0T
        return FHK0
    if (h - k) % 3 == 0:
        return FCONTROL
    if kind == ABC:
        return FL1 if abs(l) < C.FAULT_MIN_L else FAFFECTED
    return FEVEN if l % 2 == 0 else FODD


def geometry(hkl, a_nm, c_nm) -> Tuple[float, float, float]:
    """(d* in 1/nm, F = |l|/(c d*), phi in degrees) for hexagonal indices."""
    h, k, l = hkl
    dz = abs(l) / c_nm
    dxy = np.sqrt(4.0 / 3.0 * (h * h + h * k + k * k)) / a_nm
    ds = float(np.hypot(dxy, dz))
    F = dz / ds if ds > 0 else 0.0
    return ds, float(F), float(np.degrees(np.arctan2(dxy, dz)))


def affected_families(kind) -> Tuple[str, ...]:
    return (FAFFECTED,) if kind == ABC else (FEVEN, FODD)


# ------------------------------------------------------------------ the fit
def _voigt_beta(bL, bG):
    """Integral breadth of a Voigt from its Lorentzian and Gaussian integral breadths (Langford, 1978)."""
    from scipy.special import erfcx
    bL, bG = np.asarray(bL, float), np.asarray(bG, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(bG > 0, bG / erfcx(np.where(bG > 0, bL / (np.sqrt(np.pi) * np.where(bG > 0, bG, 1.0)), 0.0)),
                       bL)
    return out


def gaussian_share(rho) -> float:
    """g with Voigt(rho, g) = 1: the Gaussian integral breadth of a Voigt of unit breadth whose Lorentzian
    integral breadth is rho. A Voigt's breadth scales with its components, so g fixes its shape."""
    from scipy.optimize import brentq
    if not np.isfinite(rho):
        return np.nan
    if rho >= 1.0:
        return 0.0
    return float(brentq(lambda g: float(_voigt_beta(rho, g)) - 1.0, 1e-12, 1.0))


def add_lorentzian(base, inc, rho, g=None):
    """Integral breadth when a Lorentzian of breadth `inc` is added to a Voigt of breadth `base` whose
    Lorentzian share is rho: the Lorentzian parts add and the Gaussian part is unchanged, which is exact
    for Voigt profiles (their Fourier coefficients multiply). With rho NaN the breadths simply add."""
    if not np.isfinite(rho):
        return base + inc
    if g is None:
        g = gaussian_share(rho)
    return _voigt_beta(rho * base + inc, g * base)


def lorentzian_increment(obs, base, rho, g=None):
    """The Lorentzian breadth that, added to `base`, gives `obs` (inverse of add_lorentzian)."""
    from scipy.optimize import brentq
    if not np.isfinite(rho):
        return obs - base
    if not (np.isfinite(obs) and np.isfinite(base)) or obs <= 0 or base <= 0:
        return np.nan
    if g is None:
        g = gaussian_share(rho)
    f = lambda x: float(add_lorentzian(base, x, rho, g)) - obs
    # A line narrower than the base profile has a negative increment. The Voigt breadth keeps falling
    # smoothly as the Lorentzian part goes below zero, so the bracket is widened downwards instead of
    # clamping: a clamp would make the excess insensitive to the line's own breadth and its error
    # vanish (review of #67, finding 1).
    lo, hi = -rho * base, max(2.0 * obs, base)
    step = max(base, 1e-12)
    while f(lo) > 0:
        lo -= step
        step *= 2.0
        if step > 1e6 * max(base, obs):
            return np.nan
    while f(hi) < 0:
        hi *= 2.0
    return float(brentq(f, lo, hi))


# ------------------------------------------------------------------ crystallite shapes
ELLIPSOID, CYLINDER = "ellipsoid", "cylinder"


def _cyl_lvol(phi, h, ny=201, nu=601):
    """<L>vol / H for a cylinder (axis along c, height H, diameter D = H / h) along a direction phi (rad)
    from its axis: the integral over the projected area of chord length squared, over the volume."""
    R, H = 0.5 / h, 1.0
    s, c = np.sin(phi), np.cos(phi)
    y = np.linspace(-R, R, ny)[:, None]
    w = np.sqrt(np.clip(R * R - y * y, 0, None))
    umax = R * c + H / 2 * s
    u = np.linspace(-umax, umax, nu)[None, :]
    if s < 1e-9:
        L = np.where(u * u + y * y <= R * R, H, 0.0)
    elif c < 1e-9:
        L = np.where(np.abs(u) <= H / 2, 2 * w, 0.0) * np.ones_like(u)
    else:
        lo = np.maximum((-u * c - w) / s, (u * s - H / 2) / c)
        hi = np.minimum((-u * c + w) / s, (u * s + H / 2) / c)
        L = np.clip(hi - lo, 0, None)
    return float((L ** 2).sum() / L.sum())


CYL_H_MIN, CYL_H_MAX = 1e-3, 1e3      # H / D range of the table; beyond it, its edge rows
_CYL_LH = np.linspace(np.log(CYL_H_MIN), np.log(CYL_H_MAX), 81)
_CYL_PSI = np.linspace(0.0, 90.0, 91)
CYL_TABLE_FILE = os.path.join(os.path.dirname(__file__), "cylinder_table.npy")


def _cyl_limit(h, phi):
    """max(cos phi, (3 pi h / 8) sin phi): H / <L>vol in the slab and rod limits (H = 1, D = 1 / h)."""
    return np.maximum(np.cos(np.radians(phi)), 3 * np.pi * h / 8 * np.sin(np.radians(phi)))


def _cyl_psi(h, phi):
    """The table's angle: psi = atan((3 pi h / 8) tan phi), which puts the change from face-bound to
    side-bound chords at psi = 45 degrees whatever the aspect ratio, so that the table stays accurate
    when that change falls within a fraction of a degree of phi = 0 (rods) or 90 (slabs)."""
    return np.degrees(np.arctan2(3 * np.pi * h / 8 * np.sin(np.radians(phi)), np.cos(np.radians(phi))))


def build_cylinder_table() -> np.ndarray:
    """ln(<L>vol / H x the limit form) on the grid (ln H/D, psi); about 7 s. Stored in cylinder_table.npy."""
    out = np.empty((len(_CYL_LH), len(_CYL_PSI)))
    for i, a in enumerate(_CYL_LH):
        h = np.exp(a)
        for j, q in enumerate(_CYL_PSI):
            phi = np.degrees(np.arctan(np.tan(np.radians(q)) / (3 * np.pi * h / 8))) if q < 90 else 90.0
            out[i, j] = np.log(_cyl_lvol(np.radians(phi), h) * _cyl_limit(h, phi))
    return out


@lru_cache(maxsize=1)
def _cyl_table():
    """Interpolator of build_cylinder_table(); read from the package file, or built if it is missing."""
    from scipy.interpolate import RegularGridInterpolator
    tab = None
    if os.path.exists(CYL_TABLE_FILE):
        tab = np.load(CYL_TABLE_FILE)
        if tab.shape != (len(_CYL_LH), len(_CYL_PSI)) or not np.all(np.isfinite(tab)):
            raise ValueError(f"{CYL_TABLE_FILE} is damaged; delete it to have it rebuilt")
    if tab is None:
        tab = build_cylinder_table()
    return RegularGridInterpolator((_CYL_LH, _CYL_PSI), tab)


def size_term(shape, phi_deg, u, v):
    """1 / <L>vol (1/nm) in direction phi from c, for L_c = 1/u along c and L_ab = 1/v in the plane.

    ellipsoid: hypot(u cos phi, v sin phi), exact for an ellipsoid of revolution.
    cylinder:  height H = L_c and diameter D = 3 pi L_ab / 8 (a disc's in-plane <L>vol is 8D/3pi),
               with <L>vol(phi) from chord lengths (cf. Langford & Louër, 1982, J. Appl. Cryst. 15, 20),
               interpolated to better than 0.1 % for 0.001 <= H/D <= 1000."""
    phi = np.asarray(phi_deg, float)
    u, v = np.asarray(u, float), np.asarray(v, float)
    if shape != CYLINDER:
        return np.hypot(np.cos(np.radians(phi)) * u, np.sin(np.radians(phi)) * v)
    phi = np.clip(phi, 0.0, 90.0)
    u, v, phi = np.broadcast_arrays(u, v, phi)
    shp = u.shape
    with np.errstate(divide="ignore", invalid="ignore"):
        h = 8.0 * v / (3.0 * np.pi * u)            # H / D
    # The table holds <L>vol x the slab-and-rod limit form against psi, which places the change from
    # face-bound to side-bound chords at 45 degrees for any aspect ratio. Beyond H/D = 0.001 or 1000 that
    # ratio no longer changes with H/D at fixed psi, so the edge row is used at the true psi (better than
    # 0.04 % to H/D = 1e-5 and 1e5). A finite u = 0 or v = 0 is the infinite slab or rod itself:
    # max(u cos phi, v sin phi).
    ok = np.isfinite(h) & (h > 0)
    out = np.array(np.maximum(u * np.cos(np.radians(phi)), v * np.sin(np.radians(phi))), dtype=float, ndmin=1)
    u, v, phi, h, ok = (np.atleast_1d(a) for a in (u, v, phi, h, ok))
    if np.any(ok):
        hi, qi = h[ok], phi[ok]
        lh = np.clip(np.log(hi), np.log(CYL_H_MIN), np.log(CYL_H_MAX))
        corr = np.exp(_cyl_table()(np.stack([lh, _cyl_psi(hi, qi)], axis=-1)))   # f x limit
        out[ok] = u[ok] * _cyl_limit(hi, qi) / corr
    return out.reshape(shp) if shp else float(out[0])


def cylinder_outside(u, v) -> bool:
    """True when H / D lies beyond the tabulated range, where its edge rows are used."""
    if not (u > 0):
        return True
    h = 8.0 * v / (3.0 * np.pi * u)
    return not (CYL_H_MIN <= h <= CYL_H_MAX)


def _nsize(iso):
    return 1 if iso else 2


def cross_shape(r) -> float:
    """X = d*(xy) d*(z) / d* = d* sin(phi) cos(phi): how an a–c cross strain (Stephens's S202 term)
    broadens a line, per unit of its coefficient s."""
    return float(np.sin(np.radians(r.phi_deg)) * np.cos(np.radians(r.phi_deg)) * r.dstar)


def _model(params, rows, fams, K, iso, strain=False, rho=np.nan, g=np.nan, shape=ELLIPSOID, cross=False):
    """Breadth of each line (1/nm): size term of the shape, + S d* if strain, + a Lorentzian F B_rod for
    affected lines, + a Lorentzian s X for every line if cross (an a–c cross strain, #59)."""
    u = params[0]
    v = params[0] if iso else params[1]
    off = _nsize(iso)
    S = params[off] if strain else 0.0
    off += 1 if strain else 0
    s = params[off + len(fams)] if cross else 0.0
    out = []
    phis = np.array([r.phi_deg for r in rows])
    sizes = K * size_term(shape, phis, u, v)
    for r, sz in zip(np.atleast_1d(rows), np.atleast_1d(sizes)):
        m = sz + S * r.dstar
        inc = (r.F * params[off + fams.index(r.family)] if r.family in fams else 0.0) \
            + (s * cross_shape(r) if cross else 0.0)
        if r.family in fams or inc != 0.0:
            m = add_lorentzian(m, inc, rho, g)
        out.append(m)
    return np.array(out, float)


def _npar(iso, strain, fams, cross) -> int:
    return _nsize(iso) + (1 if strain else 0) + len(fams) + (1 if cross else 0)


def _fit(y, sig, rows, fams, K, iso, x0=None, strain=False, rho=np.nan, shape=ELLIPSOID, cross=False):
    g = gaussian_share(rho)
    from scipy.optimize import least_squares
    ns = _nsize(iso)
    n = _npar(iso, strain, fams, cross)
    if x0 is None:
        x0 = np.full(n, 0.0)
        x0[:ns] = max(np.median(y), 1e-3) / max(K, 1e-9)
        x0[ns:] = 1e-3
    res = least_squares(lambda p: (_model(p, rows, fams, K, iso, strain, rho, g, shape, cross) - y) / sig, x0,
                        bounds=(np.zeros(n), np.full(n, np.inf)), method="trf")
    _fit.last_jac = res.jac
    return res.x, float(np.sum(res.fun ** 2))


def _strain_needed(y, sig, rows, fams, K, iso, rho=np.nan, shape=ELLIPSOID) -> Tuple[bool, float]:
    """F-test: does an isotropic strain term S d* improve the family fit significantly?

    The term is offered only when the lines span a factor of 1.5 or more in d* (otherwise S d* cannot
    be told from the size term) and the fit keeps at least two degrees of freedom."""
    from scipy.stats import f as _f
    ds = np.array([r.dstar for r in rows])
    n0 = _nsize(iso) + len(fams)
    if len(rows) < n0 + 3 or ds.max() < C.FAMILY_STRAIN_DSTAR_SPAN * ds.min():
        return False, np.nan
    _, chi0 = _fit(y, sig, rows, fams, K, iso, rho=rho, shape=shape)
    _, chi1 = _fit(y, sig, rows, fams, K, iso, strain=True, rho=rho, shape=shape)
    dof1 = len(rows) - n0 - 1
    if chi1 <= 0 or chi0 <= chi1:
        return False, 1.0
    F = (chi0 - chi1) / (chi1 / dof1)
    p = float(_f.sf(F, 1, dof1))
    return p < C.FAMILY_STRAIN_P, p


@dataclass
class _Solution:
    """One least-squares solution of the family model, with its Monte Carlo refits."""
    rows: list
    fams: tuple
    strain: bool
    shape: str
    cross: bool
    iso: bool
    p: np.ndarray
    perr: np.ndarray
    P: np.ndarray
    chi2: float
    dof: int


def _solve(st: StackingResult, rows, fams, strain, shape, rho, peaks_by_label, n_draws, cross=False) -> _Solution:
    """Fit the model to `rows`, with linearised errors (scaled by the Birge ratio when the scatter exceeds
    the line sigmas) and a Monte Carlo refit to draws of every line's breadth."""
    iso = st.isotropic
    y = np.array([r.beta_L for r in rows])
    sig = np.array([line_sigma(r) for r in rows])
    npar = _npar(iso, strain, fams, cross)
    p, chi2 = _fit(y, sig, rows, fams, st.K, iso, strain=strain, rho=rho, shape=shape, cross=cross)
    dof = len(rows) - npar
    try:
        J = _fit.last_jac
        cov = np.linalg.inv(J.T @ J) * max(1.0, chi2 / max(dof, 1))
        perr = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        perr = np.full(npar, np.nan)
    draws = []
    for r in rows:
        pk = peaks_by_label[r.label]
        d = pk.mc.get("beta_s" if st.breadth.startswith("total") else "beta_Ls")
        conv = np.cos(pk.theta) / pk_lambda(pk)
        draws.append(np.asarray(d)[:n_draws] * conv if d is not None and len(d) else np.full(n_draws, r.beta_L))
    nd = min(len(d) for d in draws)
    P = np.empty((nd, npar))
    for j in range(nd):
        yj = np.array([d[j] for d in draws])
        P[j], _ = _fit(yj, sig, rows, fams, st.K, iso, x0=p.copy(), strain=strain, rho=rho, shape=shape,
                       cross=cross)
    return _Solution(rows=list(rows), fams=tuple(fams), strain=strain, shape=shape, cross=cross, iso=iso,
                     p=p, perr=perr, P=P, chi2=float(chi2), dof=int(dof))


def _apply(st: StackingResult, sol: _Solution) -> None:
    """Take sizes, strain, fault and cross-strain terms from a solution, and recompute every line's
    fault-free breadth and excess."""
    p, P, perr = sol.p, sol.P, sol.perr
    iso = sol.iso
    for r in st.lines:
        r.in_fit = False
    for r in sol.rows:
        r.in_fit = True
    st.shape, st.strain_in_fit = sol.shape, sol.strain
    st.chi2, st.dof = sol.chi2, sol.dof
    st.B_rod, st.B_rod_err, st.B_rod_draws = {}, {}, {}
    with np.errstate(divide="ignore"):
        Lc = 1.0 / P[:, 0]
        Lab = 1.0 / (P[:, 0] if iso else P[:, 1])
    u, v = p[0], (p[0] if iso else p[1])
    st.L_c = float(1.0 / u) if u > 0 else np.inf
    st.L_ab = float(1.0 / v) if v > 0 else np.inf
    su, sv = perr[0], (perr[0] if iso else perr[1])
    st.L_c_err = float(np.nanmax([_robust_sd(Lc), su / u ** 2 if u > 0 else np.nan]))
    st.L_ab_err = float(np.nanmax([_robust_sd(Lab), sv / v ** 2 if v > 0 else np.nan]))
    off = _nsize(iso)
    S_draws = np.zeros(len(P))
    st.strain_S, st.strain_S_err = 0.0, np.nan
    if sol.strain:
        st.strain_S = float(p[off])
        st.strain_S_err = float(np.nanmax([np.std(P[:, off]), perr[off]]))
        S_draws = P[:, off]
        off += 1
    for i, f in enumerate(sol.fams):
        st.B_rod[f] = float(p[off + i])
        mc_sd = float(np.std(P[:, off + i]))
        lin = float(perr[off + i]) if np.isfinite(perr[off + i]) else 0.0
        # widen the draws so that their spread matches the larger of the two estimates
        scale = max(1.0, lin / mc_sd) if mc_sd > 0 else 1.0
        st.B_rod_draws[f] = p[off + i] + (P[:, off + i] - np.mean(P[:, off + i])) * scale
        st.B_rod_err[f] = float(max(mc_sd, lin))
    st.cross_in_fit = sol.cross
    st.cross_s, st.cross_s_err = 0.0, np.nan
    if sol.cross:
        k = off + len(sol.fams)
        st.cross_s = float(p[k])
        st.cross_s_err = float(np.nanmax([np.std(P[:, k]), perr[k]]))
    if sol.shape == CYLINDER and cylinder_outside(u, v):
        h = 8.0 * v / (3.0 * np.pi * u) if u > 0 else np.inf
        st.notes.append(f"The cylinder's aspect ratio H/D = {h:.3g} lies beyond the tabulated range "
                        f"({CYL_H_MIN:g} to {CYL_H_MAX:g}); the table's edge row is used, which holds well beyond it.")
    st.fit_ok = True
    for r in st.lines:
        if not np.isfinite(r.beta_L):
            continue
        # the fault-free breadth: size term plus the strain term when it is in the fit
        r.model_size = float(st.K * size_term(sol.shape, r.phi_deg, u, v) + st.strain_S * r.dstar)
        size_draws = st.K * size_term(sol.shape, r.phi_deg, P[:, 0], P[:, 0] if iso else P[:, 1]) \
            + S_draws * r.dstar
        r.model_size_err = float(np.std(size_draws))
        r.cross = st.cross_s * cross_shape(r)
        # the excess is the Lorentzian breadth added to the fault-free profile; in total-breadth mode it is
        # found by inverting add_lorentzian, and its errors scale with that inversion's derivatives
        g = st.base_g
        r.excess = float(lorentzian_increment(r.beta_L, r.model_size, st.base_rho, g))
        h = 1e-4 * max(r.beta_L, 1e-6)
        j_obs = (lorentzian_increment(r.beta_L + h, r.model_size, st.base_rho, g) - r.excess) / h
        j_base = (lorentzian_increment(r.beta_L, r.model_size + h, st.base_rho, g) - r.excess) / h
        r.excess_err = float(np.hypot(j_obs * r.beta_L_err, j_base * r.model_size_err))
        r.excess_sigma = float(np.hypot(j_obs * line_sigma(r), j_base * r.model_size_err))


def family_fit(st: StackingResult, peaks_by_label, n_draws: int, seed: int = 0) -> None:
    """Fit the size model (ellipsoid or cylinder), an optional strain term and the fault term(s) to the
    used single lines (in place)."""
    kind = st.model
    fams_all = affected_families(kind)
    used = [r for r in st.lines if r.used and r.family != FL1 and np.isfinite(r.beta_L)]
    unaff = [r for r in used if r.family in (F00L, FHK0)]
    tail = [r for r in used if r.family == FHK0T]
    if tail and not any(r.family == FHK0 for r in unaff):
        unaff = unaff + tail
        st.notes.append("No hk0 line with h − k = 3n is available, so hk0 lines with h − k ≠ 3n are used for the "
                        "in-plane size; they carry a second-order fault tail, so L_ab may be understated when the "
                        "fault probability is large.")
    ctrl = [r for r in used if r.family == FCONTROL]
    aff = [r for r in used if r.family in fams_all]
    if not any(r.family in (FHK0, FHK0T) for r in unaff) and ctrl:
        unaff = unaff + ctrl
        st.controls_in_fit = True
        st.notes.append("No hk0 line is available, so the control lines (h − k = 3n, l ≠ 0) are used in the fit "
                        "and cannot test it.")
    fit_rows = unaff + aff
    fams = tuple(f for f in fams_all if any(r.family == f for r in aff))
    if len(fit_rows) < 2:
        st.fit_note = "fewer than two usable single lines"
        return
    st.isotropic = not any(r.phi_deg > 45.0 for r in unaff)
    if st.isotropic:
        st.notes.append("No unaffected line lies more than 45° from c*, so L_c and L_ab cannot be told apart: "
                        "an isotropic size (L_c = L_ab) is imposed.")
    npar = _npar(st.isotropic, False, fams, False)
    if len(fit_rows) <= npar:
        st.fit_note = f"{len(fit_rows)} usable single lines for {npar} parameters"
        return
    y = np.array([r.beta_L for r in fit_rows])
    sig = np.array([line_sigma(r) for r in fit_rows])
    if st.breadth.startswith("total"):
        st.base_rho = _base_rho(unaff)
        if not np.isfinite(st.base_rho):
            st.notes.append("No unaffected line has a resolved Lorentzian part, so the fault term is added to "
                            "the total breadths directly, which understates it when the lines are partly Gaussian.")
    rho = st.base_rho
    st.base_g = gaussian_share(rho)
    # Each shape gets its own strain test and its Akaike criterion (chi2 + 2k). The ellipsoid is the default;
    # the cylinder is taken only when its criterion is lower by more than SHAPE_DELTA_AIC (Burnham and
    # Anderson, 2002: a difference of 2 or less does not tell the models apart).
    tried = {}
    for shape in ((ELLIPSOID,) if st.isotropic else (ELLIPSOID, CYLINDER)):
        strain_s, sp = _strain_needed(y, sig, fit_rows, fams, st.K, st.isotropic, rho, shape)
        k = npar + (1 if strain_s else 0)
        _, chi_s = _fit(y, sig, fit_rows, fams, st.K, st.isotropic, strain=strain_s, rho=rho, shape=shape)
        st.shape_aic[shape] = float(chi_s + 2 * k)
        tried[shape] = (strain_s, sp)
    shape = ELLIPSOID
    if CYLINDER in st.shape_aic and st.shape_aic[ELLIPSOID] - st.shape_aic[CYLINDER] > C.SHAPE_DELTA_AIC:
        shape = CYLINDER
    if len(st.shape_aic) > 1:
        d = st.shape_aic[ELLIPSOID] - st.shape_aic[CYLINDER]
        st.notes.append(f"Crystallite shape: {shape} (Akaike criterion, ellipsoid minus cylinder: {d:+.1f}; the "
                        f"cylinder is taken only when this exceeds {C.SHAPE_DELTA_AIC:g}).")
    strain, st.strain_p = tried[shape]
    st.strain_tested = bool(np.isfinite(st.strain_p))
    sol = _solve(st, fit_rows, fams, strain, shape, rho, peaks_by_label, n_draws)
    _apply(st, sol)


def joint_refit(st: StackingResult, peaks_by_label, control_labels, n_draws: int):
    """Refit the family model with an a–c cross strain s X added to every line (#59), on the family fit's
    lines plus the control lines that are usable. Returns (summary, solution); the solution is applied
    with `use_solution` when the faults separate from the cross strain.

    The faults are separated when cross strain alone (the fault terms held at zero) is rejected, by a
    chi-square difference on as many degrees of freedom as there are fault terms (Birge-scaled when the
    full fit's scatter exceeds the line sigmas), at p < JOINT_P, and the primary fault term is resolved at
    FAULT_SIGNIFICANCE sigma with the cross strain free."""
    from scipy.stats import chi2 as _chi2
    fams = tuple(st.B_rod)
    if not st.fit_ok or not fams:
        return dict(tested=False, note="no family fit"), None
    rows = [r for r in st.lines if r.in_fit]
    rows += [r for r in st.lines if r.family == FCONTROL and r.label in control_labels and not r.in_fit
             and r.used and np.isfinite(r.beta_L)]
    tested = [r for r in rows if r.family in fams or r.family == FCONTROL]
    dxy = np.array([np.sin(np.radians(r.phi_deg)) * r.dstar for r in tested])
    npar = _npar(st.isotropic, st.strain_in_fit, fams, True)
    if len(rows) <= npar:
        return dict(tested=False, note=f"{len(rows)} lines for {npar} parameters"), None
    spread = np.ptp(dxy) / max(np.mean(dxy), 1e-9) if len(dxy) else 0.0
    if spread < C.JOINT_DXY_SPREAD:
        return dict(tested=False, note="every line has the same in-plane d* (|hk|), so faults and cross strain "
                                       "broaden them in the same proportion and cannot be told apart"), None
    rho = st.base_rho
    sol = _solve(st, rows, fams, st.strain_in_fit, st.shape, rho, peaks_by_label, n_draws, cross=True)
    y = np.array([r.beta_L for r in rows])
    sig = np.array([line_sigma(r) for r in rows])
    _, chi2_alt = _fit(y, sig, rows, (), st.K, st.isotropic, strain=st.strain_in_fit, rho=rho, shape=st.shape,
                       cross=True)
    scale = max(1.0, sol.chi2 / max(sol.dof, 1))
    dchi2 = max(chi2_alt - sol.chi2, 0.0) / scale
    pval = float(_chi2.sf(dchi2, len(fams)))
    off = _nsize(st.isotropic) + (1 if st.strain_in_fit else 0)
    B = {f: float(sol.p[off + i]) for i, f in enumerate(fams)}
    B_err = {f: float(max(np.std(sol.P[:, off + i]), sol.perr[off + i] if np.isfinite(sol.perr[off + i]) else 0))
             for i, f in enumerate(fams)}
    k = off + len(fams)
    s_val = float(sol.p[k])
    s_err = float(np.nanmax([np.std(sol.P[:, k]), sol.perr[k]]))
    primary = FEVEN if FEVEN in fams else fams[0]
    sep = bool(pval < C.JOINT_P and B[primary] > C.FAULT_SIGNIFICANCE * B_err[primary])
    # The separation must not rest on one control line: control lines sit among broader affected lines,
    # whose tails can distort a breadth that still passes the clearance test. Leaving out each control
    # line in turn, cross strain alone must still be rejected and the fault term must stay within
    # FAULT_SIGNIFICANCE sigma of the full fit.
    fragile = []
    if sep:
        for r in [r for r in rows if r.family == FCONTROL]:
            keep = [q for q in rows if q is not r]
            yk = np.array([q.beta_L for q in keep])
            sk = np.array([line_sigma(q) for q in keep])
            pk, ck = _fit(yk, sk, keep, fams, st.K, st.isotropic, x0=sol.p.copy(), strain=st.strain_in_fit,
                          rho=rho, shape=st.shape, cross=True)
            _, ak = _fit(yk, sk, keep, (), st.K, st.isotropic, strain=st.strain_in_fit, rho=rho, shape=st.shape,
                         cross=True)
            dk = max(ak - ck, 0.0) / max(1.0, ck / max(len(keep) - npar, 1))
            bk = pk[off + fams.index(primary)]
            if _chi2.sf(dk, len(fams)) >= C.JOINT_P or abs(bk - B[primary]) > C.FAULT_SIGNIFICANCE * B_err[primary]:
                fragile.append(r.label)
    if fragile:
        sep = False
    info = dict(tested=True, B=B, B_err=B_err, cross_strain_per_nm=s_val, cross_strain_err=s_err,
                chi2=float(sol.chi2), dof=int(sol.dof), chi2_cross_strain_only=float(chi2_alt),
                delta_chi2=float(dchi2), p=pval, lines=[r.label for r in rows], separates=sep, families=list(fams),
                fragile=fragile)
    if fragile:
        info["note"] = ("the separation rests on " + ", ".join(fragile) + ": without it, faults and cross strain are "
                        "no longer told apart, or the fault term moves by more than 2σ")
    return info, sol


def use_solution(st: StackingResult, sol) -> None:
    """Make a joint (faults plus cross strain) solution the family model."""
    _apply(st, sol)


def line_sigma(r: LineRecord) -> float:
    """Standard deviation given to a line's Lorentzian breadth in the fit and the tests.

    When 4.1's split gave the line no significant Lorentzian part (its sample breadth went to the
    Gaussian part, so beta_L = 0 with no spread), the Lorentzian breadth is only known to lie between
    zero and the total sample breadth, and that is its uncertainty."""
    s = max(r.beta_L_err, C.LINE_SIGMA_FLOOR * abs(r.beta_L), 1e-4)
    if np.isfinite(r.snr) and 0 < r.snr < C.LINE_SIGMA_SNR_REF:
        s *= C.LINE_SIGMA_SNR_REF / r.snr
    if not r.L_resolved:
        s = max(s, r.beta_s if np.isfinite(r.beta_s) else 0.0)
    return float(s)


def _base_rho(rows) -> float:
    """Median Lorentzian share (beta_L / beta) of the unaffected lines whose Lorentzian part was resolved."""
    v = [r.beta_Lpart / r.beta_s for r in rows
         if np.isfinite(r.beta_Lpart) and np.isfinite(r.beta_s) and r.beta_s > 0 and r.beta_Lpart > 0]
    return float(np.clip(np.median(v), 0.0, 1.0)) if v else np.nan


def _robust_sd(x) -> float:
    """Half the 16–84 % range of the draws. Infinite draws (a size the draw left unbounded) are kept,
    so that an unbounded size gives an infinite spread instead of an understated one (#62)."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if len(x) < 3:
        return np.nan
    x = np.sort(x)
    q16, q84 = x[int(np.floor(0.16 * (len(x) - 1)))], x[int(np.ceil(0.84 * (len(x) - 1)))]
    return float((q84 - q16) / 2) if np.isfinite(q84) and np.isfinite(q16) else np.inf


def pk_lambda(pk) -> float:
    """Kα1 wavelength in nm, from the peak's d and theta."""
    return float(2 * pk.d_nm * np.sin(pk.theta))


def _family_summaries(st: StackingResult, peaks_by_label, lam, K) -> None:
    from .methods import williamson_hall
    fams = [F00L, FHK0, FHK0T, FCONTROL] + list(affected_families(st.model)) + ([FL1] if st.model == ABC else [])
    for f in fams:
        rows = [r for r in st.lines_in(f) if r.used]
        if not rows:
            continue
        s = FamilySummary(family=f, lines=[r.label for r in rows])
        if f == F00L and np.isfinite(st.L_c):
            s.size_nm, s.size_err, s.size_what = st.L_c, st.L_c_err, "L_c (family fit)"
        elif f == FHK0 and np.isfinite(st.L_ab):
            s.size_nm, s.size_err, s.size_what = st.L_ab, st.L_ab_err, "L_ab (family fit)"
        ok = [r for r in rows if np.isfinite(r.strain)]
        if ok:
            w = np.array([1.0 / max(r.strain_err, 1e-6) ** 2 for r in ok])
            e = np.array([r.strain for r in ok])
            s.strain = float(np.sum(w * e) / np.sum(w))
            s.strain_err = float(1.0 / np.sqrt(np.sum(w)))
        if len(rows) >= C.MIN_PEAKS_LINEAR:
            wh = williamson_hall([peaks_by_label[r.label] for r in rows], lam, K)
            if wh.success:
                s.method = f"Williamson–Hall within the family: {wh.size_text()}, strain {wh.strain_text()}"
                s.wh_text = f"{wh.size_text()}; strain {wh.strain_text()}"
            else:
                msg = (wh.message or "no size from the intercept").rstrip(".")
                msg = msg[0].lower() + msg[1:]
                s.method = f"Williamson–Hall within the family: {msg}"
                s.wh_text = f"— ({msg})"
        if not s.method:
            s.method = (f"per line ({len(rows)} line{'s' if len(rows) > 1 else ''}; a Williamson–Hall fit needs "
                        f"{C.MIN_PEAKS_LINEAR})")
            s.wh_text = f"— (needs {C.MIN_PEAKS_LINEAR} lines)"
        st.families.append(s)


def analyse(res) -> Optional[StackingResult]:
    """Families and the family fit for the analysed phase, if it has a stacking model."""
    ix = res.indexing
    if ix is None or not ix.phases:
        return None
    setting = getattr(res.settings, "stacking", "none")
    phase = ix.phases[0]
    if setting == "none":
        kind = stacking_kind(phase)
        if kind is not None:
            res.log.append(f"Stacking: {phase.name} ({phase.space_group}) could hold {kind} stacking faults. "
                           "Völva's fault analysis is off unless asked for: set stacking to 'auto' "
                           "(command line: --stacking auto) to analyse the line families for faults.")
        return None
    kind = stacking_kind(phase) if setting == "auto" else {"abc": ABC, "two-layer": TWO_LAYER}.get(setting)
    if kind is None:
        if setting == "auto":
            res.log.append(f"Stacking: {phase.name} ({phase.space_group}) has no stacking model in Völva (ABC for "
                           "R-3m and R3m, two-layer for P6₃/mmc and P6₃mc), so no stacking analysis was made; set "
                           "the model by hand if the structure is layered.")
        return None
    a, b, c, al, be, ga = phase.cell
    hexagonal = abs(a - b) < 1e-4 * a and abs(al - 90) < 1e-3 and abs(be - 90) < 1e-3 and abs(ga - 120) < 1e-3
    if not (hexagonal or _rhombohedral_axes(phase.cell)):
        res.warnings.append(f"The {kind} stacking model was asked for, but {phase.name} has neither a hexagonal nor "
                            "a rhombohedral cell, so no stacking analysis was made.")
        return None
    if setting != "auto" and stacking_kind(phase) != kind:
        res.warnings.append(f"The {kind} stacking model was asked for, but {phase.name}'s space group "
                            f"({phase.space_group}) is not one Völva associates with it; check that this is intended.")
    a_A, c_A = hexagonal_cell(phase.cell)
    a_nm, c_nm = a_A / 10.0, c_A / 10.0
    lam = res.wavelength["ka1"]
    K = res.settings.K
    st = StackingResult(model=kind, phase=phase.name, a_nm=a_nm, c_nm=c_nm,
                        layer_nm=c_nm / LAYERS_PER_CELL[kind], size_label=res.settings.size_label, K=K)
    lines = {(L.phase, L.label): L for L in ix.lines}
    by_label = {}
    for p in res.peaks:
        if p.status != "single" or p.phase != phase.name:
            continue
        L = lines.get((p.phase, p.hkl))
        if L is None:
            continue
        hkl = _positive_l(hexagonal_hkl(L.hkls[0], phase.cell))
        ds, F, phi = geometry(hkl, a_nm, c_nm)
        conv = np.cos(p.theta) / lam
        r = LineRecord(two_theta=p.two_theta, hkl=hkl, label=p.hkl, family=classify(hkl, kind), F=F, phi_deg=phi,
                       dstar=ds, used=bool(p.use), beta_L=p.beta_Ls * conv, beta_L_err=p.beta_Ls_err * conv,
                       beta_G=p.beta_Gs * conv, beta_G_err=p.beta_Gs_err * conv,
                       guided="guided" in p.fit.flags, L_resolved=p.component_mode != "Gaussian only",
                       beta_s=p.beta_s * conv, beta_s_err=p.beta_s_err * conv, snr=float(p.fit.snr_fit))
        r.lclass = (hkl[2] % 3) if kind == ABC else (hkl[2] % 2)
        r.strain = r.beta_G / (2 * ds)
        r.strain_err = r.beta_G_err / (2 * ds)
        st.lines.append(r)
        by_label[p.hkl] = p
    st.lines.sort(key=lambda r: r.two_theta)
    # Which breadths carry size and faults. 4.1's split puts strain in the Gaussian part, but a size
    # distribution also gives a profile between Gaussian and Lorentzian, whose Lorentzian part alone
    # understates the size broadening. So unless 4.1 resolved a strain, the total sample breadth is used.
    mode = getattr(res.settings, "stacking_breadth", "lorentzian")
    strain = getattr(res.interpretation, "strain_state", "") if res.interpretation is not None else ""
    use_total = mode == "total" or (mode == "auto" and strain != "resolved")
    if use_total:
        st.breadth = "total sample breadths"
        for r in st.lines:
            r.beta_Lpart = r.beta_L if r.L_resolved else np.nan
            r.beta_L, r.beta_L_err, r.L_resolved = r.beta_s, r.beta_s_err, True
    st.notes.append(f"The family fit uses the {st.breadth}"
                    + (" (4.1 resolved no strain)" if use_total and mode == "auto" else
                       " (4.1 resolved a strain, which the Gaussian parts carry)" if mode == "auto" else " (as set)")
                    + ".")
    disp = ix.displacement if np.isfinite(ix.displacement) else 0.0
    for L in ix.lines:
        if L.phase != phase.name:
            continue
        hkl = _positive_l(hexagonal_hkl(L.hkls[0], phase.cell))
        ds, F, phi = geometry(hkl, a_nm, c_nm)
        st.all_lines.append((hkl, L.two_theta + disp * np.cos(np.radians(L.two_theta / 2)), classify(hkl, kind),
                             F, phi, ds))
    n_draws = min(C.FAMILY_MC_DRAWS, int(res.settings.mc_samples))
    if n_draws < C.FAMILY_MC_MIN:
        res.warnings.append(f"The stacking-fault analysis needs at least {C.FAMILY_MC_MIN} Monte Carlo draws for its "
                            f"uncertainties; this analysis has {int(res.settings.mc_samples)}, so it was not run.")
        return None
    family_fit(st, by_label, n_draws, seed=res.settings.seed)
    from .faults import analyse as analyse_faults
    st.faults = analyse_faults(st, by_label, lam)
    # after the fault analysis, which may replace the family model with the joint fit
    _family_summaries(st, by_label, lam, K)
    return st
