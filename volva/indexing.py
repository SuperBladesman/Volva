"""
Indexing: give each fitted peak its reflections, its phase and a status.

For each phase the allowed reflections in the scan range come from its space
group (and, when its CIF has atoms, a calculated powder intensity). Reflections
of one phase at the same d-spacing form one line. A specimen-displacement
correction, delta(2theta) = p cos(theta), is fitted from the unambiguous lines and
the peaks are assigned again. Each fitted peak is then:

- **single**: one line of one phase within the assignment tolerance;
- **composite**: two or more lines of one phase within the observed FWHM, which
  one fitted peak cannot separate;
- **ambiguous**: lines of more than one phase within the observed FWHM;
- **unindexed**: no line within the tolerance;
- **excluded range**: its centre lies in a 2theta range the user excluded.

Only single peaks of the first phase are used for size and strain by default.
The others keep every component in the record and are never given one hkl label.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, List, Optional, Sequence, Tuple

import numpy as np

from .wording import count
from . import constants as C

if TYPE_CHECKING:  # gemmi is imported only where it is needed, so exclusions alone do not load it
    import gemmi
    from .cif import Phase

SINGLE, COMPOSITE, AMBIGUOUS, UNINDEXED, EXCLUDED = "single", "composite", "ambiguous", "unindexed", "excluded range"


@dataclass
class Line:
    """One diffraction line of one phase: every reflection at the same d-spacing."""
    phase: str
    d: float                              # Å
    two_theta: float                      # degrees, for Kα1, before any displacement correction
    hkls: List[Tuple[int, int, int]]      # one representative per symmetry-equivalent set
    multiplicity: int
    intensity: Optional[float] = None     # % of the phase's strongest line, if the phase has atoms

    @property
    def label(self) -> str:
        return "/".join(hkl_label(h) for h in self.hkls)


@dataclass
class Assignment:
    status: str
    phase: str = ""
    label: str = ""
    two_theta_calc: float = np.nan        # after the displacement correction
    delta: float = np.nan                 # observed minus calculated, degrees
    components: List[dict] = field(default_factory=list)
    note: str = ""


@dataclass
class IndexResult:
    phases: List["Phase"]
    lines: List[Line]
    assignments: List[Assignment]
    displacement: float = np.nan          # p in delta(2theta) = p cos(theta), degrees; NaN if not fitted
    displacement_err: float = np.nan
    n_displacement_lines: int = 0
    notes: List[str] = field(default_factory=list)

    @property
    def primary(self) -> str:
        return self.phases[0].name if self.phases else ""

    def counts(self) -> dict:
        out = {}
        for a in self.assignments:
            if a.status:
                out[a.status] = out.get(a.status, 0) + 1
        return out

    def to_dict(self) -> dict:
        return dict(phases=[p.to_dict() for p in self.phases], displacement_deg=self.displacement,
                    displacement_err_deg=self.displacement_err, n_displacement_lines=self.n_displacement_lines,
                    notes=list(self.notes))


def hkl_label(hkl) -> str:
    """'113' when every index is a single non-negative digit, else '1 0 10' or '-1 0 2'."""
    if all(0 <= v <= 9 for v in hkl):
        return "".join(str(v) for v in hkl)
    return " ".join(str(v) for v in hkl)


def _representative(hkl, ops: "gemmi.GroupOps") -> Tuple[int, int, int]:
    """The equivalent (Friedel mates included) that reads most naturally: non-negative indices first."""
    eq = set()
    for op in ops.sym_ops:
        h = tuple(op.apply_to_hkl(list(hkl)))
        eq.add(h)
        eq.add(tuple(-v for v in h))
    return max(eq, key=lambda h: (sum(v >= 0 for v in h), h[2] >= 0, h[0] >= 0, h[1] >= 0, -sum(abs(v) for v in h),
                                  h))


def lines_for(phase: "Phase", wavelength_nm: float, tt_min: float, tt_max: float) -> List[Line]:
    """Allowed lines of one phase between tt_min and tt_max (degrees 2theta), for Kα1."""
    import gemmi
    lam = wavelength_nm * 10.0
    cell = phase.unit_cell
    sg = phase.spacegroup
    ops = sg.operations()
    dstar_max = 2 * np.sin(np.radians(min(tt_max, 179.0) / 2)) / lam
    dstar_min = 2 * np.sin(np.radians(max(tt_min, 0.0) / 2)) / lam
    hmax = [int(np.ceil(dstar_max * x)) + 1 for x in (cell.a, cell.b, cell.c)]
    asu = gemmi.ReciprocalAsu(sg)
    groups = {}
    for h in range(-hmax[0], hmax[0] + 1):
        for k in range(-hmax[1], hmax[1] + 1):
            for l in range(-hmax[2], hmax[2] + 1):
                if h == k == l == 0:
                    continue
                hkl = [h, k, l]
                ds = 1.0 / cell.calculate_d(hkl)
                if ds > dstar_max or ds < dstar_min:
                    continue
                if ops.is_systematically_absent(hkl):
                    continue
                key = tuple(asu.to_asu(hkl, ops)[0])
                g = groups.setdefault(key, [hkl, 0, ds])
                g[1] += 1
    # The structure's own cell carries the symmetry images that cif.py set up, so |F| is summed over
    # the whole unit cell, with special positions counted once.
    calc = gemmi.StructureFactorCalculatorX(phase.small.cell) if phase.has_atoms else None
    refl = []
    for key, (hkl, mult, ds) in groups.items():
        d = 1.0 / ds
        tt = 2 * np.degrees(np.arcsin(lam / (2 * d)))
        inten = None
        if calc is not None:
            F = calc.calculate_sf_from_small_structure(phase.small, list(key))
            th = np.radians(tt / 2)
            lp = (1 + np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
            inten = float(abs(F) ** 2 * mult * lp)
        refl.append((d, tt, _representative(key, ops), mult, inten))
    if calc is not None and refl:
        top = max(r[4] for r in refl)
        # Structure-specific zeros (numerically nil intensity) are not lines.
        refl = [(d, tt, h, m, 100 * i / top) for d, tt, h, m, i in refl if i > C.INDEX_NIL_INTENSITY * top]
    refl.sort(key=lambda r: -r[0])
    lines: List[Line] = []
    for d, tt, h, m, i in refl:
        if lines and abs(lines[-1].d - d) <= 1e-6 * d:
            L = lines[-1]
            L.hkls.append(h)
            L.multiplicity += m
            if i is not None:
                L.intensity = (L.intensity or 0.0) + i
        else:
            lines.append(Line(phase=phase.name, d=d, two_theta=tt, hkls=[h], multiplicity=m, intensity=i))
    for L in lines:
        L.hkls.sort(key=lambda h: (-sum(v >= 0 for v in h), h))
    return lines


def _component(L: Line, tt_calc: float) -> dict:
    return dict(phase=L.phase, hkl=L.label, two_theta=round(float(tt_calc), 4),
                intensity=None if L.intensity is None else round(float(L.intensity), 3))


def exclusion(tt, excluded) -> Optional[Assignment]:
    """An 'excluded range' assignment if tt lies in one of the ranges, else None."""
    for lo, hi in excluded:
        if min(lo, hi) <= tt <= max(lo, hi):
            return Assignment(status=EXCLUDED, note=f"inside the excluded range {min(lo, hi):g}–{max(lo, hi):g}°")
    return None


def _tolerance(sigma, fwhm):
    """3 s.u. or a quarter of the FWHM, whichever is larger, but never more than half the FWHM:
    a line further than that from the fitted centre is not the peak's line."""
    tol = max(C.INDEX_TOL_SIGMA * (sigma if np.isfinite(sigma) else 0.0), C.INDEX_TOL_FWHM * fwhm)
    return min(tol, C.INDEX_TOL_MAX_FWHM * fwhm)


def _blended(i, tt, fwhm, lines, tt_calc, dist, mine):
    """Lines of the same phase that no fitted peak owns, close enough to swell this peak's fitted breadth.

    A neighbour counts when it lies within BLEND_FWHM x the observed FWHM and is at least BLEND_MIN_INTENSITY
    of this line's calculated intensity; with no calculated intensities (a phase without atoms) any such
    line counts."""
    out = []
    for k in np.flatnonzero(dist <= C.BLEND_FWHM * fwhm):
        if k == i or not mine[k] or lines[k].phase != lines[i].phase:
            continue
        Ik, Ii = lines[k].intensity, lines[i].intensity
        if Ik is not None and Ii and Ik < C.BLEND_MIN_INTENSITY * Ii:
            continue
        out.append(int(k))
    return out


def _assign_one(tt, sigma, fwhm, lines, tt_calc, excluded, mine) -> Assignment:
    """mine: which lines lie nearer this peak than any other fitted peak."""
    ex = exclusion(tt, excluded)
    if ex is not None:
        return ex
    tol = _tolerance(sigma, fwhm)
    reach = C.UNRESOLVED_FWHM * fwhm
    dist = np.abs(tt_calc - tt)
    # A line within reach that another fitted peak sits closer to belongs to that peak:
    # the two were resolved, and neither is a composite on its account.
    comp = [i for i in np.argsort(dist) if dist[i] <= max(reach, tol) and mine[i]]
    if not comp:
        if len(dist):
            j = int(np.argmin(dist))
            return Assignment(status=UNINDEXED, note=f"nearest line {lines[j].phase} {lines[j].label} at "
                                                     f"{tt_calc[j] - tt:+.3f}°")
        return Assignment(status=UNINDEXED)
    comps = [_component(lines[i], tt_calc[i]) for i in comp]
    phases = sorted({lines[i].phase for i in comp})
    if len(phases) > 1:
        lab = " + ".join(f"{lines[i].phase} {lines[i].label}" for i in comp)
        return Assignment(status=AMBIGUOUS, label=lab, components=comps,
                          note="lines of " + " and ".join(phases) + " within the observed FWHM")
    if len(comp) > 1:
        lab = "+".join(lines[i].label for i in sorted(comp, key=lambda i: tt_calc[i]))
        return Assignment(status=COMPOSITE, phase=phases[0], label=lab, components=comps,
                          note=f"{len(comp)} lines within the observed FWHM")
    i = comp[0]
    blend = _blended(i, tt, fwhm, lines, tt_calc, dist, mine)
    if blend:
        return Assignment(status=COMPOSITE, phase=lines[i].phase,
                          label="+".join(lines[k].label for k in sorted([i] + blend, key=lambda k: tt_calc[k])),
                          components=comps + [_component(lines[k], tt_calc[k]) for k in blend],
                          note="no peak was fitted to " + ", ".join(
                              f"{lines[k].label} ({tt_calc[k] - tt:+.3f}°"
                              + (f", {100 * lines[k].intensity / lines[i].intensity:.0f} % of this line"
                                 if lines[k].intensity and lines[i].intensity else "") + ")" for k in blend)
                               + f", within {C.BLEND_FWHM:g} × the FWHM, so this breadth includes it")
    if dist[i] > tol:
        return Assignment(status=UNINDEXED, components=comps,
                          note=f"nearest line {lines[i].phase} {lines[i].label} at {tt_calc[i] - tt:+.3f}°, "
                               f"outside the tolerance (±{tol:.3f}°)")
    return Assignment(status=SINGLE, phase=lines[i].phase, label=lines[i].label, two_theta_calc=float(tt_calc[i]),
                      delta=float(tt - tt_calc[i]), components=comps)


def _assign_all(peaks, lines, p, excluded):
    base = np.array([L.two_theta for L in lines])
    tt_calc = base + p * np.cos(np.radians(base / 2))
    centres = np.array([pk[0] for pk in peaks]) if len(peaks) else np.zeros(0)
    owner = (np.argmin(np.abs(tt_calc[:, None] - centres[None, :]), axis=1) if len(centres)
             else np.zeros(len(tt_calc), int))
    return [_assign_one(tt, s, w, lines, tt_calc, excluded, owner == j) for j, (tt, s, w) in enumerate(peaks)]


def _displacement_pairs(peaks, lines, excluded):
    """(cos theta, delta, sigma) for each peak with exactly one line of any phase within reach.

    Reach is the larger of DISPLACEMENT_SEARCH_DEG and the composite window, so a displacement larger
    than the assignment tolerance of a sharp peak is still found, and no composite is used."""
    base = np.array([L.two_theta for L in lines])
    out = []
    for tt, s, fw in peaks:
        if any(lo <= tt <= hi for lo, hi in excluded):
            continue
        reach = max(C.DISPLACEMENT_SEARCH_DEG, C.UNRESOLVED_FWHM * fw, _tolerance(s, fw))
        near = np.flatnonzero(np.abs(base - tt) <= reach)
        if len(near) == 1:
            sig = s if np.isfinite(s) and s > 0 else 0.05 * fw
            out.append((np.cos(np.radians(tt / 2)), float(tt - base[near[0]]), max(sig, 1e-4)))
    return out


def _wls(x, y, w):
    p = float(np.sum(w * x * y) / np.sum(w * x * x))
    resid = y - p * x
    dof = len(x) - 1
    s2 = float(np.sum(w * resid ** 2) / dof) if dof > 0 else 1.0
    return p, float(np.sqrt(max(s2, 1.0) / np.sum(w * x * x))), resid


def _fit_displacement(pairs):
    """Weighted least squares for p in delta(2theta) = p cos(theta), refitted once without outliers."""
    if len(pairs) < C.MIN_DISPLACEMENT_LINES:
        return np.nan, np.nan, len(pairs)
    x, y, sig = (np.array(v) for v in zip(*pairs))
    w = 1.0 / sig ** 2
    p, err, resid = _wls(x, y, w)
    scale = max(1.4826 * float(np.median(np.abs(resid - np.median(resid)))), float(np.median(sig)))
    keep = np.abs(resid) <= C.DISPLACEMENT_OUTLIER_SIGMA * scale
    if keep.sum() >= C.MIN_DISPLACEMENT_LINES and not keep.all():
        p, err, _ = _wls(x[keep], y[keep], w[keep])
    return p, err, int(keep.sum()) if keep.sum() >= C.MIN_DISPLACEMENT_LINES else len(pairs)


def _unique_names(phases) -> None:
    seen = {}
    for ph in phases:
        key = ph.name
        if key in seen:
            seen[key] += 1
            ph.notes.append(f"Renamed from '{key}', which another phase already has.")
            ph.name = f"{key} ({seen[key]})"
        else:
            seen[key] = 1


def index_peaks(peaks: Sequence[Tuple[float, float, float]], phases: Sequence["Phase"], wavelength_nm: float,
                tt_range: Tuple[float, float], excluded: Sequence[Tuple[float, float]] = ()) -> IndexResult:
    """
    peaks: (centre, centre s.u., FWHM) per fitted peak, degrees 2theta.
    phases: the first is the phase whose size and strain are wanted. Phases are told apart by name,
    so a name that repeats is made unique first.
    """
    excluded = [(min(a, b), max(a, b)) for a, b in excluded]
    _unique_names(phases)
    lo, hi = tt_range
    lines: List[Line] = []
    for ph in phases:
        lines += lines_for(ph, wavelength_nm, max(lo - 2.0, 0.5), hi + 2.0)
    res = IndexResult(phases=list(phases), lines=lines, assignments=[])
    for ph in phases:
        for n in ph.notes:
            res.notes.append(f"{ph.name} ({ph.source}): {n}")
    if not lines:
        res.assignments = [exclusion(tt, excluded) or Assignment(status=UNINDEXED) for tt, _, _ in peaks]
        res.notes.append("No allowed reflections fall in the scan range.")
        return res
    p, err, n = _fit_displacement(_displacement_pairs(peaks, lines, excluded))
    res.displacement, res.displacement_err, res.n_displacement_lines = p, err, n
    if np.isfinite(p):
        res.notes.append(f"Specimen displacement fitted from {n} lines, each the only line within reach of "
                         f"its peak: Δ2θ = p cos θ with p = {p:+.4f} ± {err:.4f}°.")
    else:
        res.notes.append(f"No displacement correction: {count(n, 'peak')} with a single line within reach, fewer "
                         f"than {C.MIN_DISPLACEMENT_LINES}.")
    res.assignments = _assign_all(peaks, lines, p if np.isfinite(p) else 0.0, excluded)
    return res
