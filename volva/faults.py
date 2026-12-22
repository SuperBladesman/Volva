"""
Fault analysis (4.2): convert the family fit's rod breadth into a coherence length and fault
probabilities, and test whether the broadening really looks like faulting.

ABC stacking (#44)
- Stacking coherence length Lambda_c = 1 / B_rod, whatever the fault model.
- Probabilities under both models: twins, beta = 2 d B_rod / FAULT_COEFF_TWIN, and isolated
  inversions, alpha = 2 d B_rod / FAULT_COEFF_INVERSION, to first order; above
  FAULT_FIRST_ORDER_MAX the calibration curve of the built-in recursion is used instead.
- Projection test: the affected lines follow |l|/(c d*) (chi-square, p >= PROJECTION_TEST_P).
- Unaffected test: the 00l and hk0 lines follow the size model by the same test.
- Control test: the control lines (h - k = 3n, l != 0) agree with the size model within
  CONTROL_AGREEMENT sigma; then faulting is separated from cross strain.
- Shift test: the cell and displacement are refined from the unaffected lines; isolated
  inversions shift the l = 1 and l = 2 (mod 3) affected lines in opposite directions, by about
  0.15 of a breadth, and twins hardly at all.

Two-layer stacking (#45)
- Parity test: in Warren's hcp result, persistent (growth) faults broaden l even lines three
  times as much as l odd lines, and isolated (deformation) faults broaden both alike. Strain
  varies smoothly with l and cannot make alternate lines differ. The two slopes give both
  probabilities: beta = 2 d (b_even - b_odd), alpha = (4/3) d b_even - beta (first order).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np

from .wording import count
from . import constants as C
from .stacking import (line_sigma, ABC, F00L, FAFFECTED, FCONTROL, FEVEN, FHK0, FHK0T, FL1, FODD, TWO_LAYER,
                       StackingResult, affected_families)


@dataclass
class Probability:
    model: str                 # twin, inversion, persistent, isolated
    value: float = np.nan
    err: float = np.nan
    method: str = ""           # first-order or calibrated
    in_range: bool = True
    note: str = ""


@dataclass
class FaultResult:
    model: str
    assessed: bool = False
    reason: str = ""
    n_unaffected: int = 0
    n_affected: int = 0
    B_rod: float = np.nan                  # 1/nm (ABC; for two-layer the l even slope)
    B_rod_err: float = np.nan
    resolved: bool = False                 # fault term > FAULT_SIGNIFICANCE sigma (and above the ABC floor)
    below_floor: bool = False              # resolved in sigma, but below FAULT_DETECTION_DB_ABC
    Lambda_c: float = np.nan               # nm
    Lambda_c_err: float = np.nan
    probabilities: List[Probability] = field(default_factory=list)
    projection: dict = field(default_factory=dict)
    unaffected: dict = field(default_factory=dict)
    control: dict = field(default_factory=dict)
    shift: dict = field(default_factory=dict)
    parity: dict = field(default_factory=dict)
    joint: dict = field(default_factory=dict)       # faults and a-c cross strain fitted together (#59)
    handover: List[str] = field(default_factory=list)
    cautions: List[str] = field(default_factory=list)   # shown as warnings; they do not change the verdict
    inplane_untested: List[str] = field(default_factory=list)   # in-plane lines of one spacing the size rests on (#71)
    inplane_controls: List[str] = field(default_factory=list)   # held-out control lines of that same spacing
    notes: List[str] = field(default_factory=list)
    verdict: str = ""
    verdict_level: str = ""
    verdict_key: str = ""

    def prob(self, model) -> Optional[Probability]:
        return next((p for p in self.probabilities if p.model == model), None)

    def to_dict(self) -> dict:
        d = {k: v for k, v in self.__dict__.items() if k != "probabilities"}
        d["probabilities"] = [p.__dict__ for p in self.probabilities]
        return d


def _residual_test(st: StackingResult, rows, nparam) -> dict:
    """Chi-square of the lines' residuals from the full family model."""
    from scipy.stats import chi2 as _chi2
    dof = len(rows) - nparam
    if dof <= 0:
        return dict(tested=False, chi2=np.nan, dof=dof, p=np.nan, passed=True,
                    note=f"not testable: {count(len(rows), 'line')} for {count(nparam, 'parameter')}")
    s = 0.0
    z = []
    for r in rows:
        model = st.predict(r)
        sig = line_sigma(r)
        z.append((r.label, (r.beta_L - model) / sig, r.dstar))
        s += z[-1][1] ** 2
    p = float(_chi2.sf(s, dof))
    worst = sorted(z, key=lambda t: -abs(t[1]))[:3]
    return dict(tested=True, chi2=float(s), dof=int(dof), p=p, passed=p >= C.PROJECTION_TEST_P,
                lines=[r.label for r in rows],
                worst=[(lab, round(float(v), 1), round(float(d), 2)) for lab, v, d in worst])


def _worst_text(test) -> str:
    w = test.get("worst") or []
    return ("; largest residuals " + ", ".join(f"{lab} {v:+.1f} σ (d* {d:.1f} nm⁻¹)" for lab, v, d in w)) if w else ""


def _convert_abc(st: StackingResult, fr: FaultResult, lines_fit) -> None:
    from .forward import calibration
    d = st.layer_nm
    b = st.B_rod[FAFFECTED]
    draws = st.B_rod_draws[FAFFECTED]
    hkl_w = [(r.hkl, r.F, 1.0 / line_sigma(r) ** 2) for r in lines_fit]
    for fault, coeff in (("twin", C.FAULT_COEFF_TWIN), ("inversion", C.FAULT_COEFF_INVERSION)):
        pr = Probability(model=fault)
        p1 = 2 * d * b / coeff
        p1d = 2 * d * draws / coeff
        if p1 <= C.FAULT_FIRST_ORDER_MAX / 2:
            # well inside the first-order range, where the calibration and Warren's relation agree to ~2 %
            pr.value, pr.err, pr.method = float(p1), float(np.std(p1d)), "first-order"
        else:
            # the calibration curve is used from half the first-order limit upwards, so that the reported
            # value does not jump where one method hands over to the other
            cal = calibration(ABC, fault, hkl_w)
            pv = cal.probability(b * d)
            pdr = np.array([cal.probability(x * d) for x in draws[:200]])
            pr.value, pr.method = float(pv), "calibrated (built-in recursion)"
            pr.err = float(np.nanstd(pdr)) if np.isfinite(pdr).sum() > 2 else np.nan
            if p1 <= C.FAULT_FIRST_ORDER_MAX:
                # blend linearly to the first-order value at the bottom of the overlap
                f = (p1 - C.FAULT_FIRST_ORDER_MAX / 2) / (C.FAULT_FIRST_ORDER_MAX / 2)
                pr.value = float((1 - f) * p1 + f * pv) if np.isfinite(pv) else float(p1)
                pr.method = "first-order blended with the calibration"
            if not np.isfinite(pv):
                pr.in_range = False
                pr.note = "beyond the calibration curve"
        if np.isfinite(pr.value) and pr.value > C.FAULT_MAX:
            pr.in_range = False
            pr.note = f"above {C.FAULT_MAX:g}, where breadths no longer give a reliable probability"
        fr.probabilities.append(pr)


def _refine_cell(st: StackingResult, peaks_by_label, lam_nm, rows):
    """Least-squares a, c and displacement p (Δ2θ = p cos θ) from the given lines' positions."""
    from scipy.optimize import least_squares
    tt = np.array([r.two_theta for r in rows])
    sig = np.array([max(peaks_by_label[r.label].fit.center_err, 0.002) if np.isfinite(
        peaks_by_label[r.label].fit.center_err) else 0.01 for r in rows])
    H = np.array([r.hkl for r in rows], float)

    def calc(par, hkl):
        a, c, p = par
        h, k, l = hkl[:, 0], hkl[:, 1], hkl[:, 2]
        ds = np.sqrt(4.0 / 3.0 * (h * h + h * k + k * k) / a ** 2 + l * l / c ** 2)
        t = 2 * np.degrees(np.arcsin(np.clip(lam_nm * ds / 2, -1, 1)))
        return t + p * np.cos(np.radians(t / 2))

    res = least_squares(lambda q: (calc(q, H) - tt) / sig, [st.a_nm, st.c_nm, 0.0], method="lm")
    J = res.jac
    try:
        cov = np.linalg.inv(J.T @ J)
        dof = len(tt) - 3
        if dof > 0:
            cov *= max(2 * res.cost / dof, 1.0)
    except np.linalg.LinAlgError:
        cov = np.full((3, 3), np.nan)
    return res.x, cov, calc


def _shift_test(st: StackingResult, fr: FaultResult, peaks_by_label, lam_nm) -> None:
    unaff = [r for r in st.lines if r.used and r.family in (F00L, FHK0, FCONTROL)]
    aff = [r for r in st.lines if r.used and r.family == FAFFECTED]
    if len(unaff) < C.SHIFT_MIN_UNAFFECTED:
        fr.shift = dict(status="not possible", note=f"{count(len(unaff), 'unaffected single line')}; the cell and "
                        f"displacement need {C.SHIFT_MIN_UNAFFECTED}")
        return
    q, cov, calc = _refine_cell(st, peaks_by_label, lam_nm, unaff)
    out = {1: [], 2: []}
    for r in aff:
        pk = peaks_by_label[r.label]
        H = np.array([r.hkl], float)
        t = float(calc(q, H)[0])
        # propagate the cell's covariance to the predicted position
        g = np.zeros(3)
        for i in range(3):
            dq = np.zeros(3)
            dq[i] = 1e-6 * max(abs(q[i]), 1e-3)
            g[i] = (calc(q + dq, H)[0] - t) / dq[i]
        s_pred = float(np.sqrt(max(g @ cov @ g, 0.0))) if np.all(np.isfinite(cov)) else np.nan
        s_obs = pk.fit.center_err if np.isfinite(pk.fit.center_err) else 0.01
        br = pk.beta_obs_deg
        out.setdefault(r.lclass, []).append((r.label, (r.two_theta - t) / br, np.hypot(s_obs, s_pred) / br))
    means = {}
    for k in (1, 2):
        v = out.get(k, [])
        if not v:
            continue
        x = np.array([s for _, s, _ in v])
        w = 1.0 / np.array([max(e, 1e-4) for _, _, e in v]) ** 2
        means[k] = (float(np.sum(w * x) / np.sum(w)), float(1 / np.sqrt(np.sum(w))), [lab for lab, _, _ in v])
    rec = dict(cell_a_nm=float(q[0]), cell_c_nm=float(q[1]), displacement_deg=float(q[2]),
               lines={k: [(lab, round(s, 3), round(e, 3)) for lab, s, e in v] for k, v in out.items()})
    if 1 not in means or 2 not in means:
        rec.update(status="not possible", note="affected lines of only one l class (mod 3)")
        fr.shift = rec
        return
    (m1, e1, _), (m2, e2, _) = means[1], means[2]
    D, sD = m1 - m2, float(np.hypot(e1, e2))
    rec.update(mean_l1=m1, err_l1=e1, mean_l2=m2, err_l2=e2, difference=D, difference_err=sD)
    # the built-in recursion's prediction for isolated inversions: l = 1 (mod 3) up, l = 2 down
    if abs(D) > C.SHIFT_TEST_SIGMA * sD and np.sign(m1) != np.sign(m2):
        if D > 0:
            rec.update(status="isolated inversions favoured",
                       note="the l ≡ 1 lines are shifted to higher angle and the l ≡ 2 lines to lower angle, as "
                            "isolated inversions shift them and twins do not")
        else:
            rec.update(status="inconclusive", note="opposite shifts, but in the opposite sense to the one isolated "
                                                   "inversions give")
    else:
        rec.update(status="inconclusive", note="no significant opposite shifts of the l ≡ 1 and l ≡ 2 lines; "
                                               "both fault models stand")
    fr.shift = rec


def _predicted_breadth_deg(st: StackingResult, F, phi, ds, family, lam_nm) -> float:
    """Integral breadth (degrees 2θ) the family model gives a line, sample part only."""
    c, s = np.cos(np.radians(phi)), np.sin(np.radians(phi))
    X = ds * np.sin(np.radians(phi)) * np.cos(np.radians(phi))         # cross-strain shape, as cross_shape
    b = st.add_lorentzian(float(st.size_term(phi)) + st.strain_S * ds, F * st.B_rod.get(family, 0.0)
                          + st.cross_s * X)
    th = np.arcsin(min(lam_nm * ds / 2, 1.0))
    return float(np.degrees(b * lam_nm / np.cos(th)))


def _control_test(st: StackingResult, fr: FaultResult, lam_nm: float) -> None:
    ctrl = [r for r in st.lines if r.family == FCONTROL and r.used and not r.in_fit and np.isfinite(r.excess)]
    tails = []
    for r in list(ctrl):
        for hkl, tt, fam, F, phi, ds in st.all_lines:
            if fam not in st.B_rod:
                continue
            w = _predicted_breadth_deg(st, F, phi, ds, fam, lam_nm) * 2 / np.pi     # Lorentzian FWHM
            if abs(tt - r.two_theta) < C.CONTROL_CLEARANCE * w:
                tails.append(f"{r.label} lies on the tail of {''.join(str(v) for v in hkl) if all(0 <= v <= 9 for v in hkl) else ' '.join(map(str, hkl))}")
                ctrl.remove(r)
                break
    # The cross strain that would explain the affected lines' excess instead of faults: an
    # a-c cross term broadens each line by s * X, X = d*(xy) d*(z) / d* (Stephens's S202 form).
    aff = [r for r in st.lines if r.in_fit and r.family in st.B_rod and np.isfinite(r.excess)]
    def X(r):
        return float(np.sin(np.radians(r.phi_deg)) * np.cos(np.radians(r.phi_deg)) * r.dstar)
    num = sum(X(r) * r.excess / r.excess_sigma ** 2 for r in aff)
    den = sum(X(r) ** 2 / r.excess_sigma ** 2 for r in aff)
    s_cross = num / den if den > 0 else 0.0
    weak, z = [], []
    usable = [r.label for r in ctrl]
    for r in ctrl:
        if not r.L_resolved:
            # 4.1 put the whole breadth into the Gaussian part, so the line says nothing about the
            # Lorentzian broadening the test compares; a weak line's total breadth was not reliable either
            weak.append(f"{r.label} (its Lorentzian part was not resolved)")
            continue
        ex, sig = r.excess, r.excess_sigma
        predicted = max(s_cross, 0.0) * X(r)
        # the power requirement matters only when there is a fault-like excess to explain
        excess_found = any(st.B_rod[f] > C.FAULT_SIGNIFICANCE * st.B_rod_err.get(f, np.inf) for f in st.B_rod)
        if excess_found and predicted <= C.CONTROL_POWER_SIGMA * sig:
            weak.append(f"{r.label} (σ {1000 * sig:.1f} × 10⁻³ nm⁻¹; cross strain would add {1000 * predicted:.1f})")
            continue
        z.append((r.label, ex / max(sig, 1e-9)))
    if not z:
        note = "no control line (h − k = 3n, l ≠ 0) outside the fit"
        if st.controls_in_fit:
            note = "the control lines had to be used in the fit, so none can test it"
        parts = (["left out: " + "; ".join(tails)] if tails else []) + \
                (["too weak to detect the cross strain that would explain the affected lines: " + "; ".join(weak)]
                 if weak else [])
        fr.control = dict(status="none", note="; ".join(parts) if parts else note, usable=usable)
        return
    broad = [lab for lab, v in z if v > C.CONTROL_AGREEMENT]
    agree = [lab for lab, v in z if abs(v) <= C.CONTROL_AGREEMENT]
    status = "broadened" if broad else ("agree" if agree else "narrower")
    fr.control = dict(status=status, lines=[(lab, round(float(v), 2)) for lab, v in z],
                      cross_strain_per_nm=float(s_cross), usable=usable)
    notes = (["left out: " + "; ".join(tails)] if tails else []) + (["too weak to test: " + "; ".join(weak)] if weak else [])
    if notes:
        fr.control["note"] = "; ".join(notes)


def _joint_fit(st: StackingResult, fr: FaultResult, peaks_by_label):
    """Faults and an a–c cross strain fitted together (#59): the family model refitted with s X added to every
    line, on the family fit's lines and the usable control lines. X / F = d*(xy) is the same for every line
    with the same |hk|, so the two separate only when the lines span more than one |hk|. See
    stacking.joint_refit for the test."""
    from .stacking import joint_refit
    n_draws = min((len(v) for v in st.B_rod_draws.values()), default=C.FAMILY_MC_DRAWS)
    info, sol = joint_refit(st, peaks_by_label, set(fr.control.get("usable", [])), n_draws)
    fr.joint = info
    return sol


def _two_layer(st: StackingResult, fr: FaultResult) -> None:
    d = st.layer_nm
    if FEVEN not in st.B_rod or FODD not in st.B_rod:
        fam = next(iter(st.B_rod))
        fr.parity = dict(status="not possible", note=f"affected lines of one parity only ({fam})")
        b = st.B_rod[fam]
        fr.B_rod, fr.B_rod_err = b, st.B_rod_err[fam]
        draws = st.B_rod_draws[fam]
        if fam == FEVEN:
            cands = [("isolated", C.FAULT_COEFF_ISOLATED), ("persistent", C.FAULT_COEFF_PERSISTENT_EVEN)]
        else:
            cands = [("isolated", C.FAULT_COEFF_ISOLATED), ("persistent", C.FAULT_COEFF_PERSISTENT_ODD)]
        for fault, coeff in cands:
            pr = Probability(model=fault, value=float(2 * d * b / coeff), err=float(np.std(2 * d * draws / coeff)),
                             method="first-order, one fault type assumed")
            pr.in_range = pr.value <= C.FAULT_MAX
            fr.probabilities.append(pr)
        return
    be, bo = st.B_rod[FEVEN], st.B_rod[FODD]
    de, do = st.B_rod_draws[FEVEN], st.B_rod_draws[FODD]
    fr.B_rod, fr.B_rod_err = be, st.B_rod_err[FEVEN]
    D = de - do
    diff, sdiff = be - bo, float(np.std(D))
    sig = abs(diff) > C.PARITY_TEST_SIGMA * sdiff
    fr.parity = dict(b_even=be, b_even_err=st.B_rod_err[FEVEN], b_odd=bo, b_odd_err=st.B_rod_err[FODD],
                     difference=diff, difference_err=sdiff, significant=bool(sig),
                     ratio=float(be / bo) if bo > 0 else np.inf)
    # Warren, first order: b_even d = (1.5 alpha + 1.5 beta)/2, b_odd d = (1.5 alpha + 0.5 beta)/2
    ce, co, ci = C.FAULT_COEFF_PERSISTENT_EVEN, C.FAULT_COEFF_PERSISTENT_ODD, C.FAULT_COEFF_ISOLATED
    beta = 2 * d * (be - bo) / (ce - co)
    betad = 2 * d * D / (ce - co)
    alpha = (2 * d * be - ce * beta) / ci
    alphad = (2 * d * de - ce * betad) / ci
    if sig and diff < 0:
        fr.parity["status"] = "reversed"
        fr.parity["note"] = ("the l odd lines are broader than the l even lines, which neither fault type gives")
    else:
        fr.parity["status"] = "persistent faults present" if sig else "no parity difference"
    for fault, v, vd in (("persistent", beta, betad), ("isolated", alpha, alphad)):
        pr = Probability(model=fault, value=float(max(v, 0.0)), err=float(np.std(vd)), method="first-order")
        if v < 0:
            pr.note = f"fitted value {v:.4f} clipped at zero"
        if pr.value > C.FAULT_FIRST_ORDER_MAX:
            pr.note = (pr.note + "; " if pr.note else "") + ("first order may overestimate it by about 5 % at "
                                                             "0.05 and 10 % at 0.10 (built-in recursion)")
        pr.in_range = pr.value <= C.FAULT_MAX
        fr.probabilities.append(pr)


def _merge_check(st: StackingResult, lam_nm: float) -> str:
    """The design note's 'affected lines merge' condition (#62), reported as a caution: at the fitted fault
    broadening, do most affected lines overlap a neighbouring line (predicted integral breadth wider than
    the gap)?"""
    aff = [t for t in st.all_lines if t[2] in st.B_rod]
    if len(aff) < 2:
        return ""
    pos = np.array(sorted(t[1] for t in st.all_lines))
    n = 0
    for hkl, tt, fam, F, phi, ds in aff:
        gaps = np.abs(pos - tt)
        gaps = gaps[gaps > 1e-6]
        if len(gaps) and _predicted_breadth_deg(st, F, phi, ds, fam, lam_nm) > gaps.min():
            n += 1
    if n >= C.MERGE_FRACTION * len(aff):
        return (f"the affected lines merge: {n} of {len(aff)} would be wider than the gap to their nearest line at "
                "the fitted fault broadening, so their breadths cannot be measured line by line")
    return ""


def analyse(st: StackingResult, peaks_by_label, lam_nm) -> FaultResult:
    fr = FaultResult(model=st.model)
    fams = (FAFFECTED,) if st.model == ABC else (FEVEN, FODD)
    unaff = [r for r in st.lines if r.used and r.in_fit and r.family in (F00L, FHK0, FHK0T, FCONTROL)]
    aff = [r for r in st.lines if r.used and r.in_fit and r.family in fams]
    fr.n_unaffected, fr.n_affected = len(unaff), len(aff)
    if not st.fit_ok:
        fr.reason = f"no family fit ({st.fit_note})"
        return fr
    if len(unaff) < C.MIN_FAULT_UNAFFECTED or len(aff) < C.MIN_FAULT_AFFECTED:
        fr.reason = (f"{len(unaff)} unaffected and {len(aff)} affected single lines; a fault assessment needs "
                     f"{C.MIN_FAULT_UNAFFECTED} and {C.MIN_FAULT_AFFECTED}")
        return fr
    fr.assessed = True
    nsize = (1 if st.isotropic else 2) + (1 if st.strain_in_fit else 0)
    fr.projection = _residual_test(st, aff, len(st.B_rod))
    fr.unaffected = _residual_test(st, unaff, nsize)
    _control_test(st, fr, lam_nm)
    sol = None
    agreed = ""
    if fr.control.get("status") == "agree" and any(
            st.B_rod[f] > C.FAULT_SIGNIFICANCE * st.B_rod_err.get(f, np.inf) for f in st.B_rod):
        # A control line that could see the cross strain that would explain ALL of the excess can still miss one that
        # explains half of it, and the fault term would then be quoted too large. The joint fit uses every line, so it
        # sees less: a cross strain resolved there overturns the agreement.
        sol = _joint_fit(st, fr, peaks_by_label)
        j = fr.joint
        if j.get("tested"):
            s, e = j["cross_strain_per_nm"], j["cross_strain_err"]
            found = np.isfinite(e) and s > C.FAULT_SIGNIFICANCE * e
            agreed = f"a joint fit finds {'a' if found else 'no significant'} cross strain, " \
                     f"s = {1000 * s:.1f} ± {1000 * e:.1f} × 10⁻³"
            if found:
                fr.control["status"] = "overturned"
                fr.control["note"] = "; ".join(filter(None, [
                    fr.control.get("note", ""), agreed]))
        if fr.control["status"] == "agree":
            sol = None
            fr.joint = dict(tested=False, note="not needed: the control lines agree" + (f", and {agreed}" if agreed
                                                                                       else ""))
    elif fr.control.get("status") in ("none", "broadened"):
        # only when the control lines cannot decide, or are broadened too: otherwise the joint fit's result
        # would not be used, and its Monte Carlo refits cost seconds
        sol = _joint_fit(st, fr, peaks_by_label)
    else:
        fr.joint = dict(tested=False, note=f"not needed: the control lines {fr.control.get('status')}")
    if fr.joint.get("separates") and fr.control.get("status") in ("none", "broadened", "overturned"):
        # The control lines either could not test the family fit (none) or are broader than it (broadened);
        # the joint fit separates the faults from a cross strain, so it becomes the family model: sizes,
        # strain, fault terms and their draws are taken from it, with the cross strain free.
        from .stacking import use_solution
        fr.joint["family_fit_B"] = {f: float(st.B_rod[f]) for f in fr.joint["families"]}
        use_solution(st, sol)
        fr.joint["used"] = True
        fr.projection = _residual_test(st, aff, len(st.B_rod) + 1)
        fr.unaffected = _residual_test(st, unaff, nsize)
        fr.notes.append(f"Faults separated from an a–c cross strain by refitting the family model with both "
                        f"({len(fr.joint['lines'])} lines of more than one |hk|): cross strain alone is rejected "
                        f"(Δχ² = {fr.joint['delta_chi2']:.1f} on {len(st.B_rod)} d.o.f., p = {fr.joint['p']:.2g}); "
                        f"s = {1000 * st.cross_s:.1f} ± {1000 * st.cross_s_err:.1f} × 10⁻³ (held at or above "
                        "zero); the sizes and fault terms below are from this fit.")
    if st.model == ABC:
        b, e = st.B_rod[FAFFECTED], st.B_rod_err[FAFFECTED]
        fr.B_rod, fr.B_rod_err = b, e
        _convert_abc(st, fr, aff)
        _shift_test(st, fr, peaks_by_label, lam_nm)
    else:
        _two_layer(st, fr)
    fr.resolved = bool(np.isfinite(fr.B_rod) and fr.B_rod > C.FAULT_SIGNIFICANCE * fr.B_rod_err)
    if st.model == TWO_LAYER and fr.parity.get("significant"):
        fr.resolved = True
    if (st.model == ABC and fr.resolved and st.layer_nm * fr.B_rod < C.FAULT_DETECTION_DB_ABC
            and fr.control.get("status") != "agree"):
        # significant against the line errors, but within the offset that a spread of crystallite shapes
        # gives unfaulted powders (validation grid, #65). Control lines that agree with the model have
        # checked it between 00l and hk0, where that offset arises, so then the floor does not apply.
        fr.resolved, fr.below_floor = False, True
    draws = np.concatenate([st.B_rod_draws[f] for f in st.B_rod_draws if f in (FAFFECTED, FEVEN)]) \
        if st.B_rod_draws else np.array([])
    if fr.resolved and fr.B_rod > 0:
        fr.Lambda_c = float(1.0 / fr.B_rod)
        pos = draws[draws > 0]
        fr.Lambda_c_err = float(np.std(1.0 / pos)) if len(pos) > 2 else np.nan
    # reasons to hand over to a full fault refinement
    if fr.projection.get("tested") and not fr.projection["passed"]:
        fr.handover.append(f"the affected lines do not follow |l|/(c d*) (χ² {fr.projection['chi2']:.1f} for "
                           f"{fr.projection['dof']} d.o.f., p = {fr.projection['p']:.2g}{_worst_text(fr.projection)})")
    if fr.control.get("status") == "narrower":
        fr.handover.append("the control lines are narrower than the fault-free model predicts ("
                           + ", ".join(f"{lab} {v:+.1f} σ" for lab, v in fr.control["lines"])
                           + "), so the size model does not describe them")
    if fr.unaffected.get("tested") and not fr.unaffected["passed"]:
        fr.handover.append(f"the unaffected lines do not follow the size model (χ² {fr.unaffected['chi2']:.1f} for "
                           f"{fr.unaffected['dof']} d.o.f., p = {fr.unaffected['p']:.2g}{_worst_text(fr.unaffected)}); "
                           "unequal layer spacings, another hkl-dependent broadening, or line breadths distorted "
                           "where lines crowd together at high angle")
    # a bound quoted at value + 2 sigma must also lie in range, or the verdict would quote it
    for p in fr.probabilities:
        if p.in_range and np.isfinite(p.value) and np.isfinite(p.err) and p.value + 2 * p.err > C.FAULT_MAX \
                and fr.control.get("status") != "agree":
            p.in_range = False
            p.note = (p.note + "; " if p.note else "") + f"its upper bound exceeds {C.FAULT_MAX:g}"
    if fr.resolved and any(not p.in_range for p in fr.probabilities):
        fr.handover.append("the fault probability is beyond the range in which breadths give it")
    merged = _merge_check(st, lam_nm)
    if fr.resolved and merged:
        fr.cautions.append(merged + "; a full fault refinement (FAULTS, TOPAS) will be more reliable")
    if fr.parity.get("status") == "reversed":
        fr.handover.append(fr.parity["note"])
    return fr


# ------------------------------------------------------------------ verdicts (#46)
def _pv(v, e, digits=3):
    """Value ± error, with enough decimals that the error shows two significant figures when it is small."""
    if np.isfinite(e) and e > 0:
        digits = max(digits, min(6, 1 - int(np.floor(np.log10(e)))))
    return f"{v:.{digits}f} ± {e:.{digits}f}" if np.isfinite(e) else f"{v:.{digits}f}"


def _bound(v):
    """An upper bound to two significant figures."""
    d = max(3, min(6, 1 - int(np.floor(np.log10(v))))) if v > 0 else 3
    return f"{v:.{d}f}"


def _sizes_text(st: StackingResult) -> str:
    n00 = len([r for r in st.lines if r.in_fit and r.family == F00L])
    nhk = len([r for r in st.lines if r.in_fit and r.family in (FHK0, FHK0T)])
    naf = len([r for r in st.lines if r.in_fit and r.family not in (F00L, FHK0, FHK0T, FCONTROL)])
    nct = len([r for r in st.lines if r.in_fit and r.family == FCONTROL])
    ctl = f", {nct} control" if nct else ""
    lab = st.size_label
    if st.isotropic:
        return (f"{lab} {st.L_c:.1f} ± {st.L_c_err:.1f} nm, isotropic (no in-plane unaffected line), "
                f"from {n00} 00l{ctl} and {naf} affected lines")
    return (f"{lab} along c {st.L_c:.1f} ± {st.L_c_err:.1f} nm, in-plane {st.L_ab:.1f} ± {st.L_ab_err:.1f} nm "
            f"(fitted to {n00} 00l, {nhk} hk0{ctl} and {naf} affected lines)")


_NAMES = {"twin": "twins", "inversion": "isolated inversions", "persistent": "persistent (growth) faults",
          "isolated": "isolated (deformation) faults"}


def _probs_text(fr: FaultResult, bound: bool) -> str:
    parts = []
    for p in fr.probabilities:
        if not np.isfinite(p.value):
            continue
        if bound:
            parts.append(f"≤ {_bound(p.value + 2 * (p.err if np.isfinite(p.err) else 0))} if {_NAMES[p.model]}")
        else:
            parts.append(f"{_pv(p.value, p.err)} if {_NAMES[p.model]}")
    return " or ".join(parts)


def projection_text(fr) -> str:
    return "Affected lines follow |l| / (c d*)" if fr.projection.get("passed") else "Affected lines depart from |l| / (c d*)"


def unaffected_text(fr) -> str:
    return ("Unaffected lines follow the size model" if fr.unaffected.get("passed")
            else "Unaffected lines depart from the size model")


CONTROL_TEXT = {"agree": "Control lines agree: faults, not cross strain",
                "broadened": "Control lines are broadened too",
                "overturned": "Control lines agree, but a fit to every line finds a cross strain",
                "narrower": "Control lines are narrower than the model",
                "none": "No control line could decide"}


def _comparison_only(it, family_sizes: bool = True) -> None:
    """With a stacking verdict, say first where the sizes come from, and drop the six methods' advice on which
    of them to quote."""
    from .diagnostics import Finding, SCHERRER_ADVICE, SIZE_STRAIN_ADVICE
    for f in it.findings:
        if f.topic == "Strain":
            f.text = f.text.replace(SCHERRER_ADVICE, "").replace(SIZE_STRAIN_ADVICE, "")
    # what the stacking analysis found, and what holds for every fit (the data), come first; then the six
    # methods' findings, for comparison, at most at the info level (an OK there would read as a pass of the result)
    own = ("Setup", "Instrument", "Resolution", "Angular range", "Overlap", "Indexing", "Excluded ranges", "Overlaps",
           "Guided fitting", "Unindexed peaks", "Stacking faults")
    ours = [f for f in it.findings if f.topic in own or f.level == "critical"]
    rest = [f for f in it.findings if not (f.topic in own or f.level == "critical")]
    for f in rest:
        if f.level == "ok":
            f.level = "info"
    lead = ("Sizes come from the family fit. The six standard methods assume one size for every reflection, so "
            "here they mix fault broadening, which depends on hkl, with size broadening: their sizes, and the "
            "findings on them below, are for comparison only." if family_sizes else
            "The six standard methods assume one size for every reflection; with this hkl-dependent broadening "
            "their sizes, and the findings on them below, are not reliable.")
    it.findings[:] = ours + [Finding("info", "Sizes", lead)] + rest


def inplane_untested(st: StackingResult, fr: FaultResult) -> List[str]:
    """The lines that set the in-plane size, when nothing here can tell it from an in-plane strain (#71), else [].

    An in-plane strain broadens a line by about 2 e d*(xy)^2 / d*, and the in-plane size term goes as
    d*(xy) / d* (exactly so for hk0 lines; the ellipsoid adds its c part in quadrature, so 113, 116 and 119
    differ from it by a few per cent of the strain breadth). Across lines that share one in-plane spacing
    (one value of h^2 + hk + k^2) the two therefore scale almost alike, and the fit reads an in-plane strain
    largely as a smaller L_ab. A second in-plane spacing among the unaffected lines that set or test the size
    model (300 beside 110) tells them apart. This is a count of in-plane spacings, not a threshold: the lines
    counted are the unaffected lines other than 00l that are in the fit or are usable control lines, and the
    lines returned are those in the fit."""
    aff = set(affected_families(st.model)) | {FL1}
    usable = {a for a, _ in fr.control.get("lines", [])}
    rows = [r for r in st.lines if r.family not in aff and r.family != F00L and (r.in_fit or r.label in usable)]
    spacings = {r.hkl[0] ** 2 + r.hkl[0] * r.hkl[1] + r.hkl[1] ** 2 for r in rows}
    if len(spacings) != 1:
        return []
    fr.inplane_controls = [r.label for r in rows if not r.in_fit]
    return [r.label for r in rows if r.in_fit]


def _lines_text(labels) -> str:
    return labels[0] if len(labels) == 1 else ", ".join(labels[:-1]) + " and " + labels[-1]


def _inplane_caution(labels, controls) -> str:
    one = len(labels) == 1
    held = (f" The control line{'' if len(controls) == 1 else 's'} {_lines_text(controls)} "
            f"{'shares' if len(controls) == 1 else 'share'} that spacing and so test{'s' if len(controls) == 1 else ''} "
            "this only weakly." if controls else "")
    return (f"the in-plane size rests on {_lines_text(labels)}"
            + ("" if one else ", which share one in-plane spacing")
            + ". An in-plane strain broadens lines of one in-plane spacing almost as the in-plane size does, so "
              "without a second spacing (300 beside 110, for example) the fit reads it largely as a smaller L_ab."
            + held
            + " An in-plane strain also broadens the affected lines, so it would shift the fault term by an amount, "
              "and in a direction, that these lines cannot fix; on explicit-stack P3 patterns (Cu Kα to 100°, "
              "total breadths) it lowered the fault probabilities")


def apply_verdict(res) -> None:
    """Set the verdict, headline and findings from the fault analysis, as the 4.2 design note's table says."""
    st = res.stacking
    it = res.interpretation
    if st is None or it is None:
        return
    if it.verdict_level == "critical":
        # a setup mismatch or a missing instrument profile makes the breadths themselves wrong, and with them the
        # family fit: that verdict and headline stand, and no fault probability is given
        # (the record of a joint fit is kept: the Methods text describes the family fit from it)
        st.faults = FaultResult(st.model, reason=f"{it.verdict[0].lower() + it.verdict[1:]}, so the breadths that "
                                                 "the fault analysis and the family fit rest on are not the sample's "
                                                 "own", joint=st.faults.joint if st.faults is not None else {})
    fr = st.faults
    model = f"{st.model} stacking of {st.phase}"
    faults_in = f"{st.model[0].upper() + st.model[1:]} stacking faults in {st.phase}"
    if fr is None or not fr.assessed:
        reason = fr.reason if fr is not None else st.fit_note
        fr_key = "not assessed"
        it.add("info", "Stacking faults", f"Faults not assessed for {model}: {reason}. The family table is in the "
                                          "report" + (", for diagnosis only." if it.verdict_level == "critical" else
                                                      "; the verdict is the six methods'."))
        if fr is not None:
            short = "Faults not assessed" + ("" if it.verdict_level == "critical" else ": too few single lines")
            fr.verdict, fr.verdict_level, fr.verdict_key = short, "info", fr_key
        return
    tests = [f"{projection_text(fr).lower()} (p = {fr.projection['p']:.2g})" if fr.projection.get("tested")
             else "affected lines: not testable",
             f"{unaffected_text(fr).lower()} (p = {fr.unaffected['p']:.2g})" if fr.unaffected.get("tested")
             else "unaffected lines: not testable",
             CONTROL_TEXT.get(fr.control.get("status"), str(fr.control.get("status"))).split(":")[0].lower()
             + (f" ({', '.join(f'{a} {b:+.1f}σ' for a, b in fr.control.get('lines', []))})" if fr.control.get('lines')
                else "")]
    if st.model == ABC:
        tests.append(f"shift test: {fr.shift.get('status', 'not run')}")
    else:
        tests.append(f"parity test: {fr.parity.get('status', 'not run')}")
    fr.inplane_untested = inplane_untested(st, fr)
    if fr.inplane_untested and _inplane_caution(fr.inplane_untested, fr.inplane_controls) not in fr.cautions:
        fr.cautions.append(_inplane_caution(fr.inplane_untested, fr.inplane_controls))
    brod = f"fault breadth B_rod = {1000 * fr.B_rod:.2f} ± {1000 * fr.B_rod_err:.2f} × 10⁻³ nm⁻¹"
    checks = "; ".join(tests)
    it.add("info", "Stacking faults", f"{brod[0].upper() + brod[1:]} for {model}. {checks[0].upper() + checks[1:]}.")
    for n in fr.notes + [p.note for p in fr.probabilities if p.note]:
        it.add("info", "Stacking faults", n)
    for c in fr.cautions:
        it.add("warning", "Stacking faults", c[0].upper() + c[1:] + ".")
    not_explained = ((fr.projection.get("tested") and not fr.projection["passed"])
                     or (fr.unaffected.get("tested") and not fr.unaffected["passed"])
                     or fr.parity.get("status") == "reversed"
                     or fr.control.get("status") == "narrower")
    beyond = fr.resolved and any(not p.in_range for p in fr.probabilities)
    sizes = _sizes_text(st)
    lab = _lines_text(fr.inplane_untested) if fr.inplane_untested else ""
    one = len(fr.inplane_untested) == 1
    if_size = (f"if {lab} {'is' if one else 'are'} broadened by size alone, which these data cannot establish (see the "
               "cautions)" if lab else "")
    cond = (f" These hold {if_size}." if lab else "")
    replace = True
    if not_explained:
        key, level = "not explained", "warning"
        text = "hkl-dependent broadening not explained by faulting"
        head = (f"The broadening depends on hkl in a way this fault model does not explain ({'; '.join(fr.handover)}). "
                "Per-reflection values are in the tables; whole-pattern modelling of the stacking is recommended "
                "(FAULTS, TOPAS).")
    elif not fr.resolved:
        key, level = "no faulting", it.verdict_level
        replace = False
        lim = fr.B_rod + C.FAULT_SIGNIFICANCE * fr.B_rod_err
        if fr.below_floor:
            tw = fr.prob("twin")
            it.add("ok", "Stacking faults",
                   f"No faulting resolved: the fault term (d B_rod = {st.layer_nm * fr.B_rod:.4f}"
                   + (f", twin probability {tw.value:.3f}" if tw is not None else "")
                   + f") is below the detection limit, d B_rod = {C.FAULT_DETECTION_DB_ABC:g} (twin probability "
                   f"{2 * C.FAULT_DETECTION_DB_ABC:.3f}). Unfaulted powders with a spread of crystallite shapes give "
                   f"a fault term this large (VALIDATION.md §7). Family fit: {sizes}."
                   + (f" This holds {if_size}." if lab else ""))
        else:
            it.add("ok", "Stacking faults", f"No faulting resolved: the fault term is within {C.FAULT_SIGNIFICANCE:g}σ of "
                                            f"zero (Λ_c > {1 / lim:.0f} nm). Family fit: {sizes}."
                   + (f" The bound on Λ_c holds {if_size}." if lab else ""))
        text, head = "No faulting resolved", ""
    elif beyond:
        key, level = "beyond range", "warning"
        text = "Faulting beyond the integral-breadth range: refine the stacking"
        head = (f"Faulted beyond what breadths can quantify: stacking coherence length Λ_c = "
                f"{fr.Lambda_c:.1f} nm; the fault probability exceeds {C.FAULT_MAX:g} under at least one model. "
                "Refine the stacking with a full fault model (FAULTS or TOPAS).")
    elif fr.control.get("status") == "agree" or fr.joint.get("used"):
        key, level = "faulted", "info"
        text = "Faulted"
        favour = ""
        if st.model == ABC and fr.shift.get("status") == "isolated inversions favoured":
            pi = fr.prob("inversion")
            favour = f" The shift test favours isolated inversions: α = {_pv(pi.value, pi.err)}."
        head = (f"{faults_in}: {sizes}; stacking coherence length Λ_c = "
                f"{_pv(fr.Lambda_c, fr.Lambda_c_err, 1)} nm; fault probability {_probs_text(fr, False)}.{favour}{cond}")
    else:
        key, level = "not separated", "warning"
        why = {"none": "no usable control line", "broadened": "the control lines are broadened too",
               "overturned": "a fit to every line finds a cross strain as well",
               "narrower": "the control lines are narrower than the size model"}.get(fr.control.get("status"),
                                                                                  "no usable control line")
        lo = 1.0 / (fr.B_rod + 2 * fr.B_rod_err) if fr.B_rod > 0 else np.inf
        if lab:
            # the bounds assume the in-plane lines are broadened by size alone, which nothing here tests
            text = "Faulting likely, not separated from strain; bounds conditional"
            head = (f"Faulting likely, but not separated from cross strain ({why}): {sizes}. Λ_c ≥ {lo:.0f} nm and "
                    f"fault probability {_probs_text(fr, True)}, {if_size}.")
        else:
            text = f"Faulting likely, not separated from strain: fault probability {_probs_text(fr, True)}"
            head = (f"Faulting likely, but not separated from cross strain ({why}): {sizes}; stacking coherence "
                    f"length Λ_c ≥ {lo:.0f} nm; fault probability {_probs_text(fr, True)}.")
    fr.verdict, fr.verdict_level, fr.verdict_key = text, level, key
    if replace:
        it.set_verdict(text, level)
        it.headline = head
        it.headline_key, it.headline_method = "", "family fit"
        it.headline_size, it.headline_size_err = st.L_c, st.L_c_err
        _comparison_only(it, family_sizes=key != "not explained")
