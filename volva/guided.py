"""
Guided fitting (4.2): fit the lines that blind detection missed, where the cell says they are.

Given a phase, every line of the first (analysed) phase that no fitted peak owns is tried once,
at its calculated position after the specimen-displacement correction. The fit is made on the
pattern with every accepted peak's model subtracted, so a guided line is never fitted into the
tail of a stronger neighbour. The centre is held within GUIDED_CENTRE_FWHM of the expected FWHM
of its calculated position, and the fit is accepted at GUIDED_AREA_SIGMA instead of the 5σ used
for blind detection; every other acceptance test is the one used for detected peaks. A line
that fails is reported as not detected, never as a zero breadth.

Lines are not tried when another line, of any phase, lies within UNRESOLVED_FWHM of the expected
FWHM (the fitted peak would be a composite and not used), when a fitted peak already lies that
close, or when they fall in an excluded range.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from . import constants as C
from .peaks import Candidate, PeakFit, fit_group, peak_model


@dataclass
class GuidedAttempt:
    hkl: str
    two_theta_calc: float          # degrees, displacement-corrected
    accepted: bool
    note: str
    area_sigma: float = np.nan


def expected_fwhm(tt: float, peaks, profile=None) -> float:
    """FWHM expected at tt: interpolated from the fitted single peaks, else 1.5 x the instrument's."""
    pts = sorted((p.two_theta, p.fit.fwhm) for p in peaks if getattr(p, "status", "") == "single")
    if len(pts) >= 2:
        x, y = np.array(pts).T
        return float(np.interp(tt, x, y))
    if len(pts) == 1:
        return float(pts[0][1])
    if profile is not None:
        return 1.5 * float(profile.total_fwhm_at(tt))
    return 0.1


def _owned(ix) -> set:
    out = set()
    for a in ix.assignments:
        for c in a.components:
            out.add((c.get("phase"), c.get("hkl")))
        if a.status == "single":
            out.add((a.phase, a.label))
    return out


def guided_fits(two_theta, y_sub, noise, ix, peaks, wl, settings, profile, min_fwhm, log) -> tuple:
    """Try each missed line of the primary phase. Returns (accepted PeakFits with their hkl, attempts)."""
    if not ix.phases:
        return [], []
    primary = ix.primary
    p = ix.displacement if np.isfinite(ix.displacement) else 0.0
    lo, hi = float(two_theta.min()), float(two_theta.max())
    excluded = [tuple(r) for r in settings.excluded_ranges]
    owned = _owned(ix)
    accepted_fits = [pk.fit for pk in peaks]
    model = np.zeros_like(y_sub, dtype=float)
    for f in accepted_fits:
        model += peak_model(f, two_theta, wl)
    resid = y_sub - model
    all_tt = np.array([L.two_theta + p * np.cos(np.radians(L.two_theta / 2)) for L in ix.lines])
    centres = np.array([pk.two_theta for pk in peaks]) if peaks else np.array([])
    fits_out, attempts = [], []
    for k, L in enumerate(ix.lines):
        if L.phase != primary or (L.phase, L.label) in owned:
            continue
        if L.intensity is not None and L.intensity < C.GUIDED_MIN_INTENSITY:
            continue
        tt = float(all_tt[k])
        w = expected_fwhm(tt, peaks, profile)
        if tt - 2 * w < lo or tt + 2 * w > hi:
            continue
        if any(min(a, b) <= tt <= max(a, b) for a, b in excluded):
            continue
        reach = C.UNRESOLVED_FWHM * w
        others = [j for j in range(len(ix.lines)) if j != k and abs(all_tt[j] - tt) <= reach]
        if others:
            attempts.append(GuidedAttempt(L.label, tt, False, "not tried: within one FWHM of "
                                          + ", ".join(f"{ix.lines[j].phase} {ix.lines[j].label}" for j in others)))
            continue
        if len(centres) and np.min(np.abs(centres - tt)) <= C.GUIDED_CLEARANCE_FWHM * w:
            attempts.append(GuidedAttempt(L.label, tt, False, "not tried: within "
                                          f"{C.GUIDED_CLEARANCE_FWHM:g} FWHM of a fitted peak, whose tail it would share"))
            continue
        i = int(np.argmin(np.abs(two_theta - tt)))
        cand = Candidate(pos=tt, height=float(max(resid[i], 1e-9)), fwhm_est=w, prominence=0.0, snr=0.0)
        fits = fit_group(two_theta, resid, [cand], wl, doublet=settings.doublet, group_id=-1, noise=noise,
                         min_r2=settings.min_r2, min_fwhm=min_fwhm,
                         min_area_sigma=C.GUIDED_AREA_SIGMA, centre_halfwidth=C.GUIDED_CENTRE_FWHM * w)
        f = fits[0]
        f.flags.append("guided")
        if f.accepted and not (np.isfinite(f.snr_fit) and f.snr_fit >= C.GUIDED_AREA_SIGMA):
            f.accepted = False
            f.message = "no uncertainty on the fitted area"
        if f.accepted and f.fwhm < C.GUIDED_MIN_WIDTH * w:
            f.accepted = False
            f.message = (f"narrower than {C.GUIDED_MIN_WIDTH:g} × the FWHM expected here ({f.fwhm:.3f}° against "
                         f"{w:.3f}°)")
        if f.accepted:
            fits_out.append(f)
            # later guided fits see this one subtracted, and are kept clear of it
            resid = resid - peak_model(f, two_theta, wl)
            centres = np.append(centres, f.center)
            attempts.append(GuidedAttempt(L.label, tt, True, "fitted", f.snr_fit))
        else:
            attempts.append(GuidedAttempt(L.label, tt, False, f"not detected: {f.message}", f.snr_fit))
    for a in attempts:
        s = f", area {a.area_sigma:.1f}σ" if np.isfinite(a.area_sigma) else ""
        log.append(f"  guided {primary} {a.hkl} at {a.two_theta_calc:.3f}°: {a.note}{s}")
    return fits_out, attempts
