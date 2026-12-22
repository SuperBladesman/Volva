"""The uncertainties of the peak fits match the real scatter between repeated measurements."""
import numpy as np
import pytest
import synth
from conftest import CU

import volva.peaks as P
from volva.background import auto_half_width, local_noise, snip

TT = np.arange(20, 125, 0.02)
N = 30


def _scatter_over_quoted(D):
    """For each reflection: the SD of the fitted FWHM over N noise draws, over its median quoted uncertainty."""
    out = {True: {}, False: {}}
    widths = {True: [], False: []}
    try:
        for s in range(N):
            t, y, truth = synth.pattern(synth.CEO2(), D, 0, tt=TT, seed=700 + s)
            bg = snip(t, y, auto_half_width(t, y)[0])
            sg = local_noise(y, bg)
            cands = P.detect_peaks(t, y - bg, CU, noise=sg)
            for old in (True, False):
                P.UNIFORM_NOISE = old
                for f in P.fit_all(t, y - bg, cands, CU, noise=sg):
                    if f.accepted:
                        k = int(np.argmin([abs(q["tt"] - f.center) for q in truth]))
                        out[old].setdefault(k, []).append((f.fwhm, f.fwhm_err))
                        widths[old].append(f.fwhm)
    finally:
        P.UNIFORM_NOISE = False
    ratio = {old: np.array([np.std([a for a, _ in v], ddof=1) / np.median([b for _, b in v])
                            for v in out[old].values() if len(v) >= 0.8 * N]) for old in out}
    return ratio, widths


@pytest.mark.parametrize("D, old_at_least", [(20, 1.15), (60, 1.5)])
def test_quoted_widths_scatter_by_their_uncertainty(D, old_at_least):
    ratio, widths = _scatter_over_quoted(D)
    assert len(ratio[False]) >= 11
    assert 0.8 < np.median(ratio[False]) < 1.2, ratio[False]      # 30 draws fix each SD to about 13 %
    assert np.median(ratio[True]) > old_at_least                  # as to 4.3.1
    assert widths[True] == widths[False]                          # the uncertainty changes, the fit does not


def test_weak_data_with_the_background_already_subtracted_keep_their_peaks():
    """Points whose estimated noise is near zero must not blow the uncertainties up and get the peaks rejected."""
    kept = {True: 0, False: 0}
    try:
        for s in range(4):
            t, y, _ = synth.pattern(synth.CEO2(), 50, 0, tt=TT, seed=40 + s, scale=2e3)
            y = y - synth.pattern(synth.CEO2(), 50, 0, tt=TT, seed=0, scale=1e-9)[1].mean()
            bg = snip(t, y, auto_half_width(t, y)[0])
            sg = local_noise(y, bg)
            cands = P.detect_peaks(t, y - bg, CU, noise=sg)
            for old in kept:
                P.UNIFORM_NOISE = old
                kept[old] += sum(f.accepted for f in P.fit_all(t, y - bg, cands, CU, noise=sg))
    finally:
        P.UNIFORM_NOISE = False
    assert kept[True] >= 40 and kept[False] >= 0.95 * kept[True], kept
