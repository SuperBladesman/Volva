# Völva 4.1: validation protocol

**Purpose:** show, on this lab's instruments, that Völva reports crystallite size within agreed limits and never reports a size for crystallites beyond instrumental resolution. Complete this protocol before the tool is used for reported results.

## 1. Before measuring: settle the convention

Völva reports **L_vol**, the volume-weighted mean column length (integral breadth, K = 1). NIST SRM 1979 certifies L_vol for each reflection, so no conversion is needed. Do not compare with FWHM-based sizes or with K = 0.9/0.94 values.

## 2. Materials

| Material | Role | Check |
|---|---|---|
| NIST SRM 660c LaB₆ | Instrument profile | FWHM scatter about the Caglioti curve ≤ 5% of the typical width; no standard peak more than 10% from the model; no η-noise warning; position check passes. Scan with a step ≤ FWHM/5 (≈ 0.015° on a typical Bragg–Brentano instrument) |
| NIST SRM 1979 ZnO, 15 nm material | Small-size accuracy | Per-line L_vol against certificate (certified 14.5–28.6 nm across 22 lines) |
| NIST SRM 1979 ZnO, 60 nm material | Larger-size accuracy | Per-line L_vol against certificate (certified 66.7–112.4 nm) |
| CeO₂ round-robin sample (Balzar et al., *J. Appl. Cryst.* 37, 911, 2004), if available | Near-isotropic check | Size and strain against the published consensus |
| Well-crystallised LaB₆ or Si run as a *sample* | Negative control | Must be reported as "> X nm (resolution-limited)" |
| Two or three routine lab samples | Real-world agreement | Compare with whole-pattern fitting (GSAS-II / HighScore) |

The SRM 1979 certification used SRM 660b for its instrument profile. Record which LaB₆ lot you use.

## 3. Measurements

Use the lab's routine optics and scan programme; the instrument profile must match what users will run. For each material:

1. Take three fresh mounts, by two operators.
2. Measure at step sizes of 0.01°, 0.02° and 0.03° (same counting statistics per degree where possible).
3. Analyse with default settings, then again after unticking any flagged peaks. Record both.

Save each run's export bundle; the `_session.json` file is the record.

## 4. Suggested acceptance criteria (to be agreed with the lab manager)

| Criterion | Limit |
|---|---|
| 60 nm ZnO, per-line L_vol | within ±10% of the certificate |
| 15 nm ZnO, per-line L_vol | within ±15% of the certificate |
| Repeatability (mounts, operators) | CV < 5% |
| Step-size dependence | < 5% change in L_vol |
| Negative control | flagged resolution-limited in 100% of runs |
| Upper reporting limit | largest L_vol the lab will quote; set from the 60 nm results and the resolution threshold |

## 5. Results log (fill in)

| Date | Material | Mount / operator | Step (°) | Profile file | Völva version | Headline | Per-line within limit (n/N) | Pass? |
|---|---|---|---|---|---|---|---|---|
| | | | | | 4.1.2 | | | |

## 6. Re-validation triggers

Re-run the SRM 1979 check after any of the following:

- a change of optics, detector or tube;
- a new instrument profile made with a different standard lot;
- any Völva release that changes `profiles.py`, `peaks.py`, `correction.py` or `methods.py`.

## 7. Stacking faults (4.2): validation against DIFFaX — first run, not yet passed

**Status, 15th December 2026: in progress. The fault analysis is not yet validated, and the results below are reported as found.**

### Generator
Patterns are made with GSAS-II's DIFFaX routines (Treacy, Newsam & Deem, 1991; Toby & Von Dreele, 2013) through `volva.forward.GSASIIDiffax`. The script is `validation/generate.py`, and the run used GSAS-II from its public GitHub repository with `pydiffax` compiled with f2py. The model is P3-like: an MO₂ slab (M = Mn, O at ±0.18 d, Na0.67 half-way between slabs above M), a = 2.89 Å, d = 5.6 Å, N slabs per crystal and a lateral width W. It is illustrative, not a refined structure. The faults are the twin and isolated-inversion models of `volva.forward`. Each sample pattern is convolved with the shipped synthetic instrument profile (`examples/SYNTHETIC_LaB6_profile.json`). Cu Kα₂ is added, the pattern is resampled to the 0.0217° step of the Aeris scans over 10–100°, scaled to 8000 counts at the strongest point over a background of about 200, and given Poisson noise. The noise-free DIFFaX output is kept in `validation/sample/`. The .xy patterns are not committed (the repository ignores *.xy): `validation/run.py` remakes them exactly from that output when they are missing, so the analysis can be rerun without GSAS-II. The table below is from patterns remade that way.

### First run (small set), after the review fixes
- Set: twin and isolated inversion, p = 0, 0.01, 0.02, 0.05, 0.10, 0.20, N = 40 (22.4 nm), W = 20 nm, no strain, three noise draws each. That is 11 cases and 33 patterns.
- Analysis: each pattern with the P3 cell it was made with and default settings.
- Results: `validation/results_small.csv`. These are from the second generation, made after the independent review corrected the slab geometry of the GSAS-II input; the first generation had octahedral interlayers.

Twin probability recovered under the twin model (mean ± SD over three draws):

| True p | 0.01 | 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|
| Recovered | 0.009 ± 0.002 | 0.025 ± 0.004 | 0.052 ± 0.000 | 0.107 ± 0.003 | 0.165 ± 0.002 |
| Bias | −9 % | +26 % | +4 % | +7 % | −18 % |

Verdicts on the 18 twin patterns:

| True p | Verdicts |
|---|---|
| 0 | not explained ×3 |
| 0.01 | no faulting ×2, not explained ×1 |
| 0.02 | not separated ×2, faulted ×1 |
| 0.05, 0.10 | not separated ×3 each |
| 0.20 | not explained ×3 |

Findings that stop this counting as a validation:
1. **False alarms.** All three unfaulted patterns are called *not explained*. A false alarm on unfaulted data is a failure.
2. **Size along c.** The family fit gives L_c ≈ 13–14 nm for N d = 22.4 nm. Measured directly on the noise-free DIFFaX output, the 00l lines are already broader than N layers alone would make them. So part of the gap lies in how DIFFaX's finite stack is set up here, and part in the analysis. The mismatch in the size model is the likely cause of finding 1.
3. **Isolated inversions.** No inversion case gives a usable result. DIFFaX still reports that these patterns lack the Laue symmetry it was given. Running the same case with the Laue class −1 gives an identical pattern, so the symmetry setting is not the cause. The inversion input, or how DIFFaX treats a transition matrix with identical rows, is still to be understood, and these patterns are not used.
4. **Control lines.** At p = 0.05 and 0.10 the twin patterns are *not separated*: their control line sits on the tail of 0 1 11, or is too weak to test. That is the behaviour the review asked for, but it means the faulted verdict is rarely reached on this model.
5. **Small p.** At p = 0.01 the fault term is barely resolved against the size broadening.

What is still to do before 4.2.0 is released:
- Explain findings 1 to 3.
- Run the full set (`python validation/generate.py --full`; N = 20, 40, 100; W = 10, 20, 50 nm; p to 0.30; ten draws).
- Add the negative controls (unfaulted platelets, cross strain, an O3 intergrowth, P2 indexed as P3) and the two-layer cases.
- Set the working range and the provisional thresholds (`FAULT_FIRST_ORDER_MAX`, `FAULT_MAX`, `LINE_SIGMA_*`, `CONTROL_CLEARANCE`) from the results.

### Explicit-stack generator (#58): first results, 15th December 2026
DIFFaX driven through GSAS-II proved unreliable as a truth. For one 40-slab crystal its 00l lines disagreed in breadth by up to a factor of 7 (003 against 006), and its isolated-inversion runs were unusable.

`validation/explicit.py` replaces it as the default generator (`generate.py --generator explicit`):
- It draws explicit stacking sequences from each fault model and sums the scattering of every slab exactly.
- Each crystal is a disc. Thickness and diameter follow independent lognormal distributions (log-SD 0.4), because a single size gives the Laue interference shape, which no real powder shows.
- The true volume-weighted column lengths are computed from the drawn population.
- The powder average is a Monte Carlo integral over reciprocal space.
- It shares no code with the recursion it tests.

Set: median N = 40 slabs, median W = 20 nm, two noise draws per case. Fault probability recovered under the true model:

| Model, p | Lorentzian parts (default): p, L_c, L_ab | Total breadths: p, L_c, L_ab | True L_c, L_ab |
|---|---|---|---|
| none, 0 | 0.014, 48.7, 36.3 | 0.010, 27.0, 23.2 | 27.7, 24.2 |
| twin, 0.02 | 0.037, 51.4, 39.4 | 0.029, 26.1, 25.1 | 26.9, 27.1 |
| twin, 0.05 | 0.072, 48.8, 35.7 | 0.053, 25.2, 25.7 | 25.5, 27.3 |
| twin, 0.10 | 0.094, 47.0, 34.0 | 0.099, 28.2, 25.6 | 29.3, 27.2 |
| inversion, 0.02 | 0.036, 46.9, 41.4 | 0.025, 26.6, 23.9 | 27.3, 24.1 |
| inversion, 0.05 | 0.061, 43.5, 35.7 | 0.049, 26.5, 22.4 | 28.2, 23.0 |
| inversion, 0.10 | 0.122, 45.4, 42.5 | 0.104, 29.0, 26.0 | 30.8, 26.3 |

Results are in `validation/results_explicit_probe_*.csv`. Sizes are in nm.

What this shows:
- **Lorentzian parts are biased.** With a realistic size distribution the profile lies between Gaussian and Lorentzian. Its Lorentzian part understates the size broadening, so the default fit overestimates sizes by 60–90 % and biases the probabilities.
- **Total breadths work.** Sizes come back within about 5 %, and probabilities within 7 % at p = 0.05–0.10 for both fault models.
- **A small offset remains.** At low p there is an offset of about 0.01 in probability, which turns unfaulted patterns into *not separated*. The ellipsoid size model is the likely cause, since the crystals are discs (#60).
- **The trade-off.** With total breadths, a weak control line no longer separates a Lorentzian cross strain from faults: two negative-control tests fail. So the default stays on Lorentzian parts until the joint fault and cross-strain fit (#59) is in. `stacking_breadth="total"` is available meanwhile.
