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

### First run (small set)
- Set: twin and isolated inversion, p = 0, 0.01, 0.02, 0.05, 0.10, 0.20, N = 40 (22.4 nm), W = 20 nm, no strain, three noise draws each. That is 11 cases and 33 patterns.
- Analysis: each pattern with the P3 cell it was made with and default settings.
- Results: `validation/results_small.csv`.

Twin probability recovered under the twin model (mean ± SD over three draws):

| True p | 0.01 | 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|
| Recovered | 0.0023 ± 0.0012 | 0.018 ± 0.005 | 0.050 ± 0.004 | 0.105 ± 0.004 | 0.159 ± 0.016 |
| Bias | −77 % | −10 % | +1 % | +5 % | −21 % |

Findings that stop this counting as a validation:
1. **Verdicts.** On the twin patterns the verdict was *not explained* in 13 of 18, including all three unfaulted ones, and *not separated* in the other 5. The χ² tests fail on DIFFaX patterns, where they passed on patterns built on the family model. A false *not explained* on unfaulted data is a failure.
2. **Size along c.** The family fit gives L_c ≈ 14–16 nm for N d = 22.4 nm. Measured directly on the noise-free DIFFaX output, the 003 and 006 lines already give 1/β* ≈ 18–19 nm, so part of the gap lies in how the finite stack is represented and part in the analysis. Neither is understood yet.
3. **Isolated inversions.** No inversion case could be assessed. DIFFaX reported that these patterns do not have the Laue symmetry it was given. At p = 0, the pure-orientation crystal did not reproduce the pattern of the 50:50 twin crystal at p = 0, which a powder pattern should. So the inversion input to DIFFaX, or this layer model's symmetry, is wrong, and these patterns are not used.
4. **Small p.** At p = 0.01 the fault term is too small against the size broadening to be recovered. The working range will start above it.

What is still to do before 4.2.0 is released:
- Explain findings 1 to 3.
- Run the full set (`python validation/generate.py --full`; N = 20, 40, 100; W = 10, 20, 50 nm; p to 0.30; ten draws).
- Add the negative controls (unfaulted platelets, cross strain, an O3 intergrowth, P2 indexed as P3) and the two-layer cases.
- Set the working range and the provisional thresholds (`FAULT_FIRST_ORDER_MAX`, `FAULT_MAX`, `LINE_SIGMA_*`, `CONTROL_CLEARANCE`) from the results.
