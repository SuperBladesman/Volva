# Völva: validation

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

## 7. Stacking faults (4.2): validation on synthetic patterns

**Status, 18th December 2026: for ABC stacking on synthetic laboratory Cu Kα patterns (10–100° 2θ, no strain), the validation grid (#65, below) sets a working range. Faults are detected from a twin probability of about 0.025. Reported probabilities carry an additive offset of about +0.01 for powders with a spread of crystallite shapes, which Völva does not subtract. Between 0.05 and 0.10, the mean value less that offset is within 5 % of the truth; single patterns scatter by 10–15 %. Median sizes come back 1–8 % low. The *Faulted* verdict is reached in 30 of 54 patterns at 0.05 and 7 of 54 at 0.10 (rerun of 22nd December, §10), most of the rest being reported as not separated from strain. An in-plane microstrain is read largely as a smaller L_ab and moved the probability by up to 0.015 on the line set tested (#71, below); cross strain and intergrowths are not covered. Two-layer stacking was tested on a small synthetic sample and on NIST's SRM 1979 ZnO, against information values only (§8). The fault analysis has not yet been tested on measured patterns of a layered oxide. The earlier runs below are kept as found.**

### Generator
Patterns are made with GSAS-II's DIFFaX routines (Treacy, Newsam & Deem, 1991; Toby & Von Dreele, 2013) through `volva.forward.GSASIIDiffax`. The script is `validation/generate.py`, and the run used GSAS-II from its public GitHub repository with `pydiffax` compiled with f2py. The model is P3-like: an MO₂ slab (M = Mn, O at ±0.18 d, Na0.67 half-way between slabs above M), a = 2.89 Å, d = 5.6 Å, N slabs per crystal and a lateral width W. It is illustrative, not a refined structure. The faults are the twin and isolated-inversion models of `volva.forward`. Each sample pattern is convolved with the shipped synthetic instrument profile (`examples/SYNTHETIC_LaB6_profile.json`). Cu Kα₂ is added, the pattern is resampled to the 0.0217° step of a typical laboratory scan over 10–100°, scaled to 8000 counts at the strongest point over a background of about 200, and given Poisson noise. The noise-free DIFFaX output is kept in `validation/sample/`. The .xy patterns are not committed (the repository ignores *.xy): `validation/run.py` remakes them exactly from that output when they are missing, so the analysis can be rerun without GSAS-II. The table below is from patterns remade that way.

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
- Set the working range and the provisional thresholds (`FAULT_FIRST_ORDER_MAX`, `FAULT_MAX`, `LINE_SIGMA_*`, `CONTROL_CLEARANCE`) from the results: done with the grid, below.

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
- **The trade-off.** With total breadths, a weak control line no longer separated a Lorentzian cross strain from faults: two negative-control tests failed. The SRM 1979 work (§8) resolved this: the control test now requires 95 % power, the fault term is added to the Lorentzian part of the profile, and total breadths are the default.

After those changes, and the cylinder size model (#60) chosen by the Akaike criterion alone (before the rule that the cylinder must win by more than 2), the same seven cases gave (total breadths, two draws each): unfaulted 0.006 (*no faulting*, both draws); twins 0.029, 0.058 and 0.108 at 0.02, 0.05 and 0.10; inversions 0.026, 0.056 and 0.113. A positive bias of about 0.006–0.013 remains, and several faulted cases come out *not separated* (no usable control line) or *not explained*. The full grid (#65, below) explains the bias and sets the working range.

### Validation grid (#65): 16th December 2026
**Set.** Explicit-stack patterns (`validation/grid.py`), three noise draws each:
- ABC stacking (P3-like): twins and isolated inversions at p = 0.02, 0.05, 0.10 and 0.20, with median thickness N = 20, 40 and 100 slabs and median diameter W = 10, 20 and 50 nm, plus unfaulted patterns at the same nine sizes;
- two-layer stacking (P2-like): persistent and isolated faults at p = 0.02, 0.05 and 0.10, plus unfaulted, at N = 40 and W = 20 nm;
- a negative control: the two-layer patterns analysed with an ABC cell, the wrong model.

That is 88 cases and 264 patterns, plus 21 wrong-model analyses: 285 analyses, none dropped. Each was run with the true cell, `stacking="auto"`, total breadths and 300 Monte Carlo draws, with the code of commit 260586b. Results: `validation/grid/results.csv`; summary: `validation/grid/summary.md` (`python validation/grid.py summary`). Not covered: strain, a–c cross strain, intergrowths, and data other than Cu Kα over 10–100°.

**Fault probability, ABC stacking** (each p: 54 patterns over both fault models and all sizes; unfaulted: 27):

| True p | 0 | 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|
| Recovered, mean | 0.011 | 0.029 | 0.059 | 0.109 | 0.190 |
| Less the unfaulted offset, relative to p | | −12 % | −4 % | −2 % | −11 % |

- **An offset of about +0.01.** It is the same at every p up to 0.10, so it is additive, and it is larger for small crystallites: +0.015 to +0.017 at N = 20 and W = 10–20 nm, +0.005 to +0.007 at N = 100.
- **Its cause is the spread of crystallite shapes.** For discs whose thickness and diameter vary independently (lognormal, log-SD 0.4, as generated), the volume-weighted breadth at 45° from c is 20 % above the ellipsoid that passes through the population's 00l and hk0 breadths, and 12 % above a single cylinder. This holds at every size tried (computed with `stacking.size_term` over 20 000 drawn crystals). The affected lines lie between 00l and hk0, so the excess goes into the fault term. Real powders have shape spreads too, so this is a property of the method, not only of the generator.
- **The cylinder is rarely chosen** (5 of 264 analyses), because neither single shape describes the population.
- **Uncertainties are conservative.** Between noise draws the probabilities scatter by about 0.35–0.44 of their reported uncertainty. Once the offset is removed, 90 % lie within 2σ of the truth. The raw 2σ coverage (56–81 %) is low because of the offset, not the error bars, so `LINE_SIGMA_*` are unchanged.
- **Sizes** come back 1–8 % low: medians of L_c and L_ab are 0.92–0.99 of the truth.

**Verdicts, ABC stacking,** with the detection limit below applied to the same fits:

| True p | Faulted | Not separated | Not explained | No faulting | Beyond range | Not assessed |
|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 3 | 24 | 0 | 0 |
| 0.02 | 16 | 21 | 10 | 7 | 0 | 0 |
| 0.05 | 31 | 15 | 8 | 0 | 0 | 0 |
| 0.10 | 8 | 26 | 14 | 0 | 0 | 6 |
| 0.20 | 0 | 0 | 8 | 1 | 24 | 21 |

The files in `validation/grid/` are now those of the rerun of 22nd December with corrected peak uncertainties (§10), which give *Faulted* in 12, 30, 7 and 0 of 54 patterns at p = 0.02, 0.05, 0.10 and 0.20; the text and tables here are the first run's.

- **The control lines were rarely usable.** Across the 237 right-model analyses that reached the control test, the status was none in 173, agree in 51, narrower in 11 and broadened in 2. In P3 the controls (113, 116, 119) sit on the tails of affected lines or are too weak. The joint fit decided 44 analyses.
- **The verdicts are cautious.** At p = 0.05 *Faulted* is reached in 31 of 54; at 0.10, in 8 of 54, because the lines broaden and crowd. The probability itself is reported under *not separated* as an upper bound.
- **Unfaulted patterns, before the limit:** 1 of 27 was called *Faulted* and 15 *Faulting likely, not separated*. With the limit, none is. Three remain *not explained*: controls narrower than the model, at N = 20 and W = 50 nm.

**Two-layer stacking** (three patterns per case, a small sample):
- persistent faults recovered at 0.018, 0.057 and 0.103 for p = 0.02, 0.05 and 0.10, all *Faulted* at 0.05 and 0.10;
- isolated faults biased high: 0.031, 0.066 and 0.165;
- unfaulted: *no faulting* twice, *not separated* once.

**Wrong model.** The 21 two-layer patterns analysed as ABC were all *not assessed* (a median of 7 of 14 peaks unindexed). None was called faulted.

**Thresholds set from the grid:**
- `FAULT_DETECTION_DB_ABC` = 0.012 (new). In ABC stacking a fault term with d B_rod below 0.012 (twin probability 0.024) is reported as no faulting, unless the control lines agree with the fault-free model; agreeing controls have checked the size model where the offset arises. The 95th percentile of d B_rod on the unfaulted patterns was 0.0114. Two-layer stacking has the parity test, which the offset does not affect, and no limit.
- `FAULT_FIRST_ORDER_MAX` = 0.05, kept: less the offset, the bias is −4 % at 0.05 and −2 % at 0.10.
- `FAULT_MAX` = 0.20, kept: at 0.20 the value comes back 5 % low, but 21 of 54 patterns are not assessable and 8 not explained.
- `LINE_SIGMA_*`, kept (conservative, above).
- `CONTROL_CLEARANCE`, kept. Controls are lost mostly to weakness, not to the clearance.

**Working range** for ABC stacking on laboratory Cu Kα data:
- faults are detected from a twin probability of about 0.025;
- reported probabilities carry an offset of about +0.01 for powders with a spread of crystallite shapes, which Völva does not subtract, because it depends on that spread;
- between 0.05 and 0.10 the value less that offset is within 5 % of the truth.

### In-plane microstrain (#71): 16th December 2026
**Question.** In a laboratory Cu Kα scan to 100° 2θ, a P3-like phase has one in-plane spacing among its unaffected lines: 110, with the control lines 113, 116 and 119, which share it (300 lies near 135° and overlaps 1 0 19). An in-plane strain broadens such lines almost as the in-plane size does (exactly so for 110; on 113, 116 and 119 the ellipsoid's c part leaves a few per cent of the strain breadth over). What does an in-plane strain do to the fault term?

**Set.** `validation/grid_inplane.py`: the grid's ABC twin cases at p = 0.05 and 0.10, N = 40 slabs, W = 20 nm, with each crystal's in-plane lattice parameter spread by a relative SD e_ab = 0, 0.001 or 0.002 (`validation/explicit.py`). The 400 drawn crystals realise that spread to within 7 % (volume-weighted, in the table). Each strained pattern shares its unstrained twin's sample seed and noise draws, so the pair differs by the strain alone; the unstrained samples are identical to the main grid's (checked). Three noise draws each: 18 analyses, none dropped, total breadths, with the code of this change. The files in `validation/grid_inplane/` are those of the rerun of 22nd December (§10): the shifts agree with this table to 0.0006, and two patterns went from *Faulted* to *not separated*.

| p | e_ab | realised | e_WH / % | n | L_ab / true | twin p recovered | Δp | B_rod / 10⁻³ nm⁻¹ | ΔB_rod | strain in fit | in-plane caution | verdicts |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0 | 0.00000 | 0.000 | 3 | 0.941 ± 0.009 | 0.0639 ± 0.0005 | +0.0000 | 61.18 ± 0.48 | +0.00 | 0 of 3 | 3 of 3 | faulted 2, not separated 1 |
| 0.05 | 0.001 | 0.00101 | 0.126 | 3 | 0.830 ± 0.013 | 0.0621 ± 0.0009 | -0.0019 | 59.29 ± 0.88 | -1.88 | 0 of 3 | 3 of 3 | faulted 2, not separated 1 |
| 0.05 | 0.002 | 0.00201 | 0.252 | 3 | 0.682 ± 0.016 | 0.0561 ± 0.0022 | -0.0079 | 53.20 ± 2.21 | -7.97 | 0 of 3 | 3 of 3 | not explained 2, not separated 1 |
| 0.10 | 0 | 0.00000 | 0.000 | 3 | 0.938 ± 0.008 | 0.1115 ± 0.0018 | +0.0000 | 113.27 ± 2.14 | +0.00 | 0 of 3 | 3 of 3 | faulted 2, not separated 1 |
| 0.10 | 0.001 | 0.00107 | 0.134 | 3 | 0.803 ± 0.009 | 0.1062 ± 0.0029 | -0.0054 | 107.00 ± 3.42 | -6.28 | 0 of 3 | 3 of 3 | not separated 2, faulted 1 |
| 0.10 | 0.002 | 0.00215 | 0.269 | 3 | 0.651 ± 0.020 | 0.0965 ± 0.0016 | -0.0150 | 95.95 ± 1.69 | -17.32 | 0 of 3 | 3 of 3 | faulted 2, not separated 1 |

**Result.**
- An in-plane strain is read largely as a smaller in-plane size: L_ab falls from 0.94 of the truth to 0.80–0.83 at e_ab = 0.001 and to 0.65–0.68 at e_ab = 0.002.
- The twin probability fell by 0.002 and 0.005 at e_ab = 0.001 (p = 0.05 and 0.10), and by 0.008 and 0.015 at e_ab = 0.002 (a Williamson–Hall strain of about 0.25 %).
- The isotropic strain term was not kept in any of the 18.
- Of the 12 strained patterns, the control lines (which share 110's in-plane spacing) were usable in 4. They agreed with the model in 2 and were narrower than it in 2 (verdict *not explained*), so they test the in-plane size only weakly.
- The strain partly or wholly cancels the grid's positive offset of about +0.01 (above): at p = 0.05 the strained values still lie above the truth, and at p = 0.10 with e_ab = 0.002 below it.

The sign is not established beyond this line set. An in-plane strain also broadens the affected lines, by an amount that depends on their in-plane spacing (10l, 20l), and the smaller L_ab absorbs that differently in each family. So the shift it gives the fault term depends on which affected lines are fitted.

**What Völva does about it.** When the unaffected lines that set or test the in-plane size share one in-plane spacing, Völva:
- adds a caution naming them;
- says in the headline that the fault values hold only if those lines are broadened by size alone;
- for *not separated*, gives its bounds only on that condition.

This is a count of in-plane spacings, not a threshold, and every pattern here gets the caution. An in-plane strain term would need a second in-plane spacing in the fit (300 beside 110), which these data do not have, so it is not fitted.

## 8. Certified data: NIST SRM 1979 and SRM 660c (15th December 2026)

**Status: per-line ⟨L⟩vol passed for both powders; ⟨L⟩area passed for the 15 nm powder and is 15 % low for the 60 nm powder, for the reason given below.** First run on a development version after 4.1.3; rerun with 4.3.0 on 18th December 2026, with identical per-line results (only the wording of the *Faulted* headlines in the summary files changed: 60 nm in every run, 15 nm in the 2θ ≤ 27.8° run).

### Data
NIST released the data behind both certificates (data release mds2-2269, https://doi.org/10.18434/M32269):
- `srm_1979_cifs_20201110a.zip`: nine pdCIF files from APS 11-BM (λ = 0.41419 Å, capillary), five bottles of the 15 nm powder and four of the 60 nm powder. Each holds the measured pattern, the same pattern on a corrected angle scale, and NIST's recomputed fit; Völva reads the corrected measured block.
- `srm_660c_cifs_20201029_081700.zip`: 20 laboratory scans of SRM 660c LaB₆ (NIST divergent-beam diffractometer, Cu Kα, post-specimen graphite analyser), segmented around the peaks.

The files are not in the repository. Unpack the zips and run `python validation/srm1979.py FOLDER` and `python validation/srm660c_null.py FOLDER`; the outputs are in `validation/results_srm1979/`. The certified values (Tables 3–5 of Cline *et al.*, 2020, *J. Res. NIST* 125, 125020) are in `validation/srm1979_certified.json`.

### What is compared
NIST certifies ⟨L⟩area and ⟨L⟩vol for 22 reflections of each powder, from Fourier transforms of the individual 11-BM profiles. They are apparent values: each includes every kind of sample broadening (size, faults, strain). Völva's equivalents need no model: ⟨L⟩vol = λ / (β cos θ) from the integral breadth of the sample profile, and ⟨L⟩area = λ / (2 β_L cos θ) from its Lorentzian part (a Voigt's Fourier coefficients are exp(−2β_C L − πβ_G² L²), so the initial slope gives ⟨L⟩area = 1/2β_C). Each value is the mean over the bottles, against the certified value and its expanded (k = 2) Type A+B uncertainty.

**Phase.** `validation/srm1979_ZnO_15nm.cif` and `_60nm.cif` hold NIST's atom sites with the certified cells. NIST's own block gives γ = 90° and no b, α or β for this hexagonal cell; Völva now refuses a cell that lacks the space group's symmetry, so the CIF was written out in full.

**Instrument.** The run-specific 11-BM calibration (a high-resolution SRM 660c scan) is not in the release. The nominal GSAS-II parameters for APS 11-BM at 30 keV were used (`defaultIparms.py`: U 1.163, V −0.126, W 0.063 centideg², X = Y = 0), an instrument FWHM of 0.006–0.010°, purely Gaussian, against sample breadths of about 0.2° (15 nm) and 0.03° (60 nm).

### Per-line results (all 2θ, nominal instrument profile)
Völva / certified ± U, in nm; **✗** marks a value outside the certified uncertainty.

| hkl (NIST) | Warren class | 15 nm ⟨L⟩vol: Völva / certified | 15 nm ⟨L⟩area | 60 nm ⟨L⟩vol | 60 nm ⟨L⟩area |
|---|---|---|---|---|---|
| 010 | unaffected | 26.7 / 26.5 ± 2.9 | 18.2 / 18.4 ± 3.0 | 116.7 / 112.4 ± 12.8 | 65.2 / 76.1 ± 15.5 |
| 002 | unaffected | 29.1 / 28.6 ± 3.0 | 19.8 / 18.9 ± 3.1 | 107.4 / 106.0 ± 12.0 | 64.6 / 75.5 ± 12.3 |
| 011 | affected, l odd | 23.3 / 23.5 ± 2.6 | 14.1 / 14.7 ± 2.4 | 102.4 / 101.7 ± 11.6 | 55.1 / 67.7 ± 10.9 **✗** |
| 012 | affected, l even | 16.2 / 16.3 ± 1.9 | 8.1 / 8.3 ± 1.4 | 77.7 / 76.0 ± 8.8 | 38.8 / 39.6 ± 6.5 |
| 110 | unaffected | 25.6 / 26.1 ± 2.8 | 17.4 / 19.2 ± 3.5 | 106.7 / 106.5 ± 11.9 | 58.0 / 71.6 ± 11.3 **✗** |
| 013 | affected, l odd | 19.8 / 20.1 ± 2.2 | 10.6 / 11.2 ± 1.8 | 83.5 / 84.0 ± 10.4 | 43.7 / 52.1 ± 12.2 |
| 020 | unaffected | 24.8 / 24.7 ± 2.8 | 16.0 / 16.4 ± 3.3 | 101.6 / 97.0 ± 12.9 | 56.0 / 57.6 ± 14.0 |
| 112 | unaffected | 24.8 / 24.8 ± 2.6 | 15.8 / 16.1 ± 2.6 | 97.0 / 97.7 ± 11.0 | 51.1 / 63.7 ± 10.2 **✗** |
| 021 | affected, l odd | 23.0 / 23.4 ± 2.8 | 14.1 / 15.5 ± 3.4 | 95.8 / 96.6 ± 10.7 | 48.2 / 61.1 ± 9.6 **✗** |
| 004 | unaffected | 26.1 / 26.7 ± 3.0 | 16.3 / 18.8 ± 3.7 | 94.9 / 95.9 ± 11.1 | 51.1 / 63.3 ± 10.5 **✗** |
| 022 | affected, l even | 17.7 / 17.8 ± 2.0 | 9.3 / 9.4 ± 1.5 | 79.3 / 79.1 ± 9.6 | 39.7 / 44.5 ± 10.9 |
| 014 | affected, l even | 14.4 / 14.5 ± 1.8 | 7.2 / 7.8 ± 1.8 | 66.7 / 66.7 ± 8.7 | 33.3 / 34.4 ± 8.2 |
| 023 | affected, l odd | 19.5 / 19.7 ± 2.2 | 10.7 / 11.1 ± 1.8 | 81.0 / 82.0 ± 9.1 | 40.5 / 50.0 ± 8.2 **✗** |
| 210 | unaffected | 24.2 / 22.9 ± 2.5 | 16.5 / 14.1 ± 2.2 **✗** | 93.6 / 88.7 ± 10.2 | 47.4 / 48.5 ± 7.7 |
| 211 | affected, l odd | 22.2 / 22.0 ± 2.3 | 13.3 / 13.2 ± 2.1 | 88.7 / 87.4 ± 11.0 | 44.9 / 49.4 ± 11.8 |
| 114 | unaffected | 23.4 / 23.3 ± 2.5 | 13.8 / 13.6 ± 2.2 | 85.5 / 85.2 ± 10.3 | 43.6 / 49.9 ± 11.9 |
| 212 | affected, l even | 18.1 / 17.8 ± 2.0 | 9.6 / 9.4 ± 1.6 | 76.4 / 76.6 ± 9.7 | 38.2 / 41.9 ± 10.1 |
| 015 | affected, l odd | 18.2 / 18.7 ± 2.2 | 9.3 / 10.3 ± 2.4 | 74.3 / 75.8 ± 8.7 | 37.2 / 45.8 ± 7.1 **✗** |
| 024 | affected, l even | 17.9 / 15.3 ± 1.9 **✗** | 12.8 / 8.5 ± 1.6 **✗** | 66.4 / 67.0 ± 8.7 | 33.2 / 37.4 ± 8.7 |
| 030 | unaffected | 22.8 / 22.9 ± 2.4 | 13.9 / 14.3 ± 2.4 | 88.7 / 89.6 ± 9.7 | 44.8 / 56.3 ± 9.0 **✗** |
| 213 | affected, l odd | 19.3 / 19.4 ± 2.1 | 10.6 / 10.8 ± 1.7 | 77.7 / 78.5 ± 9.9 | 38.8 / 44.6 ± 10.5 |
| 032 | unaffected | 22.3 / 22.3 ± 2.4 | 13.3 / 13.6 ± 2.3 | 84.4 / 86.0 ± 10.3 | 42.2 / 50.9 ± 8.2 **✗** |

| | ⟨L⟩vol within U | median ratio | ⟨L⟩area within U | median ratio |
|---|---|---|---|---|
| 15 nm | 21 / 22 | 0.996 | 20 / 22 | 0.979 |
| 60 nm | 22 / 22 | 0.999 | 13 / 22 | 0.856 |

Against the protocol's criteria in §4 (±15 % per line at 15 nm, ±10 % at 60 nm), ⟨L⟩vol passes for 21 of 22 lines at 15 nm (024: +17 %) and 22 of 22 at 60 nm.

**Sensitivity to the instrument profile** (instrument widths × 0 and × 2):

| Instrument widths | 15 nm ⟨L⟩vol | 60 nm ⟨L⟩vol | 15 nm ⟨L⟩area | 60 nm ⟨L⟩area |
|---|---|---|---|---|
| × 0 (none) | 21 / 22, 0.992 | 22 / 22, 0.928 | 20 / 22, 0.979 | 13 / 22, 0.849 |
| × 1 (nominal) | 21 / 22, 0.996 | 22 / 22, 0.999 | 20 / 22, 0.979 | 13 / 22, 0.856 |
| × 2 | 21 / 22, 1.011 | 0 / 22, 1.310 | 20 / 22, 0.979 | 21 / 22, 1.078 |

What this shows:
- **⟨L⟩vol is right** for both powders with the nominal profile, and is insensitive to the instrument at 15 nm.
- **The 60 nm ⟨L⟩area is 15 % low.** It is the only quantity that depends on the instrument's Lorentzian part, which the nominal profile sets to zero, so any Lorentzian component of the real 11-BM profile is counted as sample broadening. Doubling the Gaussian widths moves ⟨L⟩area into agreement but puts ⟨L⟩vol 31 % high, so no Gaussian-only profile fits both; the real profile has a Lorentzian part. NIST give ⟨L⟩area the wider uncertainty (15 % against 10 %) because it is the more sensitive quantity. This needs the run-specific instrument scan to settle.
- **The two outliers at 15 nm** are weak, broad lines: 024 (an l-even affected line, the broadest in the pattern) and the ⟨L⟩area of 210.

### Stacking faults (information values, not certified)
NIST's TOPAS fits (Table 2 of Cline *et al.*; Warren model, spherical log-normal crystallites, Lorentzian strain) give fault probabilities as information values. Völva's two-layer analysis (`stacking="auto"`; mean of the bottles, with the spread between bottles in brackets):

| | Range | Verdict | Growth faults β | Deformation faults α | L_c / L_ab (nm) | Strain e |
|---|---|---|---|---|---|---|
| 15 nm | 2θ ≤ 27.8° (certified lines, d* ≤ 11.6 nm⁻¹) | *Faulted*, 5/5 (control lines agree) | 0.0096 (0.0005) | 0.0025 (0.0003) | 32.9 / 30.8 | 5 × 10⁻⁴ |
| 15 nm | all, to d* = 19 nm⁻¹ | *not explained*, 5/5 | | | 25.0 / 24.1 | |
| 60 nm | 2θ ≤ 27.8° | *Faulted*, 4/4 (control lines agree) | 0.0014 (0.0001) | 0.0003 (0.0000) | 131.4 / 143.7 | 2 × 10⁻⁴ |
| 60 nm | all | *Faulted*, 4/4 (3 by the joint fit, 1 with control lines agreeing) | 0.0014 (0.0001) | 0.0002 (0.0001) | 131.9 / 142.5 | 2 × 10⁻⁴ |
| NIST, 11-BM | | | 0.0126 (15 nm), 0.00157 (60 nm) | 0.0012, 0.00028 | ⟨L⟩vol 31.4, 138.9 (spheres) | ε₀ = 200, 73 × 10⁻⁶ (TOPAS Lorentzian strain, a different quantity) |
| NIST, laboratory | | | 0.0108, 0.00147 | 0.0016, 0.00035 | 31.7, 128.3 | |

- At 60 nm Völva's sizes agree with NIST's, the growth-fault probability is 11 % below NIST's 11-BM value, and the deformation-fault probability agrees. At 15 nm the growth-fault probability is 24 % below NIST's 11-BM value and 11 % below their laboratory value; the deformation-fault probability is twice NIST's. The sum, α + β, is about 12 % below NIST's (0.0121 against 0.0138); the split between the two is the less certain part.
- The ellipsoid is kept for every bottle: the cylinder is taken only when its Akaike criterion is lower by more than 2, and on these data it never is.
- Over the full range the 15 nm verdict is *not explained*: the lines beyond d* ≈ 12 nm⁻¹ crowd together, their residuals are large (214, 321) and the control lines are broadened too. NIST found the same limit with whole-pattern fitting: beyond d* = 13 nm⁻¹ the Warren model's hkl dependence no longer matched their ⟨L⟩area values (Cline *et al.*, 2020, §7). Limiting the range to the resolved lines is the user's decision, and the verdict lists the lines with the largest residuals to help make it.
- At 60 nm over the full range, no control line in three bottles was strong enough to detect the cross strain that would explain the faults. The joint fit (faults and cross strain refitted together over lines of more than one |hk|) rejects cross strain alone. Its growth-fault probability matches the certified range (0.0014); its deformation-fault probability is lower (0.00015, SD 0.00010, against 0.0003), at the edge of what these data resolve.
- **Rerun of 22nd December 2026** (corrected peak uncertainties, §10; the files in `validation/results_srm1979/` are this run's, the text and tables above the first run's). ⟨L⟩vol and ⟨L⟩area: the same counts and medians. Certified range: the same verdicts and probabilities, sizes within 0.2 nm. 60 nm, all 2θ: *Faulted* in 4/4, now all by the joint fit, growth 0.0014 as before, deformation 0.0001 (SD 0.00003), further below NIST's 0.0003, and L_c / L_ab 130.4 / 141.5 nm. With no instrument profile Völva no longer assesses faults (since 4.3.1). SRM 660c as a sample: still no size for any of the 19 scans, L_vol > 149–196 nm.
- The numbers in this section rest on the nominal 11-BM instrument profile. The per-line ⟨L⟩vol at 60 nm depends on it (table above: 0/22 within U with the instrument widths doubled); the fault probabilities hardly do (60 nm growth 0.0014 with no instrument correction, 0.0016 with the widths doubled).

### Repeating it in the desktop application
1. In step 1, **Load…** `validation/profiles/APS_11-BM_nominal_profile.json`.
2. Open one of NIST's SRM 1979 pattern files (release mds2-2269), for example `5858_15_nm_068.cif`.
3. Tick *Limit 2θ to* and enter 2 and 27.8, the certified range.
4. Under *Edit phases and stacking…*, add `validation/srm1979_ZnO_15nm.cif` (or the 60 nm file) and set the stacking analysis to *from the space group*.
5. Press **Analyse**. For `5858_15_nm_068.cif` the verdict is *Faulted*, with growth faults 0.0088 ± 0.0014, deformation faults 0.0028 ± 0.0011, and L_vol 33.0 nm along c and 30.5 nm in-plane, as in `results_srm1979/srm1979_inst1_tt27.8_summary.json`.

### SRM 660c as a sample (negative control)
Scan 100a calibrated the instrument; the other 19 scans were analysed as samples. **All 19 gave no size**: *lower bound only, beyond the instrument's reliable range* (L_vol > 152–206 nm), with 22–23 of 24 reflections at or below the resolution threshold (21–22 flagged as resolution-limited in the peak table) (`results_srm1979/srm660c_null_profile_100a.csv`). The two lowest-angle lines (100, 110) are 20–35 % broader than the Caglioti curve predicts. This is the low-angle mismatch of the instrument model that NIST also report for this diffractometer (§7 of the SRM 1979 paper). It does not change the verdict.

### Bugs found by this validation (fixed)
- Two sharp peaks inside each other's 0.3° fitting window but outside the grouping reach were fitted separately, each with the other unmodelled in its window, and both fits failed (60 nm: 112 and 201 lost).
- A line of the same phase 0.13° away with no fitted peak was absorbed into a "single" peak (15 nm: 315 and 322).
- gemmi gave the NIST block, which has an incomplete cell, a 1 Å cubic cell without a word.
- Without a strain term the family fit failed the unaffected test on the 15 nm powder; the fault term was added to total breadths (understating it); the control test passed a weak line by chance half the time.

### Fixed after an independent review of this work
- A control line narrower than the model had its excess clamped, which removed the line's own error: an 8 % narrow weak line came out at millions of σ and made the verdict *not explained*. The inversion is no longer clamped.
- In two-layer stacking, a pattern with 100 and 200 but no 110 put the control lines into the fit, so they could not test it.
- A measured pdCIF block whose name contains "calc" (calcite, a calcined sample) was taken for a calculated pattern.
- The cylinder size term was wrong for aspect ratios beyond 1:50; it now uses a table to H/D = 0.001–1000, accurate to 0.05 %, whose edge rows keep it accurate to 0.04 % at 10⁻⁵ and 10⁵.
- The crystallite shape flipped between bottles of one powder on Akaike differences below 1; the cylinder now needs a difference above 2.
- The joint fit worked on the residuals of a fit without cross strain, treated the shared size-model error as independent between lines, and used a fixed seed. The family model is now refitted with the cross strain in it, with Monte Carlo errors, and tested on as many degrees of freedom as there are fault terms.
- A cell within rounding of its space group's symmetry (γ = 119.99°) was refused; it is now made exact, with a note.

### Still to do
- The run-specific 11-BM instrument profile, to settle the 60 nm ⟨L⟩area.
- The IUCr CPD ceria round robin (Balzar *et al.*, 2004): its data could not be fetched from here.
- Laboratory data on SRM 1979 (the protocol in §§1–5) on the instruments Völva will be used on.

## 9. Quadrature against component-wise removal of the instrument (18th December 2026)

**Status: a benchmark, not a pass or fail test. Script `validation/quadrature_benchmark.py`; outputs in `validation/results_quadrature/` (`summary.json` and one CSV per part).**

A common way to remove the instrument's contribution is to subtract the standard's total peak width from the observed one in quadrature, FWHM_s = (FWHM_obs² − FWHM_inst²)^½. That is exact only when both profiles are Gaussian. Völva removes the instrument component by component: Gaussian widths in quadrature, Lorentzian widths linearly. That is exact for Voigt profiles, because the convolution of two Voigt functions is a Voigt function whose Gaussian widths add in quadrature and whose Lorentzian widths add linearly. This section measures what the difference does to a size.

**Instruments.** NIST's SRM 660c laboratory scan 100a (divergent beam, Cu Kα, graphite analyser; data release mds2-2269), calibrated by Völva: Gaussian FWHM 0.054°, 0.048° and 0.049° and Lorentzian FWHM 0.033°, 0.040° and 0.076° at 2θ = 25°, 60° and 120°. For comparison, the shipped synthetic profile (`examples/SYNTHETIC_LaB6_profile.json`).

**Sample.** CeO₂, 13 reflections from 25° to 120° 2θ, size broadening only: a Lorentzian whose integral breadth gives the stated ⟨L⟩vol.

**Three parts.**
- **A, exact algebra.** Observed widths computed exactly, with no fit and no noise; both corrections applied. Component-wise removal recovers the sample width exactly by construction.
- **B, through the fit.** Synthetic patterns with the same instrument (Cu Kα doublet, Poisson noise, three noise draws per size, 200 Monte Carlo draws) analysed by Völva. For each fitted line, the sample width from Völva's correction and the one from quadrature subtraction of the fitted total widths are compared with the truth. The patterns use Völva's own Voigt model, so this part shows that fitting does not change the conclusion of part A; it does not test the model.
- **C, measured data.** NIST's SRM 1979 patterns (§8), nominal 11-BM profile; both corrections applied to the same fits.

A size from either correction divided by the true size equals the true sample width divided by the corrected width, whatever constant then turns a width into a size.

**Size from the correction / true size** (median over lines; in part B, range over 39 lines from three draws):

| ⟨L⟩vol | A: NIST 660c lab, quadrature | A: shipped profile, quadrature | B: NIST 660c lab, quadrature | B: NIST 660c lab, component-wise | B: Völva's reported ⟨L⟩vol |
|---|---|---|---|---|---|
| 5 nm | 0.97 | 0.98 | | | |
| 10 nm | 0.94 | 0.96 | 0.94 (0.93–0.95) | 1.00 (0.98–1.02) | 10.1 nm |
| 20 nm | 0.89 | 0.92 | 0.89 (0.88–0.90) | 1.00 (0.97–1.01) | 20.0–20.1 nm |
| 50 nm | 0.77 | 0.81 | 0.77 (0.75–0.79) | 1.00 (0.96–1.02) | 50.0–50.1 nm |
| 100 nm | 0.64 | 0.68 | 0.64 (0.62–0.66) | 1.00 (0.92–1.04) | 99.2–100.1 nm |
| 200 nm | 0.50 | 0.54 | | | |

- **Quadrature makes sizes too small, by more as the crystallites grow.** On the NIST laboratory instrument the shortfall is 6 % at 10 nm, 23 % at 50 nm and 36 % at 100 nm. It grows as the instrument becomes a larger share of the observed width: mostly because the instrument's Lorentzian part should be subtracted linearly, and partly because a Lorentzian sample width does not add to a Gaussian one in quadrature (the cause of part C's 5.5 %). In part B Völva kept every line at every size fitted (10–100 nm); at 200 nm, which was not fitted, the observed FWHM is still 1.28–1.47 times the instrument's.
- **The fit does not change this.** Part B's medians reproduce part A's to within 0.01 (single lines differ by up to 0.03). Völva's component-wise correction recovers the true width, per line within −8 % to +4 % as a size, and its reported ⟨L⟩vol within 1 %.
- **On SRM 1979 the two corrections cannot be told apart by the certificate.** Quadrature gives sizes 0.2 % smaller than component-wise removal for the 15 nm powder and 5.5 % smaller for the 60 nm powder (medians over every fitted single line of every bottle; 0.1 % and 5.3 % over the certified lines alone), and both agree with the certified ⟨L⟩vol within its uncertainty for the same lines (21 of 22 and 22 of 22). The nominal 11-BM profile is narrow and has no Lorentzian part; the 5.5 % comes from the sample's own Lorentzian part, which quadrature on total widths also mishandles. A test that separates the two corrections on measured data needs a laboratory instrument and a certified powder (§§1–5).

The files are those of a rerun on 22nd December (§10): part A's medians are unchanged to 0.001 and part B's to 0.01; Völva's reported sizes at 100 nm are 99.1–99.4 nm.

Not covered: sample profiles with a Gaussian part (strain, or a broad size distribution; parts A and B use a pure Lorentzian sample, so the percentages above hold for that case), asymmetric instrument profiles and instruments other than the two above. The comparison is of FWHM; the guide (docs/guide/04-instrument.md) also discusses quadrature on integral breadths. Rerun with `python validation/quadrature_benchmark.py --srm660c FOLDER --srm1979 FOLDER` on the unpacked zips of mds2-2269.

## 10. Uncertainties of the peak fits (22nd December 2026)

**Status: the quoted uncertainty of a fitted width now matches the real scatter between repeated measurements, for peaks limited by counting noise. It does not for very broad, overlapping peaks. Scripts `validation/peak_uncertainties.py` and `validation/cross_strain.py`; outputs in `validation/results_peak_uncertainties/`.**

**The fault.** Völva fits every point of a peak with the same weight. To 4.3.1 it also worked out the uncertainty of the result as if every point had the same noise. Counting noise grows with intensity, so the top of a sharp peak, which decides its width, is much noisier than its feet, and the quoted uncertainty was too small. The covariance is now (JᵀJ)⁻¹ JᵀSJ (JᵀJ)⁻¹, with S the noise variance of each point, scaled by the residual sum of squares over the value S predicts for it. The fit itself is unchanged, so no fitted width moves.

**Why not a weighted fit?** Weighting each point by 1/noise is the obvious alternative, so it was run beside the other two.

**A. Synthetic CeO₂** (13 reflections, 60 noise draws): SD of the fitted FWHM over its median quoted uncertainty; median over reflections (lowest–highest). 1 is right.

| Size parameter, counts | To 4.3.1 | Now | Weighted fit |
|---|---|---|---|
| 10 nm, strong | 1.39 (0.96–16.3) | 1.00 (0.87–12.1) | 0.99 (0.80–11.6) |
| 20 nm, strong | 1.32 (0.93–1.66) | 0.94 (0.76–1.08) | 0.90 (0.77–0.99) |
| 20 nm, weak | 1.17 (1.03–1.47) | 1.01 (0.80–1.42) | 1.00 (0.78–1.42) |
| 60 nm, strong | 1.78 (1.36–2.02) | 0.94 (0.71–1.15) | 0.99 (0.75–1.15) |
| 60 nm, weak | 1.21 (0.95–1.54) | 0.96 (0.86–1.11) | 0.97 (0.86–1.06) |

Weak is a tenth of the counts; 11 reflections were fitted often enough there at 20 nm. At 10 nm one overlapped reflection scatters by over ten times its uncertainty in all three. The weighted fit's widths scatter as much as the unweighted fit's: 5 % less at best (20 nm, strong), otherwise within 2 %.

**B. What changes in an analysis** (24 noise draws per case, default settings, 4.3.1's uncertainties against the present ones). Fitted widths are the same, but Völva uses uncertainties to decide things, for example whether a peak's Gaussian part is real, so some later numbers move.

| Case | Reported size / true | Lines within 2 s.u. of the truth | Strain called resolved |
|---|---|---|---|
| 5 nm | 0.956 → 0.956 | 45 % → 46 % | 0 → 0 |
| 10 nm | 1.013 → 1.013 | 72 % → 74 % | 0 → 0 |
| 20 nm, weak | 1.047 → 1.047 | 92 % → 94 % | 0 → 0 |
| 50 nm | 1.004 → 1.005 | 87 % → 92 % | 0 → 0 |
| 50 nm, weak | 1.023 → 1.024 | 90 % → 96 % | 0 → 0 |
| 150 nm | 0.998 → 1.001 | 97 % → 98 % | 0 → 0 |
| 50 nm, strain 0.1 % | 0.986 → 0.982 | | 24 → 24 |
| 50 nm, strain 0.03 % | 0.987 → 0.976 | | 21 → 13 |

- **Strain-free sizes** move by at most 0.3 %.
- **A faint strain is found less often.** At 0.03 % it was called resolved in 21 of 24 and now in 13, and the mean size is 1.1 % lower for it. No strain-free pattern was called strained by either.
- **Peaks of 5–10 nm.** Their errors come from overlap and background, which a counting-noise uncertainty does not contain, before or after this change.
- **Very few counts.** Where most points hold no counts the local noise cannot be estimated; Völva then takes it as uniform, and the uncertainties are still too small, as they were.

**C. SRM 660c** (NIST, the same LaB₆ in 20 scans, 24 reflections): the ratio of part A is 1.81 (0.69–2.43) to 4.3.1, 1.04 (0.45–1.39) now and 1.18 (0.51–1.78) with weights. The weighted widths scatter slightly more between scans (1.45 % against 1.37 %) and lie further from the smooth instrument curve (0.0013° against 0.0010°), but η scatters less (0.015 against 0.019).

**D. SRM 1979** (NIST, certified): lines within the certified uncertainty, and the median ratio to the certificate.

| | To 4.3.1 | Now | Weighted fit |
|---|---|---|---|
| 15 nm, ⟨L⟩vol | 21 of 22, 0.996 | 21 of 22, 0.996 | 21 of 22, 0.997 |
| 60 nm, ⟨L⟩vol | 22 of 22, 0.999 | 22 of 22, 0.999 | 22 of 22, 1.001 |
| 15 nm, ⟨L⟩area | 20 of 22, 0.979 | 20 of 22, 0.979 | 20 of 22, 0.987 |
| 60 nm, ⟨L⟩area | 13 of 22, 0.856 | 13 of 22, 0.856 | **19 of 22, 0.887** |

- **Decision: correct the uncertainties, keep the unweighted fit.** Weights make the widths no more precise and leave ⟨L⟩vol, the size Völva reports, where it was.
- **What that gives up.** Weights do improve ⟨L⟩area on the 60 nm powder, which rests on the Lorentzian tails, though the 15 nm powder's deviations grow (r.m.s. 14 % against 12 %). If area-weighted sizes become a headline result, this should be looked at again.

**E. Faults or cross strain?** Larger uncertainties let a control line agree with the fault-free model more easily, so its word alone is no longer taken: if a joint fit of faults and an a–c cross strain to every line finds a cross strain above 2σ, the agreement is overturned. ABC-stacked patterns, 40 noise draws each; *Faulted* verdicts, with the range of B_rod they give:

| True B_rod, cross strain s | 4.3.1 | Now |
|---|---|---|
| 0, 0.0075 | **3** (0.030–0.031) | 0 |
| 0.020, 0.0075 | 6 (0.025–0.052) | 7 (0.027–0.042) |
| 0.020, 0.004 | 11 (0.022–0.038) | 11 (0.021–0.038) |
| 0.020, 0 | 38 (0.017–0.022) | 38 (0.018–0.022) |
| 0, 0 | 0 | 0 |

- **Cross strain alone is no longer called faulting** in these patterns.
- **With both present the fault term is still overstated.** At s = 0.004, seven of the eleven give about 0.037 for a true 0.020: a small cross strain can be read as faults, in this version as in the last.
- On the grid of §7, *Faulted* is reached in 12, 30, 7 and 0 of 54 patterns at p = 0.02, 0.05, 0.10 and 0.20 (12, 30, 8 and 0 with 4.3.1), and in none of the 27 unfaulted ones; 10 of 243 verdicts changed.

**One odd reflection.** A single small size among larger ones could make a whole sample "anisotropic", depending on the noise. A small size has a small absolute uncertainty, so it set the weighted mean and the others looked like the outliers. Each reflection is now left out in turn. With one line of 13 at 8 nm and the rest at 50 nm, 7 of 24 patterns were called anisotropic by 4.3.1 and none is now; with alternate lines at 80 and 30 nm, all 24 still are.
