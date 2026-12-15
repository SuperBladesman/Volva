# Changelog

## Unreleased

For 4.2.0. The changes for 4.1.4 are in the next section.

### Added
- **Indexing against a CIF or a cell** (#36). `AnalysisSettings(phases=[...], excluded_ranges=[...])`, or `volva-cli analyse --cif FILE ... --cell "a b c α β γ" --space-group SG --exclude LO-HI`; the first phase given, by `--cif` or `--cell`, is the one analysed. Völva lists each phase's allowed reflections in the scan range, with calculated powder intensities (|F|² over the whole cell × multiplicity × Lorentz–polarisation) when the CIF has atoms. It fits a specimen-displacement correction (Δ2θ = p cos θ) from peaks with only one line within reach, refitted without outliers, and gives each fitted peak a status: single, composite (two or more reflections of one phase within the observed FWHM), ambiguous (reflections of more than one phase), unindexed, or in an excluded range. Only single reflections of the first phase are used. The report gains an INDEXING section; the peaks CSV and the session file gain phase, status, calculated position and components; the session file records each CIF's SHA-256; the methods text names the phases, lists the reflections used by hkl and gives every exclusion with its reason (`volva/indexing.py`). A phase that cannot be read raises `CifError` (the command line exits with status 2) rather than leaving the analysis unindexed.
- **CIF reading with gemmi** (#41), with the repairs Eir's reading stage needed, each recorded: non-ASCII and double-encoded spaces, dashes and minus signs (read as hyphens), `data_` followed by a space, repeated block names, unquoted multi-word space-group names, quoted numbers in the atom-site loop (which gemmi reads as NaN), loops of placeholders, several data blocks, and rhombohedral groups in the reverse setting (converted to obverse, U13 and U23 included). The file's operators decide the group and its setting; a symbol naming another group is reported (`volva/cif.py`).
- **Guided fitting** (#42). With a phase, the lines of the first phase that detection missed are fitted once each at their displacement-corrected calculated positions, on the pattern with every accepted peak subtracted, with the centre held within 0.25 × the expected FWHM. A guided line is accepted at 3σ on its area (5σ for detected peaks) and passes every other existing test; one that fails is reported as not detected. Lines within one FWHM of another line or of a fitted peak are not tried. The log, the findings, the methods text and the session file record each attempt; guided peaks carry the flag `guided`. `--no-guided` or `AnalysisSettings(guided=False)` turns it off (`volva/guided.py`). New thresholds: `GUIDED_AREA_SIGMA`, `GUIDED_MIN_INTENSITY`, `GUIDED_CENTRE_FWHM`, all unsourced.
- **Reflection families and the family fit for layered structures** (#43). When the first phase has a stacking model (from its space group: ABC for R-3m and R3m; two-layer for P6₃/mmc and P6₃mc; or `--stacking`), its single lines are sorted into 00l, hk0, control (h − k = 3n, l ≠ 0), affected (h − k ≠ 3n; split by the parity of l in two-layer stacking) and, for ABC, l = 1. The Lorentzian parts are fitted together with an ellipsoid of revolution about c (L_c, L_ab) plus a fault term F × B_rod on the affected lines, F = |l|/(c d*); control lines are kept out of the fit to test it. Uncertainties come from Monte Carlo refits. Per-family strains from the Gaussian parts, and Williamson–Hall within a family of three or more lines. New outputs: a STACKING section in the report, `_families.csv`, family, F and φ columns in the peaks CSV, the session record and a fault plot (`volva/stacking.py`). New thresholds: `MIN_FAULT_UNAFFECTED`, `MIN_FAULT_AFFECTED` (unsourced) and `FAULT_MIN_L` (provisional).
- **Forward models of stacking faults** (#47). `volva.forward.BuiltinRecursion`, a numpy Hendricks–Teller recursion for MO₂ slabs, with four fault models (ABC twin and isolated inversion; two-layer persistent and isolated). It gives each line's rod breadth and peak shift, and `calibration()` turns them into the curve used to convert a rod breadth to a probability. It reproduces Warren's first-order breadths to within 2–3 % at p = 0.02 and the first-order bias of the 4.2 design note (1.02, 1.05, 1.11 for twins at 0.02, 0.05 and 0.10). `GSASIIDiffax` builds GSAS-II Layers input for the two-state models and runs its DIFFaX routines when GSAS-II is installed. Other packages can register a model under the entry-point group `volva.forward_models` (`volva/forward.py`).
- **Fault analysis** (#44, #45). The stacking coherence length Λ_c = 1/B_rod and probabilities under each model: for ABC stacking, twins (β = 2d B_rod) and isolated inversions (α = 4d B_rod/3), first order up to 0.05 and from the calibration curve above, none above 0.20; for two-layer stacking, Warren's persistent and isolated probabilities from the l even and l odd slopes (parity test). The projection test (the affected lines follow |l|/(c d*)), the unaffected test (the 00l and hk0 lines follow the size model), the control test (a control line agrees with the size model, so faulting is separated from cross strain; a control line on an affected line's tail is left out) and, for ABC, the shift test (opposite shifts of the l ≡ 1 and l ≡ 2 lines favour isolated inversions). Each line's standard deviation in the fit and tests is at least 5 % of its breadth and is scaled up for weak lines (`volva/faults.py`). New thresholds: `FAULT_COEFF_*` (sourced, provisional), `FAULT_FIRST_ORDER_MAX`, `FAULT_MAX` (provisional), `FAULT_SIGNIFICANCE`, `PROJECTION_TEST_P`, `CONTROL_AGREEMENT`, `CONTROL_CLEARANCE`, `SHIFT_MIN_UNAFFECTED`, `SHIFT_TEST_SIGMA`, `PARITY_TEST_SIGMA`, `LINE_SIGMA_FLOOR`, `LINE_SIGMA_SNR_REF` (unsourced).
- **Verdicts, outputs and methods text for stacking faults** (#46). With a stacking model the verdict follows the 4.2 design table. *Faulted* gives the sizes from the family fit, the stacking coherence length and the probability under each model. *Faulting likely, not separated from strain* gives a lower bound on Λ_c and upper bounds on the probabilities, when no control line is usable or the controls disagree. *hkl-dependent broadening not explained by faulting* is given when a χ² test fails. *Faulting beyond the integral-breadth range* is given above 0.20. *No faulting resolved* keeps 4.1's verdict and adds the family fit. *Faults not assessed* applies when there are too few lines. No overall Scherrer or mean size is quoted when faults are reported. The report's STACKING section gains a fault block (each test, each probability and every reason to hand over); the methods text describes the families, the fit, the conversion and the tests. The GUI gains a *Faults* tab and a family table on the *Result* tab; they show results only once phases can be given in the GUI, which is not yet possible (phases are set from the command line or Python). README: the known limitation on stacking faults is rewritten.
- **The thresholds that decide results are in `constants.py`** (#4): the 2σ significance level used throughout (`SIGNIFICANCE_SIGMA`) and every test in the interpretation (strain evidence, anisotropy, the η split, linearity, agreement, the range warnings, the wavelength check), with their values unchanged; the 4.1.3 regression test passes. `docs/THRESHOLDS.md` marks them as moved and keeps the fitting and calibration mechanics that remain in the code.
- New thresholds in `constants.py` and the README table, each marked unsourced with its reason: `INDEX_TOL_SIGMA`, `INDEX_TOL_FWHM`, `INDEX_TOL_MAX_FWHM`, `UNRESOLVED_FWHM`, `MIN_DISPLACEMENT_LINES`, `DISPLACEMENT_SEARCH_DEG`, `DISPLACEMENT_OUTLIER_SIGMA`.
- A regression test: an analysis without a cell gives exactly what 4.1.3 wrote for the shipped examples (session record, both CSVs, methods text and report; `tests/data/regression_4_1_3.json`), and a cell for CeO₂ changes only the labels.

### Dependencies
- gemmi (MPL-2.0), `>=0.7`, for CIFs, space groups and structure factors.

### Fixed after an independent review (before release)
- A weak or Gaussian-only control line could let an unfaulted sample with a–c cross strain be called *Faulted*; the line's own error was counted twice in its test. A control line now counts only if it could have seen the cross strain that would explain the affected lines, and a line whose Lorentzian part was not resolved is not used (`CONTROL_POWER_SIGMA`). A negative-control test with a weakened 116 covers it.
- The GSAS-II Layers input placed the oxygens of each slab the wrong way round, which made the interlayers octahedral instead of prismatic; the validation patterns were remade.
- Guided fitting no longer tries a line within three FWHM of a fitted peak, rejects a guided fit narrower than 0.7 × the expected FWHM, and subtracts each accepted guided line before the next (`GUIDED_CLEARANCE_FWHM`, `GUIDED_MIN_WIDTH`).
- The probability no longer drops where first order hands over to the calibration: they are blended between 0.025 and 0.05.
- A stacking model forced on a cell that is neither hexagonal nor rhombohedral is refused with a warning; one that does not match the space group is warned about.
- An upper bound above 0.20 now hands over instead of being quoted. The methods text says when the size was isotropic or the controls had to be fitted. Three literals that duplicated moved thresholds now use the constants.

## Unreleased, for 4.1.4

### Added
- **Methods text.** Edit ▸ Copy methods text (Ctrl+Shift+C) copies a Methods paragraph describing the analysis as run: the version and its DOI, the peak model and Kα2 handling, the background, the reflections used, the standard and the instrument model, how the instrument was removed, the size convention and K, the six methods, the Monte Carlo and calibration uncertainties, and which method the quoted value comes from, followed by the citation. The *Result* tab shows it, every export writes it as `<name>_methods.txt`, and `volva.report.methods_text(result)` returns it (#32).
- `volva/citation.py` holds the DOI for all versions and the DOI of each release; the About box gives the citation.
- **Verdict.** A few words above the headline say what kind of answer the analysis gives (size and strain resolved, size resolved, a lower bound only, anisotropic, approximate, or not reported), coloured by level. It is also the first line of the result in the text report, and a `# Verdict:` header line in the summary CSV (`Interpretation.verdict`, `verdict_level`) (#33).
- Each tab carries a tooltip saying what it shows; the method tabs say what the method assumes (`volva.methods.ASSUMPTIONS`) (#33).
- Alt+← and Alt+→ step through the reflections on the *Peak* tab, and moving through the peak table moves the *Peak* tab with it (#33).

### Changed
- Axis labels are written as quantity / unit (2θ / °, Size / nm, β cos θ / mrad), in place of quantity (unit) (#33).

### Repository
- CI uses actions/checkout@v5 and actions/setup-python@v6, which run on Node.js 24; GitHub has deprecated Node.js 20 (#22).

## 4.1.3: 16 November 2026

Preparation for the first public release. No change to any result.

### Fixed
- The command line crashed on Windows when its output went to a file or a pipe, which Windows encodes as cp1252: the calibration log and the progress lines contain →, ≈ and η. Output to files and pipes is now UTF-8, and a console shows any character it cannot encode as "?". `tests/test_cli.py` runs the command line under both encodings.

### Repository
- MIT licence (Nik Reeves-McLaren, University of Sheffield).
- Continuous integration: the tests, the offscreen GUI smoke test and the command line on Linux, Windows and macOS, under Python 3.11 to 3.13, and on Windows with the versions pinned in `requirements.txt`.
- `CONTRIBUTING.md`, issue templates, `CITATION.cff` and `.zenodo.json`.
- `docs/HISTORY.md` explains how the history before this release was rebuilt.
- `tests/test_release.py` checks that every copy of the version string agrees; `tools/bump_version.py` sets them for a release.

### Thresholds
- Every default in `constants.py` is marked as sourced (with its reference) or unsourced (with what it was set on), and the README tabulates them. `docs/THRESHOLDS.md` lists, marked the same way, the thresholds still written into the code.
- The comment on `INST_REL_UNC_FLOOR` was wrong: the 3 % is added in quadrature to the calibration uncertainty in every case, not only when the calibration residuals are smaller.

### Packaging
- `requires-python` is now 3.11, the oldest version tested.

### Documentation
- README rewritten for the public repository: installation with pip, a check on the synthetic examples, the command line and the Python interface. Corrected: 4.1.2 had 48 tests, not 42 (there are now 52), and asymmetry is fitted (split pseudo-Voigts, from 4.1.1), so the limitation that said it was not modelled has gone.


## 4.1.2: 24 September 2026

Prompted by slow, noise-dominated analyses of four real laboratory patterns run at a 3σ detection threshold.

### Speed
- Peak fitting now calls `scipy.optimize.least_squares` (trust-region reflective, native bounds) directly. The Kα₂ component is computed inside the model rather than through lmfit constraint expressions, which took most of the run time. Results on the LaB₆ calibration and the synthetic size/strain sweep are identical to 4.1.1 to the printed precision.
- Typical analysis: 15 s → 0.7 s; calibration: 5 s → 0.2 s; the 3σ case that took 1.5–2 min now takes about 1 s. The test suite runs in 20 s rather than 77 s.
- Parallel processing was considered and not adopted: after these changes fitting takes under a second, and starting worker processes in the frozen Windows app would cost more than it saves.

### Peak detection and acceptance
- **Detection significance** is now the net peak area above a local straight baseline, divided by the *local* counting noise (√(gain × expected counts), with the gain estimated from the data). The old test (smoothed prominence against one global σ) accepted hundreds of noise features at 3σ, especially on the high low-angle background and on the flanks of broad peaks. Results are now insensitive to the threshold (3σ and 5σ give the same peaks on the four real patterns). The default is 5σ.
- Features narrower than half the instrument FWHM are ignored at detection. Fitted peaks narrower than 0.7 × the instrument FWHM are rejected as noise or spikes; the fitted width cannot go below that limit.
- Split maxima of one broad peak are merged.
- Within a group, candidates that turn out to be spurious (area < 3σ, width at a bound, narrower than the instrument) are removed and the group is refitted, so noise cannot distort real peaks.
- A peak is accepted if its area is ≥ 5σ and the fit is adequate: R² ≥ threshold, **or** residuals within counting noise (χ²ν ≤ 1.5). This admits weak high-angle reflections on the real patterns that R² alone rejected, which extends the angular range of the linear plots.

### Interpretation
- If the sample η is at 0 or 1 (or undetermined) for most reflections, the Gaussian/Lorentzian split is not determined by the data. Single-line Voigt and Voigt W-H are then shown greyed out and excluded from the strain vote, the anisotropy test and the headline. All four real patterns are in this state: their peaks are more heavy-tailed than a Lorentzian, as a broad or bimodal crystallite-size distribution produces (reproduced with a synthetic bimodal sample).
- With strain present and the shape undetermined, anisotropy is not claimed; the scatter about the Halder-Wagner line is reported as an upper limit.

### Other
- Method table in the text report no longer runs columns together.


## 4.1.1: 24 September 2026

Changes prompted by the first calibration from a real LaB₆ scan.

### Instrument profile
- Peaks are now fitted as **split (asymmetric) pseudo-Voigts**. The real LaB₆ peaks have a strong low-angle tail from axial divergence, largest at low angle and falling with 2θ; symmetric fits turned this into erratic G/L splits. Height, FWHM and integral breadth are independent of the asymmetry parameter.
- **New instrument model:** a Caglioti curve for the *total* FWHM plus a smooth η, with G and L obtained by TCH decomposition of the smooth curves. The 4.1.0 model (separate G and L fits per peak) produced a zig-zag Gaussian width and scattered Lorentzian widths on real data. Old profiles still load and use the old model.
- η is constant unless a linear trend is significant (> 2 SE); peaks whose η hits 0 or 1 are down-weighted; η is not extrapolated outside the calibrated range (previously the instrument Gaussian width could fall to zero above ~105°).
- Fits that stall with η at a bound are retried with the bound parameter fixed.
- New calibration warnings: noisy η, and under-sampled peaks (FWHM < 3 steps). The recommended calibration step is ≤ FWHM/5.

### Interpretation
- Anisotropy is claimed only if it survives dropping the most deviant reflection. If one reflection alone causes the spread (on one of the real patterns, a single weak peak), Völva names it and asks for it to be checked instead of declaring the sample anisotropic.

### Interface
- Instrument tab: total FWHM with the Caglioti curve and derived G/L; η and asymmetry against 2θ; sample/instrument breadth after an analysis.
- Peak inspector, peak CSV and session JSON include the asymmetry (skew).
- The status bar no longer says "Calibrating instrument profile…" after calibration has finished.
- Strain from methods that find no Gaussian broadening reads "none detected".


## 4.1.0: 24 September 2026

This release rebuilds Völva 4.0 as a package with a PySide6 desktop application. The audit IDs (C1–C5, M1–M8) refer to *Völva 4.0 audit for lab rollout*.

### Correctness
- **C1:** pseudo-Voigt FWHM is now 2σ, lmfit's definition. 4.0 overestimated widths by up to 17.7%.
- **C2:** instrumental correction is now Voigt-based: TCH decomposition, with Gaussian widths subtracted in quadrature and Lorentzian widths linearly. The 7–35% size underestimate is removed.
- **C3:** unresolved reflections give "> X nm" bounds, calculated from each reflection's 2σ breadth limit. They are never averaged into a size, in any output.
- **C4:** SSP is removed as a separate method. In its dimensionally consistent form it is identical to Halder-Wagner, and this is now tested. The citation is corrected to Pal (2025).
- **C5:** the SNIP background width is set in degrees and chosen automatically from peak widths, so results no longer depend on scan step size. SNIP is vectorised and works in LLS space.
- **M1:** the Kα₂ component is always fitted when enabled, at its exact Bragg-law position. Resolved Kα₂ lines are recognised and not treated as peaks.
- **M2:** Mo Kα₂ is corrected to 0.0713590 nm. Wavelengths are read from XRDML files.
- **M7:** integral breadths are used throughout. Sizes are L_vol (K = 1), sphere diameter (K = 4/3) or a custom K.
- **M8:** a negative W-H slope is reported as non-physical, not as strain.
- Strain is tested for significance and materiality. Non-significant strain is given as an upper limit.
- Sample Gaussian and Lorentzian components are assigned only if they are significant, so the correction preserves the observed total breadth. Sizes near the resolution limit (340–475 nm synthetic) are now within ±3%.
- If most reflections are near or below the resolution threshold, the headline is a 2σ lower bound and no mean is given.
- The calibration systematic is estimated from ±1σ offset and tan θ tilt of the instrument profile, and strain is re-tested against it.

### Methods
- New methods: single-line Voigt (de Keijser 1982) and Voigt Williamson-Hall (Langford 1992).
- New interpretation layer: the strain vote, an anisotropy χ² test, a Monshi slope test, profile shape, scatter about each line, and method agreement. From these it chooses a headline value and says why.
- Overlapping peaks are fitted together, each with a local linear background.

### Traceability
- **M3:** uncertainties are propagated by Monte Carlo from fit covariances and calibration scatter, with a fixed seed.
- **M4:** exports carry full provenance: the session JSON, SHA-256 hashes of sample and standard files, all settings, library versions, and CSV headers.
- **M5:** a missing instrument profile is flagged as critical and every result is labelled a lower bound.
- **M6:** a mismatch in wavelength or Kα₂ handling between the calibration and the sample is critical, and no values are reported.
- Instrument profiles can be saved and loaded as JSON, with a LaB₆ / Si position check (wavelength and zero error).

### Usability
- The PySide6 application runs from Anaconda Prompt (`python -m volva`) or as a stand-alone PyInstaller build.
- A command-line batch mode (`python -m volva analyse *.xy`) is added.
- A robust loader reads headers, comma decimals, CSV and XRDML.
- A test suite of 42 tests is included, covering end-to-end synthetic recovery and the edge cases found by an independent review.
