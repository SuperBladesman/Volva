# Changelog

## 1.0.0: unreleased

**Völva is now Longstone** (#100). This is the program that was Völva 4.3.2, under a new name; no calculation has changed, so results are the same. Version numbers start again at 1.0.0.

Old code still works: `import volva` gives Longstone's own modules with a `DeprecationWarning`, and the old commands still run. Both will be removed in 2.0. If Völva was installed with pip, run `pip uninstall volva` before installing Longstone.

### Added
- **A Windows installer**, `Longstone_1.0.0_Setup.exe`, on the release page (#106). It needs no Python and no administrator rights. GitHub builds it, and installs, uses, updates and uninstalls it before it is added to a release. The licences of the packages inside it come with it.
- ***Help ▸ Check for updates…*** (#106) asks GitHub for the latest version and shows what has changed. A copy made by the installer can then update itself: the download is checked against the SHA-256 GitHub publishes before it is run. Copies installed with pip are given the command. `longstone-cli check-updates` does the same check. Longstone never contacts GitHub unless asked to.

- **Figures ready for a journal** (#110). *File ▸ Export results* draws every figure at its printed width, as an editable PDF and a 600 dpi PNG, with the numbers plotted and a draft legend that says what the symbols and error bars are and gives n. *File ▸ Save current figure* asks for the publisher, column width and format. `longstone-cli analyse` has `--journal`.
- ***View ▸ Colour scheme*** (#110): dark blue, dark grey, dark purple, high contrast, light and cream, each from one of Crameri's maps. Text is at least 4.5:1 against its background in all of them, and 7:1 in high contrast.

### Changed
- The package is `longstone`; the commands are `longstone` (the application) and `longstone-cli`, and `python -m longstone` does the same as `longstone-cli`. `volva`, `volva-cli` and `python -m volva` run them with a notice.
- The repository is https://github.com/SuperBladesman/Longstone (#102); GitHub redirects the old address.
- The conda environment in `environment.yml` is `longstone`, and `launch_volva.bat` is `launch_longstone.bat`. `conda rename -n volva longstone` renames an existing environment.
- The Windows build is `Longstone.exe`, and its installer is separate from Völva's, so it goes beside an installed Völva and does not replace it.
- `longstone-cli` writes to `longstone_results` unless told otherwise (it was `volva_results`).
- An instrument profile records the program that made it, as `made_with` (it was `volva_version`), in the profile file and in the session file. A script that reads `volva_version` from either file needs the new name; `profile.volva_version` still works in Python. Profiles saved by Völva still open, and keep their version. The application copies Völva's settings the first time it runs.
- Forward models can be registered under `longstone.forward_models`; `volva.forward_models` still works until 2.0.
- The Methods text and the citation name Longstone, and still give Völva for 4.3.2 and earlier.
- The README's check of the installation gives the headline as it has been since 4.3.2, 34.0 ± 0.3 nm (it said 33.9 ± 0.2 nm).
- The README says what each part of a version number means, and why the program is called Longstone.
- The README has a photo of Longstone Edge, by Jonathan Clitheroe (CC BY-SA 2.0) (#104).
- The Zenodo DOI of 4.3.2 is recorded in `longstone/citation.py`, `CITATION.cff` and the README (#94).
- The app icon is redrawn in claret, white and sky blue, the colours the author's tools now share, with the smallest sizes drawn separately so that they stay legible (#98).
- The fifteen tabs are now seven (#108): *Reflections*, *Results* (the one that opens), *Pattern*, *Methods*, *Faults*, *Instrument* and *Record*. *Pattern* holds the whole pattern, the single peak and the gallery; *Methods* opens on the comparison of all six methods, with each method's own plot beside it; *Record* holds the report and the log.

- Exported figures are in a `figures` folder (#110), and the Monshi–Scherrer plot is now among them.
- In the plots, the Lorentzian and Gaussian series of the Voigt Williamson–Hall plot are dark blue and olive; dark red is kept for fitted lines and limits (#110).
- matplotlib 3.6 or later is needed (#110; it was 3.5).

### Fixed
- In exported patterns, two fits whose ranges overlap were both drawn across the overlap, which left stray lines; the one with the nearer reflection is now drawn (#110).
- Numbers and labels no longer sit under lines, legends or boxes in the comparison, instrument and Voigt Williamson–Hall plots, and the Halder–Wagner axis gives its power of ten in the label (#110).
- The Analyse button's text in the light scheme was a little too faint (#110).
- The window opens maximised when the screen has no room for its usual size, as on a laptop scaled to 125 % (#108). The Analyse button was hidden below the edge of the screen. The steps on the left are never cut off at the side, and the scroll bars no longer have a hatched background.

## 4.3.2: 22nd December 2026

Völva 4.3.2 corrects the uncertainties of fitted peak widths, which were too small, and two decisions that rested on them: whether broadening is faults or strain, and whether one odd reflection makes a sample anisotropic. **Some results change, though no fitted width does:** strain-free sizes moved by at most 0.3 % in tests, but verdicts on faint strain, stacking faults and anisotropy can differ from 4.3.1's. Quote the version used.

### Fixed
- **The uncertainty of a fitted peak width was too small, by up to a factor of two for sharp peaks** (#91). The fit's covariance took the noise to be the same at every point; it now uses the counting noise of each. On synthetic CeO₂ and on NIST's SRM 660c the scatter between repeats is now 0.94–1.04 of the quoted uncertainty for the median reflection (it was 1.2–1.8). Fitted widths do not change, but decisions that rest on their uncertainties can: in tests strain-free sizes moved by at most 0.3 %, and a faint strain (0.03 %) was called resolved in 13 patterns of 24, not 21, with the size 1.1 % lower. A noise-weighted fit was tested too and not adopted (VALIDATION.md §10).
- **A control line that agrees with the fault-free model no longer settles alone that broadening is faults** (#91). A joint fit now checks for a cross strain, and one found there overturns the agreement. Of 40 synthetic patterns with a cross strain and no faults, 4.3.1 called 3 *Faulted*; none is now.
- **One odd reflection no longer makes a sample "anisotropic"** (#91). The check that should have found it looked for the reflection furthest from the weighted mean, which one small size can set by itself. Each reflection is now left out in turn.

### Added
- `validation/peak_uncertainties.py` and `validation/cross_strain.py`, the tests behind VALIDATION.md §10. The validation grids and the NIST comparisons were rerun.
- Tests that quoted uncertainties match the scatter, and that one odd reflection is found whatever the noise. The comparison with 4.1.3's numbers now runs with the old uncertainty formula put back; the comparison of step sizes at 5 nm no longer uses quoted uncertainties, which do not cover the errors of such broad peaks.

### Changed
- The Zenodo DOI of 4.3.1 is recorded in `volva/citation.py`, `CITATION.cff` and the README (#89).

## 4.3.1: 22nd December 2026

Völva 4.3.1 corrects faults found in a code audit of 4.3.0. Two of them could put a wrong result in front of a user, so results made with a stacking model but no matching instrument profile, or from XRDML files that hold repeat scans, should be run again (see *Fixed*). Peak fitting and the six methods are unchanged, and an instrument profile changes only if peaks were rejected as outliers in the last round of its calibration.

### Fixed
Found in a code audit of 4.3.0 (#86). Each has a test that failed on 4.3.0.

- **The fault verdict no longer replaces a safety stop.** With a stacking model on, a setup mismatch (*Not reported*) or a missing instrument profile (*Lower bound only*) was overwritten by *Faulted*, with sizes and fault probabilities. Those verdicts now stand, and faults are not assessed; the family fit stays in the report, marked for diagnosis only. **Results made with a stacking model on, and either no instrument profile or a radiation or Kα₂ setting that differs from the profile's, should be run again.**
- **Repeat scans in one XRDML file are added together, with a warning,** not sorted into each other by angle. That needs the same grid, point for point: a scan inside another's range that does not match it, such as an aborted repeat, is left out with a warning, and one with a different step is refused. Partly overlapping ranges change over in the middle of the overlap, with a warning. **Results from XRDML files that hold repeat scans should be run again.**
- XRDML `counts` recorded behind an automatic beam attenuator are multiplied by the file's attenuation factors. `intensities` are already corrected and are left alone.
- A batch no longer overwrites one sample's results with another's of the same file name: the folder, then the extension, is added to the names that repeat.
- In the application, a pattern or profile cannot be opened while an analysis runs. Before, the new sample's name could stand beside the old one's result, and a stacking re-run ended in an error.
- The instrument curve is refitted after the last round of outlier rejection; before, it could still include the last peaks rejected. Profiles are unchanged unless peaks were rejected in the third round.
- Calibrating with *From file* on a pattern that records no wavelength is refused; it used Cu Kα without saying so.
- The Methods text quotes no method after a setup mismatch.
- The session file holds the verdict, and its provenance records the instrument model in use (F_U, F_V, F_W and η), not the zeros of the 4.1.0 model.
- On the command line, a missing standard, a file that is not a profile, *Custom* without `--ka1` and 2θ limits that leave no data give a message, not a traceback, and a damaged file no longer stops a batch.

Documentation:

- The Zenodo DOIs of 4.2.0, 4.2.1 and 4.3.0 were missing (#82) from `volva/citation.py` and `CITATION.cff`, so the Methods text of those versions gave the DOI for all versions and said the version had none of its own.
- README: the test count (191, one skipped without GSAS-II), the citation example (4.3.0) and the SRM 1979 summary (4.3.0, not a development version).
- CHANGELOG, 4.2.0: the fault results in the desktop application were said to need phases that could not yet be given there; the redesigned application in the same release can.

### Added
- **Benchmark: quadrature against component-wise removal of the instrument** (#84). `validation/quadrature_benchmark.py` applies both corrections to exact widths, to Völva's fits of synthetic CeO₂ patterns and to NIST's SRM 1979 patterns, with a laboratory instrument profile calibrated from NIST's SRM 660c data. On that instrument, quadrature subtraction makes sizes 6 % too small at 10 nm, 23 % at 50 nm and 36 % at 100 nm; Völva's correction recovers them within 1 %. On SRM 1979 both corrections agree with the certificate (VALIDATION.md §9).

### Changed
- Continuous integration runs Linux and Windows on every pull request and every push to `main`, and the full matrix, macOS included, weekly and on demand (#80). GitHub's hosted macOS runners often left jobs unstarted, and each such job marked the whole run as failed. Branch pushes no longer start a second run beside the pull request's, and tags are not tested again.
- The conda environment is now called `volva` (was `volva41`) in `environment.yml`, the README, `launch_volva.bat`, `build_windows.bat` and `windows/diagnose_qt.py`; the two batch files no longer call it Völva 4.1. An environment made from the old file can be renamed with `conda rename -n volva41 volva`, or made again.
- Keywords are the same in `.zenodo.json`, `CITATION.cff` and `pyproject.toml` (which had none), with "Scherrer equation" in place of "Scherrer".
- VALIDATION.md §7 (#82): the status line and heading now follow the validation grid of 16th December, which sets a working range for ABC stacking on laboratory data; the earlier runs are kept as found. §8: the SRM 1979 and SRM 660c checks were rerun with 4.3.0, with identical per-line results. README: the validation grid's generator is named.

## 4.3.0: 16th December 2026

Völva 4.3.0 adds a guide to the theory behind every step, which opens beside the results from inside the application, and follows up the first use of 4.2.1: residuals in units of the counting noise, real subscripts, clearer instrument and phases steps, and peaks left out by hand that stay out when the pattern is analysed again. No computed number changes for an analysis without such choices; the 4.1.3 regression test still checks every one.

### Added
- **A guide to the theory, inside the app** (#77). `docs/guide` explains, for final-year undergraduate and MSc students, where peak breadth comes from, peak shapes and integral breadths, counting noise, background and fitting, the instrument correction, crystallite size and the constant *K*, microstrain and its conventions, the six methods, uncertainties and verdicts, indexing, and stacking faults in layered structures, with the equations, derivations in optional boxes, worked examples on the bundled data and a table of symbols. *Help ▸ Explain this tab* (F1), or the **?** beside the tabs, opens the section about the tab you are on in a pane beside the results; *Help ▸ Völva guide* opens the contents. GitHub shows the same pages with their equations.
  - The pages are built by `tools/build_guide.py` from `docs/guide/src`; every number in the worked examples is computed from the bundled patterns by `tools/guide_values.py`, never typed, and a test checks that the committed guide matches its sources and that its numbers match a fresh analysis.
  - A new example, `examples/SYNTHETIC_P3_faulted.xy`, a synthetic ABC-stacked layered oxide with stacking faults, for the guide's fourth worked example.
- The fault plot's legend sits beside the plot, clear of the 00l lines at *F* = 1.

### Changed
- **Desktop application: residuals, symbols, and the instrument and phases steps** (#74):
  - the *Pattern* and *Peak* tabs plot residuals as (obs − calc)/σ, with σ the counting noise that each fit's χ²ν uses, on a fixed ±5σ axis with dashed lines at ±3σ, so that noise looks the same at any intensity and a misfit stands out; points of accepted fits beyond ±5σ are marked at the edge and counted, each group's once, and *View ▸ Fit the residual axis to the data* (remembered) widens the axis to show them. Exported pattern figures keep the conventional difference curve, obs − calc on the counts scale, offset below the pattern;
  - symbols are typeset: L<sub>vol</sub>, Λ<sub>c</sub>, B<sub>rod</sub>, χ²<sub>red</sub>, Kα<sub>1</sub>, LaB<sub>6</sub>, β<sub>obs</sub>/β<sub>inst</sub> and the like with real subscripts and superscripts in the strip, tiles, checklist, families table, settings, method table, table headers and plots, and space groups in Hermann–Mauguin form (*P*6<sub>3</sub>*mc*, *R*3̄*m*). The `.txt` report and CSV column names keep the plain forms (L_vol), which scripts read;
  - the instrument card has two buttons, **Load…** (a saved profile) and **New from standard…**, which opens a short dialog for the standard, an optics note and the standard's pattern, and says which radiation the profile will be made for; saving stays under *File*;
  - the phases window says plainly when there is no phase, folds the form for a cell and space group under *Or enter a cell and space group*, and shows loaded phases as read-only entries with their space groups typeset. A CIF refused because its cell does not have the symmetry of its space group (as in a pdCIF whose cell block gives γ = 90° for a hexagonal phase) opens the form with the file's cell and space group, to correct the wrong one and add; with the space group unchanged, the file is read again with the corrected cell, so that its atoms are kept for the calculated intensities. Rows in an excluded range can no longer be ticked in the *Reflections* table: the range decides.

### Fixed
- **Peaks left out by hand came back after Analyse** (#75). Unticking a peak or typing its hkl in the *Reflections* table re-ran the methods and kept the choice, but pressing **Analyse** again, as a change of radiation, background or detection settings asks, refitted the pattern and reset which peaks were used. Departures from what the analysis decided are now kept in the settings (and the session file) and applied after indexing, one choice to one fitted peak within half its FWHM, closest pairs first, following small shifts in position; an excluded range wins over a choice to use a peak inside it; a choice whose peak is no longer fitted, or now fitted together with another, is dropped with a warning that gives its position; and the status bar says how many were kept. *File ▸ New analysis* and opening another pattern clear them.

## 4.2.1: 16th December 2026

Völva 4.2.1 follows the first use of 4.2.0 on real data. The desktop application says each thing once and plainly; monochromatic radiation and nominal instrument profiles are described as what they are; and the stacking-fault analysis says when the in-plane size rests on lines of one in-plane spacing, which cannot tell it from an in-plane strain. No computed number changes: only text, the display and that caution do, and the 4.1.3 regression test still checks every number.

### Changed
- **Desktop application, from first use on real data:**
  - the reflections table is now the *Reflections* tab, second after *Results*, so the results and plots have the full height;
  - *File ▸ New analysis* (Ctrl+N) clears the pattern, phases, stacking, excluded ranges, 2θ limit and results, and keeps the instrument profile and settings;
  - typing a 2θ limit ticks *Limit 2θ to*, and opening a pattern sets the limit fields to its range;
  - with radiation *From file*, the Kα₁ and Kα₂ fields show the file's wavelengths, and monochromatic radiation turns off and greys out the Kα₂ fit (the analysis already ignored it);
  - the phases step says when its space group allows a stacking model that is switched off;
  - the verdict chip above the tabs shows a short label, not the verdict's whole first sentence;
  - the number boxes draw their arrows on Windows;
  - the table's columns fit their contents; β/βᵢ shows "—", not "inf", without an instrument profile, and the "no instrument correction" flag is no longer repeated on every row (the verdict says it);
  - the Results tiles no longer show the recommended method twice.
- **Each thing said once, and plainly** (#70):
  - the verdict and headline appear once, in the strip above the tabs (the full verdict is the chip's tooltip), instead of also in the *Results* tab, at the top of its details and in the status bar; *Open results* is hidden on the *Results* tab;
  - without a stacking model the tiles give the size and strain quoted and the spread across methods, instead of repeating the method table below them; when the verdict quotes no single size (not reported, anisotropic, beyond the resolution) there are no tiles;
  - with a stacking model, one families table (family fit, Williamson–Hall within the family, role), sized to show every family, replaces the two that differed, and the report's family table has the same columns; a Williamson–Hall fit with no size from its intercept still gives its strain; the per-family mean of the lines' Gaussian strains, which mixes size spread into strain when total breadths are fitted, stays in `_families.csv` only. The isotropic strain is given in %, as everywhere else;
  - the stacking headline starts "Two-layer stacking faults in …" rather than repeating *Faulted*, and the *Faulted* verdict is that word alone, so that it no longer gives Λ_c rounded differently from the headline;
  - with a stacking model, the findings open with the data warnings and what the stacking analysis found, then say that the six methods' sizes and findings are for comparison only (not reliable, when the broadening is not explained); those findings are shown at most as notes, not as OK, and the *Strain* finding no longer advises Scherrer or a size-strain method; the *Stacking faults* finding, the checklist and the report name each test by what it found, and a failed test reads as one ("affected lines depart from |l| / (c d*)");
  - a mixed profile shape is no longer said to mean that size and strain both contribute, nor a mostly Gaussian one to mean strain: size broadening alone can give either;
  - counts read naturally ("All 23 fitted peaks are single reflections of …"; "One … line missed by detection was fitted"; no "(s)" plurals left), a guided line that was not found is said to have been tried, and the CIF repair note lists only what it changed;
  - a nominal instrument profile (such as the APS 11-BM one) is described as nominal parameters in the instrument card, the report, the profile summary, the headline's systematic and the Methods text, which no longer says it was measured with the same optics or fitted to a standard's reflections; its uncertainty is given as the assumed 3 % it is, which does not cover a difference between the nominal and the actual instrument;
  - monochromatic radiation is shown as one wavelength, λ, in the settings, the pattern card, the log and the report; the profile name is not repeated on the instrument card, *Custom K* appears only when chosen, the start page is titled *Getting started*, and the status bar says the analysis finished, with its verdict;
  - the report gives the control lines as "112 +0.4σ, …" rather than a Python list, and the family table's columns fit their contents; em dashes are gone from the window title, status messages and report header.

### Added
- **In-plane size resting on one in-plane spacing** (#71). An in-plane strain broadens lines of one in-plane spacing (one value of h² + hk + k², as 110, 113, 116 and 119 are in a laboratory scan of a P3-type oxide) almost as the in-plane size does, so the family fit reads it largely as a smaller L_ab, and it shifts the fault term. Völva now counts the spacings among the unaffected lines that set or test the in-plane size (no threshold). When there is one, it adds a caution naming the lines, says in the headline that the fault values hold only if those lines are broadened by size alone, and gives the *not separated* bounds only on that condition. The fault result records the lines (`inplane_untested`, `inplane_controls`). `validation/explicit.py` can spread each crystal's in-plane lattice parameter or layer spacing (`e_ab`, `e_c`). `validation/grid_inplane.py` adds in-plane-strained twins of grid cases, sharing their samples and noise: with total breadths, an in-plane Williamson–Hall strain of about 0.25 % lowered the recovered twin probability by 0.008 at p = 0.05 and by 0.015 at p = 0.10 (VALIDATION.md §7). No in-plane strain term is fitted.
- `validation/profiles/APS_11-BM_nominal_profile.json`: the nominal APS 11-BM instrument profile used for SRM 1979, so that the validation can be repeated in the app (VALIDATION.md section 8).

## 4.2.0: 16th December 2026

Völva 4.2 adds a stacking-fault analysis for layered structures (opt-in), indexing against a CIF or a cell, and a redesigned desktop application. It is checked against NIST's certified line-profile standard SRM 1979, against SRM 660c as a sample with no size broadening, and on a grid of synthetic explicit-stack patterns (VALIDATION.md, sections 7 and 8). Analyses without a phase still give exactly what 4.1.3 gave for the shipped examples, which a regression test checks; one fix to how overlapping peaks are grouped can change other patterns (under *Fixed*). This release also carries the changes prepared for 4.1.4, listed at the end of this section; there will be no separate 4.1.4.

### Added
- **Indexing against a CIF or a cell** (#36). `AnalysisSettings(phases=[...], excluded_ranges=[...])`, or `volva-cli analyse --cif FILE ... --cell "a b c α β γ" --space-group SG --exclude LO-HI`; the first phase given, by `--cif` or `--cell`, is the one analysed. Völva lists each phase's allowed reflections in the scan range, with calculated powder intensities (|F|² over the whole cell × multiplicity × Lorentz–polarisation) when the CIF has atoms. It fits a specimen-displacement correction (Δ2θ = p cos θ) from peaks with only one line within reach, refitted without outliers, and gives each fitted peak a status: single, composite (two or more reflections of one phase within the observed FWHM), ambiguous (reflections of more than one phase), unindexed, or in an excluded range. Only single reflections of the first phase are used. The report gains an INDEXING section; the peaks CSV and the session file gain phase, status, calculated position and components; the session file records each CIF's SHA-256; the methods text names the phases, lists the reflections used by hkl and gives every exclusion with its reason (`volva/indexing.py`). A phase that cannot be read raises `CifError` (the command line exits with status 2) rather than leaving the analysis unindexed.
- **CIF reading with gemmi** (#41), with the repairs Eir's reading stage needed, each recorded: non-ASCII and double-encoded spaces, dashes and minus signs (read as hyphens), `data_` followed by a space, repeated block names, unquoted multi-word space-group names, quoted numbers in the atom-site loop (which gemmi reads as NaN), loops of placeholders, several data blocks, and rhombohedral groups in the reverse setting (converted to obverse, U13 and U23 included). The file's operators decide the group and its setting; a symbol naming another group is reported (`volva/cif.py`).
- **Guided fitting** (#42). With a phase, the lines of the first phase that detection missed are fitted once each at their displacement-corrected calculated positions, on the pattern with every accepted peak subtracted, with the centre held within 0.25 × the expected FWHM. A guided line is accepted at 3σ on its area (5σ for detected peaks) and passes every other existing test; one that fails is reported as not detected. Lines within one FWHM of another line or of a fitted peak are not tried. The log, the findings, the methods text and the session file record each attempt; guided peaks carry the flag `guided`. `--no-guided` or `AnalysisSettings(guided=False)` turns it off (`volva/guided.py`). New thresholds: `GUIDED_AREA_SIGMA`, `GUIDED_MIN_INTENSITY`, `GUIDED_CENTRE_FWHM`, all unsourced.
- **Reflection families and the family fit for layered structures** (#43). When the first phase has a stacking model (from its space group: ABC for R-3m and R3m; two-layer for P6₃/mmc and P6₃mc; or `--stacking`), its single lines are sorted into 00l, hk0, control (h − k = 3n, l ≠ 0), affected (h − k ≠ 3n; split by the parity of l in two-layer stacking) and, for ABC, l = 1. The Lorentzian parts are fitted together with an ellipsoid of revolution about c (L_c, L_ab) plus a fault term F × B_rod on the affected lines, F = |l|/(c d*); control lines are kept out of the fit to test it. Uncertainties come from Monte Carlo refits. Per-family strains from the Gaussian parts, and Williamson–Hall within a family of three or more lines. New outputs: a STACKING section in the report, `_families.csv`, family, F and φ columns in the peaks CSV, the session record and a fault plot (`volva/stacking.py`). New thresholds: `MIN_FAULT_UNAFFECTED`, `MIN_FAULT_AFFECTED` (unsourced) and `FAULT_MIN_L` (provisional).
- **Forward models of stacking faults** (#47). `volva.forward.BuiltinRecursion`, a numpy Hendricks–Teller recursion for MO₂ slabs, with four fault models (ABC twin and isolated inversion; two-layer persistent and isolated). It gives each line's rod breadth and peak shift, and `calibration()` turns them into the curve used to convert a rod breadth to a probability. It reproduces Warren's first-order breadths to within 2–3 % at p = 0.02 and the first-order bias of the 4.2 design note (1.02, 1.05, 1.11 for twins at 0.02, 0.05 and 0.10). `GSASIIDiffax` builds GSAS-II Layers input for the two-state models and runs its DIFFaX routines when GSAS-II is installed. Other packages can register a model under the entry-point group `volva.forward_models` (`volva/forward.py`).
- **Fault analysis** (#44, #45). The stacking coherence length Λ_c = 1/B_rod and probabilities under each model: for ABC stacking, twins (β = 2d B_rod) and isolated inversions (α = 4d B_rod/3), first order up to 0.05 and from the calibration curve above, none above 0.20; for two-layer stacking, Warren's persistent and isolated probabilities from the l even and l odd slopes (parity test). The projection test (the affected lines follow |l|/(c d*)), the unaffected test (the 00l and hk0 lines follow the size model), the control test (a control line agrees with the size model, so faulting is separated from cross strain; a control line on an affected line's tail is left out) and, for ABC, the shift test (opposite shifts of the l ≡ 1 and l ≡ 2 lines favour isolated inversions). Each line's standard deviation in the fit and tests is at least 5 % of its breadth and is scaled up for weak lines (`volva/faults.py`). New thresholds: `FAULT_COEFF_*` (sourced, provisional), `FAULT_FIRST_ORDER_MAX`, `FAULT_MAX` (provisional), `FAULT_SIGNIFICANCE`, `PROJECTION_TEST_P`, `CONTROL_AGREEMENT`, `CONTROL_CLEARANCE`, `SHIFT_MIN_UNAFFECTED`, `SHIFT_TEST_SIGMA`, `PARITY_TEST_SIGMA`, `LINE_SIGMA_FLOOR`, `LINE_SIGMA_SNR_REF` (unsourced).
- **Verdicts, outputs and methods text for stacking faults** (#46). With a stacking model the verdict follows the 4.2 design table. *Faulted* gives the sizes from the family fit, the stacking coherence length and the probability under each model. *Faulting likely, not separated from strain* gives a lower bound on Λ_c and upper bounds on the probabilities, when no control line is usable or the controls disagree. *hkl-dependent broadening not explained by faulting* is given when a χ² test fails. *Faulting beyond the integral-breadth range* is given above 0.20. *No faulting resolved* keeps 4.1's verdict and adds the family fit. *Faults not assessed* applies when there are too few lines. No overall Scherrer or mean size is quoted when faults are reported. The report's STACKING section gains a fault block (each test, each probability and every reason to hand over); the methods text describes the families, the fit, the conversion and the tests. The GUI gains a *Faults* tab and a family table on the *Result* tab; they show results once phases are given, which the redesigned application allows (#63, below). README: the known limitation on stacking faults is rewritten.
- **The thresholds that decide results are in `constants.py`** (#4): the 2σ significance level used throughout (`SIGNIFICANCE_SIGMA`) and every test in the interpretation (strain evidence, anisotropy, the η split, linearity, agreement, the range warnings, the wavelength check), with their values unchanged; the 4.1.3 regression test passes. `docs/THRESHOLDS.md` marks them as moved and keeps the fitting and calibration mechanics that remain in the code.
- New thresholds in `constants.py` and the README table, each marked unsourced with its reason: `INDEX_TOL_SIGMA`, `INDEX_TOL_FWHM`, `INDEX_TOL_MAX_FWHM`, `UNRESOLVED_FWHM`, `MIN_DISPLACEMENT_LINES`, `DISPLACEMENT_SEARCH_DEG`, `DISPLACEMENT_OUTLIER_SIGMA`.
- A regression test: an analysis without a cell gives exactly what 4.1.3 wrote for the shipped examples (session record, both CSVs, methods text and report; `tests/data/regression_4_1_3.json`), and a cell for CeO₂ changes only the labels.

- **Powder CIF (pdCIF) patterns** are read, as NIST, APS 11-BM and the ICDD distribute them: measured data on a corrected angle scale are preferred, calculated patterns (blocks named with a separate `calc` token) are never used, weights become standard deviations, and the wavelength is taken from the file. The log names the block used.
- **Certified-standard validation** (#64): `validation/srm1979.py` runs Völva on NIST's SRM 1979 certification data (data release mds2-2269) and compares each reflection's ⟨L⟩vol and ⟨L⟩area with the certificate (`validation/srm1979_certified.json`, Tables 3–5 of Cline *et al.*, 2020). Results are in VALIDATION.md.
- **Family fit: crystallite shape** (#60). A cylinder (platelet or rod; height L_c, diameter 3π L_ab / 8, ⟨L⟩vol from a chord-length table good to 0.05 % for H/D = 0.001–1000 and to 0.04 % at 10⁻⁵ and 10⁵ through its edge rows) is fitted beside the ellipsoid. The ellipsoid is kept unless the cylinder's Akaike criterion is lower by more than 2 (`SHAPE_DELTA_AIC`); the report gives the difference. Chosen by the Akaike criterion alone, it lowered the false fault signal on unfaulted synthetic disc-shaped crystallites from p ≈ 0.013 to 0.006; with the ΔAIC rule it is rarely chosen on the validation grid (5 of 264), because neither single shape describes a population of shapes (VALIDATION.md §7).
- **Faults separated from cross strain without a control line** (#59). When no control line can decide, or the control lines are broadened too, the family model is refitted with a cross-strain term X s added to every line (s ≥ 0, X = d*(xy) d*(z)/d*), on the family fit's lines and the usable control lines. When the lines span more than one |hk| (`JOINT_DXY_SPREAD`), cross strain alone is rejected at p < 0.0455 on as many degrees of freedom as there are fault terms (`JOINT_P`), and the fault term is still resolved with s free, the verdict is *Faulted*, with sizes and fault terms from this fit. The fault plot then takes X s off each excess.
- **Fault analysis: the remaining review items** (#62).
  - The calibration curve is inverted only where it rises with p.
  - The design note's *affected lines merge* condition is in (`MERGE_FRACTION`), as a caution beside the verdict.
  - In two-layer stacking, hk0 lines with h − k ≠ 3n form their own family, used for the in-plane size only when no hk0 line with h − k = 3n is available. Their rod passes through l = 0, and on the built-in recursion the breadth of 100 grew by about 8 % at B_rod = 0.15 nm⁻¹.
  - Infinite Monte Carlo draws, from an unbounded size, now widen the size uncertainty instead of being dropped.
- **Family fit: strain.** An isotropic strain term S d* is added when an F-test keeps it (`FAMILY_STRAIN_P`, `FAMILY_STRAIN_DSTAR_SPAN`). Without it the SRM 1979 15 nm data failed the unaffected test.

- **Desktop application, redesigned** (#63). The four steps of an analysis (instrument profile, sample pattern, phases, settings) run down the left side as numbered cards, with **Analyse** always in view; the verdict and headline sit above the tabs, with the reflections table (use, 2θ, hkl, status, family, FWHM, η, β/βᵢ, size, flags) below. A *Results* tab opens with the verdict, the key numbers as tiles and, for stacking faults, the fault plot and a checklist of the tests behind the verdict. *Edit ▸ Phases, stacking and excluded ranges…* (Ctrl+P) takes CIFs by drag and drop or a typed cell, says why a file is refused, switches the stacking analysis and records a reason for each excluded range. A dark theme by default and a light one (*View ▸ Light theme*), in Crameri's batlow colours; plots stay on white, with the colour-blind-safe batlowS series and a marker for each.

- **Validation grid** (#65): `validation/grid.py` makes, analyses and summarises 88 explicit-stack cases (ABC twins and inversions over p, thickness and diameter; two-layer persistent and isolated faults; a wrong-model control), 285 analyses. It found an additive offset of about +0.01 in ABC fault probabilities, caused by the spread of crystallite shapes, and set `FAULT_DETECTION_DB_ABC` = 0.012: below it, in ABC stacking and without agreeing control lines, the verdict is no faulting. Before it, 16 of 27 unfaulted patterns were called *Faulted* or *Faulting likely*; with it, none. The other provisional thresholds were checked and kept. Results and the working range are in VALIDATION.md §7.

### Changed
- **The stacking-fault analysis is opt-in** (#61). `stacking` now defaults to `"none"`; `"auto"` (command line `--stacking auto`) takes the model from the space group as before. When the space group allows layer stacking, the log says that the analysis is available.
- **The family fit uses total sample breadths by default**, and adds the fault term to the Lorentzian part of a Voigt fault-free profile, not to the total breadth (exact when the fault-free profile is a Voigt, whose Fourier coefficients multiply; one Lorentzian share, the median of the unaffected lines, is assumed for every line, so it is an approximation where that share varies). Lorentzian parts alone overstated sizes by 25–90 % on synthetic and SRM 1979 data. `stacking_breadth="lorentzian"` keeps the old behaviour.
- **Control test power** raised from 2σ to 3.65σ (`CONTROL_POWER_SIGMA`), so that a cross strain makes a control line "agree" by chance less than 5 % of the time; at 2σ a weak 116 did so half the time. Control lines narrower than the fault-free model now make the verdict *not explained*.
- Verdicts list the three lines with the largest residuals when a χ² test fails, and give small probabilities to two significant figures.

### Fixed
- **Peak fitting (affects 4.1 results too):** two peaks whose cores fell inside each other's minimum fitting window (0.3°) but outside the grouping reach were fitted separately, each with the other unmodelled in its window. Both fits failed: on the SRM 1979 60 nm data the 112 and 201 lines (0.26° apart, 0.018° wide) were lost. Such peaks are now fitted together, and a window otherwise stops short of a neighbour (`WINDOW_MERGE_CORE_FWHM`, `WINDOW_CLEAR_FWHM`). The shipped examples, and the 4.1.3 regression test, are unchanged.
- **Indexing:** a peak with a line of the same phase within 2 × its FWHM that no peak was fitted to is now composite, not single (`BLEND_FWHM`, `BLEND_MIN_INTENSITY`); on SRM 1979, 315 and 322 (0.13° apart) had been fitted as one line.
- **CIF reading:** gemmi gave a block with an incomplete cell a 1 Å cubic cell without a word. Missing parameters are now filled in where the crystal system fixes them, with a note, and refused otherwise; a cell within 0.1 % and 0.1° of the space group's symmetry is made exact, with a note, and one further off is refused (NIST's SRM 1979 block gives γ = 90° for P6₃mc; `CELL_LENGTH_TOL`, `CELL_ANGLE_TOL`); monoclinic cells keep the angle of their own unique axis; a space group given only by its number is accepted when the number has one setting.

### Dependencies
- gemmi (MPL-2.0), `>=0.7`, for CIFs, space groups and structure factors.

### Fixed after an independent review (before release)
- A control line narrower than the fault-free model had its excess clamped at the model's Gaussian part, which removed the line's own error: a weak line 8 % narrow came out at millions of σ and made the verdict *not explained*. The inversion now continues below zero.
- In two-layer stacking, with 100 and 200 but no 110 the control lines were put into the fit and could not test it.
- A measured pdCIF block named for calcite or a calcined sample was taken for a calculated pattern.
- The cylinder size term was clipped beyond H/D = 1:50 and could be badly wrong there; it is now right to 0.05 % from H/D = 10⁻⁵ to 10⁵.
- The crystallite shape flipped between bottles of one powder on Akaike differences below 1.
- The joint fit worked on residuals of a fit without cross strain, treated the shared size-model error as independent and used a fixed seed; it is now a refit of the whole family model (above).
- The *affected lines merge* condition was reported as a hand-over beside a *Faulted* verdict; it is a caution.
- After a second independent check: the joint fit is no longer adopted when its separation rests on one control line (each is left out in turn); it runs only when the control lines cannot decide or are broadened, so its Monte Carlo no longer costs seconds otherwise; the Methods text, report and families table describe the model actually used (cylinder, strain, cross strain) and are made after the joint fit; edits re-run the fault analysis off the GUI thread; long file and phase names wrap or elide instead of widening the window; the cylinder table's edge rows are used beyond it; equal cell values are kept exactly; the frozen app bundles the cylinder table; fewer than 50 Monte Carlo draws skip the fault analysis with a warning; a range typed with a decimal comma is read, and an unreadable one is refused when the phases window is applied.
- A weak or Gaussian-only control line could let an unfaulted sample with a–c cross strain be called *Faulted*; the line's own error was counted twice in its test. A control line now counts only if it could have seen the cross strain that would explain the affected lines, and a line whose Lorentzian part was not resolved is not used (`CONTROL_POWER_SIGMA`). A negative-control test with a weakened 116 covers it.
- The GSAS-II Layers input placed the oxygens of each slab the wrong way round, which made the interlayers octahedral instead of prismatic; the validation patterns were remade.
- Guided fitting no longer tries a line within three FWHM of a fitted peak, rejects a guided fit narrower than 0.7 × the expected FWHM, and subtracts each accepted guided line before the next (`GUIDED_CLEARANCE_FWHM`, `GUIDED_MIN_WIDTH`).
- The probability no longer drops where first order hands over to the calibration: they are blended between 0.025 and 0.05.
- A stacking model forced on a cell that is neither hexagonal nor rhombohedral is refused with a warning; one that does not match the space group is warned about.
- An upper bound above 0.20 now hands over instead of being quoted. The methods text says when the size was isotropic or the controls had to be fitted. Three literals that duplicated moved thresholds now use the constants.

### Prepared for 4.1.4: added
- **Methods text.** Edit ▸ Copy methods text (Ctrl+Shift+C) copies a Methods paragraph describing the analysis as run: the version and its DOI, the peak model and Kα2 handling, the background, the reflections used, the standard and the instrument model, how the instrument was removed, the size convention and K, the six methods, the Monte Carlo and calibration uncertainties, and which method the quoted value comes from, followed by the citation. The *Result* tab shows it, every export writes it as `<name>_methods.txt`, and `volva.report.methods_text(result)` returns it (#32).
- `volva/citation.py` holds the DOI for all versions and the DOI of each release; the About box gives the citation.
- **Verdict.** A few words above the headline say what kind of answer the analysis gives (size and strain resolved, size resolved, a lower bound only, anisotropic, approximate, or not reported), coloured by level. It is also the first line of the result in the text report, and a `# Verdict:` header line in the summary CSV (`Interpretation.verdict`, `verdict_level`) (#33).
- Each tab carries a tooltip saying what it shows; the method tabs say what the method assumes (`volva.methods.ASSUMPTIONS`) (#33).
- Alt+← and Alt+→ step through the reflections on the *Peak* tab, and moving through the peak table moves the *Peak* tab with it (#33).

### Prepared for 4.1.4: changed
- Axis labels are written as quantity / unit (2θ / °, Size / nm, β cos θ / mrad), in place of quantity (unit) (#33).

### Prepared for 4.1.4: repository
- CI uses actions/checkout@v5 and actions/setup-python@v6, which run on Node.js 24; GitHub has deprecated Node.js 20 (#22).
- `volva-cli --help` names the program `volva-cli`, not `volva`, which starts the desktop app (#26).
- Documentation fixes (#25): no test count in `environment.yml`; copyright 2025–2026; generic instrument examples in the calibration note; dates with ordinals everywhere, including those `tools/bump_version.py` writes; users' own patterns, profiles, CIFs and tables at the top level are ignored by git.

## 4.1.3: 16th November 2026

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


## 4.1.2: 24th September 2026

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


## 4.1.1: 24th September 2026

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


## 4.1.0: 24th September 2026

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
