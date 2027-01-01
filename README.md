# Longstone

**Crystallite size and microstrain from powder X-ray diffraction line broadening, with the instrument removed properly and the limits stated.**

[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)
![Version 1.0.0](https://img.shields.io/badge/version-1.0.0-green.svg)
[![tests](https://github.com/SuperBladesman/Longstone/actions/workflows/tests.yml/badge.svg)](https://github.com/SuperBladesman/Longstone/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24293731.svg)](https://doi.org/10.5281/zenodo.24293731)

**Longstone was called Völva until December 2026.** It is the same program, and code that imports `volva` still works ([moving from Völva](#moving-from-völva)).

Longstone measures crystallite size and microstrain from the broadening of powder X-ray diffraction peaks. You give it a sample pattern and a pattern of a line-profile standard (NIST SRM 660c LaB₆) measured on the same diffractometer. It then:

- fits every reflection as a split pseudo-Voigt Kα₁ + Kα₂ doublet, with overlapping peaks fitted together;
- removes the instrument's contribution component by component: Gaussian widths in quadrature, Lorentzian widths linearly;
- runs six methods on what is left: Scherrer, single-line Voigt, Monshi–Scherrer, Williamson–Hall, Voigt Williamson–Hall and Halder–Wagner;
- says where the methods agree, which of their assumptions the data contradict, and which value to quote;
- gives Monte Carlo uncertainties, with any error in the instrument calibration carried as a systematic;
- reports a lower bound where the crystallites are larger than the instrument can resolve, and no value at all if the radiation setting does not match the calibration;
- writes a report, CSV tables, figures, a session file recording every setting and file checksum, and a Methods paragraph with the version and DOI.

It runs as a desktop application, as a command line for batches of patterns, and as a Python package, on Windows, macOS and Linux. It is written for anyone measuring crystallite size on a laboratory diffractometer who needs a number they can defend.

> **Validation status.** On NIST's own certification data for SRM 1979 (ZnO, APS 11-BM), Longstone's per-reflection volume-weighted column lengths agree with the certified values within their uncertainty for 21 of 22 reflections of the 15 nm powder and 22 of 22 of the 60 nm powder, with a median ratio of 0.996 and 0.999 (Völva 4.3.0, with the nominal 11-BM instrument profile because the run-specific one is not published; details in [VALIDATION.md](VALIDATION.md)). A sharp LaB₆ standard (SRM 660c) analysed as a sample gives no size, only a lower bound. Validate it on your own diffractometer with the protocol in [VALIDATION.md](VALIDATION.md) before you report results.

## What Longstone does, and why

**Instrumental correction is Voigt-based.** Each fitted pseudo-Voigt (FWHM, η) is split into Gaussian (G) and Lorentzian (L) widths using the Thompson–Cox–Hastings relations. The instrument profile is modelled as Rietveld programs do: the total FWHM of the standard follows a Caglioti curve, FWHM² = U tan²θ + V tan θ + W, and η is constant (or linear in 2θ if the trend is significant); instrument G and L at any angle come from TCH decomposition of these smooth curves. Standard and sample peaks are fitted as split pseudo-Voigts, so axial-divergence asymmetry does not bias the widths. Sample widths follow: G in quadrature, L linearly. The common shortcut, subtracting total widths in quadrature, is exact only for Gaussian peaks; for peaks with any Lorentzian character it overstates the sample breadth, so sizes come out too small.

**Breadths are integral breadths.** With K = 1, the Scherrer equation then gives the volume-weighted column length L_vol, the quantity certified for NIST SRM 1979. *Sphere diameter* (K = 4/3) and a custom K are also available.

**Uncertainties are propagated.** Fit covariances, computed with the counting noise of each point, and the calibration scatter are carried through by Monte Carlo, with a fixed seed so that identical inputs give identical outputs. Linear methods report regression standard errors; per-reflection methods report the spread between reflections.

**Calibration error is treated as a systematic.** An error in the instrument profile is common to every reflection, so neither statistic above captures it. Longstone re-runs every method with the instrument profile shifted by ±1σ, both uniformly and as a tilt in tan θ (which can mimic strain), and the headline quotes the resulting systematic uncertainty. A strain is called resolved only if it exceeds 2 × (statistical ⊕ calibration) uncertainty.

**Sample components need to be significant.** A Gaussian or Lorentzian sample component is assigned only if the observed width exceeds the instrument's by more than 2σ; otherwise the whole excess breadth goes to the other component. This stops noise in the quadrature subtraction from inflating breadths near the resolution limit.

**Results are honest about limits.**
- A reflection whose sample breadth is below 2σ gives only a lower bound, from its own 2σ breadth limit.
- If most reflections are within the resolution threshold (β_obs/β_inst < 1.2, adjustable), the headline is a 2σ lower bound ("> X nm") and no mean is reported.
- Longstone warns when a size exceeds half the largest size the instrument can resolve.
- Strain that is not significant is reported as an upper limit.
- Without an instrument profile, every result is labelled a lower bound.
- If the radiation or Kα₂ setting does not match the instrument profile, no values are reported.

### The six methods and what their contrasts mean

| Method | Size from | Strain from | Assumption |
|---|---|---|---|
| Scherrer | total sample breadth, each reflection | – | all broadening is size |
| Single-line Voigt (de Keijser 1982) | Lorentzian part, each reflection | Gaussian part, each reflection | size is Lorentzian, strain is Gaussian |
| Monshi–Scherrer (2012) | intercept of ln β vs ln(1/cos θ) | slope ≠ 1 signals strain | size only |
| Williamson–Hall (UDM) | intercept | slope | size and strain breadths add linearly |
| Voigt Williamson–Hall (Langford 1992) | Lorentzian intercept | Gaussian slope | size is Lorentzian, strain is Gaussian |
| Halder–Wagner (1966) | slope | intercept | parabolic Voigt approximation |

The *Results* tab turns these contrasts into explicit statements:

- **Strain present?** Longstone asks whether the Williamson–Hall, Voigt Williamson–Hall, Halder–Wagner and single-line strains are both significant (above 2σ) and material (at least 15 % of the high-angle breadth), and whether Scherrer sizes fall with sin θ. If strain is present, Scherrer sizes are lower bounds and the headline moves to a size–strain method.
- **Anisotropic?** Per-reflection sizes are tested for spread beyond their uncertainties (χ² test, CV > 20 %). If one reflection alone causes the spread, Longstone names it rather than calling the sample anisotropic. If the sizes do differ, a single size is not representative; Longstone says so and reports the range. Add hkl labels to see which directions are short.
- **Monshi slope** consistent with 1 means size-only broadening.
- **Profile shape.** A mostly Lorentzian sample profile points to size broadening, a mostly Gaussian one to strain or defects. If η sits at 0 or 1 for most reflections the split is not determined, and the two methods that depend on it are left out of the decision.
- **Agreement.** The spread of sizes across methods is shown against their differing assumptions.

The size–strain plot (SSP) is not reported separately. In its dimensionally consistent form it is algebraically identical to Halder–Wagner (Pal, *J. Alloys Compd.* **1048**, 185324, 2025); the test `test_ssp_dimensionally_consistent_form_equals_hw` checks this.

## Getting started

### Windows: the installer

Download `Longstone_1.0.0_Setup.exe` from the [latest release](https://github.com/SuperBladesman/Longstone/releases/latest) and double-click it. You need no Python and no administrator rights: it installs into your own user folder, with shortcuts on the desktop and in the Start menu. It needs 64-bit Windows 10 or later.

The installer is not code-signed, so Windows may say "Windows protected your PC". If you downloaded it from the page above, choose *More info*, then *Run anyway*. On a managed PC, IT may need to allow it. The first start takes 10–20 s.

To update, choose *Help ▸ Check for updates…*. If there is a newer version, Longstone shows what has changed, and **Update** downloads the installer, checks it against the SHA-256 that GitHub publishes for it (which catches a damaged download), and runs it once you say so. An update replaces the application, not your profiles or results. Longstone contacts GitHub only when you ask it to check, and sends only its own name and version. To remove it, use *Settings ▸ Apps* in Windows.

### Any system: pip

You need Python 3.11 or later. Longstone is tested with Python 3.11 to 3.13 on Linux, Windows and macOS.

```bash
pip install "git+https://github.com/SuperBladesman/Longstone.git"
```

This installs two commands: `longstone`, the desktop application, and `longstone-cli`, the command line. `python -m longstone` does the same as `longstone-cli`, and starts the application if given no arguments.

### Moving from Völva

Remove the old package first, because both provide `volva`: `pip uninstall volva`, then install as above. If you installed Longstone first and `import volva` has stopped working, add `--force-reinstall --no-deps` to the install command and run it again. If you use the conda environment, rename it: `conda rename -n volva longstone`.

- `import volva` still works, and gives Longstone's own modules with a `DeprecationWarning`. The commands `volva` and `volva-cli` still run, with a notice. Both go at Longstone 2.0.
- Instrument profiles saved by Völva open as before and keep the version that made them. The application copies Völva's settings (theme, last folder, last profile) the first time it runs.
- `longstone-cli` writes to `longstone_results` unless told otherwise (it was `volva_results`).
- The Windows installer puts Longstone beside an installed Völva. Uninstall Völva when you no longer need it.

### Check the installation

The repository has synthetic example patterns (`examples/`, described in [examples/README.md](examples/README.md)). From a copy of the repository:

```bash
git clone https://github.com/SuperBladesman/Longstone.git
cd Longstone
longstone-cli analyse examples/SYNTHETIC_CeO2_Lvol34nm.xy --profile examples/SYNTHETIC_LaB6_profile.json -o results
```

The headline should be L_vol = 34.0 ± 0.3 nm from Scherrer over 13 reflections, with strain not resolved; the pattern was made with L_vol = 33.9 nm and no strain. To run the tests as well:

```bash
pip install ".[test]"
python -m pytest
```

### Command line

```bash
longstone-cli calibrate LaB6_scan.xy -o my_instrument_Cu.json --note "Cu, 1/4° divergence slit" --figure
longstone-cli analyse data/*.xy --profile my_instrument_Cu.json -o results
```

To index the peaks against the phases present, give a CIF for each (the first is the phase analysed), or a cell and space group, and any 2θ ranges to leave out:

```bash
longstone-cli analyse sample.xy --profile my_instrument_Cu.json --cif P3.cif --cif NiO.cif --exclude 25-26 -o results
longstone-cli analyse sample.xy --profile my_instrument_Cu.json --cell "5.411 5.411 5.411 90 90 90" --space-group Fm-3m
```

`longstone-cli check-updates` asks GitHub whether there is a newer version. `longstone-cli calibrate --help` and `longstone-cli analyse --help` list the options. Radiation, Kα₂, size convention, background width, detection threshold and minimum R² can be set there; the resolution limit only in the application and from Python, for now.

### From Python

```python
from longstone import load_pattern, InstrumentProfile, run_analysis

profile = InstrumentProfile.load("examples/SYNTHETIC_LaB6_profile.json")
result = run_analysis(load_pattern("examples/SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy"), profile)

print(result.interpretation.headline)
for key, m in result.methods.items():
    print(m.name, m.size_nm, m.strain)
```

`calibrate_from_standard(pattern, wavelength)` builds a profile from a standard pattern and returns it with its log, the fits and the background; `AnalysisSettings` has the settings; `rerun_methods` repeats the methods after peaks are deselected or labelled.

### Windows: a conda environment, or your own build

With Anaconda, from Anaconda Prompt in a copy of the repository:

```bat
conda env create -f environment.yml
conda activate longstone
python -m pytest -q
python -m longstone
```

`launch_longstone.bat` activates the environment and starts the application, so users can double-click it. If Anaconda is not in `%USERPROFILE%\anaconda3`, edit `CONDA_ROOT` in that file.

To build the stand-alone app yourself:

```bat
conda activate longstone
build_windows.bat
```

This runs the tests and builds the app with PyInstaller, which takes a few minutes. Output goes to `%USERPROFILE%\Longstone_build\`, outside any synced folder, because it is about 350 MB:

- `dist\Longstone\Longstone.exe` is the application, and `dist\Longstone\Create desktop shortcut.bat` adds it to the desktop and the Start menu.
- `Longstone_1.0.0_Setup.exe` is the installer, built only if the free [Inno Setup 6](https://jrsoftware.org/isinfo.php) is installed.

The installer on the release page is built on GitHub by [installer.yml](.github/workflows/installer.yml), which installs it, analyses a pattern with it, updates over it and uninstalls it before it is added to the release. The licences of the packages inside it are in its `licences` folder.

## Learning the theory

[The Longstone guide](docs/guide/00-index.md) explains the physics and the mathematics behind every step, from why diffraction peaks have width to stacking faults in layered oxides, with worked examples on the bundled patterns. It is written for final-year undergraduates and MSc students. In the application, F1 opens the part of it that explains the tab you are on.

## Workflow

The window has the four steps of an analysis down its left side, numbered, with **Analyse** (Ctrl+R) below them; the verdict and the headline sit above the tabs: *Reflections*, *Results* (the one that opens), *Pattern* (the whole pattern, one peak at a time, or a gallery of every fit), *Methods* (all six compared, then each on its own), *Faults*, *Instrument* and *Record* (the report and the log). *File ▸ New analysis* (Ctrl+N) clears the pattern, phases and results and keeps the instrument profile and settings. *View ▸ Light theme* switches from the dark theme. Plots are drawn on white, in Crameri's colour-blind-safe batlow colours, so that they print and export as they look.

1. **Instrument profile (once per instrument configuration).** Measure NIST SRM 660c LaB₆ with exactly the optics, slits and scan programme used for samples. Use **New from standard…** on the instrument card (or *File ▸ New instrument profile from a standard…*), choose the standard and its pattern, check the **Instrument** tab and save the profile (`.json`) with *File ▸ Save instrument profile*. **Load…** reuses a saved profile, and Longstone reloads the last one at start-up. Recalibrate after any change to the optics, or at the lab's agreed interval.
2. **Sample pattern.** Open `.xy`, `.xye`, `.txt`, `.dat`, `.csv`, `.asc`, `.xrdml` or a powder CIF (pdCIF, as NIST, APS 11-BM and the ICDD distribute data). For XRDML and pdCIF files, the wavelength the file records is used, and a single recorded wavelength (synchrotron, monochromated or neutron data) switches off the Kα₂ fit. Typing a 2θ limit applies it. Repeat scans in one XRDML file are added together, with a warning: if they are a temperature or time series, export each scan on its own. A pdCIF file can hold several patterns: Longstone takes measured data on a corrected angle scale if there is one, never a calculated pattern, and says which block it used.
3. **Phases (optional).** *Edit phases and stacking…* (Ctrl+P) takes CIF files, dropped on the window or chosen, or a cell and space group typed in (*Or enter a cell and space group*); the first phase is the one analysed. A file Longstone refuses says why, and if its cell does not have the symmetry of its space group, the cell and space group it holds are put in the form to correct by hand; with the space group left as it is, the file's atoms are kept for the calculated intensities. The same window turns the stacking-fault analysis on (off by default; *from the space group*, or ABC or two-layer set by hand) and lists the 2θ ranges to leave out, each with its reason, which the Methods text repeats. See [Indexing](#indexing).
4. **Settings** holds the radiation, the size convention and the detection settings; the defaults suit most laboratory data.
5. **Analyse.** Longstone fits the background, detects peaks, fits every peak as a pseudo-Voigt Kα₁ + Kα₂ doublet (overlapping peaks together), removes the instrument profile and runs all six methods; with a phase it first indexes the peaks.
6. **Check the fits.** Under *Pattern*, use the *Whole pattern*, *Peak* (◀ ▶, or Alt+← and Alt+→; moving through the *Reflections* table moves it too) and *Gallery* views. Residuals are plotted as (obs − calc)/σ, with σ the counting noise used for each fit's χ²ν, on a fixed ±5σ axis with lines at ±3σ: almost all noise lies between the lines at any intensity, and a misfit stands out of them. Points beyond ±5σ are marked at the edge and counted; *View ▸ Fit the residual axis to the data* widens the axis to show them. Exported pattern figures keep the conventional difference curve, obs − calc on the counts scale. Untick doubtful peaks in the *Reflections* tab, and type hkl labels if known; the results update straight away, and a later **Analyse** of the same pattern keeps these choices (a choice whose peak is no longer fitted is dropped, with a warning). The table gives each reflection's status (single, composite, ambiguous, unindexed) and, with a stacking model, its family.
7. **Read the result.** The verdict (a resolved size, size and strain, a lower bound only, anisotropic, faulted, or not reported) and the headline stay in the strip above the tabs; hold the pointer over the verdict for its full wording. The *Results* tab opens with the key numbers as tiles: the size and strain quoted and the spread across methods, or, with a stacking model, the family-fit sizes, Λ_c and the fault probabilities. With a stacking model it then shows the fault plot, a checklist of the tests that decided the verdict and the reflection families, each with its Williamson–Hall fit. Below are what the methods say together, the full method table and the Methods text. Each tab's tooltip says what it shows and, for the method tabs, what the method assumes.
8. **Edit ▸ Copy methods text** (Ctrl+Shift+C) copies a Methods paragraph describing the analysis as run, with the version, DOI and citation.
9. **File ▸ Export results** writes a report, CSV tables, journal-ready figures with their draft legends and data, the methods text and a session file (see [Outputs](#outputs)).

***View ▸ Colour scheme*** changes the window: dark blue (the default), dark grey, dark purple, high contrast, light or cream. Plots stay on white in all of them, as they will be published.

## Indexing

Given one or more phases, each as a CIF or as a cell and space group, Longstone lists the allowed reflections of each in the scan range, with calculated powder intensities (|F|² over the whole cell × multiplicity × Lorentz–polarisation) when a CIF has atoms. It fits one specimen-displacement correction, Δ2θ = p cos θ, from the peaks that have only one line within reach (at least three; outliers are refitted without), and assigns each fitted peak:

| Status | Meaning | Used |
|---|---|---|
| single | one reflection (or reflections at the same d) of one phase, within the tolerance | yes, if of the first phase |
| composite | two or more reflections of one phase within the observed FWHM, which one fitted peak cannot separate; or a reflection of the same phase that no peak was fitted to within 2 × the FWHM, whose tail the peak's breadth includes (at least 10 % of the line's calculated intensity, or any line when the phase has no atoms) | no |
| ambiguous | reflections of more than one phase within the observed FWHM | no |
| unindexed | no reflection within the tolerance; another phase may be present | no |
| excluded range | inside a 2θ range given with `--exclude` | no |

**Guided fitting.** Given a phase, Longstone also fits the lines of the first phase that detection missed, at their calculated positions after the displacement correction. Each is fitted once, on the pattern with every accepted peak subtracted, with its centre held within 0.25 × the expected FWHM of the calculated position. Because the cell fixes the position, there is no search and no look-elsewhere penalty, so a guided line is accepted at 3σ on its fitted area instead of 5σ; every other acceptance test is the one used for detected peaks. A line that fails is reported as not detected, never as a zero breadth. Lines within one FWHM of another line are not tried, because the result would be a composite, nor are lines within three FWHM of a fitted peak, whose tail a single guided fit would share. A guided fit narrower than 0.7 × the expected FWHM is rejected, and each accepted guided line is subtracted before the next is tried. Lines below 0.5 % of the phase's strongest calculated line are not tried; a phase given by a cell alone has no intensities, and every line is tried. `--no-guided` (or `guided=False`) turns it off.

Composite and ambiguous peaks keep every component in the report, the peaks CSV and the session file; they are never given one hkl label. Any line of any phase given counts, whatever its intensity, so leave out a phase that is not in the sample. Phases that share a name are renamed. The methods text names the phases, lists the reflections used by hkl and gives every exclusion with its reason. A phase that cannot be read stops the analysis with the reason, rather than running it unindexed. Without phases or excluded ranges, Longstone behaves as Völva 4.1.3 did, apart from the uncertainties of fitted peaks, corrected in 4.3.2: with the old formula put back, a regression test checks the session record, both CSVs, the methods text and the report of the shipped examples against what 4.1.3 wrote.

### Reflection families in layered structures

The fault analysis is off unless asked for, because the space groups that allow layer stacking also include graphite, MoS₂, MAX phases and NiAs types, for which it may not be wanted. When the first phase's space group allows it, the log says so. `--stacking auto` (or `AnalysisSettings(stacking="auto")`) takes the model from the space group: ABC stacking for R-3m and R3m (P3, O3) and two-layer stacking for P6₃/mmc and P6₃mc (P2, hcp, wurtzite); `--stacking abc` or `two-layer` sets it by hand. Longstone then sorts the first phase's single reflections into families and fits them together. Indices are hexagonal, with c along the stacking direction; a rhombohedral cell is converted.

Any fault that only shifts or turns whole layers sideways leaves every reflection with h − k = 3n sharp, and spreads the others along c* into rods of one breadth, B_rod, to first order the same at every l. A powder line samples the rod radially, so its breadth gains F × B_rod, where F = |l|/(c d*) = cos φ and φ is the angle between d* and c*. The families are:

| Family | Members (P3, Cu, to 100°) | Faults | Used for |
|---|---|---|---|
| 00l | 003, 006, 009 | no | size along c, L_c |
| hk0 | 110 | no | in-plane size, L_ab |
| control (h − k = 3n, l ≠ 0) | 116; 113 and 119 when resolved | no | a test of the fit: they feel cross strain but not faults |
| affected (h − k ≠ 3n) | 012, 104, 015, 107, 018, 202, 024, 205 … | yes | the rod breadth B_rod; in two-layer stacking split by the parity of l |
| l = 1 (ABC only) | 101, 021 | yes, distorted | reported, not fitted |

The used lines are fitted together. Each line's sample breadth (in reciprocal units, β* = β cos θ / λ) is a size term plus, when it is needed, a strain term, plus on affected lines a fault term:

- **Size.** K / ⟨L⟩vol(φ) for one of two crystallite shapes, each described by L_c (along c) and L_ab (in the plane): an ellipsoid of revolution about c, 1/⟨L⟩vol = √((cos φ / L_c)² + (sin φ / L_ab)²), the uniaxial model GSAS-II also uses; or a cylinder (a platelet or rod) of height H = L_c and diameter D = 3π L_ab / 8, with ⟨L⟩vol(φ) from the chord lengths through it (cf. Langford & Louër, 1982). The ellipsoid is the default; the cylinder replaces it only when its Akaike criterion is lower by more than 2 (`SHAPE_DELTA_AIC`), and the report gives the difference.
- **Strain.** An isotropic term S d* (S = 2e, the Williamson–Hall apparent strain), kept only when an F-test gives p < 0.01 and the lines span a factor of 1.5 in d*.
- **Faults.** F B_rod, one per affected family. Faults broaden a line with a Lorentzian, so the term is added to the Lorentzian part of the fault-free profile, treated as a Voigt whose Lorentzian share is the median of the unaffected lines' (the Voigt's Gaussian part is unchanged). Adding it to the total breadth instead would understate it by 10–35 % for partly Gaussian lines.

By default the total sample breadths are fitted: with a realistic size distribution a line lies between Gaussian and Lorentzian, and its Lorentzian part alone overstated sizes by 25–90 % on synthetic and SRM 1979 data. `AnalysisSettings(stacking_breadth="lorentzian")` fits the Lorentzian parts instead. Control lines are left out of the fit so that they can test it, unless no hk0 line is available. When no unaffected line lies more than 45° from c*, L_c and L_ab cannot be told apart and an isotropic ellipsoid is imposed. Uncertainties come from refitting the model to Monte Carlo draws of every line's breadths. The Gaussian parts give a strain for each family; a Williamson–Hall fit is made within a family only when it has at least three lines. The report, a `_families.csv` file, the peaks CSV (family, F and φ), the session file and a fault plot (excess Lorentzian breadth against F; faulting puts the affected lines on a line through the origin) record it all.

### The fault analysis

From the family fit Longstone reports a stacking coherence length, Λ_c = 1/B_rod, which holds whatever the fault model, and converts B_rod into probabilities under each model. With d the interlayer spacing:

- **ABC stacking (P3, O3).** Twins, β = 2d B_rod, and isolated inversions, α = 2d B_rod/1.5 = 4d B_rod/3 (Warren's fcc coefficients; Warren, 1969). Below 0.025 the first-order conversion is used; above 0.05, the calibration curve of the built-in recursion for the lines actually used; between the two they are blended linearly, so that the value does not jump (first order overestimates by about 5 % at 0.05). Above 0.20, or when an upper bound quoted at 2σ would exceed 0.20, no probability is quoted in the headline; the report and session file keep the value, marked out of range. A **shift test** refines a, c and the displacement from the unaffected lines (at least three) and asks whether the affected lines with l ≡ 1 and l ≡ 2 (mod 3) are shifted in opposite directions, in units of each line's breadth, at 2σ. Isolated inversions shift them oppositely by about 0.15 of the fault part of the breadth (l ≡ 1 to higher angle); twins hardly shift them. Measured against the whole observed breadth, which includes size and the instrument, real shifts are a fraction of that, so the test is weak on laboratory data. If the test finds such shifts, isolated inversions are favoured; otherwise both probabilities stand.
- **Two-layer stacking (P2, hcp).** The **parity test**: persistent (growth) faults broaden the l even lines three times as much as the l odd lines; isolated (deformation) faults broaden both alike; strain varies smoothly with l and cannot make alternate lines differ (Warren's hcp result). The two slopes give both probabilities to first order: β = 2d (b_even − b_odd) and α = (4/3) d b_even − β. Odd lines broader than even lines are not explained by either fault and are handed over.

**Verdicts.** With a stacking model the verdict comes from the fault analysis, and no overall Scherrer or mean size is quoted, because those assume one size for every reflection:

| Verdict | When | Level |
|---|---|---|
| Faulted: sizes from unaffected lines; stacking coherence Λ_c | the fault term exceeds 2σ, the χ² tests pass, a control line agrees with the size model, and the probability is in range | info |
| Faulting likely, not separated from strain: probability ≤ Y | as above, but no usable control line, or the controls disagree; Λ_c is a lower bound and the probabilities upper bounds | warning |
| hkl-dependent broadening not explained by faulting | a χ² test fails, or (two-layer) odd lines are broader than even ones | warning |
| Faulting beyond the integral-breadth range: refine the stacking | a probability above 0.20 | warning |
| No faulting resolved | the fault term within 2σ of zero: 4.1's verdict stands, with the family fit added | as 4.1 |
| Faults not assessed | fewer than two unaffected and two affected single lines | info |

Three tests decide how far the result can be trusted:
- **Projection test.** The affected lines follow |l|/(c d*): the χ² of their residuals from the fit has p ≥ 0.01.
- **Unaffected test.** The 00l and hk0 lines follow the size model by the same test. Failing it points to unequal layer spacings, another hkl-dependent broadening, or breadths distorted where lines crowd together at high angle; the verdict lists the three lines with the largest residuals, so that the cause can be judged.
- **Control test.** A control line (h − k = 3n, l ≠ 0) agrees with the fault-free model within 2σ. Only then is faulting separated from an a–c cross strain, which broadens the 01l lines in exactly the angular pattern faults do (Stephens, 1999). A control line counts only if the test could have seen the cross strain that would explain the affected lines: the excess that strain would give it, fitted from the affected lines, must be at least 3.65σ of the line, so that a cross strain would make it "agree" by chance less than 5 % of the time. A weak control line, one whose Lorentzian part 4.1 could not resolve (with Lorentzian-part breadths; total breadths, the default, need no split), and one within two predicted FWHMs of an affected line (on its tail) are left out, and with no usable control line the joint fit below decides, or the verdict is *not separated*. Control lines narrower than the fault-free model predicts mean the model does not describe the sample: *not explained*.
  An agreeing control line can still miss a cross strain that explains only part of the excess, so when faults are resolved the joint fit below is run as well: a cross strain it resolves at 2σ overturns the agreement.
- **Joint fit.** When no control line can decide, the control lines are broadened too, or their agreement is overturned, the family model is refitted with a Lorentzian cross-strain term X s added to every line (X = d*(xy) d*(z)/d*, s ≥ 0), on the family fit's lines and the usable control lines. Because X/F = d*(xy), faults and cross strain separate only when the lines span more than one |hk|, for example the 20l lines beside the 10l lines. If cross strain alone (fault terms held at zero) is rejected at p < 0.0455 by a χ² difference on as many degrees of freedom as there are fault terms (`JOINT_P`), and the fault term is still resolved at 2σ with s free, the result is *Faulted*, with sizes and fault terms from this fit and the cross strain reported. The separation must survive leaving out each control line in turn, so that one line distorted by a neighbour's tail cannot decide it.

**In-plane size.** An in-plane strain broadens lines of one in-plane spacing (one value of h² + hk + k², such as 110, 113 and 116) almost as the in-plane size does, so only a second spacing (300 beside 110) tells them apart. When the unaffected lines that set or test the in-plane size share one spacing, as in a laboratory Cu Kα scan of a P3-type oxide, a caution names them, the headline says the fault values hold only if those lines are broadened by size alone, and *not separated* bounds are given only on that condition. An in-plane strain is then read largely as a smaller L_ab; it also broadens the affected lines, so the shift it gives the fault term depends on which lines are fitted. On explicit-stack P3 patterns (Cu Kα to 100°, total breadths) it lowered the twin probability (VALIDATION.md §7). No in-plane strain term is fitted: with one spacing it cannot be told from size.

Each line's standard deviation in the fit and tests is at least 5 % of its breadth, scaled up for lines whose fitted area is below 50 standard errors. The Monte Carlo spread from the fit's covariance alone understated the scatter of weak lines on synthetic patterns. A line whose Lorentzian part 4.1 could not resolve is given its whole sample breadth as its uncertainty. The fit's uncertainties are the larger of the Monte Carlo spread and the linearised errors, scaled by the Birge ratio.

### Forward models

Longstone ships its own stacking-fault model, a numpy Hendricks–Teller recursion for an infinite crystal (Hendricks & Teller, 1942, in the matrix form of Treacy, Newsam & Deem, 1991). Layers are MO₂ slabs in two orientations. It covers four fault models: in ABC stacking, twins (the orientation persists and reverses with probability p) and isolated inversions (each slab inverted independently with probability p); in two-layer stacking, persistent faults (the alternation skips a flip) and isolated faults (one slab has the wrong orientation). To first order the rod's integral breadth in L, in units of 1/d, is coeff × p/2, with coeff 1 for twins, 1.5 for inversions, 1.5 and 0.5 for persistent faults on l even and l odd, and 1.5 for isolated faults (Warren, 1969). The recursion reproduces these to within about 2 % at p = 0.02 (the test allows 3 %), and its departure from them at larger p gives the calibration curve Longstone uses. It also gives the direction of the peak shifts that the shift test looks for (l ≡ 1 up, l ≡ 2 down, for isolated inversions); the test uses that direction, not the predicted size. A test checks that the h − k = 3n rods carry no intensity between their Bragg points.

If GSAS-II is installed (Toby & Von Dreele, 2013), `longstone.forward.GSASIIDiffax` calls its DIFFaX routines (Treacy et al., 1991) to simulate a full-structure powder pattern for the twin, inversion and persistent models; the first validation runs used it as an independent generator, and the validation grid uses an explicit-stack generator (VALIDATION.md §7). The four-state isolated two-layer model is not offered through GSAS-II: in GSAS-II's DIFFaX it gave the 00l lines a quarter of the intensity the two-state models give, which is not yet understood. Any other package can offer a model by registering a callable under the entry-point group `longstone.forward_models`; `longstone.forward.registry()` lists what is available.

CIFs are read with [gemmi](https://gemmi.readthedocs.io/). Before gemmi sees a file, Longstone repairs the faults that Eir's reading stage found in files from many programs, and records each change: non-ASCII and double-encoded spaces, `data_` followed by a space, repeated block names, unquoted multi-word space-group names, quoted numbers in the atom-site loop, loops of placeholders, several data blocks (the first may hold no atoms), and rhombohedral groups in the reverse setting (converted to obverse). When a file lists symmetry operators, they decide the group, because they fix the setting (rhombohedral or hexagonal axes, origin choice) that a symbol alone may not; a symbol naming a different group is reported. A file that gives only the space-group number is accepted when that number has a single setting, and refused otherwise. Cell parameters left out of a file are filled in only where the crystal system fixes them (b = a for hexagonal axes, for instance), with a note; gemmi itself would silently give such a block a 1 Å cubic cell. A cell within 0.1 % (lengths) and 0.1° (angles) of the space group's symmetry is made exact, with a note (γ = 119.99° becomes 120°); one further off is refused: NIST's own block for SRM 1979 gives γ = 90° for hexagonal ZnO. Monoclinic cells keep the angle of their unique axis, whichever it is. A cell given with a symbol uses the angles to choose rhombohedral or hexagonal axes.

## Outputs

| File | Contents |
|---|---|
| `<name>_report.txt` | headline, findings, method table, per-reflection table, method notes, instrument profile, full log |
| `<name>_peaks.csv` | per reflection: position, FWHM, η, G/L (observed, instrument, sample), breadths, ratio, Scherrer size or bound, flags; when indexed, also phase, status, calculated position and components |
| `<name>_summary.csv` | per method: size ± error or bound, strain ± error or limit, R², n, warnings |
| `<name>_session.json` | complete record: software and library versions, SHA-256 of sample and standard files, all settings, profile parameters, results, log |
| `<name>_methods.txt` | a Methods paragraph describing the analysis as run, with the version, DOI and citation |
| `figures/<name>_*.pdf`, `.png` | pattern, sizes by reflection, comparison, Monshi–Scherrer, Williamson–Hall, Voigt Williamson–Hall, Halder–Wagner, instrument and, with a stacking model, faults: at a journal's column width (below) |
| `figures/<name>_*_data.csv` | the numbers plotted in each figure |
| `figures/<name>_legends.txt` | a draft legend for each figure: what the symbols, error bars and bands are, n, and the results |

Every CSV starts with `#` header lines giving the version, run time, file checksum, instrument profile, wavelength and K.

### Figures for a paper

Exported figures are drawn at the width they will be printed, so 8 pt text is 8 pt on the page. They have no gridlines, titles or boxes of results, which belong in the legend; text in the PDF stays editable; and series differ in symbol or line style as well as colour, so a figure still works in greyscale. Each is saved as a PDF (vector) and a PNG (600 dpi).

*File ▸ Save current figure* saves the plot on show, with the zoom you have set, for the publisher, column width and format (PDF, TIFF, PNG, SVG or EPS) you choose. It saves what is on screen: the pattern keeps its residuals in units of σ, where the exported pattern has the usual difference curve, so the draft legend fits the exported one. *File ▸ Export results* then uses the same publisher. On the command line, use `--journal`, and `--figure-formats` for other formats (`--figure-formats tiff svg`):

| `--journal` | Single column / mm | Full width / mm | Text / pt |
|---|---|---|---|
| `general` (default) | 90 | 180 | 8 |
| `acs` | 82.5 | 177.8 | 7 to 8 |
| `elsevier` | 90 | 190 | 7 to 8 |
| `iucr` | 88.5 | 180 | 8 |
| `nature` | 89 | 180 | 7 |
| `rsc` | 83 | 171 | 7 to 8 |

These follow each publisher's general artwork guide (addresses in `longstone/figures.py`). A journal may differ, so check its own page too. The legends are drafts: read them against your figure before you use them.

The colours are from Fabio Crameri's Scientific colour maps (batlowS for the data, vik for fits), chosen for contrast on white. If you publish a figure, please cite F. Crameri, *Scientific colour maps*, Zenodo, https://doi.org/10.5281/zenodo.1243862, and F. Crameri, G. E. Shephard and P. J. Heron, *Nat. Commun.*, 2020, **11**, 5444.

## Settings

| Setting | Default | Notes |
|---|---|---|
| Radiation | Cu Kα | *From file* for XRDML; *Custom* for other sources |
| Fit Kα₂ | on | Turn off only for monochromatic (Kα₁) data. It must match the calibration; Longstone refuses to report if not |
| Size reported as | L_vol (K = 1) | Sphere diameter (K = 4/3), or a custom K |
| Background half-width | automatic | SNIP clipping width in **degrees**, set from peak widths. Longstone warns if it is smaller than 1.5 × the widest FWHM |
| Detection threshold | 5σ | Net peak area above a local baseline, in standard deviations of the local counting noise. Features narrower than the instrument allows are ignored |
| Minimum fit R² | 0.90 | Fit quality needed to accept a peak. A weak peak with lower R² is still accepted if its residuals are within counting noise (χ²ν ≤ 1.5). Every accepted peak also needs a fitted area of at least 5σ and a width of at least 0.7 × the instrument FWHM |
| Resolution limit | 1.2 | β_obs/β_inst below this flags a reflection as near the resolution limit. If most reflections are, only a lower bound is reported |

## Thresholds and where they come from

Every default in `longstone/constants.py` is marked there as sourced, with its reference, or unsourced, with what it was set on. This table matches it. Thresholds still written into the code are listed, marked the same way, in [docs/THRESHOLDS.md](docs/THRESHOLDS.md).

| Constant | Value | What it decides | Source |
|---|---|---|---|
| `DEFAULT_MIN_R2` | 0.90 | Minimum R² to accept a sample peak | Unsourced: 0.8 in volva-xrd, 0.65 in 4.0, 0.90 from 4.1; no measurement recorded |
| `DEFAULT_STD_MIN_R2` | 0.95 | Minimum R² to accept a standard peak | Unsourced: stricter than for samples because standard peaks are strong (4.0 used 0.7) |
| `DEFAULT_PROMINENCE_SIGMA` | 5σ | Detection: net area above a local baseline over the local counting noise | Unsourced: 4.0's 5σ height test, redefined in 4.1.2; on four real patterns 3σ and 5σ selected the same peaks |
| `MIN_AMPLITUDE_SIGNIFICANCE` | 3 | A fitted peak with area below 3 standard errors is spurious and removed from its group | Unsourced (4.1.2) |
| `MIN_AREA_SIGNIFICANCE_ACCEPT` | 5 | An accepted peak needs a fitted area of at least 5 standard errors | Unsourced: equal to the detection default |
| `MIN_FWHM_FRACTION_OF_INSTRUMENT` | 0.7 | A sample peak narrower than 0.7 × the instrument FWHM is noise or a spike | Unsourced: the physical limit is 1; no measurement recorded for the margin |
| `MAX_CHI2_RED_WEAK` | 1.5 | A fit with χ²ν at or below this is adequate even if R² is low | Unsourced: residuals within counting noise give χ²ν ≈ 1 |
| `DEFAULT_MIN_REL_HEIGHT` | 0.01 | Detection floor, as a fraction of the strongest peak; the 5σ test does the real work | Unsourced: 4.0 detected at 0.05; no measurement recorded for 0.01 |
| `DEFAULT_RESOLUTION_RATIO` | 1.2 | β_obs/β_inst below this: near the resolution limit. It sets the largest measurable size, and if more than half the reflections are near the limit or unresolved, only a 2σ lower bound is reported | Unsourced: introduced in 3.1 (November 2025) as "sample width < 20 % of instrumental" |
| `DEFAULT_MC_SAMPLES` | 2000 | Monte Carlo draws for the uncertainties | Unsourced: no convergence study recorded |
| `MIN_PEAKS_LINEAR`, `MIN_PEAKS_MONSHI` | 3 | Fewest reflections for the linear methods | Unsourced: the fewest that leave one degree of freedom for a straight line |
| `BG_MIN_HALF_WIDTH`, `BG_MAX_HALF_WIDTH`, `BG_WIDTH_FACTOR` | 0.8°, 6.0°, 2.5 | SNIP half-width: 2.5 × the 75th-percentile FWHM, within 0.8–6.0° | SNIP is sourced (Ryan *et al.* 1988); the limits and factor are unsourced (4.1.0) |
| `INST_REL_UNC_FLOOR` | 0.03 | 3 % of the instrument G and L widths, added in quadrature to the calibration uncertainty | Unsourced |
| `ETA_BOUND_UNC` | 0.15 | Uncertainty given to a standard peak's η at 0 or 1, so it is down-weighted in the η trend | Unsourced (4.1.1) |
| `INDEX_TOL_SIGMA`, `INDEX_TOL_FWHM` | 3σ, 0.25 × FWHM | A peak is assigned to a reflection within 3 s.u. of its fitted centre or 0.25 × its FWHM, whichever is larger | Unsourced: 3σ is a statistical convention; 0.25 × FWHM is judgement |
| `INDEX_TOL_MAX_FWHM` | 0.5 | The assignment tolerance never exceeds half the FWHM, however large the centre's s.u. | Unsourced |
| `GUIDED_AREA_SIGMA` | 3σ | A line fitted at its calculated position is accepted at this area significance (5σ for detected peaks) | Unsourced: the usual detection convention; the lower bar is allowed because the cell fixes the position |
| `GUIDED_MIN_INTENSITY` | 0.5 % | Lines weaker than this, relative to the phase's strongest calculated line, are not tried | Unsourced: judgement, to avoid fitting hundreds of weak lines on background |
| `GUIDED_CLEARANCE_FWHM`, `GUIDED_MIN_WIDTH` | 3, 0.7 | No guided fit within 3 FWHM of a fitted peak; a guided fit narrower than 0.7 × the expected FWHM is rejected | Unsourced: judgement, after the 4.2 review found a guided line fitted into a neighbour's tail |
| `GUIDED_CENTRE_FWHM` | 0.25 | A guided fit holds its centre within 0.25 × the expected FWHM of the calculated position | Unsourced: judgement, the same as `INDEX_TOL_FWHM` |
| `MIN_FAULT_UNAFFECTED`, `MIN_FAULT_AFFECTED` | 2, 2 | Fewest unaffected and affected single lines for a fault assessment | Unsourced: the fewest that leave one degree of freedom for the three-parameter fit |
| `FAULT_MIN_L` | 2 | In ABC stacking, affected lines with l = 1 are reported but not fitted | Provisional: the forward-model check in the 4.2 design, to be replaced by the validation |
| `FAULT_COEFF_TWIN`, `FAULT_COEFF_INVERSION` | 1, 1.5 | Rod breadth to probability in ABC stacking | Sourced: Warren (1969) for the fcc analogues; derived for MO₂ slabs; provisional until the validation |
| `FAULT_COEFF_PERSISTENT_EVEN`, `_ODD`, `FAULT_COEFF_ISOLATED` | 1.5, 0.5, 1.5 | The same for two-layer stacking | Sourced: Warren (1969), hcp; provisional |
| `FAULT_FIRST_ORDER_MAX` | 0.05 | First order below half this, the calibration curve above it, blended between | Provisional: forward-model check, first-order bias about 5 % at 0.05 |
| `FAULT_MAX` | 0.20 | Above this no probability is reported | Provisional: forward-model check, fits scatter by ±15 % |
| `FAULT_SIGNIFICANCE` | 2σ | The fault term is resolved | Unsourced: statistical convention, as 4.1's 2σ rule |
| `PROJECTION_TEST_P` | 0.01 | The affected lines follow \|l\|/(c d*), and the unaffected lines the size model | Unsourced: the level of 4.1's anisotropy test |
| `CONTROL_AGREEMENT` | 2σ | A control line agrees with the size model | Unsourced: statistical convention |
| `CONTROL_POWER_SIGMA` | 3.65σ | A control line counts only if the cross strain that would explain the affected lines would show in it by this much, so that the test has 95 % power at the 2σ agreement level | Statistical convention: Φ(2 − 3.65) < 0.05; raised from 2σ after the SRM 1979 validation |
| `JOINT_DXY_SPREAD` | 30 % | The joint fault and cross-strain fit is tried only when the lines' in-plane d* spread by this much | Unsourced: with one \|hk\| the two terms are exactly proportional |
| `FAULT_DETECTION_DB_ABC` | 0.012 | In ABC stacking, a fault term with d B_rod below this (twin probability 0.024) is reported as no faulting unless the control lines agree with the fault-free model | Provisional: the 95th percentile on 27 unfaulted validation-grid patterns was 0.0114 (VALIDATION.md §7) |
| `JOINT_P` | 0.0455 | Cross strain alone is rejected when the χ² difference has p below this | Sourced: the two-sided 2σ level used throughout (`FAULT_SIGNIFICANCE`) |
| `SHAPE_DELTA_AIC` | 2 | The cylinder replaces the ellipsoid only when its Akaike criterion is lower by more than this | Sourced: Burnham & Anderson (2002): models within 2 of the best have substantial support |
| `CELL_LENGTH_TOL`, `CELL_ANGLE_TOL` | 0.1 %, 0.1° | A CIF cell this close to its space group's symmetry is made exact; further off, it is refused | Unsourced: well beyond rounding, far below a wrong crystal system |
| `MERGE_FRACTION` | 0.5 | A caution beside the verdict when at least half the affected lines would be wider than the gap to their nearest line | Unsourced: judgement (the design note's *affected lines merge*) |
| `FAMILY_STRAIN_P`, `FAMILY_STRAIN_DSTAR_SPAN` | 0.01, 1.5 | The family fit keeps an isotropic strain term when an F-test gives p below 0.01 and the lines span a factor of 1.5 in d* | Unsourced: a conventional level; below that span the strain and size terms are nearly collinear |
| `CONTROL_CLEARANCE` | 2 FWHM | A control line this close to an affected line is left out | Unsourced: judgement, from synthetic P3 patterns at B_rod = 0.06 nm⁻¹ |
| `SHIFT_MIN_UNAFFECTED` | 3 | Fewest unaffected lines for the shift test | Unsourced |
| `SHIFT_TEST_SIGMA`, `PARITY_TEST_SIGMA` | 2σ | Opposite shifts, and different parity slopes, are significant | Unsourced: statistical convention |
| `LINE_SIGMA_FLOOR`, `LINE_SIGMA_SNR_REF` | 5 %, 50 | Least standard deviation of a line's Lorentzian breadth, and the area significance below which it is scaled up | Unsourced: set on 16 synthetic P3 patterns, where the fit's own spread gave χ² tests that failed unfaulted patterns |
| `SIGNIFICANCE_SIGMA` | 2σ | A breadth component, a slope or intercept, or a strain is significant; unresolved values are quoted as 2σ limits | Unsourced: statistical convention (moved from the code in 4.2, value unchanged) |
| `SINGLE_LINE_STRAIN_CV` | 50 % | Single-line strain is significant only if the per-reflection strains agree | Unsourced (moved in 4.2) |
| `MONSHI_SLOPE_T` | 2 | The Monshi slope differs from 1 | Unsourced: statistical convention (moved in 4.2) |
| `MATERIAL_STRAIN_FRACTION` | 15 % | A significant strain is material only if 4e tan θ is this share of the breadth at the three highest-angle reflections | Unsourced (moved in 4.2) |
| `STRAIN_EVIDENCE_NONE`, `STRAIN_EVIDENCE_RESOLVED` | 25 %, 50 % | Share of strain tests that make strain not resolved, or resolved | Unsourced (moved in 4.2) |
| `SCHERRER_TREND_R`, `SCHERRER_TREND_P` | −0.5, 0.05 | Scherrer sizes falling with angle count as evidence of strain | Unsourced (moved in 4.2) |
| `ANISOTROPY_CV_PCT`, `ANISOTROPY_P` | 20 %, 0.01 | The sample is reported as anisotropic | Unsourced (4.1.0; moved in 4.2) |
| `ETA_BOUND_LOW`, `ETA_BOUND_HIGH`, `ETA_SIGMA_MAX`, `ETA_FREE_FRACTION` | 0.005, 0.995, 0.25, 50 % | Whether the Gaussian/Lorentzian split is determined | Unsourced (4.1.2; moved in 4.2) |
| `LORENTZ_FRACTION_HIGH`, `LORENTZ_FRACTION_LOW` | 0.75, 0.35 | Profiles described as mostly Lorentzian or mostly Gaussian | Unsourced (moved in 4.2) |
| `LINEARITY_SCATTER_MAX`, `METHODS_AGREE_SPREAD` | 15 %, 15 % | A linear method is not linear enough; the methods agree | Unsourced (moved in 4.2) |
| `SIZE_RANGE_WARNING`, `ANGULAR_SPAN_MIN` | 0.5, 0.25 | Measurable-range and angular-range warnings | Unsourced (moved in 4.2) |
| `WAVELENGTH_MATCH_REL`, `BG_HALF_WIDTH_WARN` | 2 × 10⁻⁴, 1.5 | Profile and sample at different wavelengths (no values reported); background half-width warning | Unsourced (moved in 4.2) |
| `UNRESOLVED_FWHM` | 1.0 | Reflections within 1.0 × the observed FWHM of a peak's centre, and nearer it than any other fitted peak, are its components: two or more make it composite or ambiguous | Unsourced: a Rayleigh-like convention, to be tested in the 4.2 validation |
| `BLEND_FWHM`, `BLEND_MIN_INTENSITY` | 2.0, 10 % | A reflection of the same phase that no peak was fitted to, within 2 × the FWHM and at least 10 % of the line's calculated intensity, makes the peak composite | Unsourced: judgement, from the SRM 1979 15 nm data (315 and 322, 0.13° apart, fitted as one line) |
| `WINDOW_CLEAR_FWHM`, `WINDOW_MERGE_CORE_FWHM` | 3, 1 | Peaks whose core (centre ± 1 FWHM) lies inside another peak's fitting window are fitted together; a window otherwise stops 3 FWHM short of a neighbour | Unsourced: judgement, from the SRM 1979 60 nm data (112 and 201, 0.26° apart and 0.018° wide, each fell inside the other's 0.3° window) |
| `MIN_DISPLACEMENT_LINES` | 3 | Fewest peaks for the specimen-displacement correction | Unsourced |
| `DISPLACEMENT_SEARCH_DEG` | 0.2° | For that fit, a peak is paired with a line only if it is the only line within 0.2° (or the composite window, if wider) | Unsourced: the low-angle shift of a specimen about 0.4 mm off a 240 mm focusing circle |
| `DISPLACEMENT_OUTLIER_SIGMA` | 3 | Lines further than 3 × the robust scatter from the first fit are left out of the refit | Unsourced: statistical convention |

The reference values in the same file are sourced: X-ray wavelengths from *International Tables for Crystallography* Vol. C, Table 4.2.2.1 (the Kα₂/Kα₁ intensity ratio of 0.5 is the usual approximation, not a value from the table); L_vol with K = 1 from Stokes and Wilson (1942) and the sphere conversion from Langford and Wilson (1978); the LaB₆ lattice parameter from the SRM 660c certificate. The silicon lattice parameter is nominal; it is used only for the position check.

## Tests

`python -m pytest` runs 200 tests, in a minute or two on a laptop (one needs GSAS-II with its DIFFaX binary and is skipped without it):

- **Profile mathematics:** FWHM = 2σ for lmfit's pseudo-Voigt; TCH round trip; Voigt integral breadth against numerical integration; split pseudo-Voigt area and FWHM.
- **File formats:** headers, comma decimals, delimiters, XRDML with wavelength, repeat and adjoining scans, and beam attenuation.
- **Method algebra:** exact recovery from noise-free breadths; SSP ≡ Halder–Wagner.
- **End-to-end recovery** from synthetic patterns (true Voigt convolution, Kα doublet, Poisson noise).
- **Indexing:** each CIF repair on a file with that fault; reflection conditions, multiplicities and calculated intensities (CeO₂; Si, where 222 is a structural zero; corundum on rhombohedral and hexagonal axes, which must agree); origin choice 2; single, composite, ambiguous, unindexed and excluded peaks; the displacement fit, including a displacement larger than a sharp peak; phases with one name; an unreadable phase; a regression test that an analysis without a cell gives exactly what 4.1.3 wrote, and that a cell for CeO₂ changes only the labels.
- **Families:** classification for ABC and two-layer stacking; F and φ; rhombohedral cells converted; a synthetic P3 pattern built on the family model (L_c = 20 nm, L_ab = 40 nm) gives back the sizes, with B_rod within 2σ of zero when unfaulted and within 15 % of 0.02 nm⁻¹ when faulted; the report, families CSV, peaks columns and fault plot.
- **Verdicts:** no faulting keeps 4.1's verdict and adds the family fit; faulting at 0.02 nm⁻¹ gives *Faulted* with Λ_c and both probabilities, and the methods text; with the control lines taken out the verdict is *not separated*, with bounds; a spread of layer spacings is *not explained*.
- **Fault analysis:** unfaulted synthetic P3 is not called faulted and passes every test; at B_rod = 0.02 nm⁻¹ Λ_c is within 15 % of 50 nm and the twin probability within 15 % of 2d B_rod, with the inversion probability two-thirds of it; at 0.06 the calibration replaces first order and gives less; lines shifted oppositely by class are found by the shift test; for P2 the parity test finds persistent faults (0.03) and none when the faults are isolated; too few lines are not assessed.
- **Forward models:** the h − k = 3n rods carry no intensity off Bragg in all four models; Warren's first-order breadths at p = 0.02; the first-order bias at 0.05 and 0.10; inversions shift the l ≡ 1 and l ≡ 2 lines oppositely and twins hardly at all; the calibration inverts to its input; the registry takes an entry point; the GSAS-II Layers input follows the same fault models (and, where GSAS-II is installed, gives a pattern).
- **Guided fitting:** a CeO₂ line too weak for detection is found at its calculated position and used; a line left out of the pattern is reported as not detected; lines within one FWHM of another line are not tried; the methods text and session file record each attempt.
- **Command line:** calibration and analysis of the examples, with output encoded as UTF-8 and as cp1252 (what Windows gives a pipe or a file).
- **Release:** every copy of the version string agrees.

`tests/gui_smoke.py` drives the application without a display (`QT_QPA_PLATFORM=offscreen`): it loads the example profile and pattern, runs an analysis, deselects a peak and re-runs, switches theme, checks that the phases window refuses a wrong cell visibly, and runs a stacking-fault analysis through to the results dashboard. Continuous integration runs both on Linux and Windows for every pull request, and on macOS weekly.

The synthetic sweep made for 4.1 gave these results (the tests themselves check looser tolerances):

| Case | Result |
|---|---|
| Strain-free, 10–120 nm | Scherrer L_vol within −0.4 % to +2.1 % |
| e = 0.05–0.15 %, 30–120 nm | size within −9 % to 0 %; strain within −10 % to +2 % (Voigt Williamson–Hall) |
| Strain-free, 340–475 nm (near the resolution limit) | within −2 % to +1 %, with a calibration systematic of ± 30–70 nm and a measurable-range warning |
| ≥ about 600 nm on this synthetic instrument | reported only as a 2σ lower bound |
| Step size 0.01° / 0.02° / 0.03° (5 nm crystallites) | results agree within 6 % |
| 1–5 µm crystallites | reported as "> X nm" (always below the true size), never as a number |
| Other checks | anisotropy detected when real, not flagged for noisy data; missing profile flagged; wrong wavelength caught by the LaB₆ position check; Kα₂ or radiation mismatch blocks the result; single-reflection and odd-setting edge cases; identical input gives identical output |

Two caveats apply. The synthetic data use the same Voigt model that Longstone assumes, so validation on real standards ([VALIDATION.md](VALIDATION.md)) is still needed. Small strain in very small crystallites (10 nm, e ≤ 0.15 %) is often not resolved; that is the detection limit of integral-breadth methods, and Longstone reports it as mixed or unresolved rather than guessing.

## Known limitations

- Validated against one certified size standard so far (SRM 1979, synchrotron data; see the status note above). The run-specific 11-BM instrument profile is not public, so the 60 nm area-weighted column lengths, which depend most on it, came out 15 % low with a nominal profile. Validate on your own instrument.
- Integral-breadth methods cannot separate a size distribution from crystallite shape. For that, use whole-powder-pattern modelling (*e.g.* WPPM, or TOPAS or GSAS-II with microstructure models). Heavy-tailed, super-Lorentzian peaks from a broad size distribution are detected and reported, but not modelled.
- Stacking faults are treated only for layered structures with a stacking model (ABC and two-layer stacking; see [The fault analysis](#the-fault-analysis)), only to first order and with a calibration up to a fault probability of 0.20, and only when the lines that separate faulting from strain can be measured. Otherwise Longstone says so and recommends a full fault refinement (FAULTS or TOPAS). Faults in structures with more than one stacking direction, such as fcc metals, are not treated.
- A spread of crystallite shapes broadens lines between 00l and hk0 more than any single-shape size model predicts, and that excess goes into the fault term. On synthetic disc-shaped powders (thickness and diameter lognormal, log-SD 0.4) it gave ABC twin probabilities about 0.01 too high, more for small crystallites; Longstone does not subtract it, and in ABC stacking it reports no faulting below d B_rod = 0.012 unless the control lines agree with the model (VALIDATION.md §7). The choice between the ellipsoid and the cylinder is not carried into the uncertainties.
- Strain is isotropic in all the linear methods. Anisotropic strain shows up as scatter and is reported as such, not modelled.
- Asymmetry is fitted (split pseudo-Voigts), but reflections below about 20° 2θ, where axial divergence is strongest, deserve extra scrutiny.
- Binary formats (.raw, .brml) are not read. Export the scan as .xy, .xrdml or a powder CIF.

Each is, or will be, an open issue.

## Versions

The current version is **1.0.0**. Numbers start again with the new name: Völva 4.3.2 was followed by Longstone 1.0.0, so any version of 4.3.2 or below named in this repository, from 4.0 up, is Völva's. A version has three parts:

- **the last** goes up for corrections (1.0.1);
- **the middle** goes up for something new, or when results can change without an error being corrected (1.1.0);
- **the first** goes up only when code or files that worked before stop working (2.0.0).

The changelog says whether results change, whichever number goes up. [CHANGELOG.md](CHANGELOG.md) describes each change from 4.1.0, the rebuild of the 4.0 notebook as a package. The history in this repository before the first public release was rebuilt from dated copies of earlier versions, from the 1.1 desktop app of August 2025; [docs/HISTORY.md](docs/HISTORY.md) explains how, and what is missing.

## Citing Longstone

Please cite the version you used (`longstone-cli --version`). Each tagged release is archived on Zenodo with its own DOI; the last as Völva, 4.3.2, is [10.5281/zenodo.25530481](https://doi.org/10.5281/zenodo.25530481). Cite a version by the name it had, so 4.3.2 and earlier as Völva. To cite Longstone without a version, use the DOI for all versions, [10.5281/zenodo.24293731](https://doi.org/10.5281/zenodo.24293731), which always resolves to the latest. [CITATION.cff](CITATION.cff) lists every release's DOI in machine-readable form, and GitHub's "Cite this repository" button reads it.

## Contributing

Questions, bug reports and patterns Longstone gets wrong are welcome as GitHub issues. [CONTRIBUTING.md](CONTRIBUTING.md) says what to include, and how to change the code.

## Why Longstone

![A stone track runs west along the top of Longstone Edge, past a wire fence and rough grass, with heather on the ridge and the valley to the left](docs/images/longstone.jpg)

*Looking west along Longstone Edge, on the track that follows High Rake. Photo: ["Track on Longstone Edge"](https://commons.wikimedia.org/wiki/File:Track_on_Longstone_Edge_-_geograph.org.uk_-_2565172.jpg) by Jonathan Clitheroe, [CC BY-SA 2.0](https://creativecommons.org/licenses/by-sa/2.0/), resized. The photo keeps that licence; it is not covered by Longstone's MIT licence.*

Longstone Edge is a limestone ridge just north of Great Longstone, in the view from Curbar and Froggatt Edges. It was worked for fluorspar, the mineral fluorite, until 2010 (Hunter & Shaw, 2011). A tool that measures how small crystals are, named after a long ridge mined for them, seemed about right.

## Paid help

Longstone is free and open source. For paid help with diffraction data, its author also consults independently as [Norn Scientific](https://nornscientific.com).

## References

- Burnham & Anderson (2002) *Model Selection and Multimodel Inference*, 2nd edn. New York: Springer.
- Caglioti, Paoletti & Ricci (1958) *Nucl. Instrum.* 3, 223.
- Cline *et al.* (2020) *J. Res. NIST* 125, 125020 (SRM 1979).
- Crameri (2018) Scientific colour maps, Zenodo, doi:10.5281/zenodo.1243862; Crameri (2018) *Geosci. Model Dev.* 11, 2541; Crameri, Shephard & Heron (2020) *Nat. Commun.* 11, 5444.
- de Keijser, Langford, Mittemeijer & Vogels (1982) *J. Appl. Cryst.* 15, 308.
- Halder & Wagner (1966) *Acta Cryst.* 20, 312.
- Hendricks & Teller (1942) *J. Chem. Phys.* 10, 147.
- Hunter & Shaw (2011) *Mercian Geol.* 17, 229.
- Langford (1978) *J. Appl. Cryst.* 11, 10 (Voigt integral breadths).
- Langford (1992) *NIST Spec. Publ.* 846, 110.
- Langford & Louër (1982) *J. Appl. Cryst.* 15, 20 (doi:10.1107/S0021889882011297).
- Langford & Wilson (1978) *J. Appl. Cryst.* 11, 102.
- Monshi, Foroughi & Monshi (2012) *World J. Nano Sci. Eng.* 2, 154.
- Pal (2025) *J. Alloys Compd.* 1048, 185324.
- Ryan *et al.* (1988) *Nucl. Instrum. Methods B* 34, 396 (SNIP).
- Stokes & Wilson (1942) *Proc. Camb. Phil. Soc.* 38, 313.
- Stephens (1999) *J. Appl. Cryst.* 32, 281.
- Thompson, Cox & Hastings (1987) *J. Appl. Cryst.* 20, 79.
- Toby & Von Dreele (2013) *J. Appl. Cryst.* 46, 544 (GSAS-II).
- Treacy, Newsam & Deem (1991) *Proc. R. Soc. Lond. A* 433, 499 (DIFFaX).
- Warren (1969) *X-ray Diffraction*. Reading, MA: Addison-Wesley.
- Williamson & Hall (1953) *Acta Metall.* 1, 22.
- NIST SRM 660c (LaB₆) and SRM 1979 (ZnO) certificates.

## Licence

MIT, © Nik Reeves-McLaren, University of Sheffield. See [LICENSE](LICENSE).
