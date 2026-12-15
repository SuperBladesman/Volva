# Thresholds in the code

The acceptance defaults that users can change are in `volva/constants.py`, each marked as sourced or unsourced, and tabulated in the README. The thresholds below are still written into the code where they are used. None of them can be changed without editing the code, and none has a source beyond the statistical conventions noted. Each is marked the same way.

This list was taken from 4.1.2. In 4.2 (#4) the thresholds that decide results, the significance levels and the interpretation's tests, moved into `constants.py` with their values unchanged; a regression test confirms that 4.1.3's results are reproduced. They are marked **moved** below with the name of their constant. The rest are fitting and calibration mechanics (bounds, merge distances, outlier rules); they stay in the code, and each is still listed here.

## Detection and fitting

| Value | Where | What it decides | Source |
|---|---|---|---|
| 0.5 × the minimum width | `peaks.py`, `detect_peaks` | A detected feature narrower than half the minimum fitted width (below) is ignored before fitting | Unsourced (4.1.2) |
| 0.7 × instrument FWHM, never below 1.5 scan steps | `pipeline.py`, `run_analysis` | The narrowest a fitted sample peak may be; 1.5 steps alone for standards and without a profile | 0.7 is `MIN_FWHM_FRACTION_OF_INSTRUMENT`; 1.5 steps unsourced |
| 0.5 × the larger FWHM | `peaks.py`, `_merge_split` | Two maxima closer than this are one peak with a noisy top | Unsourced (4.1.2) |
| 0.35 × the Kα₁–Kα₂ separation (at least 2 steps), and 0.85 × the height | `peaks.py`, `_drop_ka2` | A weaker detection at the Kα₂ position of a peak is that peak's Kα₂ line, not a reflection | Unsourced (4.1.0, audit item M1) |
| η ≤ 0.005 or ≥ 0.995 | `peaks.py`, `_fit_once`; also `instrument.py` and `diagnostics.py` | η is at a bound, and so not determined | Unsourced |
| Width within 1 % of a fitting bound | `peaks.py`, `_fit_once` | The fit is rejected (`width_at_bound`) | Unsourced |
| Fitting bounds: centre within ±(0.6 × the estimated FWHM + 2 steps); σ up to 6 × the estimated FWHM (at least 5 steps); skew within ±0.7 | `peaks.py`, `_fit_once` | Where a fit may go; a width that ends on its bound is rejected, as above | Unsourced |
| Another peak within 1.5 × FWHM | `peaks.py`, `_fit_once` | The peak is flagged as overlapped | Unsourced |
| 0.05 | `peaks.py`, `_fit_once`; `correction.py`, `correct_peaks` | The uncertainty given to η when it is fixed at a bound | Unsourced |
| 5 % of the FWHM and 0.08 in η | `correction.py`, `correct_peaks` | The fit uncertainties assumed when a fit returns no covariance (flagged `assumed_fit_uncertainty`) | Unsourced |
| 0.25 × the smaller FWHM | `peaks.py`, `fit_all` | Two fits closer than this are one peak detected twice | Unsourced |
| 1.4826 × the median absolute deviation | `background.py`, `local_noise`; `instrument.py`, `calibrate_from_standard` | Converts a median absolute deviation into a standard deviation | Sourced: the consistency constant for normally distributed data (Rousseeuw & Croux, *J. Am. Stat. Assoc.* 88, 1273, 1993) |

## Instrument calibration

| Value | Where | What it decides | Source |
|---|---|---|---|
| 4 × the scaled median absolute deviation, up to three rounds | `instrument.py`, `calibrate_from_standard` | A standard peak this far from the Caglioti curve is left out of the profile | Unsourced |
| Detection at 10σ and at 0.005 of the strongest peak | `instrument.py`, `calibrate_from_standard` | Standard peaks are detected more strictly than sample peaks (5σ and 0.01, the defaults in `constants.py`) | Unsourced |
| Overlapped standard peaks | `instrument.py`, `calibrate_from_standard` | A standard peak flagged as overlapped is left out of the profile | Unsourced |
| Slope > 2 standard errors | `instrument.py`, `calibrate_from_standard` | A linear trend in η is kept; otherwise η is constant | Unsourced (statistical convention, about 95 %) |
| 0.02 | `instrument.py`, `calibrate_from_standard` | The smallest uncertainty allowed for the η of a standard peak | Unsourced |
| FWHM scatter > 10 % of the median width; median FWHM < 3 steps; η scatter > 0.08, or two or more peaks at a bound | `instrument.py`, `calibrate_from_standard` | Calibration warnings. The advice given, a step of at most FWHM/5, is also unsourced | Unsourced |
| Peaks within 0.3° of a reflection; at least 60 % matched; mean offset < 0.1° | `instrument.py`, `_position_check` | Whether the standard, the wavelength and the zero error are consistent | Unsourced |

## Instrumental correction

| Value | Where | What it decides | Source |
|---|---|---|---|
| Excess over the instrument > 2σ (fit and calibration combined) | `correction.py`, `correct_peaks` **moved**: `SIGNIFICANCE_SIGMA` | A Gaussian or Lorentzian sample component is assigned; otherwise the whole excess breadth goes to the other component | Unsourced (statistical convention) |
| Sample breadth < 2σ | `correction.py`, `correct_peaks` **moved**: `SIGNIFICANCE_SIGMA` | The reflection is resolution-limited: it gives only a lower bound on size (from β + 2σ) and is left out of means | Unsourced (statistical convention) |

## Methods

| Value | Where | What it decides | Source |
|---|---|---|---|
| Component breadth > 2σ | `methods.py`, `single_line` **moved**: `SIGNIFICANCE_SIGMA` | A reflection's Lorentzian part gives a size, or its Gaussian part a strain | Unsourced (statistical convention) |
| Most reflections strained, mean > 2 standard errors, and CV < 50 % | `methods.py`, `single_line` **moved**: `SIGNIFICANCE_SIGMA, SINGLE_LINE_STRAIN_CV` | Single-line strain is significant | Unsourced |
| \|t\| > 2 for slope − 1 | `methods.py`, `monshi` **moved**: `MONSHI_SLOPE_T` | The Monshi slope differs from 1, so broadening is not size-only and the Monshi size is not used | Unsourced (statistical convention) |
| \|slope\| ≤ 2σ | `methods.py`, `_strain_from_slope` **moved**: `SIGNIFICANCE_SIGMA` | A linear-method strain is not significant and is reported as an upper limit (slope + 2σ) | Unsourced (statistical convention) |
| Intercept > 2σ (Williamson–Hall, Voigt Williamson–Hall), slope > 2σ (Halder–Wagner) | `methods.py`, `_size_from_intercept`, `halder_wagner` **moved**: `SIGNIFICANCE_SIGMA` | A size is given; otherwise only a lower bound | Unsourced (statistical convention) |
| Intercept > 2σ (Halder–Wagner) | `methods.py`, `halder_wagner` **moved**: `SIGNIFICANCE_SIGMA` | Halder–Wagner strain is significant; otherwise an upper limit | Unsourced (statistical convention) |

## Interpretation

| Value | Where | What it decides | Source |
|---|---|---|---|
| 4e tan θ ≥ 15 % of the sample breadth, over the three highest-angle reflections | `diagnostics.py`, `_interpret` **moved**: `MATERIAL_STRAIN_FRACTION` | A significant strain is also material; otherwise it is treated as negligible | Unsourced |
| Material strain in none, or at most 25 %, of the tests: not resolved; in more than 50 %: resolved; otherwise inconsistent | `diagnostics.py`, `_interpret` **moved**: `STRAIN_EVIDENCE_NONE, STRAIN_EVIDENCE_RESOLVED` | Whether the headline is Scherrer or a size–strain method | Unsourced |
| More than half the reflections near the resolution limit or unresolved | `diagnostics.py`, `_interpret` | The headline is a 2σ lower bound and no mean is reported | Unsourced |
| Strain > 2 × (statistical ⊕ calibration uncertainty) | `pipeline.py`, `_systematic` **moved**: `SIGNIFICANCE_SIGMA` | A strain survives the calibration systematic; otherwise it is an upper limit | Unsourced (statistical convention) |
| 200 Monte Carlo draws | `pipeline.py`, `_systematic` **moved**: `SYSTEMATIC_MC_SAMPLES` | The re-runs with the instrument profile shifted by ±1σ use 200 draws, not `DEFAULT_MC_SAMPLES` | Unsourced |
| r < −0.5 and p < 0.05 | `diagnostics.py`, `_interpret` **moved**: `SCHERRER_TREND_R, SCHERRER_TREND_P` | Scherrer sizes fall with angle, which counts as evidence of strain | Unsourced |
| CV > 20 % and χ² p < 0.01 over at least three reflections; with four or more, it must survive removal of the most deviant one | `diagnostics.py`, `_interpret` **moved**: `ANISOTROPY_CV_PCT, ANISOTROPY_P` | The sample is reported as anisotropic | Unsourced (4.1.0; the single-reflection check 4.1.1) |
| Fewer than two reflections, or fewer than half of them, with η free and σ(η) < 0.25 | `diagnostics.py`, `_interpret` **moved**: `ETA_BOUND_LOW, ETA_BOUND_HIGH, ETA_SIGMA_MAX, ETA_FREE_FRACTION` | The Gaussian/Lorentzian split is not determined, so single-line Voigt and Voigt Williamson–Hall are not used | Unsourced (4.1.2) |
| Mean Lorentzian fraction > 0.75, or < 0.35 | `diagnostics.py`, `_interpret` **moved**: `LORENTZ_FRACTION_HIGH, LORENTZ_FRACTION_LOW` | The profile is described as mostly Lorentzian (size) or mostly Gaussian (strain) | Unsourced |
| Scatter > 15 % about the line, with at least four points | `diagnostics.py`, `_interpret` **moved**: `LINEARITY_SCATTER_MAX` | Williamson–Hall or Halder–Wagner is not linear enough for the isotropic model | Unsourced |
| Spread < 15 % of the median, with at least three methods | `diagnostics.py`, `_interpret` **moved**: `METHODS_AGREE_SPREAD` | The methods are said to agree | Unsourced |
| Scherrer size > 0.5 × the largest resolvable size | `diagnostics.py`, `_interpret` **moved**: `SIZE_RANGE_WARNING` | Measurable-range warning | Unsourced |
| sin θ spans < 0.25 | `diagnostics.py`, `_interpret` **moved**: `ANGULAR_SPAN_MIN` | Angular-range warning for the linear methods | Unsourced |
| Relative difference in λ(Kα₁) > 2 × 10⁻⁴ | `pipeline.py`, `_compatibility` **moved**: `WAVELENGTH_MATCH_REL` | The profile and the sample were measured at different wavelengths; no values are reported | Unsourced |
| SNIP half-width < 1.5 × the widest FWHM | `pipeline.py`, `run_analysis` **moved**: `BG_HALF_WIDTH_WARN` | Warning that the background may cut into peak tails | Unsourced |

## Indexing (4.2)

The decisions in indexing use the constants in `constants.py` (`INDEX_TOL_SIGMA`, `INDEX_TOL_FWHM`, `INDEX_TOL_MAX_FWHM`, `UNRESOLVED_FWHM`, `MIN_DISPLACEMENT_LINES`, `DISPLACEMENT_SEARCH_DEG`, `DISPLACEMENT_OUTLIER_SIGMA`). These values are also in the code:

| Value | Where | What it decides | Source |
|---|---|---|---|
| 1 part in 10⁶ of d | `indexing.py`, `lines_for` | Reflections of a phase at the same d-spacing are one line | Not a threshold: numerical equality |
| 10⁻⁶ of the strongest line (`INDEX_NIL_INTENSITY`) | `indexing.py`, `lines_for` | A reflection with no calculated intensity is not a line | Not a threshold: a numerical zero |
| 2° beyond the scan range | `indexing.py`, `index_peaks` | Lines are listed slightly past the data, so a peak at the edge can still be assigned | Unsourced |
| 0.05 × FWHM, at least 10⁻⁴° | `indexing.py`, `_displacement_pairs` | The position uncertainty used to weight a peak whose fit returned none | Unsourced. `correct_peaks` assumes 5 % of the FWHM for a missing width uncertainty; the same fraction is used here for the position |
