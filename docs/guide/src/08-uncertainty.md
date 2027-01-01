# Uncertainties and verdicts

<a id="uncertainty"></a>

A size without an uncertainty can't be compared with anything, and an uncertainty that leaves out the largest error is worse than none, because it looks trustworthy. Longstone tracks three kinds of uncertainty and keeps them apart.

## 1. The fit: Monte Carlo propagation

Each fit gives the FWHM and *η* of a peak and their covariance: how uncertain each is, and how their errors are linked. The points of a peak are not equally noisy: counting noise is largest at the top, where a small error moves the width most. The covariance therefore uses the noise *σ* of each point ([chapter 3](03-counts-to-peaks.md)); taking the noise to be the same everywhere would make the uncertainty of a sharp peak's width up to half what it should be. The path from those two numbers to a sample breadth is non-linear (TCH decomposition, subtraction in quadrature, Langford's formula, a constraint at zero), so the usual first-order error formulae are unreliable, especially for breadths close to the instrument's.

Longstone uses Monte Carlo propagation instead. For each peak it draws {{c.DEFAULT_MC_SAMPLES}} pairs of FWHM and *η* from a normal distribution with the fit's covariance, and the instrument's *G* and *L* at that angle from their calibration uncertainties, and runs the whole correction on every draw. The spread of the {{c.DEFAULT_MC_SAMPLES}} resulting sample breadths is the breadth's standard uncertainty, and the per-reflection methods carry the draws through to their sizes. The random numbers come from a fixed seed, so the same data and settings always give the same numbers.

For the 311 reflection of [chapter 4](04-instrument.md), the sample breadth is {{pk.bs}}° with a standard uncertainty of {{pk.bs_err}}°.

## 2. The methods: regression errors and scatter

- The per-reflection methods (Scherrer, single-line) report the mean and the standard deviation between reflections, which includes any real anisotropy.
- The straight-line methods (Monshi, Williamson–Hall, Voigt Williamson–Hall, Halder–Wagner) report the standard errors of the slope and intercept of a least-squares fit, which come from the scatter of the points about the line, propagated to the size and strain.

These are statistical uncertainties: they describe how precisely the data fix the answer, if the method's assumptions hold. They say nothing about whether the assumptions hold, which is why the six methods are compared.

<a id="systematic"></a>

## 3. The instrument: a systematic uncertainty

The instrument profile is subtracted from every reflection, so an error in it shifts every sample breadth in the same direction. It does not average out over reflections, and neither of the uncertainties above contains it. Longstone estimates it directly: it re-runs every method with the instrument profile moved by one standard uncertainty of its calibration, both up and down, in two ways:

- **as an offset,** the same at every angle;
- **as a tilt in tan *θ*,** narrower at one end and broader at the other, which mimics strain ([chapter 6](06-strain.md)).

Half the change in each result, the larger of the two ways, is its systematic uncertainty, and the headline quotes it separately: "Instrument-calibration systematic: ± 0.3 nm" means that an error of one standard uncertainty in the instrument profile would move the size by about that much. A strain is called resolved only if it exceeds {{c.SIGNIFICANCE_SIGMA}} times the statistical and systematic uncertainties added in quadrature.

<a id="significance"></a>

## Significance, upper limits and lower bounds

Longstone uses one test of significance throughout: a quantity is resolved if it exceeds {{c.SIGNIFICANCE_SIGMA}} standard uncertainties. With normal errors, a quantity that is really zero exceeds that by chance about 2 % of the time. When a quantity fails, Longstone gives a bound instead of a value, because a number with an uncertainty as large as itself invites misreading.

- **Strain not resolved:** an upper limit, "< 0.028 %", {{c.SIGNIFICANCE_SIGMA}} standard uncertainties above the fitted value (for Halder–Wagner, above the fitted intercept, from which the strain follows). When the headline quotes one, it is the looser of the Halder–Wagner and Voigt Williamson–Hall limits.
- **Size not resolved by a straight-line method** (an intercept or slope consistent with zero): a lower bound on the size.
- **A reflection at the resolution limit:** a lower bound from that reflection ([chapter 4](04-instrument.md)).
- **Most reflections at the resolution limit:** the headline is a single lower bound, "> X nm", and no mean is given.
- **No instrument profile:** the instrument's breadth has not been removed, so every size is a lower bound, and Longstone says so.

<a id="tab-results"></a>
<a id="verdicts"></a>

## Verdicts

The verdict above the tabs says in a few words what kind of answer you have; hold the pointer over it for the full wording. The ones you will meet most often are:

| Verdict | Meaning |
|---|---|
| Size resolved; no strain resolved | Strain is within its uncertainty of zero; the headline is the Scherrer mean |
| Size and strain resolved | Both are significant and material; the headline comes from a size–strain method |
| Size resolved; strain not significant, or strain evidence mixed | The methods disagree about strain; read the findings |
| Approximate size: strain indicated but not quantified | Sizes fall with angle, but no size–strain line quantifies the strain |
| Anisotropic: the size depends on direction | Per-reflection sizes differ by more than their uncertainties; report them per reflection |
| Lower bound only | No instrument profile, or crystallites beyond the instrument's resolution |
| Not reported: the settings do not match the instrument profile | The radiation or Kα<sub>2</sub> setting differs from the calibration |
| Faulted, and the other stacking verdicts | See [chapter 10](10-stacking-faults.md) |

Below the verdict, the *Results* tab gives the key numbers as tiles, the findings that led to the verdict, every method's result and the Methods text.

<a id="tab-report"></a>
<a id="tab-log"></a>

## In Longstone

*File ▸ Export results* writes a report with every number and its uncertainty, CSV tables of the reflections and methods, the figures at a journal's column width with a draft legend and the plotted numbers for each, the Methods text and a session file that records every setting and the file's checksum. The *Record ▸ Report* tab shows the report before you export it, and the *Record ▸ Log* tab shows every step of the analysis, including each fit and each rejection.
