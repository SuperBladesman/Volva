# From counts to fitted peaks

<a id="counts"></a>

A diffraction pattern is a list of counts against 2*θ*. Getting from there to a breadth for each reflection takes four steps: estimate the noise, remove the background, find the peaks and fit them. Each step can bias a breadth, so it pays to know what happens in each.

<a id="noise"></a>

## Counting noise

X-ray photons arrive at random, so a count *N* has a Poisson uncertainty:

$$
\sigma = \sqrt{N}
$$

A count of 10 000 is uncertain by 100, or 1 %; a count of 100 by 10, or 10 %. The noise is largest, in absolute terms, at the top of a strong peak, and largest relative to the signal in the weak tails, which is where the breadth is decided.

Many instruments write counts per second, or scale the data, so the numbers in the file are not raw counts. Longstone estimates a gain *g* from the scatter between neighbouring points, then takes the noise at each point as

$$
\sigma_i = \sqrt{g\,N_i}
$$

where *N*<sub>i</sub> is a smoothed estimate of the intensity there. For raw counts *g* is 1. This point-by-point σ is used to judge fits and to decide whether a peak is real.

<a id="background"></a>

## Background

Air scatter, fluorescence, amorphous material and the sample holder all add a slowly varying background. Longstone removes it with SNIP, the *statistics-sensitive non-linear iterative peak-clipping* algorithm (Ryan *et al.*, 1988). SNIP repeatedly replaces each point by the smaller of itself and the mean of its two neighbours at a distance *p*, for *p* = 1, 2, … up to a half-width *m*:

$$
v_p(i) = \min\left(v_{p-1}(i),\ \frac{v_{p-1}(i-p) + v_{p-1}(i+p)}{2}\right)
$$

Peaks narrower than the window are clipped away and the slowly varying background is left. The clipping is done on transformed data, $v = \ln(\ln(\sqrt{y+1}+1)+1)$, which compresses strong peaks so that their flanks are not eaten into, and the result is transformed back.

The window matters. Too narrow, and SNIP cuts into the tails of broad peaks, which then look narrower than they are: sizes come out too large. Too wide, and it cannot follow a curved background. Longstone measures the widths of the strongest peaks first and sets the half-width to {{c.BG_WIDTH_FACTOR}} times the 75th percentile of their FWHMs, kept between {{c.BG_MIN_HALF_WIDTH}}° and {{c.BG_MAX_HALF_WIDTH}}°. It warns if the half-width is less than {{c.BG_HALF_WIDTH_WARN}} times the FWHM of the widest fitted peak. Each fit also has its own straight-line local background, which absorbs what SNIP leaves.

<a id="detection"></a>

## Finding the peaks

Longstone smooths the background-subtracted data lightly and looks for maxima. A candidate is kept only if its net area, above a straight baseline drawn two FWHMs either side, is at least {{c.DEFAULT_PROMINENCE_SIGMA}} times the counting noise of that area. A test on area rather than height rejects the many small wiggles that noise makes, and using the local noise stops a high background at low angle from producing false peaks. A weaker maximum where a peak's Kα<sub>2</sub> line should be is recognised as Kα<sub>2</sub>, not as a reflection.

<a id="fitting"></a>

## Fitting

Peaks closer than a few widths are fitted together as a group, because the tail of one is under its neighbour. Each group is a straight-line background plus one split pseudo-Voigt Kα<sub>1</sub> and Kα<sub>2</sub> pair per peak ([chapter 2](02-peak-shapes.md)), fitted by non-linear least squares. Every point has the same weight in the fit; the noise *σ* is used afterwards, to judge the fit and to work out how uncertain its parameters are ([chapter 8](08-uncertainty.md)).

Two numbers describe how good a fit is. The coefficient of determination, *R*<sup>2</sup>, is the fraction of the variation in the data that the model explains. The **reduced chi-squared** compares the misfit with the counting noise:

$$
\chi^2_\nu = \frac{1}{N - p}\sum_i \left(\frac{y_{\mathrm{obs},i} - y_{\mathrm{calc},i}}{\sigma_i}\right)^2
$$

for *N* points and *p* fitted parameters. A fit whose residuals are pure counting noise has $\chi^2_\nu \approx 1$; a value well above 1 means the model misses something real. *R*<sup>2</sup> is low for a weak peak even when the fit is perfect, because there is little variation to explain, so Longstone accepts a fit if *R*<sup>2</sup> ≥ {{c.DEFAULT_MIN_R2}} or its residuals are within counting noise ($\chi^2_\nu \le$ {{c.MAX_CHI2_RED_WEAK}}).

A fitted peak must also pass three further tests before its breadth is used:

- its fitted area is at least {{c.MIN_AREA_SIGNIFICANCE_ACCEPT}} standard errors, so its width is reliable;
- it is at least {{c.MIN_FWHM_FRACTION_OF_INSTRUMENT}} times as wide as the instrument allows at that angle, since a sample peak cannot be narrower than the instrument makes it, and a narrower one is noise or a spike;
- its width did not end on a fitting bound.

A fit whose *η* ends at 0 or 1 is flagged: its shape is not determined, and the two methods that split the breadth into Gaussian and Lorentzian parts treat it with care.

<a id="residuals"></a>
<a id="tab-pattern"></a>

## Reading the residuals

The *Whole pattern* and *Peak* views, under the *Pattern* tab, plot the fit's residuals as (obs − calc)/*σ*, the misfit at each point in units of its own counting noise. Because the noise grows with intensity, residuals in counts look large under strong peaks even when the fit is perfect; in units of *σ*, noise looks the same everywhere.

- For a good fit, the residuals scatter about zero and almost all lie between the dashed lines at ±3*σ*; with Gaussian noise about three points in a thousand fall outside them by chance.
- A **systematic** pattern, such as a wave across a peak or a run of points on one side, means the model misses something: an unfitted shoulder, the wrong shape, or a background that cuts into a tail.
- The axis is fixed at ±5*σ* so that different fits look alike. Points beyond it are marked at the edge and counted; *View ▸ Fit the residual axis to the data* widens it.

Exported pattern figures use the conventional difference curve, obs − calc in counts, offset below the pattern, as journals expect.

<a id="tab-peak"></a>
<a id="tab-gallery"></a>

## In Longstone

The *Pattern ▸ Peak* tab shows one reflection at a time: the data, the group's fit, the Kα<sub>1</sub> and Kα<sub>2</sub> components, the residuals and the numbers for that peak. Step through the peaks with ◀ ▶ or Alt+← and Alt+→. The *Pattern ▸ Gallery* tab shows every fit at once, which is the quickest way to spot a bad one. Untick a doubtful peak in the *Reflections* tab and the results update; your choice is kept when you press **Analyse** again.

The log lists every fit with its FWHM, *η*, *R*<sup>2</sup> and the reason for any rejection.
