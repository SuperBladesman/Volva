# The six methods

<a id="methods"></a>

Once each reflection has a sample breadth, there are several ways to turn the set of breadths into a size and a strain. They differ in what they assume, and those assumptions are exactly where they disagree. Longstone runs six, side by side, so that you can see the disagreements instead of trusting one method blindly.

The examples in this chapter are the bundled synthetic pattern `SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy`, made with *L*<sub>vol</sub> ≈ 34 nm and *e* ≈ 0.106 %, as its name says, and analysed with the bundled instrument profile. {{ss.n}} reflections were used.

| Method | Size from | Strain from | Assumes | Example: size / nm | Example: strain |
|---|---|---|---|---|---|
| Scherrer | each reflection's total breadth | none | all broadening is size | {{ss.scherrer.size}} (mean ± SD) | none |
| Single-line Voigt | each reflection's Lorentzian part | each reflection's Gaussian part | Lorentzian = size, Gaussian = strain | {{ss.single_line.size}} | {{ss.single_line.strain}} |
| Monshi–Scherrer | intercept of ln *β* against ln(1/cos *θ*) | none (a slope above 1 signals it) | all broadening is size | {{ss.monshi.size}} | none |
| Williamson–Hall | intercept | slope | size and strain breadths add | {{ss.wh.size}} | {{ss.wh.strain}} |
| Voigt Williamson–Hall | Lorentzian intercept | Gaussian slope | Lorentzian = size, Gaussian = strain | {{ss.voigt_wh.size}} | {{ss.voigt_wh.strain}} |
| Halder–Wagner | slope | intercept | a parabolic Voigt approximation | {{ss.hw.size}} | {{ss.hw.strain}} |

Throughout, *K* = 1 and *β* is the sample's integral breadth in radians.

<a id="scherrer"></a>

## 1. Scherrer, reflection by reflection

Each reflection gives a size from [chapter 5](05-size.md):

$$
L_{hkl} = \frac{K\lambda}{\beta_{hkl}\cos\theta_{hkl}}
$$

Longstone reports the mean and the standard deviation between reflections. This is the right answer when there is no strain: on the size-only example the Scherrer size is {{so.scherrer.size}} nm. With strain, every value is too small and they fall with angle (from {{ss.scherrer.first}} nm at {{ss.scherrer.first_tt}}° to {{ss.scherrer.last}} nm at {{ss.scherrer.last_tt}}° here), so Longstone then reports them as lower bounds.

<a id="single-line"></a>

## 2. Single-line Voigt

De Keijser, Langford, Mittemeijer and Vogels (1982) proposed using one reflection's profile shape to separate size and strain: the Lorentzian part of its breadth is taken as size and the Gaussian part as strain,

$$
L_{hkl} = \frac{K\lambda}{\beta_{L,hkl}\cos\theta},\qquad e_{hkl} = \frac{\beta_{G,hkl}}{4\tan\theta}
$$

Its strength is that each reflection gives both numbers, so anisotropy shows up directly. Its weakness is the split itself: it needs good counting statistics, it is fragile when the sample's breadth is small beside the instrument's, and it rests on the Lorentzian-is-size assumption of [chapter 2](02-peak-shapes.md).

<a id="tab-monshi"></a>
<a id="monshi"></a>

## 3. Monshi–Scherrer

Monshi, Foroughi and Monshi (2012) take logarithms of the Scherrer equation,

$$
\ln\beta = \ln\frac{K\lambda}{L} + \ln\frac{1}{\cos\theta}
$$

and fit a straight line through all the reflections, so that every one contributes to a single size, from the intercept. If the broadening really is all size, the slope is 1. On the size-only example it is {{so.monshi.slope}}; on the strained one it is {{ss.monshi.slope}}, and the size from the intercept then means little. Longstone uses the slope as a test for strain rather than as a source of size.

![Monshi plot of the strained CeO2 example](fig/ex_monshi.png)

*The Monshi plot for the strained example: the slope is well above 1.*

<a id="tab-wh"></a>
<a id="williamson-hall"></a>

## 4. Williamson–Hall

Williamson and Hall (1953) added the size and strain breadths:

$$
\beta\cos\theta = \frac{K\lambda}{L} + 4e\sin\theta
$$

A plot of *β* cos *θ* against 4 sin *θ* is a straight line with intercept *Kλ*/*L* and slope *e*. It is the classic picture of size and strain: a flat line means size only, and a rising line means strain.

![Williamson–Hall plot of the strained CeO2 example](fig/ex_wh.png)

*Williamson–Hall plot for the strained example: slope {{ss.wh.slope}}, intercept {{ss.wh.intercept}} rad.*

The catch is the addition. Breadths add linearly only when both profiles are Lorentzian. When size broadening is Lorentzian and strain broadening Gaussian, the breadth of their convolution is *less* than the sum. A straight line through such breadths usually has both its slope and its intercept too small, so the strain comes out too small and the size too large: here a size of {{ss.wh.size}} nm and a strain of {{ss.wh.strain}}, against the 34 nm and 0.106 % the pattern was made with. Longstone shows the plot because everyone knows it, and compares it with the two methods below, which do not make this assumption.

<a id="tab-vwh"></a>
<a id="voigt-wh"></a>

## 5. Voigt Williamson–Hall

Langford (1992) split the Williamson–Hall plot in two, using the Voigt parts of each breadth:

$$
\beta_L\cos\theta = \frac{K\lambda}{L} + m_L\cdot 4\sin\theta
\qquad
\beta_G\cos\theta = e\cdot 4\sin\theta
$$

The Lorentzian line gives the size from its intercept; its slope, *m*<sub>L</sub>, is left free to take up any Lorentzian broadening that grows with angle, and is not reported. The Gaussian line, through the origin, gives the strain from its slope. (Here the subscript L means Lorentzian; *L* on its own is the size.) Because each breadth goes with the profile it belongs to, nothing has to be assumed about how the two combine. On the example it gives {{ss.voigt_wh.size}} nm and {{ss.voigt_wh.strain}}, close to the values the pattern was made with. When strain is resolved and the profile shape is determined, this is the method Longstone quotes in its headline.

![Voigt Williamson–Hall plot of the strained CeO2 example](fig/ex_voigt_wh.png)

*Voigt Williamson–Hall for the strained example: the Lorentzian line (size) and the Gaussian line through the origin (strain).*

<a id="tab-hw"></a>
<a id="halder-wagner"></a>

## 6. Halder–Wagner

Halder and Wagner (1966) approximated the breadth of a Voigt by a parabola in its two parts, in reciprocal units:

$$
\beta^{*2} = \beta^*\,\beta^*_L + \beta^{*2}_G
$$

With $\beta^*_L = K/L$ for size and $\beta^*_G = 2e\,d^*$ for strain, dividing by *d*\*<sup>2</sup> gives a straight line:

$$
\left(\frac{\beta^*}{d^*}\right)^2 = \frac{K}{L}\,\frac{\beta^*}{d^{*2}} + (2e)^2
$$

The slope gives the size, $L = K/\mathrm{slope}$, and the intercept the strain, $e = \sqrt{\mathrm{intercept}}/2$. The method uses only the total breadth, so it does not depend on the Lorentzian–Gaussian split, and it gives less weight to the high-angle reflections, which are usually the least reliable. Its parabola is an approximation, which tends to inflate small strains: here {{ss.hw.size}} nm and {{ss.hw.strain}}.

The *size–strain plot* (SSP) is sometimes presented as a separate method. Written in the dimensionally consistent form that Pal (2025) gives, it is algebraically identical to Halder–Wagner, which a test in Longstone checks, so Longstone does not report it separately.

![Halder–Wagner plot of the strained CeO2 example](fig/ex_hw.png)

*Halder–Wagner for the strained example: slope {{ss.hw.slope}} nm, intercept {{ss.hw.intercept}}.*

> **Derivation.** Start from $\beta^{*2} = \beta^*\beta^*_L + \beta^{*2}_G$ and substitute $\beta^*_L = K/L$ and $\beta^*_G = 2e\,d^*$: $\beta^{*2} = \beta^* K/L + 4e^2 d^{*2}$. Divide every term by $d^{*2}$: $(\beta^*/d^*)^2 = (K/L)(\beta^*/d^{*2}) + 4e^2$, a straight line in the variables $x = \beta^*/d^{*2}$ and $y = (\beta^*/d^*)^2$.

<a id="tab-comparison"></a>
<a id="contrasts"></a>

## What the contrasts tell you

The methods are not six attempts at one answer: each tests something. Longstone's *Results* tab turns their disagreements into statements.

- **Is there strain?** Longstone asks whether the size–strain methods find a strain that is significant and material ([chapter 6](06-strain.md)), and whether the Scherrer sizes fall with angle. If they do, the Scherrer sizes are lower bounds and the headline moves to a size–strain method.
- **Is the size the same in every direction?** If the per-reflection sizes scatter by more than their uncertainties (a χ² test at *p* < {{c.ANISOTROPY_P}}, with a coefficient of variation above {{c.ANISOTROPY_CV_PCT}} %), one size does not describe the sample, and Longstone reports the range instead. If a single reflection causes the spread, Longstone names it.
- **Is the profile shape determined?** If *η* sits at 0 or 1 for most reflections, the Lorentzian–Gaussian split is not determined, and the two methods that depend on it are left out of the decision.
- **Do the methods agree?** The *Methods ▸ Comparison* tab plots every method's size and strain with their uncertainties.

![Comparison of the six methods for the strained CeO2 example](fig/ex_comparison.png)

*The* Methods ▸ Comparison *tab for the strained example: each method's size and strain with its uncertainty.*

On the strained example the verdict is "{{ss.verdict}}", and the headline reads: *{{ss.headline}}*

## Which number should you report?

Report the headline value, with its uncertainty and the method that gave it, and say which breadth and *K* you used. The Methods text that Longstone writes says all of this. If the methods disagree badly, don't pick the one you like: the disagreement is a finding, and usually means one of the assumptions in the table above fails for your sample.
