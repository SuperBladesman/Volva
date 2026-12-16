# The instrument and its correction

<a id="instrument"></a>

Every peak you measure is the sample's own profile spread out by the instrument's. Before a breadth says anything about the sample, the instrument's share has to come out. This is the step where most published sizes go wrong, so it is worth understanding properly.

<a id="calibration"></a>

## Measuring the instrument: a line-profile standard

The instrument profile is measured with a standard whose own broadening is negligible: large, strain-free crystals of a well-characterised material. The usual choice is NIST Standard Reference Material 660c, lanthanum hexaboride (LaB<sub>6</sub>). Its peaks are as narrow as the instrument allows, so their widths *are* the instrument's widths.

The standard must be measured exactly as the samples are: the same tube, slits, monochromator or filter, detector settings and sample geometry. Change any of these and the instrument profile changes, so the standard has to be measured again. A scan from low to high angle with plenty of counts on the high-angle peaks is worth the time, because those peaks fix the profile where it changes fastest.

## Describing the profile: the Caglioti curve

Völva fits every peak of the standard, then describes how the instrument's total FWHM, *H*, varies with angle with the curve of Caglioti, Paoletti and Ricci (1958):

$$
H^2 = U\tan^2\theta + V\tan\theta + W
$$

and the Lorentzian fraction *η* as a constant, or as a straight line in 2*θ* when the trend is statistically significant. The instrument's Gaussian and Lorentzian widths at any angle come from the TCH decomposition ([chapter 2](02-peak-shapes.md)) of these smooth curves. Some Rietveld programs describe a pseudo-Voigt instrument the same way; others, such as the TCH profile in GSAS, describe its Gaussian and Lorentzian widths separately. A single smooth curve for the total width is far steadier than fitting *G* and *L* to each standard peak separately: the total width of a sharp peak is well determined, but its split into *G* and *L* is not, and separate fits turn that scatter into zig-zags.

For the bundled synthetic profile, {{inst.npeaks}} LaB<sub>6</sub> peaks between {{inst.lo}}° and {{inst.hi}}° 2*θ* give *U* = {{inst.U}}, *V* = {{inst.V}} and *W* = {{inst.W}}, all in square degrees, and *η* = {{inst.eta}}.

<a id="tab-instrument"></a>

![The instrument profile from the bundled LaB6 standard](fig/ex_instrument.png)

*The* Instrument *tab for the bundled example: the total FWHM of the standard's peaks with the Caglioti curve, the Gaussian and Lorentzian widths derived from it, the Lorentzian fraction η, and, after an analysis, the ratio of each sample peak's breadth to the instrument's.*

<a id="deconvolution"></a>

## Removing the instrument: Voigt deconvolution

The observed profile is the convolution of the sample profile with the instrument profile. If both are Voigt functions, the rule from [chapter 2](02-peak-shapes.md) applies to each part separately, and the sample's widths follow directly:

$$
G_s = \sqrt{G_\mathrm{obs}^2 - G_\mathrm{inst}^2}
$$

$$
L_s = L_\mathrm{obs} - L_\mathrm{inst}
$$

The sample's integral breadth *β*<sub>s</sub> is then Langford's Voigt breadth of *G*<sub>s</sub> and *L*<sub>s</sub>.

The shortcuts you will see in papers work on the total breadths instead. Subtracting in quadrature, $\beta_s^2 = \beta_\mathrm{obs}^2 - \beta_\mathrm{inst}^2$, is exact only if every profile is Gaussian; subtracting linearly, $\beta_s = \beta_\mathrm{obs} - \beta_\mathrm{inst}$, is exact only if every profile is Lorentzian. For real, partly Lorentzian peaks the quadrature rule overstates the sample breadth, so sizes come out too small, and the linear rule understates it.

<a id="worked-311"></a>

### One reflection, step by step

Take the 311 reflection of the bundled strained CeO<sub>2</sub> example at {{pk.tt}}° 2*θ*. All widths are in degrees of 2*θ*.

| Step | Gaussian | Lorentzian | Integral breadth |
|---|---|---|---|
| Fitted peak: FWHM {{pk.fwhm}}°, *η* = {{pk.eta}}, split by TCH | *G*<sub>obs</sub> = {{pk.Gobs}} | *L*<sub>obs</sub> = {{pk.Lobs}} | *β*<sub>obs</sub> = {{pk.bobs}} |
| Instrument at this angle, from the Caglioti curve | *G*<sub>inst</sub> = {{pk.Ginst}} | *L*<sub>inst</sub> = {{pk.Linst}} | *β*<sub>inst</sub> = {{pk.binst}} |
| Sample: quadrature for *G*, linear for *L* | *G*<sub>s</sub> = {{pk.Gs}} | *L*<sub>s</sub> = {{pk.Ls}} | *β*<sub>s</sub> = {{pk.bs}} |

With *K* = 1 and the Kα<sub>1</sub> wavelength, the Scherrer equation turns *β*<sub>s</sub> into a column length of {{pk.L_voigt}} nm. The two shortcuts on the total breadths give *β*<sub>s</sub> = {{pk.bs_quad}}° (quadrature, {{pk.L_quad}} nm) and {{pk.bs_lin}}° (linear, {{pk.L_lin}} nm). The instrument is a small part of this peak's breadth (*β*<sub>obs</sub>/*β*<sub>inst</sub> = {{pk.ratio}}), and still the shortcuts change the size by {{pk.quad_pct}} % and {{pk.lin_pct}} %; for peaks closer to the instrument's width the difference grows. (This peak is also broadened by strain, so its Scherrer size is not the crystallite size; [chapter 7](07-methods.md) deals with that.)

> **In Völva.** Noise in the fit is anti-correlated between *G* and *L*: when one comes out a little too large, the other comes out too small. If the observed *G* falls below the instrument's while *L* is above it, taking each difference separately would keep the excess in *L* and throw away the deficit in *G*, and the sample breadth would be inflated. So a sample component is assigned only if its excess over the instrument is larger than {{c.SIGNIFICANCE_SIGMA}} standard uncertainties of the fit and calibration together; otherwise the whole excess breadth goes to the other component, keeping the observed total breadth. When both components are significant they are scaled together so that the reconstructed profile has the observed breadth.

<a id="resolution"></a>

## The resolution limit

As crystallites grow, the sample's breadth shrinks towards zero and the observed peak approaches the instrument's. The difference between two nearly equal breadths is dominated by noise, so there is a largest size an instrument can measure. Völva handles this in two ways.

- A reflection whose sample breadth is less than {{c.SIGNIFICANCE_SIGMA}} standard uncertainties above zero is **resolution-limited**. It gives only a lower bound on the size, from its breadth plus {{c.SIGNIFICANCE_SIGMA}} standard uncertainties, and is left out of every mean and fit.
- A reflection whose observed breadth is less than {{c.DEFAULT_RESOLUTION_RATIO}} times the instrument's (the *resolution limit* in Settings) is flagged as near the limit, but kept: leaving such peaks out would bias the mean towards small sizes.

For the bundled instrument at {{pk.tt}}° 2*θ*, a breadth ratio of {{c.DEFAULT_RESOLUTION_RATIO}} corresponds to a size of about {{pk.Lmax}} nm. A laboratory diffractometer cannot measure sizes much above a few hundred nanometres; a synchrotron with a narrower instrument profile reaches further.

## How good is the calibration?

The Caglioti fit has its own uncertainty, which Völva carries into every sample breadth, with a further {{c.INST_REL_UNC_FLOOR_PCT}} % of the instrument's *G* and *L* added in quadrature in every case, for the errors the fit cannot see. An error in the instrument profile is shared by every reflection, so it cannot average out over many peaks; [chapter 8](08-uncertainty.md) explains how Völva turns it into a systematic uncertainty on the final size and strain.

Völva also refuses to correct a pattern with a profile made for different radiation, or with a different choice about fitting Kα<sub>2</sub>: the widths would not be comparable, and no values are reported.

## In Völva

On the instrument card, **New from standard…** asks for the standard and an optional note on the optics, then for the standard's pattern, and fits it. Check the *Instrument* tab: the standard's points should lie on the curves, and *η* should not be pinned at 0 or 1. Save the profile with *File ▸ Save instrument profile* and reuse it with **Load…** for every sample measured the same way. Völva reloads the last profile when it starts.
