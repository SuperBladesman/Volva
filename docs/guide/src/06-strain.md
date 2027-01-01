# Microstrain

<a id="strain"></a>

## Two kinds of strain

A uniform strain, the same in every crystallite, shifts each peak without broadening it. That is *macrostrain*, and residual-stress measurements are built on it. *Microstrain* is different: the spacing varies from place to place, within crystallites and between them, so each reflection is spread over a range of angles. Dislocations, vacancies and interstitials, composition gradients in a solid solution, and the stresses between grains that expand or contract unevenly all cause it. In battery electrodes it can grow with cycling as the lattice swells and shrinks.

Longstone measures microstrain from breadth; it does not measure macrostrain.

## Apparent strain

From [chapter 1](01-peak-width.md), a spread of relative spacings Δ*d*/*d* broadens a line by $2(\Delta d/d)\tan\theta$ in 2*θ*. If the relative spacings spread over ±*e*, the line spreads over 2 × 2*e* tan *θ*, which is where the factor of 4 comes from. Longstone defines the **apparent strain** *e* by the integral breadth that strain gives, in the form most Williamson–Hall analyses use:

$$
\beta_\mathrm{strain} = 4e\tan\theta
$$

or, in reciprocal units,

$$
\beta^*_\mathrm{strain} = 2e\,d^*
$$

Every method in Longstone uses this one definition, and reports *e* as a percentage.

<a id="rms-strain"></a>

## Apparent strain and root-mean-square strain

Papers report strain in several conventions, which differ by constant factors: *e* as above, a strain defined with 2 tan *θ* instead of 4 tan *θ*, or the root-mean-square strain $\varepsilon_\mathrm{rms} = \langle(\Delta d/d)^2\rangle^{1/2}$. If the strains are distributed as a Gaussian, the conversion is

$$
e = \sqrt{\pi/2}\;\varepsilon_\mathrm{rms} \approx 1.25\,\varepsilon_\mathrm{rms}
$$

Before you compare your strain with a published one, check which convention the paper used. If it doesn't say, you can't compare them.

> **Derivation.** Suppose each column has a uniform strain *ε*, and *ε* varies between columns as a Gaussian with standard deviation $\varepsilon_\mathrm{rms}$. A column with strain *ε* diffracts at $\Delta(2\theta) = -2\varepsilon\tan\theta$, so the line profile is a Gaussian in 2*θ* with standard deviation $2\varepsilon_\mathrm{rms}\tan\theta$. A Gaussian's integral breadth is $\sqrt{2\pi}$ times its standard deviation ([chapter 2](02-peak-shapes.md)), so $\beta = 2\sqrt{2\pi}\,\varepsilon_\mathrm{rms}\tan\theta$. Setting this equal to $4e\tan\theta$ gives $e = (\sqrt{2\pi}/2)\,\varepsilon_\mathrm{rms} = \sqrt{\pi/2}\,\varepsilon_\mathrm{rms}$.

## What Longstone assumes about strain

- **Strain is isotropic:** the same in every direction, so one *e* describes every reflection. Real strain is often anisotropic, because crystals are stiffer in some directions than others; Stephens (1999) gives a widely used model of it. Breadths that scatter between reflections at similar angle are a sign of it.
- **In the Voigt-based methods, strain is Gaussian.** The single-line and Voigt Williamson–Hall methods take the Gaussian part of each sample profile as strain ([chapter 2](02-peak-shapes.md) explains why this is an assumption).
- **A strain must be both significant and material to be reported.** Significant means larger than {{c.SIGNIFICANCE_SIGMA}} standard uncertainties, including the instrument calibration's. Material means it accounts for at least {{c.MATERIAL_STRAIN_FRACTION_PCT}} % of the breadth of the three highest-angle reflections, on average, where strain matters most. A strain that fails either test is reported as an upper limit, "< 0.03 %" for example, not as a value.

## Why the instrument matters even more for strain

An error in the instrument's Gaussian width grows with tan *θ*, exactly as strain broadening does. An instrument profile that is a little too narrow at high angle leaves extra breadth there, and that extra breadth looks just like strain. This is why Longstone re-runs every method with the instrument profile tilted, as well as shifted, by its uncertainty ([chapter 8](08-uncertainty.md)), and why a strain smaller than that systematic is reported as an upper limit.

## In Longstone

The strain is in the headline whenever it is resolved, and every method's strain, or its upper limit, is in the method table on the *Results* tab. The *Methods ▸ Size by reflection* tab plots the single-line strains of each reflection against 2*θ*: if strain is isotropic they scatter about one value.
