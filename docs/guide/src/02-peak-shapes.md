# Peak shapes and breadths

<a id="shapes"></a>

Before you can measure a breadth you need a shape to fit. Two functions do most of the work in diffraction, and a third is their combination.

## Gaussian and Lorentzian

A **Gaussian** peak of full width at half maximum *H*, centred at zero and with unit area, is

$$
G(x) = \frac{2}{H}\sqrt{\frac{\ln 2}{\pi}}\,\exp\left(-\frac{4\ln 2\,x^2}{H^2}\right)
$$

and a **Lorentzian** of the same FWHM and area is

$$
L(x) = \frac{2}{\pi H}\,\frac{1}{1 + 4x^2/H^2}
$$

They look alike near the top, but the Lorentzian has much longer tails (figure below). Tails matter: a fit that puts a Gaussian through a Lorentzian peak leaves the tails in the background and underestimates the breadth.

## The Voigt function

When two broadening effects act together, the observed profile is their *convolution*: every point of one profile is spread out by the shape of the other. The convolution of a Gaussian with a Lorentzian is a **Voigt** function, and it has two widths, a Gaussian FWHM *G* and a Lorentzian FWHM *L*. Convolution has a useful property, which [chapter 4](04-instrument.md) relies on:

- Gaussian widths add in quadrature: $G^2 = G_1^2 + G_2^2$.
- Lorentzian widths add linearly: $L = L_1 + L_2$.

A long tradition of line-profile analysis takes the Lorentzian part of a sample's profile as size broadening and the Gaussian part as strain broadening (de Keijser *et al.*, 1982; Langford, 1992). It is an assumption, not a law. A distribution of crystallite sizes can give a profile anywhere between Gaussian and Lorentzian with no strain at all, and a single size gives a profile that is neither. Two of Longstone's six methods make this assumption and say so; the rest use the total breadth.

<a id="pseudo-voigt"></a>

## The pseudo-Voigt

The Voigt function has no closed form, so fitting programs use an approximation, the **pseudo-Voigt**: a weighted sum of a Gaussian and a Lorentzian with the same FWHM,

$$
pV(x) = \eta\,L(x) + (1-\eta)\,G(x)
$$

where *η*, between 0 and 1, is the Lorentzian fraction. Longstone fits every peak with a pseudo-Voigt, then converts its FWHM *H* and *η* into the *G* and *L* of the equivalent Voigt with the relations of Thompson, Cox and Hastings (1987), usually called TCH:

$$
H^5 = G^5 + 2.69269\,G^4L + 2.42843\,G^3L^2 + 4.47163\,G^2L^3 + 0.07842\,GL^4 + L^5
$$

$$
\eta = 1.36603\,q - 0.47719\,q^2 + 0.11116\,q^3,\qquad q = L/H
$$

Longstone inverts these numerically: given *H* and *η* it finds the *G* and *L* that reproduce them.

![Gaussian, Lorentzian and pseudo-Voigt peaks of one FWHM](fig/profiles.png)

*Three peaks with the same FWHM and height. The dash-dotted rectangle has the Lorentzian's area and height; its width is the Lorentzian's integral breadth, 1.57 × its FWHM.*

<a id="integral-breadth"></a>

## FWHM and integral breadth

There are two common ways to put a number on a peak's width.

- The **full width at half maximum**, FWHM, is easy to see and to measure by eye.
- The **integral breadth**, *β*, is the width of a rectangle with the same area and height as the peak: area divided by height.

Longstone uses the integral breadth throughout, because it is the one with a clean physical meaning. With the integral breadth, the Scherrer equation gives the volume-weighted mean column length of the crystallites, whatever their shape ([chapter 5](05-size.md)). The FWHM has no such interpretation.

For the two basic shapes the integral breadth is a fixed multiple of the FWHM:

$$
\beta_G = \frac{1}{2}\sqrt{\frac{\pi}{\ln 2}}\,G = 1.0645\,G
\qquad
\beta_L = \frac{\pi}{2}\,L = 1.5708\,L
$$

For a Voigt it depends on the mix (Langford, 1978):

$$
\beta = \frac{\beta_G\,\exp(-k^2)}{1 - \mathrm{erf}(k)},\qquad k = \frac{\beta_L}{\sqrt{\pi}\,\beta_G}
$$

which tends to *β*<sub>G</sub> for a pure Gaussian (*k* → 0) and to *β*<sub>L</sub> for a pure Lorentzian.

> **Derivation.** A Gaussian with standard deviation *s* has height $1/(s\sqrt{2\pi})$ per unit area, so its integral breadth is $\sqrt{2\pi}\,s$. Its FWHM is $2\sqrt{2\ln 2}\,s$, and the ratio of the two gives the 1.0645 above. A Lorentzian with half width at half maximum *γ* has height $1/(\pi\gamma)$ per unit area, so its integral breadth is $\pi\gamma = (\pi/2)L$.

<a id="doublet"></a>

## The Kα doublet

A copper tube emits two lines close together, Kα<sub>1</sub> at {{cu.ka1}} nm and Kα<sub>2</sub> at {{cu.ka2}} nm, with Kα<sub>2</sub> about half as intense. Each reflection is therefore a pair of peaks, overlapping at low angle and separating at high angle. Longstone fits both: the Kα<sub>2</sub> peak has the same shape and width as the Kα<sub>1</sub> peak, {{cu.ratio}} times its area, and sits exactly where Bragg's law puts it,

$$
2\theta_2 = 2\arcsin\left(\frac{\lambda_2}{\lambda_1}\sin\theta_1\right)
$$

so the doublet adds no free parameters. All breadths are then those of the Kα<sub>1</sub> line. When the file records a single wavelength (synchrotron, monochromated or neutron data), Longstone fits one peak by itself; with a Kα<sub>1</sub> monochromator on a laboratory instrument and *Cu Ka* selected, untick *Fit the Kα<sub>2</sub> component* in Settings.

<a id="asymmetry"></a>

## Asymmetry

At low angle, axial divergence of the beam gives peaks a tail on their low-angle side. A symmetric function fitted to an asymmetric peak returns the wrong width. Longstone fits a *split* pseudo-Voigt, whose half widths on the two sides are $\sigma(1+s)$ and $\sigma(1-s)$ for a skew *s*. The split leaves the height, the FWHM and the integral breadth unchanged, so asymmetry is absorbed without biasing the breadth.

## In Longstone

Each peak is fitted as a split pseudo-Voigt Kα<sub>1</sub> and Kα<sub>2</sub> pair on a local straight-line background; overlapping peaks are fitted together. The fit gives *H*, *η* and their covariance; TCH turns them into *G* and *L*; Langford's formula turns those into an integral breadth. The *Pattern ▸ Peak* tab shows each fit with its Kα<sub>1</sub> and Kα<sub>2</sub> components, and the *Reflections* tab lists every FWHM and *η*.
