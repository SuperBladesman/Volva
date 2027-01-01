# Crystallite size

<a id="size"></a>

## The Scherrer equation

Paul Scherrer showed in 1918 that the breadth of a diffraction line measures the size of the crystals that make it. In the form Longstone uses,

$$
L = \frac{K\lambda}{\beta\cos\theta}
$$

with *β* the sample's integral breadth in radians of 2*θ*, *λ* the wavelength, *θ* half the diffraction angle, and *K* a constant. In reciprocal units it is simpler still: $\beta^* = K/L$.

It looks simple, and it is, but two questions hide in it: what exactly is *L*, and what is *K*?

<a id="column-length"></a>

## What the size means: column lengths

Imagine cutting each crystallite into thin columns of unit cells, all running perpendicular to the reflecting planes. A column of length *t* diffracts like a little one-dimensional crystal: its peak has an area proportional to *t*, the number of cells, and a height proportional to *t*<sup>2</sup>, because the waves from all its cells add in phase at the peak. A powder sums many columns, so the observed peak has an area proportional to $\sum t$ and a height proportional to $\sum t^2$, and its integral breadth in reciprocal units is

$$
\beta^* = \frac{\sum t}{\sum t^2} = \frac{1}{\langle L\rangle_\mathrm{vol}}
$$

where $\langle L\rangle_\mathrm{vol} = \sum t^2 / \sum t$ is the **volume-weighted mean column length**: the mean of *t*, with each column counted in proportion to its own volume. This is Stokes and Wilson's (1942) result, and it holds for crystallites of any shape and any size distribution, provided the breadth is the integral breadth and *K* = 1.

So, with integral breadths and *K* = 1, the Scherrer equation gives a quantity with an exact meaning and no assumption about shape. It is the quantity Longstone reports by default, *L*<sub>vol</sub>, and the quantity NIST certified for its crystallite-size standard, SRM 1979 (Cline *et al.*, 2020).

Two things follow from the definition.

- **It is a length along one direction:** the normal to the reflecting planes. Each reflection measures its own direction, so plate-like crystallites give small sizes on reflections normal to the plates and large sizes on the others.
- **It is weighted towards large crystallites,** twice over: a large crystallite has more columns, and longer ones. A sample with a broad size distribution gives an *L*<sub>vol</sub> well above its number-average size. This is not an error; it is a different average.

<a id="k"></a>

## The constant K

*K* is the stuff of long arguments, because its value depends on three choices: which breadth you measure, which size you want, and the crystallite shape you assume. With the integral breadth and the volume-weighted column length, *K* is exactly 1. If you want something else, *K* changes:

- For spheres of diameter *D*, $\langle L\rangle_\mathrm{vol} = 3D/4$ (Langford and Wilson, 1978), so the diameter is $D = (4/3)\langle L\rangle_\mathrm{vol}$, which is the integral-breadth Scherrer equation with *K* = 4/3. Longstone offers this as *Sphere diameter*.
- The familiar values 0.89, 0.9 and 0.94 belong to the FWHM, not the integral breadth, and to particular shapes. Mixing the conventions moves the size with no warning: *K* = 0.9 against 1 is 10 %, and an integral breadth is 1.06 to 1.57 times the FWHM of the same peak, depending on its shape.

The safe habit is to report which breadth and which *K* you used, and what the number means. Longstone's Methods text does this for you.

> **Derivation.** Langford and Wilson's sphere result follows from the column picture. A sphere of diameter *D* cut into columns along any direction has columns of length $t = D\cos\alpha$ at a fraction $2\sin\alpha\cos\alpha\,\mathrm{d}\alpha$ of the projected area, for α from 0 to π/2. Then $\sum t^2/\sum t$ becomes $D\int\cos^3\alpha\sin\alpha\,\mathrm{d}\alpha \,/\int\cos^2\alpha\sin\alpha\,\mathrm{d}\alpha = D\,(1/4)/(1/3) = 3D/4$.

## Size from one reflection

The Scherrer equation applied to each reflection on its own gives a size per reflection: the *Methods ▸ Size by reflection* tab plots them against 2*θ*. If all the broadening is from size, these sizes scatter about one value (or several, by direction, if the crystallites are not equiaxed). If there is also strain, they fall steadily with angle, because strain broadening grows with tan *θ* while size broadening does not. Each per-reflection Scherrer size is then a *lower bound* on the column length, and a size–strain method is needed ([chapter 7](07-methods.md)).

<a id="tab-sizes"></a>

![Sizes and strains by reflection for the strained CeO2 example](fig/ex_sizes.png)

*The* Methods ▸ Size by reflection *tab for the bundled strained CeO<sub>2</sub> example. The Scherrer sizes fall from {{ss.scherrer.first}} nm at {{ss.scherrer.first_tt}}° to {{ss.scherrer.last}} nm at {{ss.scherrer.last_tt}}°: the signature of strain. The single-line sizes, which take only the Lorentzian part of each breadth, stay level.*

## How well does it work?

On NIST's own certification data for SRM 1979 (ZnO, measured at the APS 11-BM beamline), Longstone's per-reflection volume-weighted column lengths agree with the certified values within their uncertainty for 21 of 22 reflections of the 15 nm powder and 22 of 22 of the 60 nm powder. That check uses the nominal 11-BM instrument profile, because the profile for NIST's own run is not published. The synchrotron's instrument breadth is small beside these crystallites' breadths, so the check tests the column-length analysis more than the instrument correction; VALIDATION.md shows what changing the instrument profile does. [VALIDATION.md](../../VALIDATION.md) gives the details, and the protocol to repeat the check on your own instrument.

## In Longstone

The *Size reported as* setting, in step 4, chooses *L*<sub>vol</sub> (*K* = 1), the sphere diameter (*K* = 4/3) or a custom *K*. Changing it rescales every size at once without refitting. Hover over the *Methods ▸ Size by reflection* tab for what it assumes.
