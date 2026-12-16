# Why diffraction peaks have width

<a id="width"></a>

Bragg's law tells you where a reflection appears:

$$
\lambda = 2d\sin\theta
$$

For a perfect crystal that went on for ever, illuminated by perfectly parallel, perfectly monochromatic X-rays, each reflection would be infinitely sharp: a spike at exactly 2*θ*. Real peaks have width, and that width carries information. There are three sources of it, and the whole of line-profile analysis is about telling them apart.

## Size: small crystals give broad peaks

At the exact Bragg angle, waves scattered by successive planes arrive in phase. Move a little away from it and each plane's wave is slightly out of step with the one before. In a crystal with many planes there is always another plane, deep in the stack, whose wave cancels the first one, so the intensity falls to zero very close to the Bragg angle. In a crystal only a few tens of planes thick there are not enough planes to cancel every wave, so intensity survives further from the Bragg angle and the peak is broader. The broadening depends on how far the crystal extends perpendicular to the reflecting planes, *L*, and not on the number of planes as such:

$$
\beta_\mathrm{size} = \frac{K\lambda}{L\cos\theta}
$$

where *β* is the breadth in radians of 2*θ* and *K* is a constant close to 1. This is the Scherrer equation (Scherrer, 1918), and [chapter 5](05-size.md) says what *L* and *K* mean exactly.

A word on names. What X-rays measure is the size of the regions that diffract coherently: the crystallites, or *coherent domains*. A particle seen in the electron microscope may hold many crystallites, so X-ray sizes are usually smaller than microscope sizes, and they measure a different thing. Neither is wrong.

## Strain: varying spacings smear a peak out

If the spacing *d* varies from place to place, because of dislocations, point defects, composition gradients or stresses between grains, each region diffracts at a slightly different angle and the peak is the sum of them all. Differentiating Bragg's law shows how much a change in spacing moves a peak:

$$
\frac{\Delta d}{d} = -\cot\theta\,\Delta\theta
\quad\Rightarrow\quad
\Delta(2\theta) = -2\,\frac{\Delta d}{d}\,\tan\theta
$$

So a spread of relative spacings, a *microstrain*, broadens a line in proportion to tan *θ*. [Chapter 6](06-strain.md) defines the strain that Völva reports.

## The instrument

Even a sample of large, perfect crystals gives peaks of finite width, because the instrument is imperfect too. The X-ray source has a natural line width and, for a laboratory tube, two lines, Kα<sub>1</sub> and Kα<sub>2</sub>; the beam diverges through the slits; the sample has a finite thickness and surface; the detector has a finite resolution. Their combined effect is the *instrument profile*. It is measured once with a standard of large, strain-free crystals and removed from every sample peak. [Chapter 4](04-instrument.md) explains how.

<a id="reciprocal-units"></a>

## Why reciprocal units help

Size and strain both make peaks broader at high angle, so in degrees of 2*θ* they look alike (left-hand panel below). They separate cleanly in reciprocal units. The reciprocal spacing of a reflection is

$$
d^* = \frac{1}{d} = \frac{2\sin\theta}{\lambda}
$$

and a breadth *β* in 2*θ* becomes a breadth in *d*\*:

$$
\beta^* = \frac{\beta\cos\theta}{\lambda}
$$

In these units the size broadening is the same for every reflection, *β*\* = *K*/*L*, while the strain broadening grows in proportion to *d*\* (right-hand panel). That difference is the basis of every method that separates the two, from Williamson and Hall's plot onwards.

![Size and strain broadening against angle](fig/size_strain_angle.png)

*Breadths for 30 nm crystallites with no strain, and for strain of 0.2 % in very large crystallites, for Cu Kα<sub>1</sub>. In 2θ (left) both grow with angle; in reciprocal units (right) size gives a constant breadth and strain one that rises in proportion to* d\*.

> **Derivation.** Differentiating $d^* = 2\sin\theta/\lambda$ gives $\mathrm{d}d^* = (2\cos\theta/\lambda)\,\mathrm{d}\theta = (\cos\theta/\lambda)\,\mathrm{d}(2\theta)$, so a breadth *β* in 2*θ* is $\beta\cos\theta/\lambda$ in *d*\*. Putting the Scherrer breadth into this gives $\beta^* = K/L$, the same at every angle. Putting in the strain breadth of [chapter 6](06-strain.md), $\beta = 4e\tan\theta$, gives $\beta^* = 4e\sin\theta/\lambda = 2e\,d^*$.

## What follows from this

Three practical points come straight out of the physics.

- **You need several reflections, spread over a wide range of angle.** One peak cannot separate size from strain, because one point cannot show how breadth varies with *d*\*. The wider the range of *d*\*, the better the separation.
- **High-angle peaks matter most for strain,** and they are the weakest and the most overlapped. A slow scan to high angle is worth the time.
- **Size and strain need not be the same in every direction.** Plate-like crystallites are thinner along one axis; strain may be larger along soft directions; faults broaden some reflections and not others. Breadths that scatter widely between reflections at similar *d*\* are telling you this, and [chapter 10](10-stacking-faults.md) shows how Völva treats one important case.

## In Völva

Every method in Völva works with the breadth of the sample's own profile, after the instrument's has been removed, in radians of 2*θ* or in reciprocal units, at the Kα<sub>1</sub> wavelength. The next three chapters describe how that breadth is measured.
