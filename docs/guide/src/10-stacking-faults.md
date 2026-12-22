# Stacking faults in layered structures

<a id="stacking"></a>

Layered materials, such as the P2 and P3 (or O3) sodium-ion cathodes, graphite, MoS<sub>2</sub>, hexagonal close-packed metals and wurtzite, are built from layers that are perfect in themselves but can stack in the wrong sequence. A layer that slides to the wrong position, or a stack that changes its sense of rotation, is a *stacking fault*. Faults broaden some reflections strongly and leave others sharp. That hkl-dependent broadening breaks the assumption behind every method in [chapter 7](07-methods.md), that one size describes every reflection; worse, it can be mistaken for small crystallites.

The analysis in this chapter is off by default, because the space groups that allow it also include materials where it may not be wanted. Turn it on in the phases window.

<a id="rods"></a>

## Which reflections faults broaden

In ABC stacking (P3 and O3 types), each layer sits in one of three positions, A, B or C, related by in-plane translations of (1/3, 2/3) and (2/3, 1/3) on hexagonal axes. A translation **t** changes the phase of a layer's scattering for the reflection hkl by $\exp(2\pi i\,\mathbf{h}\cdot\mathbf{t})$. For $\mathbf{t} = (1/3, 2/3)$ that is $\exp[2\pi i\,(h + 2k)/3]$, and since $h + 2k$ and $h - k$ differ by a multiple of 3, the phase is 1 whenever $h - k = 3n$. For those reflections every layer scatters in phase wherever it sits, so a wrong stacking sequence makes no difference: they stay sharp. For every other reflection the layers' phases depend on the sequence, and faults smear the reciprocal-lattice points into **rods** along *c*\*.

![Reciprocal-lattice rods of a faulted layered crystal](fig/rods.png)

*The h0l plane of reciprocal space for an ABC-stacked layered crystal on hexagonal axes, in R3̄m, where −h + l = 3n. Rows with h − k = 3n keep sharp points; the others become rods of breadth B<sub>rod</sub> along c\*.*

To first order the rods have one breadth, *B*<sub>rod</sub>, in reciprocal units, at every *l*. A powder line measures breadth along **d**\*, so it sees the rod's breadth projected on to that direction. If *φ* is the angle between **d**\* and *c*\*, the line gains a breadth

$$
F\,B_\mathrm{rod},\qquad F = \cos\varphi = \frac{|l|}{c\,d^*}
$$

So the 00l reflections (*F* = 1, but *h* − *k* = 0) are unaffected, the hk0 reflections (*F* = 0) are unaffected, and an affected reflection is broadened in proportion to how steeply its **d**\* points along *c*\*.

<a id="families"></a>

## Reflection families

Völva sorts the first phase's single reflections into families. For the bundled layered example, with Cu Kα:

| Family | Members in the example | Faults? | Used for |
|---|---|---|---|
| 00l | {{p3.fam.00l}} | no | the size along *c*, *L*<sub>c</sub> |
| hk0 | {{p3.fam.hk0}} | no | the in-plane size, *L*<sub>ab</sub> |
| control (*h* − *k* = 3*n*, *l* ≠ 0) | {{p3.fam.control}} | no | a test of the fit |
| affected (*h* − *k* ≠ 3*n*) | {{p3.fam.affected}} | yes | the rod breadth *B*<sub>rod</sub> |
| *l* = 1 (ABC only) | {{p3.fam.l = 1}} | distorted | reported, not fitted |

In two-layer stacking (P2, hcp, wurtzite) the affected reflections are split again by whether *l* is even or odd, because the two fault types broaden them differently (below).

<a id="family-fit"></a>

## The family fit

The used reflections are fitted together. In reciprocal units, each line's sample breadth is a size term, plus a strain term when the data need one, plus the fault term on the affected lines:

$$
\beta^*_{hkl} = \frac{K}{\langle L\rangle_\mathrm{vol}(\varphi)} + S\,d^* + F\,B_\mathrm{rod}
$$

The size depends on direction. By default the crystallites are taken as ellipsoids of revolution about *c*, with column lengths *L*<sub>c</sub> along *c* and *L*<sub>ab</sub> in the plane:

$$
\frac{1}{\langle L\rangle_\mathrm{vol}(\varphi)} = \sqrt{\left(\frac{\cos\varphi}{L_c}\right)^2 + \left(\frac{\sin\varphi}{L_{ab}}\right)^2}
$$

A cylinder (a platelet or a rod) is the alternative; it replaces the ellipsoid only when Akaike's information criterion, which weighs how well a model fits against how many parameters it uses, prefers it by more than {{c.SHAPE_DELTA_AIC}}. The strain term $S\,d^*$, with *S* = 2*e*, is kept only when an F-test, which asks whether an extra parameter improves the fit by more than chance would, finds it needed (*p* < {{c.FAMILY_STRAIN_P}}).

<a id="tab-faults"></a>

## The fault plot

The clearest picture of faulting plots each line's excess Lorentzian breadth, above what the size model predicts, against *F*. Faulting puts the affected lines on a straight line through the origin, with slope *B*<sub>rod</sub>; the unaffected lines sit near zero. A size or strain effect would not do this, because it does not depend on *F* in this way.

![The fault plot for the bundled layered example](fig/ex_p3_faults.png)

*The fault plot for the bundled layered example. The shaded band is the fit's uncertainty.*

<a id="fault-probabilities"></a>

## From rod breadth to fault probability

The rod breadth gives a **stacking coherence length** along *c*, the stacking's counterpart of the column length *L*<sub>vol</sub>,

$$
\Lambda_c = \frac{1}{B_\mathrm{rod}}
$$

which holds whatever kind of fault is present. It is not the mean distance between faults: that is *d*/*p* for a fault probability *p* per layer, half of Λ<sub>c</sub> for twins and three-quarters of it for isolated inversions. Turning *B*<sub>rod</sub> into a probability needs a model of the faults. With *d* the interlayer spacing, Warren's (1969) first-order results give:

- **ABC stacking, twins** (the stacking sense reverses at a fault and persists): $p_\mathrm{twin} = 2d\,B_\mathrm{rod}$.
- **ABC stacking, isolated inversions** (one layer is inverted, the stack continues): $p_\mathrm{inv} = 4d\,B_\mathrm{rod}/3$.
- **Two-layer stacking:** *persistent* (growth) faults broaden the *l*-even lines three times as much as the *l*-odd lines, while *isolated* (deformation) faults broaden both alike. The two slopes, $b_\mathrm{even}$ and $b_\mathrm{odd}$, give both probabilities: $p_\mathrm{pers} = 2d\,(b_\mathrm{even} - b_\mathrm{odd})$ and $p_\mathrm{iso} = (4/3)\,d\,b_\mathrm{even} - p_\mathrm{pers}$.

Warren writes these probabilities as *α* and *β*; Völva's report gives them in words to avoid confusion with the breadth *β*. For a given breadth, first-order theory overestimates the probability as it grows, so above {{c.FAULT_FIRST_ORDER_MAX}} Völva uses a calibration curve from its own forward model, a Hendricks–Teller recursion (Hendricks and Teller, 1942; Treacy, Newsam and Deem, 1991), blending the two between half that value and that value. Above {{c.FAULT_MAX}} no probability is quoted in the headline: the integral-breadth approach is out of its depth, and the stacking needs refining.

For the bundled P3 example, made with *L*<sub>c</sub> = 20 nm, *L*<sub>ab</sub> = 40 nm and *B*<sub>rod</sub> = 0.02 nm<sup>−1</sup>, Völva finds *L*<sub>c</sub> = {{p3.Lc}} nm, *L*<sub>ab</sub> = {{p3.Lab}} nm, *B*<sub>rod</sub> = {{p3.Brod}} nm<sup>−1</sup> and Λ<sub>c</sub> = {{p3.Lambda}} nm. With *d* = {{p3.d}} nm, that is a twin probability of {{p3.p.twin}} or an isolated-inversion probability of {{p3.p.inversion}}.

> **Derivation.** The two-layer results follow from Warren's first-order rod breadths: in units of 1/*d*, a persistent fault with probability *p* gives 1.5*p*/2 on *l*-even rods and 0.5*p*/2 on *l*-odd rods, and an isolated fault gives 1.5*p*/2 on both. So $d\,b_\mathrm{even} = 0.75\,p_\mathrm{pers} + 0.75\,p_\mathrm{iso}$ and $d\,b_\mathrm{odd} = 0.25\,p_\mathrm{pers} + 0.75\,p_\mathrm{iso}$. Subtracting gives $p_\mathrm{pers} = 2d\,(b_\mathrm{even} - b_\mathrm{odd})$, and the first equation then gives $p_\mathrm{iso}$. For ABC stacking the coefficients are 1 for twins and 1.5 for inversions, so $B_\mathrm{rod} = p_\mathrm{twin}/2d$ or $1.5\,p_\mathrm{inv}/2d$.

<a id="fault-tests"></a>

## How far to trust it

Other things also broaden reflections differently: unequal layer spacings, anisotropic strain, and overlap at high angle. Völva only calls a sample *Faulted* when the evidence separates faulting from these.

- **Projection test.** The affected lines follow *F*: the χ² of their residuals from the fit has *p* ≥ {{c.PROJECTION_TEST_P}}.
- **Unaffected test.** The 00l and hk0 lines follow the size model by the same test.
- **Control test.** A *control* line (*h* − *k* = 3*n*, *l* ≠ 0) feels no faults, but does feel a strain coupling the *a* and *c* directions, which broadens the affected lines in nearly the pattern faults do, and exactly that pattern for lines of one in-plane spacing (Stephens, 1999). If a control line agrees with the fault-free model within {{c.CONTROL_AGREEMENT}} standard uncertainties, the broadening of the affected lines is faults, not that strain, unless a fit of faults and strain together to every line still finds the strain. A control line counts only if it could have shown the strain: it must be strong enough, clear of its neighbours' tails, and broadened enough by such a strain to be seen.
- **Joint fit.** Where no control line can decide, faults and cross strain are fitted together, and faulting is accepted only if cross strain alone is rejected and the fault term survives.
- **Shift test (ABC).** Isolated inversions shift the lines with *l* ≡ 1 and *l* ≡ 2 (mod 3) in opposite directions; twins hardly shift them. If such shifts are found, isolated inversions are favoured; otherwise both probabilities stand. The shifts are small beside laboratory breadths, so the test is weak.
- **Parity test (two-layer).** Lines with odd *l* broader than lines with even *l* are explained by neither fault type, and are reported as such.

<a id="in-plane"></a>

### A caution about the in-plane size

An in-plane strain broadens lines of one in-plane spacing almost exactly as the in-plane size does, so only lines at a second in-plane spacing (300 beside 110, for example) tell them apart. In a laboratory Cu Kα scan of a P3-type oxide, the in-plane size often rests on 110 alone. Völva then says so: the fault values hold only if those lines are broadened by size alone, which the data cannot establish. That caution appears in the headline of the bundled example.

## The verdicts

| Verdict | When |
|---|---|
| Faulted | the fault term exceeds {{c.FAULT_SIGNIFICANCE}} standard uncertainties, the tests pass, and the probability is in range |
| Faulting likely, not separated from strain | as above, but no control line or joint fit separates faults from cross strain; Λ<sub>c</sub> is a lower bound and the probabilities upper bounds |
| hkl-dependent broadening not explained by faulting | a χ² test fails, or odd lines are broader than even ones |
| Faulting beyond the integral-breadth range | a probability above {{c.FAULT_MAX}} |
| No faulting resolved | the fault term is within {{c.FAULT_SIGNIFICANCE}} standard uncertainties of zero |
| Faults not assessed | fewer than {{c.MIN_FAULT_UNAFFECTED}} unaffected or {{c.MIN_FAULT_AFFECTED}} affected single lines |

ABC stacking has one more rule. A spread of crystallite shapes gives unfaulted powders a small apparent fault term, so a fault term with *d B*<sub>rod</sub> below {{c.FAULT_DETECTION_DB_ABC}} (a twin probability below {{c.FAULT_FLOOR_TWIN}}) is reported as *No faulting resolved* unless a control line agrees with the size model. The bundled example sits just below that floor (*d B*<sub>rod</sub> = {{p3.dB}}), so its *Faulted* verdict rests on its control line agreeing.

With a stacking model, no overall Scherrer or mean size is quoted, because those assume one size for every reflection.

## In Völva

Turn the analysis on in *Edit phases and stacking…*: *From the space group* takes ABC stacking for *R*3̄*m* and *R*3*m* and two-layer stacking for *P*6<sub>3</sub>/*mmc* and *P*6<sub>3</sub>*mc*; the other two choices set it by hand. The *Faults* tab shows the fault plot and the breadths against *φ*; the *Results* tab adds the families table and a checklist of the tests that decided the verdict. The [README's section on the fault analysis](../../README.md#the-fault-analysis) gives every rule and threshold.
