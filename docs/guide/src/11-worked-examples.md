# Worked examples

<a id="examples"></a>

These examples use the synthetic patterns in Longstone's `examples` folder. They were made with known sizes and strains, so you can check every answer against the truth. They are for learning and for checking an installation, never reference data. The numbers below were computed by Longstone itself when this guide was built, so if your copy gives different numbers, something has changed: tell us.

<a id="example-instrument"></a>

## 1. An instrument profile from a standard

1. On the instrument card, press **New from standard…**, choose *LaB6 (NIST SRM 660c)* and, optionally, note the optics.
2. Press **Choose the standard's pattern…** and open `SYNTHETIC_LaB6_standard.xy`.
3. Open the *Instrument* tab. Longstone has fitted {{inst.npeaks}} peaks between {{inst.lo}}° and {{inst.hi}}° 2*θ*. The Caglioti curve is *H*<sup>2</sup> = *U* tan<sup>2</sup>*θ* + *V* tan *θ* + *W*, with *U* = {{inst.U}}, *V* = {{inst.V}} and *W* = {{inst.W}} square degrees, and *η* = {{inst.eta}}.
4. Check that the standard's points lie on the curves and that the position check passed (it is in the log). Then save the profile with *File ▸ Save instrument profile*.

The same profile is supplied ready-made as `SYNTHETIC_LaB6_profile.json`; load it with **Load…** for the next three examples.

<a id="example-size"></a>

## 2. Size only

1. Load the profile, then **Open pattern…** and choose `SYNTHETIC_CeO2_Lvol34nm.xy`.
2. Press **Analyse**.

The verdict is "{{so.verdict}}", and the headline reads: *{{so.headline}}*

Three things show that the broadening is all size:

- the Monshi slope is {{so.monshi.slope}}, consistent with 1;
- the Williamson–Hall strain is {{so.wh.strain}} (the headline's looser limit is Halder–Wagner's, whose intercept is less tightly fixed);
- the per-reflection Scherrer sizes scatter about one value instead of falling with angle.

The pattern was made with *L*<sub>vol</sub> ≈ 34 nm, and the sizes from all six methods lie in the narrow range the headline gives.

![Williamson–Hall plot of the size-only CeO2 example](fig/ex_size_only_wh.png)

*A flat Williamson–Hall plot: breadth does not grow with angle, so there is no strain.*

<a id="example-strain"></a>

## 3. Size and strain

1. Open `SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy` and press **Analyse**.

This time the verdict is "{{ss.verdict}}", and the headline reads: *{{ss.headline}}*

![The strained CeO2 pattern with its fit and residuals](fig/ex_pattern.png)

*The* Pattern ▸ Whole pattern *tab: data, background, the fitted profile, the peaks used, and the residuals in units of the counting noise.*

Work through the evidence for strain:

- **The Scherrer sizes fall with angle,** from {{ss.scherrer.first}} nm at {{ss.scherrer.first_tt}}° to {{ss.scherrer.last}} nm at {{ss.scherrer.last_tt}}°: open *Size by reflection*.
- **The Monshi slope is {{ss.monshi.slope}},** well above 1.
- **The Williamson–Hall plot rises** with a slope of {{ss.wh.slope}}.

So the Scherrer sizes are lower bounds, and the headline moves to Voigt Williamson–Hall: {{ss.voigt_wh.size}} nm and {{ss.voigt_wh.strain}}, against the *L*<sub>vol</sub> ≈ 34 nm and *e* ≈ 0.106 % the pattern was made with. Halder–Wagner agrees on the size ({{ss.hw.size}} nm) and gives a somewhat higher strain ({{ss.hw.strain}}); plain Williamson–Hall, which adds the breadths, gives a larger size and a smaller strain ({{ss.wh.size}} nm, {{ss.wh.strain}}), as [chapter 7](07-methods.md) explains.

Now look at one peak. Open the *Pattern ▸ Peak* tab and step to the 311 reflection at {{pk.tt}}°.

![The 311 reflection of the strained example](fig/ex_peak.png)

*One reflection with its Kα<sub>1</sub> and Kα<sub>2</sub> components and residuals in σ. The numbers in the box are those of the table in [chapter 4](04-instrument.md).*

[Chapter 4](04-instrument.md#worked-311) takes this peak through the instrument correction step by step.

<a id="example-faults"></a>

## 4. A faulted layered oxide

`SYNTHETIC_P3_faulted.xy` is a synthetic layered oxide with ABC stacking (*a* = 2.89 Å, *c* = 16.8 Å), described here in *R*3̄*m*, the O3 setting; real P3-type oxides are *R*3*m*, and Longstone treats both as ABC stacking. It was made with *L*<sub>c</sub> = 20 nm, *L*<sub>ab</sub> = 40 nm and ABC stacking faults giving a rod breadth *B*<sub>rod</sub> = 0.02 nm<sup>−1</sup>.

1. Load the profile and open `SYNTHETIC_P3_faulted.xy`.
2. Open *Edit phases and stacking…*, choose *Or enter a cell and space group*, and enter *a* = *b* = 2.89, *c* = 16.8, *α* = *β* = 90, *γ* = 120 and the space group `R -3 m`. Press **Add phase**.
3. Under *Stacking faults*, choose *From the space group*, then **Apply** and **Analyse**.

The verdict is "{{p3.verdict}}", and the headline reads: *{{p3.headline}}*

![The layered example's pattern](fig/ex_p3_pattern.png)

*The* Pattern ▸ Whole pattern *tab for the layered example.*

The *Faults* tab shows why. The affected lines lie on a line through the origin of the fault plot; the 00l and hk0 lines lie near zero. This example sits just below the detection floor for ABC stacking ([chapter 10](10-stacking-faults.md)), so its verdict also rests on the control line 116 agreeing with the size model.

Compare the results with what the pattern was made from:

| | Made with | Longstone |
|---|---|---|
| *L*<sub>c</sub> / nm | 20 | {{p3.Lc}} |
| *L*<sub>ab</sub> / nm | 40 | {{p3.Lab}} |
| *B*<sub>rod</sub> / nm<sup>−1</sup> | 0.02 | {{p3.Brod}} |
| Λ<sub>c</sub> / nm | 50 | {{p3.Lambda}} |
| twin probability | 2 × {{p3.d}} × 0.02 | {{p3.p.twin}} |

The headline's caution is the one described in [chapter 10](10-stacking-faults.md#in-plane): the only hk0 line in this scan is 110, so an in-plane strain could not be told from the in-plane size.

## On the command line

The same analyses run without the window, for example:

```
longstone-cli analyse examples/SYNTHETIC_CeO2_Lvol34nm_strain0.106pc.xy --profile examples/SYNTHETIC_LaB6_profile.json -o results
```

`longstone-cli analyse --help` lists the options, including phases and stacking.
