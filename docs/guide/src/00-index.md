# A guide to Longstone

<a id="contents"></a>

Longstone measures crystallite size and microstrain from the breadths of powder diffraction peaks. This guide explains how: where peak breadth comes from, how a peak is measured, how the instrument's share is removed, and how six methods turn what is left into a size and a strain. It is written for final-year undergraduates and MSc students who know Bragg's law and a little statistics. Boxes marked **Derivation** take the mathematics further for anyone who wants it; you can skip them on a first read.

Each chapter ends with what Longstone does in practice, and the worked examples use the patterns that come with Longstone, so you can open the same files and get the same numbers. In the application, **F1** or the **?** beside the tabs opens the part of this guide that explains the tab you are on, beside your results; *Help ▸ Longstone guide* opens these contents. Some tabs hold several views: *Pattern ▸ Peak* means the *Peak* view under the *Pattern* tab.

## Contents

1. [Why diffraction peaks have width](01-peak-width.md): size, strain and the instrument, and why reciprocal units help
2. [Peak shapes and breadths](02-peak-shapes.md): Gaussian, Lorentzian, Voigt and pseudo-Voigt; FWHM and integral breadth
3. [From counts to fitted peaks](03-counts-to-peaks.md): background, counting noise, peak detection and fitting
4. [The instrument and its correction](04-instrument.md): line-profile standards, the Caglioti curve and Voigt deconvolution
5. [Crystallite size](05-size.md): the Scherrer equation, column lengths and the constant *K*
6. [Microstrain](06-strain.md): what "strain" means here, and how it broadens a line
7. [The six methods](07-methods.md): Scherrer, single-line, Monshi, Williamson–Hall, Voigt Williamson–Hall and Halder–Wagner
8. [Uncertainties and verdicts](08-uncertainty.md): Monte Carlo errors, calibration systematics and lower bounds
9. [Phases and indexing](09-phases.md): assigning reflections, overlaps and guided fits
10. [Stacking faults in layered structures](10-stacking-faults.md): reflection families, rods and fault probabilities
11. [Worked examples](11-worked-examples.md): three analyses from start to finish
12. [Symbols](12-symbols.md): every symbol used, with its units
13. [References](13-references.md)

## How to read it

If you are new to line-profile analysis, read chapters 1 to 7 in order, then work through the first example in chapter 11 with Longstone open. Chapters 8 to 10 can wait until you need them: chapter 8 when a result says "lower bound" or "not resolved", chapter 9 when you add a phase, chapter 10 for layered materials.

The [README](../../README.md) is the reference for every rule and threshold Longstone applies; this guide is the explanation behind them. Where the two seem to disagree, the README and the code are right, and the guide needs fixing: please open an issue.
