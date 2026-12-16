# Phases and indexing

<a id="phases"></a>

Without a phase, Völva treats every fitted peak as a single reflection of the sample and uses them all. That is fine for a clean, single-phase cubic pattern. It goes wrong when two reflections overlap in one peak, when a second phase or an impurity contributes lines, or when you need to know which reflection is which to see anisotropy. Giving Völva the phase, as a CIF or as a cell and space group, fixes all three.

<a id="indexing"></a>

## What indexing does

From the cell and space group, Völva lists every reflection the space group allows in the scan range, at the angle Bragg's law gives from its spacing *d*<sub>hkl</sub>. When the CIF has atoms, it also calculates each line's powder intensity:

$$
I_{hkl} \propto |F_{hkl}|^2\; m_{hkl}\; \frac{1 + \cos^2 2\theta}{\sin^2\theta\,\cos\theta}
$$

where *F*<sub>hkl</sub> is the structure factor summed over every atom in the cell, *m*<sub>hkl</sub> the multiplicity (how many symmetry-equivalent reflections fall at the same angle) and the last factor the Lorentz–polarisation factor for an unpolarised beam. Intensities let Völva tell a line that matters from one too weak to affect a peak.

Real patterns are rarely exactly where the cell says. A sample surface a little above or below the diffractometer's axis, a common error in Bragg–Brentano geometry, shifts every peak by

$$
\Delta 2\theta = p\cos\theta
$$

for some constant *p* (Völva fits it in degrees of 2*θ*). Völva fits *p* from the peaks that have only one possible reflection nearby, at least {{c.MIN_DISPLACEMENT_LINES}} of them, and refits without any outliers. Then it assigns each fitted peak.

| Status | Meaning | Used? |
|---|---|---|
| single | one reflection, or several at the same *d*, of one phase | yes, if of the first phase |
| composite | two or more reflections of one phase that one fitted peak cannot separate | no |
| ambiguous | reflections of more than one phase within the peak's width | no |
| unindexed | no reflection within the tolerance: another phase, or a wrong cell | no |
| excluded range | inside a 2*θ* range you chose to leave out | no |

A composite peak is left out because its breadth is partly the separation of its components, not the sample's broadening: using it would give too small a size. The [README](../../README.md#indexing) gives the exact tolerances.

<a id="guided"></a>

## Guided fitting

Detection can miss a weak line, or one sitting on the tail of a stronger neighbour. Once the phase is known, Völva fits each missed line of the first phase at its calculated position, with its centre held within {{c.GUIDED_CENTRE_FWHM}} × the expected FWHM of that position. Because the cell fixes where to look, there is no search, and so no "look-elsewhere" penalty, so a guided line needs a fitted area of only {{c.GUIDED_AREA_SIGMA}} standard errors, against {{c.MIN_AREA_SIGNIFICANCE_ACCEPT}} for a peak found by detection. A guided fit must also be at least {{c.MIN_FWHM_FRACTION_OF_INSTRUMENT}} × the expected FWHM wide, and lines are not tried within one FWHM of another line, within three FWHMs of a fitted peak, or below {{c.GUIDED_MIN_INTENSITY}} % of the phase's strongest calculated line. A line that fails is reported as not detected, never as having zero breadth.

<a id="excluded-ranges"></a>

## Excluded ranges

Some features have no place in the analysis: a sample-holder peak, an impurity line you can't index, a detector artefact. Add a 2*θ* range in the phases window, with a reason. Peaks inside it are still fitted, so they don't distort their neighbours, but not used, and the Methods text gives each range with its reason.

<a id="cifs"></a>

## Reading CIFs

CIFs from different programs and databases vary a lot. Völva reads them with gemmi, after repairing common faults (non-ASCII characters, unquoted space-group names, repeated block names, the reverse rhombohedral setting), and notes each repair. Two checks deserve a mention.

- **The symmetry operators decide the space group** when a file lists them, because they fix the setting (rhombohedral or hexagonal axes, origin choice) that a symbol alone may not.
- **The cell must have the symmetry of the space group.** A cell within 0.1 % (lengths) and 0.1° (angles) of it is made exact, with a note. One further off is refused: NIST's own cell block for SRM 1979 gives γ = 90° for hexagonal ZnO. When this happens the phases window puts the file's cell and space group in the form, so that you can correct the one that is wrong; with the space group unchanged, the file's atoms are kept.

<a id="tab-reflections"></a>

## In Völva

*Edit phases and stacking…* (Ctrl+P) takes CIFs, dropped on the window or chosen, or a cell and space group typed in. The first phase is the one analysed; the others only label peaks. Leave out a phase that is not in the sample: every line of every phase counts, whatever its intensity.

The *Reflections* tab lists every fitted peak with its 2*θ*, hkl, status, family (for layered structures), FWHM, *η*, the ratio of its breadth to the instrument's, its Scherrer size and any flags. Untick a peak to leave it out, or type an hkl label; the results update straight away, and your choices are kept when you press **Analyse** again. A choice whose peak is no longer fitted is dropped, with a warning that gives its position.
