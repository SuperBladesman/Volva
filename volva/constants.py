"""Physical constants, reference data and default settings."""

from __future__ import annotations

# ---------------------------------------------------------------------------
# X-ray wavelengths (nm). SOURCED: International Tables for Crystallography
# Vol. C, Table 4.2.2.1. Ratio = I(Ka2)/I(Ka1); 0.5 is the usual approximation,
# not a value from that table.
# Wavelengths read from an XRDML file override these values.
# ---------------------------------------------------------------------------
WAVELENGTHS = {
    "Cu Ka": {"ka1": 0.1540562, "ka2": 0.1544390, "ratio": 0.5},
    "Co Ka": {"ka1": 0.1788965, "ka2": 0.1792850, "ratio": 0.5},
    "Fe Ka": {"ka1": 0.1936042, "ka2": 0.1939980, "ratio": 0.5},
    "Cr Ka": {"ka1": 0.2289700, "ka2": 0.2293606, "ratio": 0.5},
    "Mo Ka": {"ka1": 0.0709300, "ka2": 0.0713590, "ratio": 0.5},
    "Ag Ka": {"ka1": 0.0559407, "ka2": 0.0563798, "ratio": 0.5},
}

# ---------------------------------------------------------------------------
# Size conventions. Völva measures INTEGRAL BREADTH (area / height) of the
# sample profile. With K = 1 the Scherrer equation then gives the
# volume-weighted mean column length L_vol (Stokes & Wilson, 1942), which is
# the quantity certified for NIST SRM 1979. For spheres of diameter D,
# L_vol = 3D/4, so D = (4/3) L_vol (Langford & Wilson, J. Appl. Cryst. 11,
# 102, 1978). SOURCED.
# ---------------------------------------------------------------------------
SIZE_CONVENTIONS = {
    "L_vol (volume-weighted column length, K = 1)": 1.0,
    "Sphere diameter (K = 4/3)": 4.0 / 3.0,
}
DEFAULT_SIZE_CONVENTION = "L_vol (volume-weighted column length, K = 1)"

# ---------------------------------------------------------------------------
# Line-profile standards (cubic). Used only for a position sanity check
# (wavelength / zero-shift), never for the width calibration itself.
# LaB6: SOURCED, the NIST SRM 660c certificate. Si: a nominal silicon lattice
# parameter, not taken from a particular certificate; adequate for the check,
# which matches peaks within 0.3°.
# ---------------------------------------------------------------------------
STANDARDS = {
    "LaB6 (NIST SRM 660c)": {"a_nm": 0.4156826, "lattice": "cubic_P"},
    "Si (NIST SRM 640 series)": {"a_nm": 0.5431, "lattice": "cubic_Fd3m"},
    "Other / skip position check": None,
}
DEFAULT_STANDARD = "LaB6 (NIST SRM 660c)"

# ---------------------------------------------------------------------------
# Defaults
#
# Each acceptance default is marked SOURCED, with its reference, or UNSOURCED,
# with what it was set on. The README table "Thresholds and where they come
# from" matches this list. Thresholds still written into the code, rather than
# here, are listed in docs/THRESHOLDS.md.
# ---------------------------------------------------------------------------

# UNSOURCED. 0.8 in volva-xrd (3.x defined 0.8 but did not apply it), 0.65 in
# 4.0, 0.90 from 4.1; no measurement or reference is recorded for the value.
# Weak peaks with a lower R² are still accepted if their residuals are within
# counting noise (MAX_CHI2_RED_WEAK).
DEFAULT_MIN_R2 = 0.90            # minimum R^2 for an accepted sample peak fit

# UNSOURCED. Stricter than for samples because standard peaks are strong
# (4.0 used 0.7); no measurement or reference is recorded for the value.
DEFAULT_STD_MIN_R2 = 0.95        # minimum R^2 for an accepted standard peak

# UNSOURCED. 4.0 required a 5σ height-to-noise ratio; 4.1.2 made the test the
# net peak area over the local counting noise and kept 5σ. On four real
# patterns, 3σ and 5σ selected the same peaks (CHANGELOG, 4.1.2).
DEFAULT_PROMINENCE_SIGMA = 5.0   # detection: net peak area above a local baseline, in counting-noise σ

# UNSOURCED (4.1.2). Despite the name, the test is on the fitted area (the
# amplitude of the pseudo-Voigt is its area), in standard errors: a group
# member below it is treated as spurious, removed, and the group refitted.
MIN_AMPLITUDE_SIGNIFICANCE = 3.0  # below this a group member is treated as spurious and removed

# UNSOURCED (4.1.2). Equal to the detection default above; no other reason is
# recorded.
MIN_AREA_SIGNIFICANCE_ACCEPT = 5.0  # an accepted peak needs its fitted area >= this many standard errors

# UNSOURCED (4.1.2). The physical limit is 1: a sample peak cannot be narrower
# than the instrument profile. The margin below 1 allows for the error in a
# fitted width, but no measurement is recorded for 0.7. The limit is never
# less than 1.5 scan steps (pipeline.py).
MIN_FWHM_FRACTION_OF_INSTRUMENT = 0.7  # sample peaks narrower than this x instrument FWHM are spurious

# UNSOURCED (4.1.2). Residuals consistent with counting noise give a reduced
# chi-square near 1; 1.5 is the margin allowed. No measurement is recorded.
MAX_CHI2_RED_WEAK = 1.5         # a fit with residuals within counting noise is adequate even if R² is low

# UNSOURCED. A floor for detection, as a fraction of the strongest peak; the
# 5σ significance test above does the real work. 4.0 detected at 0.05 of the
# maximum (its introduction said 0.01). No measurement is recorded for 0.01.
DEFAULT_MIN_REL_HEIGHT = 0.01    # detection floor, fraction of the strongest peak

# UNSOURCED. Introduced in 3.1 (November 2025) as "sample width < 20 % of
# instrumental" and kept since. A reflection below it is flagged as near the
# resolution limit, and the ratio sets the largest measurable size. If more
# than half the reflections are near the limit or unresolved, the headline
# becomes a 2σ lower bound and no mean is reported (diagnostics.py). Whether a
# single reflection gives a size or only a bound is decided separately, by a
# 2σ test on its sample breadth (correction.py).
DEFAULT_RESOLUTION_RATIO = 1.2   # beta_obs / beta_inst below this -> near the resolution limit

# UNSOURCED. No convergence study is recorded for the number of draws.
DEFAULT_MC_SAMPLES = 2000        # Monte Carlo draws for uncertainty propagation

# Not a threshold: any fixed seed makes the output reproducible.
DEFAULT_SEED = 20260924          # fixed seed: identical input -> identical output

# UNSOURCED. Three points are the fewest that leave one residual degree of
# freedom for a two-parameter straight line.
MIN_PEAKS_LINEAR = 3             # minimum peaks for W-H, H-W, Voigt W-H
MIN_PEAKS_MONSHI = 3

# Background (SNIP) half-width limits, degrees 2theta.
# The SNIP algorithm is SOURCED (Ryan et al., Nucl. Instrum. Methods B 34, 396,
# 1988). These limits and the factor are UNSOURCED: set by judgement in 4.1.0,
# when the width moved from points to degrees (audit item C5).
BG_MIN_HALF_WIDTH = 0.8
BG_MAX_HALF_WIDTH = 6.0
BG_WIDTH_FACTOR = 2.5            # half-width = factor x 75th-percentile FWHM of the strongest peaks

# UNSOURCED. A relative uncertainty of 3 % of the instrument Gaussian and
# Lorentzian widths, added in quadrature to the uncertainty from the
# calibration scatter (instrument.py, sigma_G and sigma_L). It is added in
# every case, not only when the calibration residuals are smaller.
INST_REL_UNC_FLOOR = 0.03

# UNSOURCED (4.1.1). A standard peak whose η sits at 0 or 1 is censored and
# its fitted error (about 1e-5) means nothing, so it is given this uncertainty
# and so down-weighted in the η trend.
ETA_BOUND_UNC = 0.15        # uncertainty assigned to a standard peak whose eta hit 0 or 1 (censored)

# ---------------------------------------------------------------------------
# Indexing against a CIF or cell (4.2; volva/indexing.py). Used only when the
# user gives one or more phases; without them nothing below is read.
# ---------------------------------------------------------------------------

# UNSOURCED. A fitted peak is assigned to a reflection that lies within 3 s.u.
# of the fitted centre (a statistical convention) or within 0.25 x the observed
# FWHM, whichever is larger (judgement: a quarter of the width allows for a
# cell or displacement error that the fit's own s.u. does not cover).
INDEX_TOL_SIGMA = 3.0
INDEX_TOL_FWHM = 0.25

# UNSOURCED. A tolerance set by a poorly determined centre (3 s.u.) never
# exceeds half the observed FWHM: a line further than that from the fitted
# centre is not the peak's line.
INDEX_TOL_MAX_FWHM = 0.5

# UNSOURCED. Every line within 1.0 x the observed FWHM of a fitted peak's
# centre is a component of that peak, unless another fitted peak lies nearer
# to it; two or more components make the peak composite (one phase) or
# ambiguous (more than one). A Rayleigh-like convention, to be tested on the
# synthetic composites in the 4.2 validation.
UNRESOLVED_FWHM = 1.0

# UNSOURCED (judgement, from the SRM 1979 15 nm data, where 315 + 322 at 0.13° apart
# was fitted as one line). A line of the same phase within 2 x the observed FWHM
# that no fitted peak owns is inside the peak's tails and swells its fitted
# breadth; when its calculated intensity is at least 10 % of the line's (or no
# intensities are known) the peak is composite, and its breadth is not used.
BLEND_FWHM = 2.0
BLEND_MIN_INTENSITY = 0.10

# UNSOURCED (judgement, from the SRM 1979 60 nm data, where 112 and 201, 0.26° apart
# and 0.018° wide, each fell inside the other's 0.3° minimum window and both fits
# failed). A group's fitting window stops 3 x a neighbouring candidate's estimated
# FWHM short of it, where a Lorentzian tail is below 3 % of its height and the
# window's linear background takes up the rest.
WINDOW_CLEAR_FWHM = 3.0
# Same origin: candidates are fitted together when one's core (its centre +- 1 x its
# FWHM) lies inside the other's fitting window (UNSOURCED, judgement).
WINDOW_MERGE_CORE_FWHM = 1.0

# UNSOURCED. The specimen-displacement correction, delta(2theta) = p cos(theta),
# is fitted only from at least this many single lines, so that it is not set
# by one or two lines.
MIN_DISPLACEMENT_LINES = 3

# UNSOURCED. For the displacement fit, a peak is paired with a line only if
# that line is the only one within 0.2 degrees (or within the composite window,
# if wider). 0.2 degrees is the shift at low angle of a specimen about 0.4 mm
# off the focusing circle of a 240 mm goniometer, 2s cos(theta)/R.
DISPLACEMENT_SEARCH_DEG = 0.2

# UNSOURCED (statistical convention). A line whose residual from the first
# displacement fit exceeds 3 x the robust scatter (1.4826 x the median absolute
# deviation, or the median position s.u. if larger) is left out of the refit.
DISPLACEMENT_OUTLIER_SIGMA = 3.0

# Not a threshold: a calculated intensity below this fraction of the phase's
# strongest line is a numerical zero (an extinction of the structure), and the
# reflection is not listed as a line.
INDEX_NIL_INTENSITY = 1e-6

# ---------------------------------------------------------------------------
# Guided fitting (4.2)
# ---------------------------------------------------------------------------
# UNSOURCED (detection convention). A line fitted at its calculated position is
# accepted when its fitted area is at least 3 standard errors, against 5 for a
# peak found by blind detection. The lower bar is allowed because the cell fixes
# the position, so there is no search over positions and no look-elsewhere
# penalty. Every other acceptance test is the same as for a detected peak.
GUIDED_AREA_SIGMA = 3.0

# UNSOURCED (judgement). A guided fit is attempted only for lines whose calculated
# intensity is at least 0.5 % of the phase's strongest line, so that a cell with
# many weak reflections does not turn into hundreds of fits on the background.
# A phase given by a cell alone has no intensities, and every line is tried.
GUIDED_MIN_INTENSITY = 0.5

# UNSOURCED (judgement, the same as INDEX_TOL_FWHM). A guided fit holds the
# centre within 0.25 x the expected FWHM of the displacement-corrected
# calculated position; a fit that ends on that limit is not accepted.
GUIDED_CENTRE_FWHM = 0.25

# ---------------------------------------------------------------------------
# Stacking faults (4.2): families and the family fit
# ---------------------------------------------------------------------------
# UNSOURCED. A fault assessment needs at least two unaffected and two affected
# single lines: the fewest that leave one degree of freedom for the
# three-parameter fit (L_c, L_ab and the rod breadth).
MIN_FAULT_UNAFFECTED = 2
MIN_FAULT_AFFECTED = 2

# PROVISIONAL (the forward-model check of the 4.2 design note; to be replaced by
# the validation in VALIDATION.md). In ABC stacking, affected lines with |l| = 1
# (101, 021) sit on the diffuse streak near hk0, which distorts their breadth,
# so they are reported but left out of the fault fit.
FAULT_MIN_L = 2

# Not a threshold: the number of Monte Carlo draws used for the uncertainties of
# the family fit (each draw refits the model to one draw of every line's
# Lorentzian and Gaussian breadths). Capped by the analysis's own draw count.
FAMILY_MC_DRAWS = 400
# Not a threshold: below this many draws the family fit's Monte Carlo uncertainties are meaningless,
# so the stacking-fault analysis is not run (a warning says so).
FAMILY_MC_MIN = 50

# ---------------------------------------------------------------------------
# Stacking faults (4.2): converting and testing the fault term
# ---------------------------------------------------------------------------
# SOURCED, PROVISIONAL. Rod breadth in L (units of 1/d) per unit fault probability,
# times 2: twin faults 1, deformation (isolated inversion) faults 1.5 in ABC
# stacking; in two-layer stacking growth (persistent) faults 1.5 on l even and
# 0.5 on l odd, deformation (isolated) faults 1.5 on both. Warren (1969),
# X-ray Diffraction, ch. 13, for the fcc and hcp analogues; derived for MO2 slabs
# in the 4.2 design note and checked against the built-in recursion (tests).
# Provisional until the validation (VALIDATION.md) repeats the check with DIFFaX.
FAULT_COEFF_TWIN = 1.0
FAULT_COEFF_INVERSION = 1.5
FAULT_COEFF_PERSISTENT_EVEN = 1.5
FAULT_COEFF_PERSISTENT_ODD = 0.5
FAULT_COEFF_ISOLATED = 1.5

# PROVISIONAL, from the validation grid (#65, VALIDATION.md section 7). In ABC stacking a fault
# term below this rod breadth per layer (d x B_rod; twin probability 2 d B_rod) is not reported as
# faulting, however many sigma it is, unless control lines agree with the fault-free model: on 27 unfaulted explicit-stack patterns (disc crystallites,
# lognormal thickness and diameter, log-SD 0.4) the 95th percentile of d B_rod was 0.0114. A spread
# of crystallite shapes broadens the lines between 00l and hk0 beyond what any single-shape size
# model predicts, and that excess projects into the fault term. Two-layer stacking has the parity
# test, which this offset does not affect, and no floor.
FAULT_DETECTION_DB_ABC = 0.012

# PROVISIONAL (forward-model check, design note section 2). Up to this
# probability the first-order conversion is used (bias <= 5 %); above it, the
# calibration curve from the built-in recursion.
FAULT_FIRST_ORDER_MAX = 0.05

# PROVISIONAL (forward-model check: fits scatter by +-15 % near 0.2). Above this
# probability Völva does not report one, and recommends a full fault refinement.
FAULT_MAX = 0.20

# UNSOURCED (statistical convention, matching 4.1's 2-sigma rule). The fault
# term is resolved when it exceeds 2 standard deviations of its Monte Carlo
# distribution.
FAULT_SIGNIFICANCE = 2.0

# UNSOURCED (the same level as 4.1's anisotropy test). The affected lines follow
# |l|/(c d*) when the chi-square of their residuals has p >= 0.01; the
# unaffected lines follow the size model by the same test.
PROJECTION_TEST_P = 0.01

# UNSOURCED (statistical convention). A control line agrees with the size model
# when its excess Lorentzian breadth is within 2 sigma of zero.
CONTROL_AGREEMENT = 2.0

# UNSOURCED. The shift test refines the cell and the specimen displacement from
# the unaffected lines, so it needs at least three of them.
SHIFT_MIN_UNAFFECTED = 3

# UNSOURCED (statistical convention). The l = 1 and l = 2 (mod 3) affected lines
# are shifted in opposite directions when their mean shifts, in units of each
# line's breadth, differ by more than 2 sigma and have opposite signs.
SHIFT_TEST_SIGMA = 2.0

# UNSOURCED (statistical convention). In two-layer stacking the l even and l odd
# affected lines have different fault slopes when the slopes differ by more
# than 2 sigma.
PARITY_TEST_SIGMA = 2.0

# Isotropic strain term in the family fit (4.2): kept when an F-test gives p below this
# (UNSOURCED: a conventional 1 % level) and the lines span at least this factor in d*
# (UNSOURCED: below it, S d* and the size term are nearly collinear).
FAMILY_STRAIN_P = 0.01
FAMILY_STRAIN_DSTAR_SPAN = 1.5

# UNSOURCED (judgement). The joint fault and cross-strain fit (#59) is tried only when
# the lines' in-plane d* (|hk|) spread by at least 30 % of its mean; with one |hk| the
# fault and cross-strain terms are exactly proportional.
JOINT_DXY_SPREAD = 0.3
# Faults are separated from a cross strain when cross strain alone is rejected at this p (chi-square
# difference on as many d.o.f. as fault terms): 0.0455 is the two-sided 2 sigma of FAULT_SIGNIFICANCE.
JOINT_P = 0.0455
# Crystallite shape: the cylinder replaces the default ellipsoid only when its Akaike criterion is lower
# by more than this (Burnham & Anderson, 2002, Model Selection and Multimodel Inference, 2nd edn: models within 2
# of the best have substantial support).
SHAPE_DELTA_AIC = 2.0

# UNSOURCED (judgement; the design note's "affected lines merge" condition, a caution). When at
# least half the affected lines would be wider than the gap to their nearest line at
# the fitted fault broadening, line-by-line breadths no longer measure the faults.
MERGE_FRACTION = 0.5

# UNSOURCED (set on synthetic P3 patterns built on the family model, 16 noise
# draws; to be checked in the validation). The Monte Carlo spread of a line's
# Lorentzian breadth comes from the fit's covariance, which understates it for
# weak lines and ignores the error of the pseudo-Voigt approximation. In the
# family fit and its tests each line's standard deviation is therefore at least
# 5 % of its breadth, and is scaled up by 50 / (area significance) for lines
# whose fitted area is below 50 standard errors.
LINE_SIGMA_FLOOR = 0.05
LINE_SIGMA_SNR_REF = 50.0

# UNSOURCED (judgement, from synthetic P3 patterns at B_rod = 0.06 nm^-1). A
# control line within 2 x the predicted FWHM (taken as Lorentzian) of an affected line of
# the same phase sits on that line's tail, which the background and its own fit
# absorb; it is left out of the control test.
CONTROL_CLEARANCE = 2.0

# ---------------------------------------------------------------------------
# Interpretation (moved from diagnostics.py in 4.2, #4; values unchanged from 4.1.3)
# ---------------------------------------------------------------------------
# UNSOURCED. sin(theta) must span at least 0.25 for the linear methods' angular range.
ANGULAR_SPAN_MIN = 0.25
# UNSOURCED. A mean Lorentzian fraction above 0.75 is "mostly Lorentzian (size)",
# below 0.35 "mostly Gaussian (strain)".
LORENTZ_FRACTION_HIGH = 0.75
LORENTZ_FRACTION_LOW = 0.35
# UNSOURCED (4.1.2). The Gaussian/Lorentzian split is determined only if at least two
# reflections, and at least half of them, have eta free (0.005 < eta < 0.995) and
# sigma(eta) < 0.25.
ETA_BOUND_LOW = 0.005
ETA_BOUND_HIGH = 0.995
ETA_SIGMA_MAX = 0.25
ETA_FREE_FRACTION = 0.5
# UNSOURCED. A significant strain is also material when 4 e tan(theta) is at least
# 15 % of the sample breadth over the three highest-angle reflections.
MATERIAL_STRAIN_FRACTION = 0.15
# UNSOURCED. Scherrer sizes falling with angle (r < -0.5, p < 0.05) count as evidence of strain.
SCHERRER_TREND_R = -0.5
SCHERRER_TREND_P = 0.05
# UNSOURCED. Material strain in at most 25 % of the tests: not resolved; in more than
# half: resolved; otherwise inconsistent.
STRAIN_EVIDENCE_NONE = 0.25
STRAIN_EVIDENCE_RESOLVED = 0.5
# UNSOURCED (4.1.0). The sample is anisotropic when the sizes' CV exceeds 20 % and a
# chi-square test gives p < 0.01 (with four or more reflections, also without the most deviant).
ANISOTROPY_CV_PCT = 20.0
ANISOTROPY_P = 0.01
# UNSOURCED. Scatter above 15 % about the Williamson–Hall or Halder–Wagner line means
# the isotropic model does not fit; a spread below 15 % of the median means the methods agree.
LINEARITY_SCATTER_MAX = 0.15
METHODS_AGREE_SPREAD = 0.15
# UNSOURCED (statistical convention). The Monshi slope differs from 1 when |t| > 2.
MONSHI_SLOPE_T = 2.0
# UNSOURCED. A Scherrer size above half the largest resolvable size triggers the
# measurable-range warning.
SIZE_RANGE_WARNING = 0.5

# UNSOURCED (statistical convention, about 95 %; moved in 4.2, #4). A breadth
# component, a regression slope or intercept, or a strain is significant when it
# exceeds 2 standard errors; limits quoted for unresolved values are at 2 sigma.
SIGNIFICANCE_SIGMA = 2.0
# UNSOURCED. Single-line strain is significant only if the per-reflection strains agree (CV < 50 %).
SINGLE_LINE_STRAIN_CV = 0.5
# UNSOURCED. The instrument profile and the sample were measured at different
# wavelengths if their Kα1 differ by more than 2 parts in 10^4; no values are then reported.
WAVELENGTH_MATCH_REL = 2e-4
# UNSOURCED. A SNIP half-width below 1.5 x the widest FWHM triggers the warning
# that the background may cut into peak tails.
BG_HALF_WIDTH_WARN = 1.5
# Not a threshold: Monte Carlo draws for the re-runs with the instrument profile
# shifted by +-1 sigma (the calibration systematic).
SYSTEMATIC_MC_SAMPLES = 200

# A control line can separate faulting from cross strain only if the test could
# see the cross strain that would explain the affected lines. A line "agrees" when
# |z| <= CONTROL_AGREEMENT (2); if cross strain were present the line's z would be
# about N(P, 1), with P the excess that strain gives it in standard deviations, so
# it would still "agree" with probability Phi(2 - P). P >= 3.65 holds that below
# 5 % (a test of 95 % power; statistical convention, set after the SRM 1979
# validation, where 2.0 let a weak 116 "agree" by chance). Otherwise the control
# line is reported as too weak to test.
CONTROL_POWER_SIGMA = 3.65

# UNSOURCED (judgement; added after the 4.2 review). A guided line is not tried
# when a fitted peak lies within 3 x the expected FWHM: fitted alone, it would
# share counts with that peak's tail. A guided fit narrower than 0.7 x the
# expected FWHM is rejected: a real line of the phase is not sharper than its
# neighbours by that much (0.7 is MIN_FWHM_FRACTION_OF_INSTRUMENT's value).
GUIDED_CLEARANCE_FWHM = 3.0
GUIDED_MIN_WIDTH = 0.7

# CIF cells (4.2): a cell within these of the space group's symmetry is made exact (rounded or slightly
# off values, e.g. gamma = 119.99); beyond them it is refused (UNSOURCED, judgement: 0.1 % in a length
# and 0.1 degree in an angle are well beyond rounding but far below a wrong crystal system).
CELL_LENGTH_TOL = 1e-3
CELL_ANGLE_TOL = 0.1
