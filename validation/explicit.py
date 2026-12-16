"""
An independent generator for the 4.2 validation: explicit stacking sequences, exact finite stacks.

Nothing here shares code with volva.forward's Hendricks–Teller recursion:
- each crystal is a stack of N MO2 slabs whose orientations are drawn by Monte Carlo from the fault
  model (twin, inversion, persistent or isolated), and its scattering amplitude along each
  reciprocal-lattice rod is the explicit sum over its N slabs;
- the rod intensity is averaged over many such crystals;
- the crystal is a disc of diameter W in the plane: each rod is spread sideways by the disc's
  shape transform, |2 J1(pi W q) / (pi W q)|^2;
- the powder pattern is a Monte Carlo integral over reciprocal space: points are drawn on every rod
  in proportion to its intensity, displaced sideways by the shape transform, and binned by |q|, each
  weighted by the Lorentz–polarisation factor (1 + cos^2 2theta) / (sin^2 theta cos theta).

Atoms: M (Mn) at the slab origin, O at +-z_O d with the bottom oxygen at sigma (2/3, 1/3), and the
interlayer cation (Na, occupancy 0.67) half-way up above M: prismatic interlayers for a ++ step,
as in volva.forward. X-ray form factors are the IT92 coefficients that gemmi carries; Uiso = 0.01 Å^2.

Sizes: a lognormal population of discs (thickness and diameter independent). The true volume-weighted
column lengths are computed from the drawn population: along c, sum(A T^2) / sum(A T); in the plane,
sum(T 16 R^3 / 3) / sum(T pi R^2) (for one disc, 8 W / (3 pi)). A single size would give the Laue
interference shape, which no real powder shows and which a pseudo-Voigt reads as Gaussian.
"""
from __future__ import annotations

import numpy as np

STEP = {0: (0.0, 0.0), 1: (2 / 3, 1 / 3), 2: (1 / 3, 2 / 3)}


def _ff(el):
    import gemmi
    c = gemmi.Element(el).it92
    a, b = np.array(c.a), np.array(c.b)
    return lambda s2: (a[:, None] * np.exp(-b[:, None] * s2[None, :])).sum(0) + c.c


def sequences(kind, fault, p, N, n_seq, rng):
    """Orientations (n_seq, N) of explicit stacks drawn from each fault model (the first slab random)."""
    sig = np.empty((n_seq, N), int)
    if kind == "ABC":
        if fault == "twin":                    # orientation persists, reverses with probability p
            s = rng.choice([1, -1], n_seq)
            for n in range(N):
                if n:
                    s = np.where(rng.random(n_seq) < p, -s, s)
                sig[:, n] = s
        else:                                  # each slab inverted with probability p, independently
            sig[:] = np.where(rng.random((n_seq, N)) < p, -1, 1)
            # half the crystals in the other orientation, as a powder of both domains would be
            flip = rng.random(n_seq) < 0.5
            sig[flip] *= -1
        return sig
    # two-layer: the alternation + - + - ...
    s = rng.choice([1, -1], n_seq)
    expected = s.copy()
    for n in range(N):
        if n:
            if fault == "persistent":          # the next slab fails to flip with probability p
                expected = np.where(rng.random(n_seq) < p, sig[:, n - 1], -sig[:, n - 1])
                s = expected
            else:                              # isolated: one slab wrong, the alternation resumes
                expected = -expected
                s = np.where(rng.random(n_seq) < p, -expected, expected)
        sig[:, n] = s
    return sig


def rod_intensity(sig, h, k, L, a, d, z_O=0.18, occ_A=0.67, U=0.01, per_crystal=False):
    """|A|^2 along the (hk) rod at L (units of 1/d) for each stack in sig (0 marks no slab), or their mean / N."""
    n_seq, N = sig.shape
    q2 = 4.0 / 3.0 * (h * h + h * k + k * k) / a ** 2 + (L / d) ** 2          # 1/Å^2
    s2 = q2 / 4.0
    dw = np.exp(-8 * np.pi ** 2 * U * s2)
    fM, fO, fA = _ff("Mn")(s2) * dw, _ff("O")(s2) * dw, _ff("Na")(s2) * dw
    w = np.exp(2j * np.pi * (2 * h + k) / 3)
    th = 2 * np.pi * L * z_O
    F = {}
    for s in (1, -1):
        F[s] = fM + fO * (w ** s * np.exp(-1j * th) + w ** (-s) * np.exp(1j * th)) \
            + occ_A * fA * np.exp(1j * np.pi * L)
    # lateral position (units of the (2/3, 1/3) step) of each slab's M
    steps = (2 * sig[:, :-1] - sig[:, 1:]) % 3
    u = np.concatenate([np.zeros((n_seq, 1), int), np.cumsum(steps, axis=1)], axis=1)   # integer multiples
    ph_z = np.exp(2j * np.pi * np.outer(np.arange(N), L))                    # (N, nL)
    lat = w ** u                                                              # (n_seq, N)
    Cp = (lat * (sig > 0)) @ ph_z                                             # sums over the + slabs
    Cm = (lat * (sig < 0)) @ ph_z
    Ij = np.abs(F[1][None, :] * Cp + F[-1][None, :] * Cm) ** 2
    if per_crystal:
        return Ij
    I = Ij.sum(0)
    return I / (n_seq * N)


def _airy_radial_sampler(W, rng, n, qmax_factor=25.0, m=20000):
    """Sample in-plane offsets |delta| (1/Å) from a disc's 2D shape transform (Airy pattern)."""
    from scipy.special import j1
    x = np.linspace(1e-6, qmax_factor / W, m)
    t = np.pi * W * x
    pdf = (2 * j1(t) / t) ** 2 * x                                            # 2D: times the ring length
    cdf = np.cumsum(pdf)
    cdf /= cdf[-1]
    r = np.interp(rng.random(n), cdf, x)
    phi = rng.random(n) * 2 * np.pi
    return r * np.cos(phi), r * np.sin(phi)


def size_ensemble(N0, W0_nm, n, rng, sigma=0.4, d=5.6):
    """Lognormal thickness (slabs) and diameter (Å) for n crystals, and their true L_vol (nm) along c and in-plane."""
    N = np.maximum(np.round(N0 * np.exp(sigma * rng.standard_normal(n))).astype(int), 3)
    W = W0_nm * 10.0 * np.exp(sigma * rng.standard_normal(n))
    R, T = W / 2, N * d
    L_c = np.sum(R ** 2 * T ** 2) / np.sum(R ** 2 * T) / 10.0
    L_ab = np.sum(T * 16 * R ** 3 / 3) / np.sum(T * np.pi * R ** 2) / 10.0
    return N, W, float(L_c), float(L_ab)


def _airy_t_sampler(rng, n, tmax=80.0, m=40000):
    """Sample t = pi W |delta| from a disc's 2D shape transform, and a direction."""
    from scipy.special import j1
    t = np.linspace(1e-6, tmax, m)
    pdf = (2 * j1(t) / t) ** 2 * t
    cdf = np.cumsum(pdf)
    cdf /= cdf[-1]
    return np.interp(rng.random(n), cdf, t), rng.random(n) * 2 * np.pi


def powder(kind, fault, p, N, W_nm, a=2.89, d=5.6, tt=np.arange(8, 102, 0.005), lam=1.5405929, n_seq=400,
           n_pts=3_000_000, seed=0, sigma=0.4, e_ab=0.0, e_c=0.0):
    """Sample-only powder pattern (Kα1) on the 2θ grid, arbitrary units, for a lognormal population of discs
    (median thickness N slabs, median diameter W_nm, log-SD sigma). Returns (pattern, true L_c, true L_ab).

    e_ab and e_c give each crystal its own in-plane lattice parameter a (1 + e_ab z) and layer spacing
    d (1 + e_c z'), with z and z' standard normal: a microstrain between crystallites, in the plane or
    along c. A Gaussian spread of relative SD e broadens a line along that direction by an integral breadth
    sqrt(2 pi) e d*, which is a Williamson–Hall strain (beta* = 2 e_WH d*) of e_WH = sqrt(pi / 2) e. The
    spreads are drawn from their own generator, so a strained pattern and its unstrained twin share every
    other random draw and differ by the strain alone."""
    rng = np.random.default_rng(seed)
    zr = np.random.default_rng([seed, 7])                                    # the strain's own stream
    s_ab = 1.0 / (1.0 + e_ab * zr.standard_normal(n_seq))                   # q scales as 1 / a
    s_c = 1.0 / (1.0 + e_c * zr.standard_normal(n_seq))
    Ns, Ws, L_c, L_ab = size_ensemble(N, W_nm, n_seq, rng, sigma, d)
    Nmax = int(Ns.max())
    sig = sequences(kind, fault, p, Nmax, n_seq, rng)
    sig[np.arange(Nmax)[None, :] >= Ns[:, None]] = 0                         # each crystal its own thickness
    area = np.pi * (Ws / 2) ** 2
    qmax = 2 * np.sin(np.radians(tt[-1] / 2)) / lam
    half = (tt[1] - tt[0]) / 2
    edges_q = 2 * np.sin(np.radians(np.append(tt - half, tt[-1] + half) / 2)) / lam
    hist = np.zeros(len(tt))
    a_star = np.array([[1.0, 0.0], [0.5, np.sqrt(3) / 2]]) * (2 / (np.sqrt(3) * a))
    Lmax = qmax * d
    L = np.linspace(-Lmax, Lmax, int(2 * Lmax * N * 30) + 1)
    rods = []
    for h in range(-3, 4):
        for k in range(-3, 4):
            qxy = h * a_star[0] + k * a_star[1]
            if np.hypot(*qxy) > qmax:
                continue
            Ij = rod_intensity(sig, h, k, L, a, d, per_crystal=True) * area[:, None]   # each crystal's share
            tot_j = np.trapezoid(Ij, L, axis=1)
            if tot_j.sum() > 0:
                rods.append((qxy, Ij, tot_j))
    total = sum(t.sum() for _, _, t in rods)
    for qxy, Ij, tot_j in rods:
        n = max(int(n_pts * tot_j.sum() / total), 5000)
        j = rng.choice(len(tot_j), size=n, p=tot_j / tot_j.sum())           # crystal, by its scattering
        cdf = np.cumsum(Ij, axis=1)
        cdf /= cdf[:, -1:]
        u = rng.random(n)
        # one sorted search over all rows: row j's CDF is shifted by j, so the rows do not overlap
        flat = (cdf + np.arange(len(cdf))[:, None]).ravel()
        idx = np.searchsorted(flat, j + u) - j * cdf.shape[1]
        Ls = L[np.minimum(idx, len(L) - 1)] + (L[1] - L[0]) * (rng.random(n) - 0.5)
        t, phi = _airy_t_sampler(rng, n)
        r = t / (np.pi * Ws[j])
        qx, qy = qxy[0] * s_ab[j] + r * np.cos(phi), qxy[1] * s_ab[j] + r * np.sin(phi)
        q = np.sqrt(qx * qx + qy * qy + (Ls * s_c[j] / d) ** 2)
        hist += np.histogram(q, bins=edges_q, weights=np.full(n, tot_j.sum() / n))[0]
    th = np.radians(tt / 2)
    lp = (1 + np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
    return hist / np.diff(edges_q) * lp * (np.cos(th) / lam), L_c, L_ab
