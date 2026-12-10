##   PYTHON FILE HEADER #
##
##   File:         [scattering.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Elastic scattering of a van der Waals pair: phase shifts, resonances and WKB widths.']

"""Elastic scattering of a van der Waals pair: absolute phase shifts, resonances, WKB widths.

Radial equation, u'' = [ (V(R) - E)/K + l(l+1)/R^2 ] u, with K = hbar^2/(2 mu) (cm-1 A^2),
E = K k^2. Numerov outward from R0 (deep in the repulsive wall, u = 0) to Rb, vectorized over
every (l, k) pair at once.

The phase shift is returned ABSOLUTE, not modulo pi. The two-point matching at the end,
    u = A [ jh_l(kR) cos(delta) - nh_l(kR) sin(delta) ],  jh = x j_l(x), nh = x y_l(x),
only gives delta mod pi. The branch comes from counting nodes. Write jh = M sin(zeta),
nh = -M cos(zeta) with the free phase zeta increasing from 0; then u = A M sin(zeta + alpha(R))
with the accumulated phase alpha(R) -> delta. Nodes of u are the crossings of zeta + alpha
through multiples of pi, so with N_u the number of nodes of u in (R0, Rb] and zeta_b the free
phase at Rb,
    N_u pi <= zeta_b + delta < (N_u + 1) pi,
which fixes the integer part. zeta_b is the integral zeta_l(x) = int_0^x dt/(jh^2 + nh^2) at
x = k Rb, by quadrature on a fine grid with jh, nh from upward recurrence (free_phases). This is
what makes narrow resonances (a jump of pi between two k points) and Levinson's theorem
(delta_l(0) = n_l pi) come out right.
"""
import numpy as np
from scipy.special import spherical_jn, spherical_yn

import rovib


def _riccati(l, x):
    return x * spherical_jn(l, x), x * spherical_yn(l, x)


def free_phases(lmax, xmax, dx=0.01):
    """Generator of (l, x, zeta_l(x)) for l = 0..lmax, zeta_l(x) = int_0^x dt/(jh^2 + nh^2).

    zeta is the continuous phase of the free Riccati-Bessel pair, jh = M sin(zeta),
    nh = -M cos(zeta) (Wronskian jh nh' - jh' nh = 1). jh and nh come from the upward
    recurrence f_{l+1} = (2l+1)/x f_l - f_{l-1}: stable for nh; unstable for jh where x < l,
    but there jh << nh and its error only enters M^2 = jh^2 + nh^2 squared. Overflow of nh
    (x << l) gives 1/M^2 = 0, the right limit. One grid in x, memory O(len(x)).
    """
    x = np.arange(0.0, xmax + 2 * dx, dx)
    xs = np.where(x > 0, x, dx * 1e-3)
    jm, nm = np.sin(xs), -np.cos(xs)                                       # l = 0
    j, n = np.sin(xs) / xs - np.cos(xs), -np.cos(xs) / xs - np.sin(xs)      # l = 1
    z = np.zeros(len(x))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for l in range(lmax + 1):
            if l == 0:
                jj, nn = jm, nm
            elif l == 1:
                jj, nn = j, n
            else:
                jj = (2 * l - 1) / xs * j - jm
                nn = (2 * l - 1) / xs * n - nm
                jm, nm, j, n = j, n, jj, nn
            g = 1.0 / (jj * jj + nn * nn)
            g = np.where(np.isfinite(g), g, 0.0)
            g[0] = 1.0 if l == 0 else 0.0
            z[1:] = np.cumsum(0.5 * (g[1:] + g[:-1])) * dx
            yield l, x, z.copy()


def free_phase(l, x):
    """zeta_l at the points x (see free_phases)."""
    x = np.atleast_1d(np.asarray(x, float))
    for ll, xg, z in free_phases(l, x.max()):
        if ll == l:
            return np.interp(x, xg, z)


def phase_shifts(V, mu, ls, ks, R0, Rb, h, renorm=1e150):
    """Absolute delta_l(k), array (len(ls), len(ks)).

    V acts on R0 <= R <= Rb only (u = 0 below R0: R0 must be deep in the wall; the tail beyond
    Rb is left to the caller). Numerov error is O(h^4); nodes are counted from sign changes,
    so h must be well below half the local wavelength everywhere (k_local*h > 1.2 raises).
    V/K is capped at 6/h^2 (a wall that high is impenetrable on the grid anyway).
    """
    K = rovib.kinetic_factor(mu)
    ls = np.atleast_1d(np.asarray(ls, dtype=float))
    ks = np.atleast_1d(np.asarray(ks, dtype=float))
    if np.any(ls != np.round(ls)) or np.any(ls < 0) or len(set(ls.tolist())) != len(ls):
        raise ValueError("ls must be distinct non-negative integers")
    R = np.arange(R0, Rb + 0.5 * h, h)
    n = len(R)
    # Numerov is unstable where h^2 f/12 >> 1 (the recursion alternates in sign and fakes nodes):
    # cap V/K at 6/h^2 there. Deep in the wall u ~ exp(-sqrt(6)/h * dR) is zero either way.
    Vk = np.minimum(V(R) / K, 6.0 / h**2)
    kloc = np.sqrt(np.maximum(ks.max() ** 2 - Vk.min(), 0.0))
    if kloc * h > 1.2:
        raise ValueError("grid too coarse: k_local*h = %.2f" % (kloc * h))
    if h * h / 12 * (Vk.max() + ls.max() * (ls.max() + 1) / R0**2) >= 1:
        raise ValueError("h^2 f/12 >= 1 at R0 (centrifugal term): Numerov would fake nodes; "
                         "raise R0 or lower h")
    L = (ls * (ls + 1))[:, None]
    k2 = (ks**2)[None, :]
    shape = (len(ls), len(ks))
    h12 = h * h / 12.0

    um = np.zeros(shape)
    u = np.full(shape, 1e-30)
    fm = Vk[0] + L / R[0] ** 2 - k2
    f0 = Vk[1] + L / R[1] ** 2 - k2
    Nu = np.zeros(shape, dtype=np.int64)
    for i in range(1, n - 1):
        fp = Vk[i + 1] + L / R[i + 1] ** 2 - k2
        up = (2.0 * u * (1.0 + 5.0 * h12 * f0) - um * (1.0 - h12 * fm)) / (1.0 - h12 * fp)
        Nu += (up * u < 0)
        um, u = u, up
        fm, f0 = f0, fp
        big = np.abs(u) > renorm
        if big.any():
            s = np.where(big, np.abs(u), 1.0)
            u /= s
            um /= s
    ua, ub = um, u
    Ra, Rb_ = R[-2], R[-1]
    delta = np.zeros(shape)
    want = {int(l): il for il, l in enumerate(ls)}
    xa, xb = ks * Ra, ks * Rb_
    for li, xg, zg in free_phases(int(ls.max()), xb.max()):
        if li not in want:
            continue
        il = want[li]
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            ja, na = _riccati(li, xa)
            jb, nb = _riccati(li, xb)
            dp = np.arctan((ua[il] * jb - ub[il] * ja) / (ua[il] * nb - ub[il] * na))
            zfrac = np.mod(np.arctan2(jb, -nb), np.pi)
        # deep under the centrifugal barrier (x << l) nh overflows: then tan(delta) -> 0 and
        # zeta_b -> 0, and the branch comes from the nodes alone (Levinson: delta = n_l pi)
        bad = ~np.isfinite(dp)
        dp = np.where(bad, 0.0, dp)
        zfrac = np.where(~np.isfinite(zfrac) | bad, 0.0, zfrac)
        zint = np.interp(xb, xg, zg)
        N0 = np.round((zint - zfrac) / np.pi)
        zb = N0 * np.pi + zfrac
        # delta + zb in [Nu pi, (Nu+1) pi): pick delta_p + m pi inside
        m = np.ceil((Nu[il] * np.pi - zb - dp) / np.pi - 1e-9)
        delta[il] = dp + m * np.pi
    return delta


def born_tail_c6(C6, mu, ls, ks):
    """First Born phase shift of V = -C6/R^6 over the whole axis (high-l limit):
    delta_l = (C6 k^4 / K) * 3 pi / [ (2l+5)(2l+3)(2l+1)(2l-1)(2l-3) ]  (checked in Maple 05)."""
    K = rovib.kinetic_factor(mu)
    ls = np.asarray(ls, float)[:, None]
    ks = np.asarray(ks, float)[None, :]
    den = (2 * ls + 5) * (2 * ls + 3) * (2 * ls + 1) * (2 * ls - 1) * (2 * ls - 3)
    return C6 * ks**4 / K * 3 * np.pi / den


# ------------------------------------------------------------------ resonances
def resonance_scan(V, mu, l, E_lo, E_hi, R0, Rb, h, npts=400, zooms=25, min_rise=0.5):
    """Quasi-bound levels of one l between E_lo and E_hi (cm-1, above 0, below the barrier).

    delta_l(E) on a grid; every run of consecutive intervals where delta rises by more than
    min_rise rad is zoomed in (window 8 Gamma over 81 points: ~20x per step) until the rise is
    resolved over several points or `zooms` runs out (then Gamma is only an upper bound,
    `resolved` = False). One entry per run: a resonance wider than the grid step is not repeated.
    Returns a list of (E_r, Gamma, resolved) with Gamma = 2 / max(d delta/dE) (Breit-Wigner).
    """
    K = rovib.kinetic_factor(mu)
    E = np.linspace(E_lo, E_hi, npts)
    d = phase_shifts(V, mu, [l], np.sqrt(E / K), R0, Rb, h)[0]
    jumps = np.nonzero(np.diff(d) > min_rise)[0]
    # a rise wider than the grid step spans consecutive intervals: one resonance, zoomed once
    runs = np.split(jumps, np.nonzero(np.diff(jumps) > 1)[0] + 1) if jumps.size else []
    found = []
    for run in runs:
        a, b = E[max(run[0] - 1, 0)], E[min(run[-1] + 2, npts - 1)]
        resolved = False
        for _ in range(zooms):
            Ez = np.linspace(a, b, 81)
            dz = phase_shifts(V, mu, [l], np.sqrt(Ez / K), R0, Rb, h)[0]
            dd = np.diff(dz) / np.diff(Ez)
            i = int(np.argmax(dd))
            Er = 0.5 * (Ez[i] + Ez[i + 1])
            G = 2.0 / dd[i]
            if G > 6 * (Ez[1] - Ez[0]):
                resolved = True
                break
            w = max(4 * G, 3 * (Ez[1] - Ez[0]))
            if w < 1e-13 * max(abs(Er), 1.0):
                break                       # below double-precision resolution in E
            a, b = max(Er - w, E_lo), min(Er + w, E_hi)
        found.append((float(Er), float(G), resolved))
    return found


def wkb_resonances(V, mu, l, Rmin, Rmax, n=40001):
    """Bohr-Sommerfeld quasi-bound levels (Langer (l+1/2)^2) and Gamow widths for one l.

    Returns list of (v, E, Gamma): int k dR = (v + 1/2) pi between the inner turning points,
    Gamma = K ln(1 + exp(-2 theta)) / int dR/k  (theta = barrier integral; Kemble/Connor form).
    Only levels with 0 < E < barrier top.
    """
    K = rovib.kinetic_factor(mu)
    R = np.linspace(Rmin, Rmax, n)
    U = V(R) + K * (l + 0.5) ** 2 / R**2
    wb = rovib.well_and_barrier(U)          # local well, not the global argmin (see rovib)
    if wb is None:
        return []
    i0, j = wb
    Utop = U[j]
    if Utop <= 0 or j == n - 1:
        return []

    def action(E):
        k = np.sqrt(np.clip((E - U[: j + 1]) / K, 0, None))
        return np.trapezoid(k, R[: j + 1])

    out = []
    v = 0
    while True:
        target = (v + 0.5) * np.pi
        lo, hi = max(U[i0], 0.0), Utop
        if action(hi) < target:
            break
        if action(lo) > target:
            v += 1
            continue
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if action(mid) < target:
                lo = mid
            else:
                hi = mid
        E = 0.5 * (lo + hi)
        if E > 0:
            kk = np.sqrt(np.clip((E - U[: j + 1]) / K, 0, None))
            well = (kk > 0)
            per = np.trapezoid(np.where(well, 1.0 / np.where(well, kk, 1.0), 0.0), R[: j + 1])
            below = np.nonzero(U[i0:j] < E)[0]
            r2 = i0 + (int(below[-1]) if below.size else 0)
            end = j + int(np.argmax(U[j:] < E)) if np.any(U[j:] < E) else n - 1
            kap = np.sqrt(np.clip((U[r2:end + 1] - E) / K, 0, None))
            theta = np.trapezoid(kap, R[r2:end + 1])
            out.append((v, float(E), float(K * np.log1p(np.exp(-2 * theta)) / per)))
        v += 1
    return out
