##   PYTHON FILE HEADER #
##
##   File:         [virial.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Second (cross) virial coefficient B12(T) of a pair of distinguishable molecules.']

"""Second (cross) virial coefficient B12(T) of a pair of distinguishable molecules.

Units: R in A, V in cm-1, mu in u, T in K; B returned in cm3/mol.

  classical        B_cl = -2 pi N_A int_0^inf (exp(-beta V) - 1) R^2 dR
  Wigner-Kirkwood  B_1  = +(pi N_A hbar^2 beta^3 / (12 mu)) int exp(-beta V) V'^2 R^2 dR
                   B_2  = -(pi N_A hbar^4 beta^4 / (240 mu^2)) int exp(-beta V)
                            [ V''^2 + 2 V'^2/R^2 + (10/9) beta V'^3/R - (5/36) beta^2 V'^4 ] R^2 dR
                   (the hbar^4 term of Kihara, as in Hirschfelder-Curtiss-Bird ch. 6, written for a
                    pair of reduced mass mu; checked in the 3D oscillator (Maple script 05) and
                    against the exact quantum B below (test_vdw))
  quantum (Beth-Uhlenbeck, distinguishable, integrated by parts with Levinson's theorem)
      B_qm = -(N_A/2) Lambda^3 [ sum_b (2l+1)(exp(-beta E_b) - 1)
                                 + (2 a/pi) sum_l (2l+1) int_0^inf k delta_l(k) exp(-a k^2) dk ]
      Lambda^3 = (4 pi beta K)^(3/2),  a = beta K,  K = hbar^2/(2 mu)
  bound part       B_bound = -(N_A/2) Lambda^3 sum_b (2l+1) exp(-beta E_b) = -(N_A/2) K_c
  anisotropic      B_an = -2 pi N_A int ( sum_s w_s exp(-beta V_s) - 1 ) R^2 dR   (<= B of the mean V)

beta = 1/(k T) in 1/cm-1: beta = C2/T. All integrals: adaptive Gauss-Kronrod (scipy quad) on
[Rc, Rt], the core R < Rc taken as exp(-beta V) = 0 (checked < 1e-300), the tail R > Rt
analytic with V = -C6/R^6 (series), so nothing is left to a fixed low-order rule.
"""
import numpy as np
from scipy.integrate import quad

import rovib

NA = 6.02214076e23
C2 = 6.62607015e-34 * 2.99792458e10 / 1.380649e-23     # cm K
A3_CM3 = 1e-24                                          # 1 A^3 in cm^3


def beta_cm(T):
    return C2 / T


def _core_radius(V, beta, lo=0.5, hi=20.0, target=40.0):
    """Largest Rc with beta V(Rc) >= target: below it exp(-beta V) <= e^-40 ~ 4e-18 is dropped
    (error <= Rc^3/3 * 4e-18 in the integral)."""
    R = np.linspace(lo, hi, 20000)
    bv = beta * V(R)
    idx = np.nonzero(bv < target)[0]
    if idx.size == 0 or idx[0] == 0:
        raise ValueError("potential never reaches beta V = %g inside [%g, %g]" % (target, lo, hi))
    return float(R[idx[0] - 1])


def _tail_mayer(beta, C6, Rt, nmax=40):
    """int_Rt^inf (exp(beta C6/R^6) - 1) R^2 dR = sum_n (beta C6)^n / n! * Rt^(3-6n) / (6n-3)."""
    s, term = 0.0, 1.0
    x = beta * C6
    for nn in range(1, nmax + 1):
        term *= x / nn
        s += term * Rt ** (3 - 6 * nn) / (6 * nn - 3)
    return s


def B_classical(V, T, C6=None, Rt=None, lo=0.5, hi=20.0):
    """Classical B12 (cm3/mol). C6 (cm-1 A^6) and Rt (A) define the analytic tail; with C6=None
    the integral runs to hi and the rest is dropped."""
    beta = beta_cm(T)
    Rc = _core_radius(V, beta, lo, hi)
    Rt = hi if Rt is None else Rt
    f = lambda R: (np.exp(-beta * V(np.array([R]))[0]) - 1.0) * R * R
    Rmin_guess = Rc + 1.0
    pts = [Rc, Rmin_guess, 0.5 * (Rmin_guess + Rt), Rt]
    val = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        v, _ = quad(f, a, b, epsabs=1e-12, epsrel=1e-12, limit=400)
        val += v
    val += -Rc**3 / 3.0
    if C6 is not None:
        val += _tail_mayer(beta, C6, Rt)
    return -2.0 * np.pi * NA * val * A3_CM3


def B_wk(V, T, mu, order=1, Rt=None, lo=0.5, hi=20.0):
    """Wigner-Kirkwood corrections B_1 (order=1) or B_2 (order=2), cm3/mol.

    hbar^2/mu = 2K (cm-1 A^2): B_1 = (pi N_A/12) 2K beta^3 int e^{-bV} V'^2 R^2 dR;
    B_2 = -(pi N_A/240) (2K)^2 beta^4 int e^{-bV}[...] R^2 dR. The tail beyond Rt is dropped
    (it is O(C6^2/Rt^11): negligible)."""
    if order not in (1, 2):
        raise ValueError("order must be 1 (hbar^2) or 2 (hbar^4)")
    beta = beta_cm(T)
    K = rovib.kinetic_factor(mu)
    Rc = _core_radius(V, beta, lo, hi)
    Rt = hi if Rt is None else Rt

    def g(R):
        r = np.array([R])
        e = np.exp(-beta * V(r)[0])
        v1 = V.d1(r)[0]
        if order == 1:
            return e * v1 * v1 * R * R
        v2 = V.d2(r)[0]
        br = v2 * v2 + 2 * v1 * v1 / R**2 + (10.0 / 9.0) * beta * v1**3 / R \
            - (5.0 / 36.0) * beta**2 * v1**4
        return e * br * R * R

    pts = [Rc, Rc + 1.0, 0.5 * (Rc + 1.0 + Rt), Rt]
    val = sum(quad(g, a, b, epsabs=0, epsrel=1e-11, limit=400)[0]
              for a, b in zip(pts[:-1], pts[1:]))
    if order == 1:
        pref = np.pi * NA / 12.0 * 2 * K * beta**3
    else:
        pref = -np.pi * NA / 240.0 * (2 * K) ** 2 * beta**4
    return pref * val * A3_CM3


def B_anisotropic(pots, T, weights=None, C6s=None, Rt=None, lo=0.5, hi=20.0):
    """Classical B12 from the orientational average of the Mayer function over sites."""
    beta = beta_cm(T)
    w = np.full(len(pots), 1.0 / len(pots)) if weights is None else np.asarray(weights)
    Rc = min(_core_radius(p, beta, lo, hi) for p in pots)
    Rt = hi if Rt is None else Rt

    def f(R):
        r = np.array([R])
        return (sum(wi * np.exp(-beta * p(r)[0]) for wi, p in zip(w, pots)) - 1.0) * R * R

    pts = [Rc, Rc + 1.0, 0.5 * (Rc + 1.0 + Rt), Rt]
    val = sum(quad(f, a, b, epsabs=1e-12, epsrel=1e-12, limit=400)[0]
              for a, b in zip(pts[:-1], pts[1:])) - Rc**3 / 3.0
    if C6s is not None:
        val += sum(wi * _tail_mayer(beta, c, Rt) for wi, c in zip(w, C6s))
    return -2.0 * np.pi * NA * val * A3_CM3


def thermal_lambda3(T, mu):
    """Lambda_mu^3 = (2 pi hbar^2 beta / mu)^(3/2) = (4 pi beta K)^(3/2), in A^3."""
    return (4.0 * np.pi * beta_cm(T) * rovib.kinetic_factor(mu)) ** 1.5


def B_bound(levels, T, mu):
    """Bound part -(N_A/2) Lambda^3 sum (2J+1) exp(-beta E) (cm3/mol); levels = {J: E array}."""
    beta = beta_cm(T)
    s = sum((2 * J + 1) * np.exp(-beta * e).sum() for J, e in levels.items())
    return -0.5 * NA * thermal_lambda3(T, mu) * s * A3_CM3


def B_quantum(levels, delta, ls, ks, T, mu):
    """Beth-Uhlenbeck B12 (cm3/mol) from bound levels {J: E} and absolute phase shifts
    delta[l, k] on the grid ks (must extend to where exp(-a k^2) is negligible).
    Returns (B_qm, B_bound_part, B_continuum_part) with the -1 of the Levinson term inside
    the bound part: B_qm = B_b(e^{-bE}-1) + B_cont."""
    beta = beta_cm(T)
    K = rovib.kinetic_factor(mu)
    a = beta * K
    L3 = thermal_lambda3(T, mu)
    sb = sum((2 * J + 1) * (np.exp(-beta * e) - 1.0).sum() for J, e in levels.items())
    w = ks * np.exp(-a * ks**2)
    integ = np.trapezoid(delta * w[None, :], ks, axis=1)
    sc = 2 * a / np.pi * np.sum((2 * np.asarray(ls) + 1) * integ)
    bb = -0.5 * NA * L3 * sb * A3_CM3
    bc = -0.5 * NA * L3 * sc * A3_CM3
    return bb + bc, bb, bc


def B_gauss_regions(V, T, R1, R2, R3, n2=6, n3=10, C6=None):
    """The paper's scheme, done right: B1 = hard core [0, R1]; B2, B3 by n-point Gauss-Legendre
    on [R1, R2] and [R2, R3] with the mapped nodes R(x) = (a+b)/2 + (b-a)/2 x; B4 = first-order
    tail (beta V) with V = -C6/R^6 beyond R3."""
    beta = beta_cm(T)
    out = -R1**3 / 3.0
    for (a, b, nn) in ((R1, R2, n2), (R2, R3, n3)):
        x, w = np.polynomial.legendre.leggauss(nn)
        R = 0.5 * (a + b) + 0.5 * (b - a) * x
        out += 0.5 * (b - a) * np.sum(w * (np.exp(-beta * V(R)) - 1.0) * R**2)
    if C6 is not None:
        out += beta * C6 / (3 * R3**3)
    return -2.0 * np.pi * NA * out * A3_CM3


def B_montecarlo(V, T, a, b, n, rng):
    """Plain Monte Carlo of int_a^b (exp(-bV)-1) R^2 dR with n uniform points, plus the hard
    core below a; returns (B, standard error)."""
    beta = beta_cm(T)
    R = rng.uniform(a, b, n)
    f = (np.exp(-beta * V(R)) - 1.0) * R**2
    m, s = f.mean(), f.std(ddof=1) / np.sqrt(n)
    pref = -2.0 * np.pi * NA * A3_CM3
    return pref * ((b - a) * m - a**3 / 3.0), abs(pref) * (b - a) * s
