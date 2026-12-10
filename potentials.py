##   PYTHON FILE HEADER #
##
##   File:         [potentials.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Analytic and tabulated intermolecular potentials for van der Waals pairs, with fits.']

"""Analytic and tabulated intermolecular potentials for van der Waals pairs, with fits.

Units: R in angstrom, energies in cm-1 (zero at the dissociation limit, V < 0 in the well).
Every potential object is callable, V(R), and has d1(R) = dV/dR and d2(R) = d2V/dR2 --
the derivatives feed the Wigner-Kirkwood corrections in virial.py.

Forms (the correct ones; see the Maple script 01 of Workflow_NH3Ng for the checks):

  LJ   V = 4 eps [ (s/R)^12 - (s/R)^6 ],                  minimum -eps at Rm = 2^(1/6) s
  ILJ  V = eps [ m/(n-m) (Rm/R)^n - n/(n-m) (Rm/R)^m ],  n(R) = beta + 4 (R/Rm)^2, m = 6
       (Pirani et al. 2008); minimum -eps at Rm, C6 = eps Rm^6
  Ryd6 V = -De [1 + sum_{i=1}^6 c_i rho^i] exp(-c1 rho),  rho = R - Re
       (the extended Rydberg of the paper; V'(Re) = 0 needs the same c1 in both places)
  Spline: cubic spline through ab initio points; below the first point an exponential wall
       (value and slope matched) or a given wall potential (value matched only); beyond the
       last point -C6/R^6 - C8/R^8 (value and slope matched, or value only when C6 is given).
       The joins are C0 or C1, not C2: V'' jumps there. Harmless for the DVR, B_cl and WK1;
       for WK2 (V''^2) the jump is ignored by the quadrature.
"""
import warnings

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

import dvr

MEV_CM = 8.065543937349212      # 1 meV in cm-1 (CODATA 2018)


class Potential:
    """Base: subclasses define _v (complex-safe) and _d1; d2 by central differences of d1."""
    name = "V"

    def __call__(self, R):
        return np.real(self._v(np.asarray(R, dtype=float)))

    def d1(self, R):
        return self._d1(np.asarray(R, dtype=float))

    def _d1(self, R):
        # complex step: exact first derivative to machine precision for analytic _v
        h = 1e-30
        return np.imag(self._v(R + 1j * h)) / h

    def d2(self, R, h=1e-4):
        R = np.asarray(R, dtype=float)
        return (self.d1(R + h) - self.d1(R - h)) / (2 * h)

    def minimum(self, lo, hi):
        """(Re, V(Re)) by golden-section refinement of a dense scan."""
        R = np.linspace(lo, hi, 4001)
        i = int(np.argmin(self(R)))
        a, b = R[max(i - 1, 0)], R[min(i + 1, len(R) - 1)]
        g = (np.sqrt(5) - 1) / 2
        for _ in range(200):
            c, d = b - g * (b - a), a + g * (b - a)
            if self(c) < self(d):
                b = d
            else:
                a = c
        x = 0.5 * (a + b)
        return x, float(self(x))


class LJ(Potential):
    name = "LJ"

    def __init__(self, eps, sigma):
        self.eps, self.sigma = float(eps), float(sigma)
        self.Rm = 2 ** (1 / 6) * self.sigma
        self.C6 = 4 * self.eps * self.sigma**6

    def _v(self, R):
        s6 = (self.sigma / R) ** 6
        return 4 * self.eps * (s6 * s6 - s6)

    def params(self):
        return {"eps": self.eps, "sigma": self.sigma}


class ILJ(Potential):
    name = "ILJ"

    def __init__(self, eps, Rm, beta, m=6.0):
        self.eps, self.Rm, self.beta, self.m = float(eps), float(Rm), float(beta), float(m)
        self.C6 = self.eps * self.Rm**6          # leading term of -V for R -> infinity

    def _v(self, R):
        x = R / self.Rm
        n = self.beta + 4.0 * x * x
        m = self.m
        return self.eps * (m / (n - m) * x ** (-n) - n / (n - m) * x ** (-m))

    def _d1(self, R):
        x = R / self.Rm
        n = self.beta + 4.0 * x * x
        dn = 8.0 * x / self.Rm
        m = self.m
        A = x ** (-n)
        dA = A * (-dn * np.log(x) - n / R)
        B = x ** (-m)
        dB = -m * B / R
        N = m * A - n * B
        dN = m * dA - dn * B - n * dB
        D = n - m
        return self.eps * (dN * D - N * dn) / D**2

    def params(self):
        return {"eps": self.eps, "Rm": self.Rm, "beta": self.beta}


class Ryd6(Potential):
    name = "Ryd6"

    def __init__(self, De, Re, c):
        self.De, self.Re = float(De), float(Re)
        self.c = np.asarray(c, dtype=float)      # c1..c6

    def _v(self, R):
        rho = R - self.Re
        poly = 1.0 + sum(ck * rho ** (k + 1) for k, ck in enumerate(self.c))
        return -self.De * poly * np.exp(-self.c[0] * rho)

    def _d1(self, R):
        rho = R - self.Re
        c = self.c
        poly = 1.0 + sum(ck * rho ** (k + 1) for k, ck in enumerate(c))
        dpoly = sum((k + 1) * ck * rho**k for k, ck in enumerate(c))
        return -self.De * (dpoly - c[0] * poly) * np.exp(-c[0] * rho)

    def params(self):
        d = {"De": self.De, "Re": self.Re}
        d.update({"c%d" % (k + 1): ck for k, ck in enumerate(self.c)})
        return d


class Spline(Potential):
    """Model-free potential from the ab initio points (R in A, E in cm-1).

    Inside [R0, RN]: cubic spline ('not-a-knot'). Below R0, one of:
      wall=W           the potential W shifted to match the spline value at R0 (always used);
      fallback_wall=W  the same, but only if the first point is not repulsive;
      neither          V = V0 exp(-b (R - R0)), b = -V'(R0)/V(R0) (value and slope matched;
                       needs V0 > 0 and V0' < 0). Ill-conditioned when V(R0) is small: b grows
                       like 1/V(R0) (He, Ne: first point at 27 cm-1 gives b = 9-16 A^-1).
    Beyond RN: -C6/R^6 - C8/R^8 with C6, C8 from value and slope at RN (or C6 given, value only).
    """
    name = "spline"

    def __init__(self, R, E, c6=None, wall=None, fallback_wall=None):
        R = np.asarray(R, float)
        E = np.asarray(E, float)
        self.R0, self.RN = R[0], R[-1]
        self.sp = CubicSpline(R, E)
        self.dsp = self.sp.derivative()
        self.d2sp = self.sp.derivative(2)
        v0, s0 = float(self.sp(R[0])), float(self.dsp(R[0]))
        self.wall = None
        repulsive = v0 > 0 and s0 < 0
        if wall is not None and fallback_wall is not None:
            raise ValueError("pass wall= or fallback_wall=, not both")
        W = wall if wall is not None else (None if repulsive else fallback_wall)
        if W is not None:
            # below R0: the wall potential shifted to match the spline value at R0
            self.wall, self.wshift = W, v0 - float(W(np.array([R[0]]))[0])
            self.V0, self.b = v0, 0.0
        elif not repulsive:
            raise ValueError("first point must be on the repulsive wall (V > 0, V' < 0); "
                             "pass wall= or fallback_wall= (e.g. an ILJ fit) to extrapolate below it")
        else:
            self.V0, self.b = v0, -s0 / v0
        vN, sN = float(self.sp(R[-1])), float(self.dsp(R[-1]))
        RN = R[-1]
        if c6 is None:
            # -C6 RN^-6 - C8 RN^-8 = vN ; 6 C6 RN^-7 + 8 C8 RN^-9 = sN
            M = np.array([[-RN**-6, -RN**-8], [6 * RN**-7, 8 * RN**-9]])
            self.C6, self.C8 = np.linalg.solve(M, [vN, sN])
        else:
            self.C6 = float(c6)
            self.C8 = -(vN + self.C6 * RN**-6) * RN**8

    def __call__(self, R):
        R = np.asarray(R, float)
        out = np.empty_like(R)
        lo, hi = R < self.R0, R > self.RN
        mid = ~(lo | hi)
        out[mid] = self.sp(R[mid])
        if self.wall is not None:
            out[lo] = self.wall(R[lo]) + self.wshift
        else:
            out[lo] = self.V0 * np.exp(-self.b * (R[lo] - self.R0))
        out[hi] = -self.C6 * R[hi] ** -6 - self.C8 * R[hi] ** -8
        return out

    def d1(self, R):
        R = np.asarray(R, float)
        out = np.empty_like(R)
        lo, hi = R < self.R0, R > self.RN
        mid = ~(lo | hi)
        out[mid] = self.dsp(R[mid])
        if self.wall is not None:
            out[lo] = self.wall.d1(R[lo])
        else:
            out[lo] = -self.b * self.V0 * np.exp(-self.b * (R[lo] - self.R0))
        out[hi] = 6 * self.C6 * R[hi] ** -7 + 8 * self.C8 * R[hi] ** -9
        return out

    def d2(self, R, h=None):
        R = np.asarray(R, float)
        out = np.empty_like(R)
        lo, hi = R < self.R0, R > self.RN
        mid = ~(lo | hi)
        out[mid] = self.d2sp(R[mid])
        if self.wall is not None:
            out[lo] = self.wall.d2(R[lo])
        else:
            out[lo] = self.b**2 * self.V0 * np.exp(-self.b * (R[lo] - self.R0))
        out[hi] = -42 * self.C6 * R[hi] ** -8 - 72 * self.C8 * R[hi] ** -10
        return out

    def params(self):
        return {"R0": self.R0, "RN": self.RN, "V0": self.V0, "b": self.b,
                "C6": self.C6, "C8": self.C8}


class Media(Potential):
    """Weighted combination of site potentials, sum_s w_s V_s (equal weights by default: the
    group's 'media' curve). Not the spherical average: for the 3-site Legendre model that is
    LegendreSites.component(0), with weights Minv[0]."""
    name = "media"

    def __init__(self, pots, w=None):
        self.pots = list(pots)
        self.w = np.full(len(self.pots), 1 / len(self.pots)) if w is None else np.asarray(w)

    def __call__(self, R):
        return sum(w * p(R) for w, p in zip(self.w, self.pots))

    def d1(self, R):
        return sum(w * p.d1(R) for w, p in zip(self.w, self.pots))

    def d2(self, R, h=1e-4):
        return sum(w * p.d2(R) for w, p in zip(self.w, self.pots))


# ----------------------------------------------------------------- input
def load_curve(path, r_unit=None, e_unit=None, zero=0.0):
    """Two-column curve file -> (R in A, E in cm-1 from the dissociation limit, units).

    Same file format, units and detection as dvr.load_csv, so one CSV feeds both programs: r in
    bohr or angstrom, V in hartree, cm-1, eV, kcal/mol or kJ/mol; r_unit/e_unit first, then the
    column header, then the magnitude of the data. `units` is the (r_unit, e_unit, how) triple
    that was applied. The magnitude rule of dvr.py was made for chemical bonds and misreads a van
    der Waals well (Re = 3.8 A passes for bohr, 80 cm-1 for eV), so it warns whenever it decides:
    name the units in the header or pass them. Points are returned in increasing R.

    zero: energy of the dissociation limit in the unit of the file (0.0: the file already counts
    from it), or "last" to take the point at the largest R as the limit. A curve whose last point
    is further from zero than the well is deep is refused: that is an absolute energy, and every
    module here would take it for a bottomless well.
    """
    r, v, units = dvr.load_csv(path, r_unit, e_unit)
    ru, eu, how = units
    if how["r"] in ("guess", "ambiguous") or how["E"] == "guess":
        warnings.warn("%s: units taken from the magnitude of the data (r = %s, V = %s); that rule "
                      "is unreliable for a van der Waals well. Pass r_unit/e_unit or name the "
                      "units in the header, e.g. 'R (angstrom),E (cm-1)'" % (path, ru, eu))
    i = np.argsort(r)
    R = r[i] / dvr.R_TO_BOHR["angstrom"]
    v0 = v[i][-1] if isinstance(zero, str) and zero == "last" else float(zero) * dvr.E_TO_HARTREE[eu]
    E = (v[i] - v0) * dvr.CM
    if abs(E[-1]) > E[-1] - E.min():
        raise ValueError("%s: V at the largest R is %.6g cm-1, further from zero than the well is "
                         "deep (%.6g cm-1). Energies must count from the dissociation limit: pass "
                         "zero=<its energy in %s> or zero='last'" % (path, E[-1], E[-1] - E.min(), eu))
    return R, E, units


# ------------------------------------------------------------------ fits
def _fit(model, p0, R, E, bounds=(-np.inf, np.inf)):
    R, E = np.asarray(R, float), np.asarray(E, float)

    def res(p):
        return model(*p)(R) - E

    sol = least_squares(res, p0, bounds=bounds, xtol=1e-15, ftol=1e-15, gtol=1e-15,
                        max_nfev=20000)
    r = sol.fun
    nu = max(len(R) - len(p0), 1)
    chi2 = float(r @ r)
    try:
        J = sol.jac
        cov = np.linalg.inv(J.T @ J) * chi2 / nu
    except np.linalg.LinAlgError:
        cov = np.full((len(p0), len(p0)), np.nan)
    return model(*sol.x), {"x": sol.x, "chi2": chi2, "chi2_red": chi2 / nu,
                           "rms": float(np.sqrt(chi2 / len(R))), "cov": cov,
                           "maxabs": float(np.max(np.abs(r))), "ok": bool(sol.success)}


def fit_ilj(R, E, p0=None):
    """ILJ fit (eps, Rm, beta free). E in the same units as the returned eps."""
    if p0 is None:
        i = int(np.argmin(E))
        p0 = (-float(E[i]), float(R[i]), 9.0)
    # beta >= 6: for beta < 6 the ILJ has a removable 0/0 at n(R) = m (V = NaN there)
    return _fit(lambda e, rm, b: ILJ(e, rm, b), p0, R, E,
                bounds=([0, 0.5 * p0[1], 6.0], [np.inf, 2 * p0[1], 30.0]))


def fit_lj(R, E, p0=None):
    if p0 is None:
        i = int(np.argmin(E))
        p0 = (-float(E[i]), float(R[i]) / 2 ** (1 / 6))
    return _fit(lambda e, s: LJ(e, s), p0, R, E)


def fit_ryd6(R, E, p0=None):
    """Extended Rydberg fit, 8 parameters (De, Re, c1..c6)."""
    if p0 is None:
        i = int(np.argmin(E))
        p0 = (-float(E[i]), float(R[i]), 1.8, -1.0, 0.7, -0.2, 0.03, 0.0)
    return _fit(lambda De, Re, *c: Ryd6(De, Re, c), p0, R, E)


class LegendreSites:
    """V(R, x) = sum_{l<n} V_l(R) P_l(x), x = cos(theta), from n site potentials at known x_s.

    With the three sites of the NH3-Ng data (two on the C3 axis, one along N-H) and n = 3 this is
    the symmetric-top truncation V0 + V1 P1 + V2 P2 (phi-dependence ignored): V_l(R) is the exact
    solution of the 3x3 system at every R. .component(l) and .orientation(x) return Potentials.
    """

    def __init__(self, pots, xs, Rlow=None, wall=None):
        """Rlow, wall: below Rlow (the first ab initio point) the site extrapolations are not to be
        trusted, and a Legendre combination of them can even go to -infinity. There the anisotropy
        is frozen at its Rlow value and the isotropic `wall` supplies the R dependence:
        V_l(R) = V_l(Rlow) + [l == 0] (wall(R) - wall(Rlow))."""
        self.pots = list(pots)
        self.xs = np.asarray(xs, float)
        n = len(self.pots)
        P = np.polynomial.legendre.legvander(self.xs, n - 1)      # P[s, l] = P_l(x_s)
        self.Minv = np.linalg.inv(P)
        self.Rlow, self.wall = Rlow, wall

    def component(self, l):
        base = _Linear(self.pots, self.Minv[l])
        return base if self.Rlow is None else _Frozen(base, self.Rlow, self.wall if l == 0 else None)

    def orientation(self, x):
        Pl = np.polynomial.legendre.legvander(np.array([x]), len(self.pots) - 1)[0]
        base = _Linear(self.pots, Pl @ self.Minv)
        return base if self.Rlow is None else _Frozen(base, self.Rlow, self.wall)


class _Frozen(Potential):
    """base(R) for R >= Rlow; base(Rlow) + wall(R) - wall(Rlow) below (wall=None: constant)."""

    def __init__(self, base, Rlow, wall):
        self.base, self.Rlow, self.wall = base, float(Rlow), wall
        r0 = np.array([self.Rlow])
        self.b0 = float(base(r0)[0])
        self.w0 = float(wall(r0)[0]) if wall is not None else 0.0

    def __call__(self, R):
        R = np.asarray(R, float)
        out = np.array(self.base(np.maximum(R, self.Rlow)), dtype=float)
        lo = R < self.Rlow
        if self.wall is not None and lo.any():
            out[lo] = self.b0 + self.wall(R[lo]) - self.w0
        return out

    def d1(self, R):
        R = np.asarray(R, float)
        out = np.array(self.base.d1(np.maximum(R, self.Rlow)), dtype=float)
        lo = R < self.Rlow
        out[lo] = self.wall.d1(R[lo]) if self.wall is not None else 0.0
        return out

    def d2(self, R, h=1e-4):
        R = np.asarray(R, float)
        out = np.array(self.base.d2(np.maximum(R, self.Rlow)), dtype=float)
        lo = R < self.Rlow
        out[lo] = self.wall.d2(R[lo]) if self.wall is not None else 0.0
        return out


class _Linear(Potential):
    """sum_s c_s V_s(R)."""

    def __init__(self, pots, coef):
        self.pots, self.coef = list(pots), np.asarray(coef, float)

    def __call__(self, R):
        return sum(c * p(R) for c, p in zip(self.coef, self.pots))

    def d1(self, R):
        return sum(c * p.d1(R) for c, p in zip(self.coef, self.pots))

    def d2(self, R, h=1e-4):
        return sum(c * p.d2(R) for c, p in zip(self.coef, self.pots))
