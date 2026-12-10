##   PYTHON FILE HEADER #
##
##   File:         [test_vdw.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Checks of the van der Waals modules against closed forms.']
##   Usage:        ['python test_vdw.py']

"""Checks of the van der Waals modules (rovib, scattering, virial, complexation, potentials)
against closed forms. Run:  python test_vdw.py"""
import math
import os
import tempfile
import warnings

import numpy as np

import complexation
import dvr
import potentials
import rovib
import scattering
import virial


class Morse(potentials.Potential):
    def __init__(self, De, a, Re):
        self.De, self.a, self.Re = De, a, Re

    def _v(self, R):
        y = np.exp(-self.a * (R - self.Re))
        return self.De * ((1 - y) ** 2 - 1)


class Zero(potentials.Potential):
    def _v(self, R):
        return 0.0 * R


def morse_exact(De, a, mu):
    K = rovib.kinetic_factor(mu)
    lam = math.sqrt(De / K) / a
    v = np.arange(int(lam - 0.5) + 1)
    return -De + K * a * a * (2 * lam * (v + 0.5) - (v + 0.5) ** 2)


def test_morse_levels():
    De, a, Re, mu = 100.0, 1.5, 4.0, 12.0
    ex = morse_exact(De, a, mu)
    e = rovib.levels_J(Morse(De, a, Re), mu, 2.0, 90.0, 3000, 0)
    assert len(e) == len(ex), (len(e), len(ex))
    err = np.max(np.abs(e - ex))
    assert err < 1e-8, err
    e30 = rovib.levels_J(Morse(De, a, Re), mu, 2.0, 30.0, 1200, 0)
    top = abs(e30[-1] - ex[-1])
    assert top > 1e-6 and np.max(np.abs(e30[:-1] - ex[:-1])) < 1e-8
    return ("Morse J=0: %d levels, max|DVR - exact| = %.1e cm-1 (box 90 A); box 30 A: top level "
            "(E = %.3f) off by %.1e, others < 1e-8" % (len(e), err, ex[-1], top))


def jones_Bstar(Ts, nmax=80):
    s = 0.0
    for j in range(nmax):
        s += 2 ** (j + 0.5) / (4 * math.factorial(j)) * math.gamma((2 * j - 1) / 4) \
            * Ts ** (-(2 * j + 1) / 4)
    return -s


def test_lj_classical():
    eps, sig = 100.0, 3.4
    V = potentials.LJ(eps, sig)
    kT = 1.0 / virial.beta_cm(1.0)          # cm-1 per K
    out = []
    for Ts in (0.8, 1.0, 2.0, 5.0):
        T = Ts * eps / kT
        B = virial.B_classical(V, T, C6=V.C6, Rt=30.0, lo=1.0, hi=30.0)
        b0 = 2 * np.pi * virial.NA * sig**3 / 3 * 1e-24
        ref = jones_Bstar(Ts)
        assert abs(B / b0 - ref) < 1e-8, (Ts, B / b0, ref)
        out.append("%.1f: %.8f" % (Ts, B / b0))
    assert abs(jones_Bstar(1.0) - (-2.5381)) < 1e-4     # tabulated B*(1) = -2.538
    return "LJ B*(T*) = Jones series to 1e-8: " + ", ".join(out)


def test_hard_sphere_phase():
    a, mu = 3.0, 4.0
    ks = np.linspace(0.05, 12.0, 240)
    d = scattering.phase_shifts(Zero(), mu, [0, 1, 2, 5], ks, a, 25.0, 0.004)
    err0 = np.max(np.abs(d[0] + ks * a))
    assert err0 < 1e-5, err0
    # l > 0: tan(delta) = jh(ka)/nh(ka), continuous from 0 at k -> 0
    for il, l in enumerate((1, 2, 5)):
        j, n = scattering._riccati(l, ks * a)
        ref = np.unwrap(2 * np.arctan(j / n)) / 2
        ref -= np.round(ref[0] / np.pi) * np.pi
        e = np.max(np.abs(d[il + 1] - ref))
        assert e < 1e-4, (l, e)
    return "hard sphere: delta_0 = -ka to %.1e rad over ka <= 36 (%.1f branches)" % (
        err0, ks[-1] * a / np.pi)


def test_levinson_morse():
    De, a, Re, mu = 100.0, 1.5, 4.0, 12.0
    V = Morse(De, a, Re)
    nb = len(morse_exact(De, a, mu))
    d = scattering.phase_shifts(V, mu, [0], [1e-3, 2e-3], 2.2, 40.0, 0.004)
    n = d[0, 0] / np.pi
    assert abs(n - nb) < 0.02, (n, nb)
    return "Levinson (Morse, l=0): delta(0)/pi = %.4f, bound states = %d" % (n, nb)


def quantum_B_point(eps, sig, mu, T, Rb=16.0, R0=2.6, h=0.004, ecut=25.0):
    """B_qm (Beth-Uhlenbeck, classical Mayer tail beyond Rb), B_cl, B_WK1, B_WK2 for an LJ pair."""
    V = potentials.LJ(eps, sig)
    lv = rovib.all_levels(V, mu, R0, 40.0, 1400)
    K = rovib.kinetic_factor(mu)
    kmax = math.sqrt(ecut / (virial.beta_cm(T) * K))
    ks = np.linspace(1e-3, kmax, 500)
    ls = np.arange(0, int(kmax * Rb) + 1)
    d = scattering.phase_shifts(V, mu, ls, ks, R0, Rb, h)
    Bq = virial.B_quantum(lv, d, ls, ks, T, mu)[0]
    Bq += -2 * np.pi * virial.NA * virial._tail_mayer(virial.beta_cm(T), V.C6, Rb) * 1e-24
    Bc = virial.B_classical(V, T, C6=V.C6, Rt=Rb, lo=1.5, hi=Rb)
    B1 = virial.B_wk(V, T, mu, 1, Rt=Rb, lo=1.5, hi=Rb)
    B2 = virial.B_wk(V, T, mu, 2, Rt=Rb, lo=1.5, hi=Rb)
    return Bq, Bc, B1, B2


def test_quantum_B_semiclassical():
    """Light LJ pair: (B_qm - B_cl)/B_WK1 -> 1 and (B_qm - B_cl - B_WK1)/B_WK2 -> 1 as T grows.
    At 600 K B_WK2 is ~0.3 % of B_WK1 and the remainder is at the level of the k-grid error
    (~1e-3 cm3/mol with 500 k points), so the hbar^4 check is made at 150 and 300 K only."""
    out = []
    for T in (150.0, 300.0, 600.0):
        Bq, Bc, B1, B2 = quantum_B_point(80.0, 3.4, 4.0, T)
        out.append((T, Bq, Bc, B1, B2, (Bq - Bc) / B1, (Bq - Bc - B1) / B2))
    for T, Bq, Bc, B1, B2, r1, r2 in out:
        assert abs(r1 - 1) < 0.05, (T, r1)
        if T <= 300:
            assert abs(r2 - 1) < 0.2, (T, r2)
    return out


def test_association_classical_limit():
    """K_c of a heavy pair -> classical bound phase-space integral 4 pi int r^2 e^{-bV} P(3/2,-bV)."""
    from scipy.special import gammainc
    eps, sig, mu = 80.0, 3.4, 100.0
    V = potentials.LJ(eps, sig)
    lv = rovib.all_levels(V, mu, 2.8, 25.0, 1100)
    T = 150.0
    q, _, _ = complexation.partition(lv, T)
    Kc = complexation.lambda3_A3(T, mu) * q[0]
    b = virial.beta_cm(T)
    R = np.linspace(2.8, 25.0, 200001)
    x = -b * V(R)
    f = np.where(x > 0, R**2 * np.exp(x) * gammainc(1.5, np.clip(x, 0, None)), 0.0)
    Kcl = 4 * np.pi * np.trapezoid(f, R)
    assert abs(Kc / Kcl - 1) < 0.01, Kc / Kcl
    return "heavy LJ (mu=100): K_c quantum/classical = %.4f" % (Kc / Kcl), Kc / Kcl


def test_load_curve_units():
    """One curve written in bohr/hartree (absolute energies) and in angstrom/cm-1 must load to the
    same (R, E) in A and cm-1; an offset that was not declared must be refused, not swallowed;
    units decided by the magnitude of the data must warn."""
    V = potentials.LJ(80.0, 3.4)
    R = np.linspace(3.0, 12.0, 60)
    E = V(R)
    off = -56.5                                  # hartree: energy of the separated fragments
    with tempfile.TemporaryDirectory() as tmp:
        au = os.path.join(tmp, "au.csv")
        np.savetxt(au, np.column_stack([R * dvr.R_TO_BOHR["angstrom"], E / dvr.CM + off]),
                   delimiter=",", header="R (bohr),E (hartree)", comments="")
        ac = os.path.join(tmp, "ac.csv")
        np.savetxt(ac, np.column_stack([R[::-1], E[::-1]]), delimiter=",",
                   header="R (angstrom),E (cm-1)", comments="")       # descending R on purpose
        bare = os.path.join(tmp, "bare.csv")
        np.savetxt(bare, np.column_stack([R, E]), delimiter=",")       # no header: units guessed

        Ra, Ea, ua = potentials.load_curve(au, zero=off)
        Rc, Ec, uc = potentials.load_curve(ac)
        assert ua[:2] == ("bohr", "hartree") and uc[:2] == ("angstrom", "cm-1"), (ua, uc)
        assert np.allclose(Ra, R, rtol=1e-12) and np.allclose(Rc, R, rtol=1e-12)
        assert np.allclose(Ea, E, atol=1e-6) and np.allclose(Ec, E, atol=1e-9), np.abs(Ea - E).max()
        Rl, El, _ = potentials.load_curve(au, zero="last")
        assert np.allclose(El, E - E[-1], atol=1e-6)
        try:
            potentials.load_curve(au)                                  # absolute energies, zero=0
        except ValueError as e:
            assert "zero" in str(e)
        else:
            raise AssertionError("accepted absolute energies as if counted from dissociation")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            potentials.load_curve(bare, r_unit="angstrom", e_unit="cm-1")
            quiet = len(w)
            potentials.load_curve(bare)
        assert quiet == 0 and len(w) == 1, [str(x.message) for x in w]
    return ("load_curve: bohr/hartree and angstrom/cm-1 files agree to %.1e cm-1; undeclared offset "
            "refused; guessed units warn" % np.abs(Ea - Ec).max())


def test_spline_wall():
    """Spline(wall=W) always uses W below R0 (it used to be dropped silently when the first
    point was repulsive); fallback_wall=W only when the first point is not repulsive."""
    V = potentials.LJ(80.0, 3.4)
    R = np.linspace(3.2, 12.0, 60)
    W = potentials.ILJ(80.0, 3.4 * 2 ** (1 / 6), 9.0)
    sw = potentials.Spline(R, V(R), wall=W)
    assert sw.wall is W
    r = np.array([2.9, 3.0, 3.1])
    assert np.allclose(sw(r), W(r) + (float(sw(np.array([3.2]))[0]) - float(W(np.array([3.2]))[0])))
    assert potentials.Spline(R, V(R), fallback_wall=W).wall is None     # repulsive first point
    R2 = np.linspace(3.9, 12.0, 60)                                     # attractive first point
    assert potentials.Spline(R2, V(R2), fallback_wall=W).wall is W
    try:
        potentials.Spline(R2, V(R2))
        raise AssertionError("an attractive first point without a wall must raise")
    except ValueError:
        pass
    return "Spline: wall= always applied below R0; fallback_wall= only for a non-repulsive first point"


def test_numerov_R0_independence():
    """Regression for the Numerov instability in a very high wall (h^2 V/12K > 1 fakes nodes):
    with V/K capped at 6/h^2 the absolute delta_l(k) must not depend on where the grid starts."""
    V = potentials.LJ(80.0, 3.4)
    mu, h = 20.0, 0.004
    K = rovib.kinetic_factor(mu)
    t = h * h / 12 * float(V(np.array([1.7]))[0]) / K
    assert t > 1, t                         # the uncapped recursion would be unstable at R0 = 1.7
    ls, ks = [0, 3, 10], np.array([0.05, 0.5, 2.0])
    d1 = scattering.phase_shifts(V, mu, ls, ks, 1.7, 14.0, h)
    d2 = scattering.phase_shifts(V, mu, ls, ks, 2.4, 14.0, h)
    err = float(np.max(np.abs(d1 - d2)))
    assert err < 1e-8, err
    return "Numerov: h^2 V/12K = %.1f at R0 = 1.7 A; max|delta(R0 = 1.7) - delta(R0 = 2.4)| = %.1e rad" % (t, err)


def test_barrier_high_J():
    """Regression: at high J the bottom of the effective well rises above U(Rmax) > 0; the barrier and
    the WKB quasi-bound levels must still be found (the global argmin used to land on Rmax)."""
    V = potentials.LJ(130.0, 3.45)
    mu = 11.95
    K = rovib.kinetic_factor(mu)
    found = None
    for J in range(20, 80):
        R = np.linspace(2.8, 40.0, 20001)
        U = V(R) + K * J * (J + 1) / R**2
        wb = rovib.well_and_barrier(U)
        if wb is not None and U[wb[0]] > U[-1] and U[wb[1]] > 0:
            found = J
            break
    assert found is not None, "no J with the well bottom above U(Rmax) in 20..79"
    b40 = rovib.effective_barrier(V, mu, found, 2.8, 40.0)
    b12 = rovib.effective_barrier(V, mu, found, 2.8, 12.0)
    assert b40 is not None and b12 is not None
    assert abs(b40[1] - b12[1]) < 1e-3 * abs(b12[1]), (b40, b12)
    w40 = scattering.wkb_resonances(V, mu, found, 2.8, 40.0)
    w12 = scattering.wkb_resonances(V, mu, found, 2.8, 12.0)
    assert len(w40) == len(w12) and len(w40) > 0, (w40, w12)
    return ("barrier at high J: J = %d (well bottom above U(40 A)); top %.2f cm-1 with Rmax = 40 and 12 A; "
            "%d WKB quasi-bound level(s) in both" % (found, b40[1], len(w40)))


def test_resonance_scan_once():
    """Regression: a resonance wider than the energy step of the scan rises over two or more
    consecutive intervals; each one used to be zoomed on its own and the same resonance came back
    twice. One entry per quasi-bound level, as many as WKB finds."""
    V = potentials.LJ(80.0, 3.4)
    mu, l = 12.0, 27
    top = rovib.effective_barrier(V, mu, l, 2.8, 40.0)[1]
    res = scattering.resonance_scan(V, mu, l, 1e-3, 0.98 * top, 2.6, 40.0, 0.004)
    wkb = scattering.wkb_resonances(V, mu, l, 2.8, 40.0)
    assert len(res) == len(wkb), (res, wkb)
    for (Er, G, _), (_, Ew, _) in zip(res, wkb):
        assert abs(Er - Ew) < 0.5, (res, wkb)       # same level, not a neighbour counted twice
    return ("resonance_scan (LJ, l = %d): %d quasi-bound level(s), each once; widest Gamma = %.3g cm-1"
            % (l, len(res), max(r[1] for r in res)))


def test_quantum_hard_spheres():
    """Quantum hard spheres (distinguishable): B/B_cl = 1 + (3/4) x + x^2/(2 pi) + ..., x = Lambda_mu/sigma."""
    class HS(potentials.Potential):
        def __init__(self, s):
            self.s = s

        def __call__(self, R):
            R = np.asarray(R, float)
            return np.where(R < self.s, 1e12, 0.0)

    sig, mu, T = 3.0, 4.0, 500.0
    K = rovib.kinetic_factor(mu)
    b = virial.beta_cm(T)
    x = math.sqrt(4 * math.pi * b * K) / sig
    kmax = math.sqrt(30.0 / (b * K))
    ks = np.linspace(1e-3, kmax, 800)
    Rb = sig + 0.5
    ls = np.arange(0, int(kmax * Rb) + 1)
    d = scattering.phase_shifts(HS(sig), mu, ls, ks, sig - 0.5, Rb, 0.002)
    Bq = virial.B_quantum({}, d, ls, ks, T, mu)[0]
    Bc = 2 * math.pi * virial.NA * sig**3 / 3 * 1e-24
    ser = 1 + 0.75 * x + x * x / (2 * math.pi)
    assert abs(Bq / Bc - ser) < 2e-3, (x, Bq / Bc, ser)
    return "quantum hard spheres, Lambda/sigma = %.3f: B/B_cl = %.5f ; series 1 + 3x/4 + x^2/2pi = %.5f" % (
        x, Bq / Bc, ser)


if __name__ == "__main__":
    print(test_morse_levels())
    print(test_lj_classical())
    print(test_hard_sphere_phase())
    print(test_levinson_morse())
    for row in test_quantum_B_semiclassical():
        print("LJ mu=4 T=%5.0f: Bqm=%9.4f Bcl=%9.4f B1=%8.4f B2=%8.4f (Bq-Bc)/B1=%.4f "
              "(Bq-Bc-B1)/B2=%.3f" % row)
    s, r = test_association_classical_limit()
    print(s)
    print(test_load_curve_units())
    print(test_spline_wall())
    print(test_numerov_R0_independence())
    print(test_barrier_high_J())
    print(test_resonance_scan_once())
    print(test_quantum_hard_spheres())
    print("VDW OK")
