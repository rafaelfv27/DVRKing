##   PYTHON FILE HEADER #
##
##   File:         [complexation.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Thermodynamics of A + B <=> AB for a van der Waals pair in the pseudo-diatomic model.']

"""Thermodynamics of A + B <=> AB for a van der Waals pair (pseudo-diatomic model).

Assumptions (the pseudo-diatomic model of the group's papers): ideal gases; the internal
states of A and B are the same free and bound (NH3 keeps rotating freely inside the complex,
which for NH3-Ng is close to the truth), so only the relative motion changes. Then

    K_c = [AB]/([A][B]) = Lambda_mu^3 q,   q = sum_{v,J} (2J+1) exp(-beta E_vJ),
    E_vJ < 0 measured from the dissociation limit, Lambda_mu = h/sqrt(2 pi mu k T),
    K  = K_c p0/(k T)          (dimensionless, standard state p0 = 1 bar)
    dG0 = -R T ln K,  dH0 = N_A <E> - (5/2) R T,  dS0 = (dH0 - dG0)/T,
<E> the Boltzmann mean energy of the bound states. At partial pressure p_B of the partner, the
fraction of A that is complexed is x = K p_B/p0 / (1 + K p_B/p0).

Units: E in cm-1, T in K, mu in u; energies out in kJ/mol, entropies in J/(mol K).
Everything here takes the level set {J: E array} of rovib.all_levels.
"""
import warnings

import numpy as np

import rovib

H, C, KB, NA = 6.62607015e-34, 2.99792458e10, 1.380649e-23, 6.02214076e23
C2 = H * C / KB
RGAS = KB * NA
P0 = 1.0e5                     # Pa
CM_KJMOL = H * C * NA / 1000   # 1 cm-1 in kJ/mol


def _flat(levels):
    if not any(len(e) for e in levels.values()):
        return np.zeros(0), np.zeros(0)
    E = np.concatenate([np.asarray(e, float) for e in levels.values()])
    g = np.concatenate([np.full(len(e), 2 * J + 1.0) for J, e in levels.items()])
    return E, g


def log_partition(levels, T):
    """ln q, <E> (cm-1) and var(E) (cm-2) over T, without overflow at very low T.
    No bound state: ln q = -inf, <E> and var = nan (with a warning)."""
    E, g = _flat(levels)
    T = np.atleast_1d(np.asarray(T, float))
    if E.size == 0:
        warnings.warn("no bound state: q = 0, K = 0, dG0 = +inf")
        nan = np.full(len(T), np.nan)
        return np.full(len(T), -np.inf), nan, nan
    x = -C2 * E[None, :] / T[:, None]
    xm = x.max(axis=1, keepdims=True)
    w = g[None, :] * np.exp(x - xm)
    s = w.sum(axis=1)
    lnq = np.log(s) + xm[:, 0]
    e1 = (w * E[None, :]).sum(axis=1) / s
    e2 = (w * E[None, :] ** 2).sum(axis=1) / s
    return lnq, e1, e2 - e1**2


def partition(levels, T):
    """q(T) = sum (2J+1) exp(-c2 E/T), energies from the dissociation limit (so q > 1 at low T).
    Returns q, <E> (cm-1) and <E^2> - <E>^2 (cm-2) arrays over T. (q overflows below ~0.3 K
    for NH3-Kr; association() works with ln q.)"""
    lnq, e1, var = log_partition(levels, T)
    with np.errstate(over="ignore"):
        return np.exp(lnq), e1, var


def lambda3_A3(T, mu):
    """Lambda_mu^3 in A^3."""
    K = rovib.kinetic_factor(mu)
    return (4 * np.pi * (C2 / np.asarray(T, float)) * K) ** 1.5


def association(levels, T, mu):
    """dict of arrays over T: q, Kc (A^3), K (p0 = 1 bar), dG0, dH0 (kJ/mol), dS0 (J/mol/K),
    dCp0 (J/mol/K), <E> (cm-1)."""
    T = np.atleast_1d(np.asarray(T, float))
    lnq, e1, var = log_partition(levels, T)
    lnK = np.log(lambda3_A3(T, mu) * 1e-30 * P0 / (KB * T)) + lnq
    with np.errstate(over="ignore"):
        q, K = np.exp(lnq), np.exp(lnK)
    Kc = lambda3_A3(T, mu) * q
    dG = -RGAS * T * lnK / 1000
    dH = e1 * CM_KJMOL - 2.5 * RGAS * T / 1000
    dS = (dH - dG) * 1000 / T
    # d<E>/dT = var * c2/T^2 (cm-1/K); dCp0 = N_A d<E>/dT - (5/2) R
    dCp = var * C2 / T**2 * CM_KJMOL * 1000 - 2.5 * RGAS
    return {"T": T, "q": q, "Kc": Kc, "K": K, "dG0": dG, "dH0": dH, "dS0": dS, "dCp0": dCp,
            "Emean": e1}


def fraction_complexed(K, p_partner_bar):
    """Equilibrium fraction of A bound to B at partner partial pressure p (bar), p0 = 1 bar."""
    y = np.asarray(K) * p_partner_bar
    return y / (1 + y)


def dG_at_pressure(dG0, T, p_bar):
    """dG of A(p) + B(p) -> AB(p), all three at the same partial pressure p (bar): the quantity
    plotted in the paper, dG0 - RT ln(p/p0) (kJ/mol). Not an equilibrium criterion by itself."""
    return dG0 - RGAS * np.asarray(T) * np.log(p_bar) / 1000


def populations(levels, T, by="v"):
    """Boltzmann populations at one T grouped by v (summed over J) or by (v, J)."""
    beta = C2 / T
    tot = 0.0
    out = {}
    for J, e in levels.items():
        for v, ev in enumerate(e):
            w = (2 * J + 1) * np.exp(-beta * ev)
            key = v if by == "v" else (v, J)
            out[key] = out.get(key, 0.0) + w
            tot += w
    return {k: w / tot for k, w in out.items()}


# ------------------------------------------------------------------ closed forms (the planilha)
def closed_forms(c, T, vmax):
    """The seven closed-form Q_rv of the group's spreadsheet (definitions of the CO Cp report,
    24/09/2026), referred to E(0,0). c: dict we, wexe, weye (optional), Be, alfae, De_k (the
    centrifugal constant; Kratzer 4Be^3/we^2 if absent). vmax: highest v kept. Returns dict.
    As in the CO report, G(v) keeps the weye term in Q1-Q3 and drops it in Q4/Q5."""
    T = np.atleast_1d(np.asarray(T, float))
    v = np.arange(vmax + 1)[:, None]
    u = v + 0.5
    we, wx = c["we"], c["wexe"]
    wy = c.get("weye", 0.0)
    G = we * u - wx * u**2 + wy * u**3
    G0 = G[0]
    Gn = we * u - wx * u**2                  # without weye (Q4, Q5)
    Bv = c["Be"] - c["alfae"] * u
    if np.any(Bv <= 0):
        raise ValueError("B_v <= 0 for v <= vmax = %d: the closed forms are meaningless" % vmax)
    x = C2 * Bv / T[None, :]
    boltz = np.exp(-C2 * (G - G0) / T[None, :])
    boltzn = np.exp(-C2 * (Gn - Gn[0]) / T[None, :])
    Dk = c.get("De_k", 4 * c["Be"] ** 3 / we**2)
    S_ok = 1 / x + 1 / 3 + x / 15 + 4 * x**2 / 315
    S_pl = 1 / x + 1 / 3 + x / 15 + x**2 / 60 - x**3 / 720
    Be = c["Be"]
    Q = {}
    Q["Q1 Mulholland per level"] = (boltz * S_ok).sum(axis=0)
    Q["Q2 Mulholland (spreadsheet series)"] = (boltz * S_pl).sum(axis=0)
    Q["Q3 separable rotor"] = T / (C2 * Be) * boltz.sum(axis=0)
    Q["Q4 Foglia"] = (boltzn * (T[None, :] / (C2 * Be))
                      * (1 + c["alfae"] / Be * u * (1 - np.exp(-C2 * Gn / T[None, :])))).sum(axis=0)
    # 2 De_k (kT)^2/B_v^3; with the Kratzer De_k = 4Be^3/we^2 this is 8 Be^3 T^2/(c2^2 we^2 Bv^3)
    Q["Q5 Allison full"] = (boltzn * (1 / 3 + T[None, :] / (C2 * Bv) + C2 * Bv / (15 * T[None, :])
                                      + 2 * Dk * T[None, :] ** 2
                                      / (C2**2 * Bv**3))).sum(axis=0)
    B0 = Be - c["alfae"] / 2
    w6 = we - wx
    q6v = 1 / (1 - np.exp(-C2 * w6 / T))
    Q["Q6 Allison harmonic"] = q6v * T / (C2 * B0)
    Q["Q7 traditional RRHO"] = 1 / (1 - np.exp(-C2 * we / T)) * T / (C2 * Be)
    return Q
