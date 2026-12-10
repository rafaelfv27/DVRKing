##   PYTHON FILE HEADER #
##
##   File:         [rovib.py]
##
##   Author(s):    ['Pedro H.F Matias','Daniel F. Scalabrini-Machado','Rafael F. Veríssimo']
##   Site(s):      ['https://github.com/phfmatias']
##   Email(s):     ['pedrohfmatias@gmail.com']
##   Credits:      ['Copyright © 2026 LEEDMOL. All rights reserved.']
##   Date:         ['10.12.2026']
##   Version:      ['0.0.1']
##   Status:       ['Development']
##   Language:     ['Python']
##   Description:  ['Rovibrational levels of a van der Waals pair for every J by sinc-DVR.']

"""Rovibrational levels of a van der Waals pair for every J, by sinc-DVR.

dvr.py diagonalizes J = 0 and 1 and extrapolates the rest with Dunham's expansion. For a
shallow well that is not good enough: the Dunham series built from the four lowest levels
misplaces the upper ones and has no notion of where the rotational ladder of each v ends. Here
every J is diagonalized directly, with the centrifugal term inside the Hamiltonian, until no
bound level is left.

Units: R in angstrom, energies in cm-1 (zero at dissociation), masses in u. The kinetic factor
is K = hbar^2/(2 mu) = HB2/mu cm-1 A^2. The Hamiltonian is the Colbert-Miller particle-in-a-box
sinc-DVR of dvr.build_hamiltonian, reused as is by passing it the "atomic-unit" mass 1/(2K).
"""
import numpy as np
from scipy.linalg import eigh

import dvr

# hbar^2/(2 u A^2) in cm-1 (CODATA 2018): K = HB2 / mu[u]
_H, _C, _U = 6.62607015e-34, 2.99792458e10, 1.66053906660e-27
HB2 = (_H / (2 * np.pi))**2 / (2 * _U * 1e-20) / (_H * _C)


def kinetic_factor(mu):
    return HB2 / mu


def hamiltonian(V, mu, Rmin, Rmax, N, J=0):
    """DVR Hamiltonian (cm-1) and grid (A) for rotation J."""
    K = kinetic_factor(mu)
    return dvr.build_hamiltonian(Rmin, Rmax, N, 1.0 / (2.0 * K),
                                 lambda r: V(r) + K * J * (J + 1) / r**2)


def levels_J(V, mu, Rmin, Rmax, N, J=0, Emax=0.0, vectors=False):
    """Eigenvalues below Emax (cm-1) for one J; optionally the eigenvectors on the grid."""
    H, x = hamiltonian(V, mu, Rmin, Rmax, N, J)
    K = kinetic_factor(mu)
    lo = float(np.min(V(x) + K * J * (J + 1) / x**2)) - 1.0   # H >= min(V_eff): T is positive
    if lo >= Emax:
        return (np.empty(0), np.empty((N, 0)), x) if vectors else np.empty(0)
    if vectors:
        e, c = eigh(H, subset_by_value=(lo, Emax))
        return e, c, x
    return eigh(H, eigvals_only=True, subset_by_value=(lo, Emax))


def all_levels(V, mu, Rmin, Rmax, N, Jmax=2000, Emax=0.0):
    """{J: array of bound E(v,J)} for J = 0, 1, ... until a J has no level below Emax."""
    out = {}
    for J in range(Jmax + 1):
        e = levels_J(V, mu, Rmin, Rmax, N, J, Emax)
        if e.size == 0:
            break
        out[J] = e
    return out


def count(levels):
    """(number of (v,J) states, sum of 2J+1 degeneracies, highest J, highest v)."""
    n = sum(len(e) for e in levels.values())
    if n == 0:
        return 0, 0, None, None
    g = sum((2 * J + 1) * len(e) for J, e in levels.items())
    return n, g, max(J for J, e in levels.items() if len(e)), max(len(e) for e in levels.values()) - 1


def expectation(V, mu, Rmin, Rmax, N, J, fn):
    """<v,J| fn(R) |v,J> for the bound levels of one J (DVR quadrature: diagonal in fn)."""
    e, c, x = levels_J(V, mu, Rmin, Rmax, N, J, vectors=True)
    return e, (c**2 * fn(x)[:, None]).sum(axis=0)


def well_and_barrier(U):
    """(i_well, i_top) of an effective potential on a grid: the FIRST local minimum from the inner wall
    (the well) and the highest point beyond it (the centrifugal barrier). None if there is no well.
    The global argmin is wrong at high J: the well bottom rises above U(Rmax) = K J(J+1)/Rmax^2 and the
    minimum lands on the last grid point."""
    d = np.diff(U)
    idx = np.nonzero((d[:-1] < 0) & (d[1:] >= 0))[0]
    if idx.size == 0:
        return None
    i0 = int(idx[0]) + 1
    return i0, i0 + int(np.argmax(U[i0:]))


def effective_barrier(V, mu, J, Rmin, Rmax, n=20001):
    """Top of V + K J(J+1)/R^2 outside the well: (R_top, V_top); None if no barrier."""
    K = kinetic_factor(mu)
    R = np.linspace(Rmin, Rmax, n)
    U = V(R) + K * J * (J + 1) / R**2
    wb = well_and_barrier(U)
    if wb is None:
        return None
    i0, j = wb
    if j == len(R) - 1 or U[j] <= 0:
        return None
    return float(R[j]), float(U[j])
