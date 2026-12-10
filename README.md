# DVRKing

Sinc-DVR solver for the 1D vibrational Schrödinger equation of a diatomic molecule
(Colbert & Miller, *J. Chem. Phys.* **96**, 1982, 1992), in Python/NumPy/SciPy.

Give it a potential energy curve and it returns the vibrational levels, the spectrum and the
spectroscopic constants.

On top of the solver there is a set of modules for van der Waals pairs (pseudo-diatomic
model): intermolecular potentials, rovibrational levels for every J, second virial
coefficient, elastic scattering and complexation thermodynamics. See
[Van der Waals modules](#van-der-waals-modules).

## What the script does

Input: a CSV with two columns — internuclear distance `r` and potential energy `V`.
Output: vibrational levels, spectrum and spectroscopic constants, in cm⁻¹.

Pipeline (`dvr.py`):

1. **Reads the CSV** and converts it to bohr/hartree. The units are detected automatically
   (column name first, magnitude of the data second) and can be forced with
   `--r-unit` / `--e-unit`.
2. **Fits an extended Rydberg potential of order 6** to the points, by variable projection
   (linear least squares in `De, xe, c2..c6` inside a 2D fit in `Re, c1`).
   Returns `De, Re, xe, c1..c6` and the rms of the fit.
3. **Builds the DVR Hamiltonian** on a uniform 500-point grid covering the `r` range of the
   CSV. Kinetic energy from the analytic Colbert-Miller formulas (particle in a box);
   potential on the diagonal.
4. **Diagonalizes** (`scipy.linalg.eigh`) for J=0 and J=1 — the centrifugal term `J(J+1)/2μr²`
   enters the potential. Every bound state below `De` is returned: the number of levels is
   automatic, not a parameter. Spurious "box" levels near the threshold are
   discarded.
5. **Computes the constants**: `we, wexe, weye` from the differences of the first 4 levels;
   `alfae, gamae` combining the J=0 constants with the J=1 spacings; `Be` and `Bv` from
   `Bv = (E_v(J=1) − E_v(J=0))/2`.
6. **Extrapolates by Dunham** to arbitrary J (the DVR only diagonalizes at J=0 and J=1) and
   finds the two summation limits: `vmax` from `ε(v,0) < De` and `vmax` from `Bv > 0`.
7. **Sums the rovibrational partition function** and from it the thermodynamics:

   ```
   Q(T) = Σ_v Σ_J (2J+1) exp(−[ε(v,J) − ε(0,0)]·hc/kT)
   ```

   Explicit double sum — no Euler-Maclaurin, so nothing assumes high T. It is cut at the
   `vmax` of `Bv > 0` (beyond it ε falls with J and the sum diverges) and at the J where the
   term is already worth `e⁻⁴⁰`. It yields `Q, U, Cv, S, G` per mole, rovibrational only: no
   translation, no electronic, no `pV` (hence `H = U` and `G = A`). Zero at `ε(0,0)`, so
   `Q → 1`, `U → 0`, `S → 0` as `T → 0`.
8. **Writes** `<name>_out.txt` and, by default, a LaTeX/PDF report `<name>_report.pdf`
   with five tables and four figures (potential energy curve + fit, fit residual,
   level ladder, spacing roll-off) — `dvrreport.py`.

Everything but the reduced mass comes from the CSV: the grid is the `r` range, the number of
levels is the set of bound states below the fitted `De`.

## How to run

Requirements: Python 3, `numpy`, `scipy`, `matplotlib` (PDF only) and `pdflatex` on the PATH
(PDF only).

```bash
pip install numpy scipy matplotlib
```

Usage:

```bash
python dvr.py <file.csv> (--mass-amu M | --mass M) [--r-unit U] [--e-unit U]
                         [--jmax J] [--temps LIST] [--no-pdf]
```

The reduced mass is mandatory, in the units you prefer:

- `--mass-amu` — in amu (converted internally by 1822.88839)
- `--mass` — in electron masses (atomic units)

Examples:

```bash
# Li–C70, reduced mass 6.884168 amu -> Li_Omega_out.txt + Li_Omega_report.pdf
python dvr.py Li_Omega.csv --mass-amu 6.884168

# text only, no LaTeX
python dvr.py potential.csv --mass 218947.07152 --no-pdf

# forcing the units of the CSV
python dvr.py mydata.csv --mass-amu 6.884168 --r-unit angstrom --e-unit eV

# custom temperatures in the thermodynamic table (--temps '' skips the table)
python dvr.py Li_Omega.csv --mass-amu 6.884168 --temps 273.15,298.15,500,1000
```

CSV format: two columns, separated by comma or whitespace, with or without a header.
Header lines naming the unit (`radii_bohr,E_hartree`) bypass the detection
heuristic. Accepted units: `r` in `bohr`/`angstrom`; `V` in `hartree`, `cm-1`, `eV`,
`kcal/mol`, `kJ/mol`.

## Van der Waals modules

Five modules treat a weakly bound pair A···B as a pseudo-diatomic. They have no command
line: import them from a Python script or notebook started in this folder. They only need
`numpy` and `scipy`.

| Module | What it gives |
|---|---|
| `potentials.py` | `LJ`, `ILJ`, `Ryd6`, `Spline` potentials, fits to ab initio points, site averages |
| `rovib.py` | bound levels `E(v,J)` for every J, by direct diagonalization |
| `virial.py` | second virial coefficient `B12(T)`: classical, Wigner-Kirkwood, quantum |
| `scattering.py` | absolute phase shifts, quasi-bound levels (resonances) and their widths |
| `complexation.py` | `A + B ⇌ AB`: `K`, `ΔG°`, `ΔH°`, `ΔS°`, fraction complexed, populations |

**Units are not those of `dvr.py`.** Here `R` is in angstrom, energies in cm⁻¹ with the zero
at the dissociation limit (`V < 0` in the well, bound levels negative), reduced mass in u and
`T` in K. `potentials.MEV_CM` converts meV to cm⁻¹. The conversion is done once, at the
input: `potentials.load_curve` reads the same CSV as `dvr.py`, in any of its units, and
returns `R` in angstrom and `E` in cm⁻¹.

The usual chain is potential → levels → virial / complexation, with scattering needed only
for the quantum virial and the resonances. The numbers in the comments below are for
`V = potentials.LJ(80.0, 3.4)` and `mu = 12.0`.

### 1. Potential

Every potential is callable, `V(R)`, and has `V.d1(R)`, `V.d2(R)`, `V.params()` and
`V.minimum(lo, hi)`.

```python
import numpy as np
import potentials

V = potentials.LJ(80.0, 3.4)             # eps (cm-1), sigma (A)
V = potentials.ILJ(80.0, 3.8, 9.0)       # eps (cm-1), Rm (A), beta
V.minimum(3.0, 6.0)                      # (Re, V(Re))

# from ab initio points: any unit dvr.py accepts in, angstrom and cm-1 out
R, E, units = potentials.load_curve("curve.csv")                    # units from the header
R, E, units = potentials.load_curve("curve.csv", r_unit="bohr", e_unit="hartree",
                                    zero=-56.512345)                # absolute energies
V, info = potentials.fit_ilj(R, E)       # also fit_lj and fit_ryd6
print(V.params(), info["rms"], info["ok"])
V = potentials.Spline(R, E)              # no model: cubic spline + wall + -C6/R^6 - C8/R^8
```

`load_curve` takes the CSV format of `dvr.py`: `r` in `bohr`/`angstrom`, `V` in `hartree`,
`cm-1`, `eV`, `kcal/mol` or `kJ/mol`, read from `r_unit`/`e_unit`, else from the header
(`R (angstrom),E (cm-1)`), else guessed from the magnitude of the data. The guess was made
for chemical bonds and misreads a van der Waals well (3.8 Å passes for bohr), so it warns:
name the units. The energies must count from the dissociation limit: `zero` is the energy
of that limit in the unit of the file (default 0), or `"last"` to use the point at the
largest `R`. A file with absolute energies and no `zero` is refused with a `ValueError`.

A fit returns the potential and a dict with `x`, `chi2`, `chi2_red`, `rms`, `maxabs`, `cov`
and `ok`. `Spline` builds its own exponential wall below the first point, which needs that
point to be repulsive; otherwise pass `wall=` or `fallback_wall=` with another potential.
For several orientations of the same pair, `Media` combines site potentials with weights and
`LegendreSites` expands them in Legendre polynomials.

### 2. Rovibrational levels

`dvr.py` diagonalizes J=0 and 1 and extrapolates with Dunham, which is poor for a shallow
well. `rovib.py` diagonalizes every J until no bound level is left.

```python
import rovib

mu = 12.0                                              # reduced mass, u
levels = rovib.all_levels(V, mu, 2.8, 40.0, 1400)      # Rmin, Rmax (A), grid points
levels[0]                                              # E(v, J=0) in cm-1, 7 levels
rovib.count(levels)                                    # (99 states, sum of 2J+1, Jmax 26, vmax 6)

rovib.levels_J(V, mu, 2.8, 40.0, 1400, J=3)            # one J only
E, r_mean = rovib.expectation(V, mu, 2.8, 40.0, 1400, 0, lambda r: r)   # <R> per level
rovib.effective_barrier(V, mu, 25, 2.8, 40.0)          # (R_top, V_top) of the centrifugal barrier
```

`levels` is the dict `{J: array of E(v,J)}` that `virial.py` and `complexation.py` take.
Put `Rmin` inside the repulsive wall and `Rmax` far enough for the last level, which is very
extended (`<R>` = 17 Å for the top level here). Check convergence by raising `Rmax` and the
number of points. `all_levels` takes around 15 s for this example.

### 3. Second virial coefficient

```python
import virial

T = 200.0                                                         # one temperature per call
Bcl = virial.B_classical(V, T, C6=V.C6, Rt=30.0, lo=1.0, hi=30.0) # -43.62 cm3/mol
B1 = virial.B_wk(V, T, mu, 1, Rt=30.0, lo=1.0, hi=30.0)           # +0.385, order hbar^2
B2 = virial.B_wk(V, T, mu, 2, Rt=30.0, lo=1.0, hi=30.0)           # -0.002, order hbar^4
B = Bcl + B1 + B2

virial.B_bound(levels, T, mu)                                     # bound-state part only
```

`B` comes out in cm³/mol. The integral runs from `lo` to `hi`; with `C6` and `Rt` the tail
beyond `Rt` is added analytically as `-C6/R^6`, without them it is dropped (`V.C6` exists
for `LJ`, `ILJ` and `Spline`, not for `Ryd6`). The functions take a scalar `T`: loop over
the temperatures. `B_anisotropic` averages the Mayer function
over a list of site potentials, and `B_quantum` is the Beth-Uhlenbeck result, which needs
the phase shifts of step 5.

### 4. Complexation thermodynamics

```python
import complexation

T = np.array([100.0, 200.0, 298.15])
out = complexation.association(levels, T, mu)
out["K"]                                           # [0.0244, 0.0037, 0.0013], p0 = 1 bar
out["dG0"], out["dH0"], out["dS0"]                 # kJ/mol, kJ/mol, J/(mol K)

complexation.fraction_complexed(out["K"], 1.0)     # fraction of A bound at 1 bar of B
complexation.dG_at_pressure(out["dG0"], T, 0.1)    # all three species at 0.1 bar
complexation.populations(levels, 298.15)           # {v: population}; by="vJ" for (v, J)
```

`association` returns arrays over `T` under the keys `q`, `Kc` (Å³), `K`, `dG0`, `dH0`,
`dS0`, `dCp0` and `<E>`. The model assumes ideal gases and that A and B keep the same
internal states free and bound, so only the relative motion counts. `closed_forms` gives the
seven closed-form rovibrational partition functions of the group's spreadsheet from a dict
of spectroscopic constants.

### 5. Scattering and resonances

```python
import math
import scattering

R0, Rb, h = 2.6, 16.0, 0.004        # start inside the wall, matching radius, Numerov step (A)
K = rovib.kinetic_factor(mu)        # hbar^2/(2 mu), cm-1 A^2;  E = K k^2
kmax = math.sqrt(25.0 / (virial.beta_cm(200.0) * K))    # exp(-E/kT) is dead beyond this
ks = np.linspace(1e-3, kmax, 300)   # wave numbers, 1/A
ls = np.arange(0, int(kmax * Rb) + 1)

delta = scattering.phase_shifts(V, mu, ls, ks, R0, Rb, h)     # shape (len(ls), len(ks)), rad
Bq, Bbound, Bcont = virial.B_quantum(levels, delta, ls, ks, 200.0, mu)

# quasi-bound levels of one l, between threshold and the top of the centrifugal barrier
l = 26
R_top, V_top = rovib.effective_barrier(V, mu, l, 2.8, 40.0)
scattering.resonance_scan(V, mu, l, 1e-3, 0.98 * V_top, R0, 40.0, h)   # [(E_r, Gamma, resolved)]
scattering.wkb_resonances(V, mu, l, 2.8, 40.0)                          # [(v, E, Gamma)], WKB
```

The phase shifts are absolute, not modulo π, so `delta[l, 0] / π` at small `k` counts the
bound states of that `l` (Levinson's theorem). `R0` must be deep in the repulsive wall and
`h` well below half the local wavelength; `phase_shifts` raises if the step is too coarse.
The potential
only acts up to `Rb`: `B_quantum` leaves out the tail beyond it, and `quantum_B_point` in
`test_vdw.py` shows how that tail is added. In `resonance_scan`, `resolved = False` means
the resonance is narrower than the scan could resolve and `Gamma` is only an upper bound.

## Files

| File | Contents |
|---|---|
| `dvr.py` | solver: CSV reading, fit, Hamiltonian, diagonalization, constants, thermodynamics |
| `dvrreport.py` | figures and LaTeX/PDF report (no physics) |
| `potentials.py` | intermolecular potentials and fits for van der Waals pairs |
| `rovib.py` | rovibrational levels of a van der Waals pair for every J |
| `virial.py` | second virial coefficient: classical, Wigner-Kirkwood and quantum |
| `scattering.py` | phase shifts, resonances and WKB widths |
| `complexation.py` | thermodynamics of `A + B ⇌ AB` |
| `test_thermo.py` | checks of `dvr.thermo` — `python3 test_thermo.py` |
| `test_vdw.py` | checks of the van der Waals modules against closed forms — `python3 test_vdw.py` |

## Notes

- `dvr.py` works in atomic units internally; energies converted with 219474.631
  (hartree → cm⁻¹) and masses with 1822.88839 (amu → electron masses).
- The van der Waals modules work in angstrom, cm⁻¹ and u, with CODATA constants.
