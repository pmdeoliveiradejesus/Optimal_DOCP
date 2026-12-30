# Optimal coordination, version for GNU Octave

Run `main_optimizer_2026_octave`. No packages are needed: the LP is solved with `glpk`, which is part of Octave (`lp_solver.m`; in MATLAB it calls `linprog`).

Differences with `main_optimizer_2026.m`. The model, the data and the convergence criterion are the same.

- `linprog` was replaced by `lp_solver`.
- Names that were both input arguments and globals are now only arguments (or only globals, in the case of `loadsflag`), because Octave rejects the double declaration.
- The program ends with the short-circuit ratio at the buses of the plants (`run_SCRcalc.m`).
- `sc_cached.m` solves each fault only once. The currents do not depend on the dials.
- The histograms were left out.

`results_octave_D.csv` (prefault load flow and loads) and `results_octave_D_no_prefault.csv` (neither): relay, relay in the paper, dial setting D. Both agree with MATLAB.

## Test cases

Choose the data file at the start of the program. Results with `loadsflag=0` and `reply2='n'`:

| Data file | Curve | FVAL [s] | Mean primary time [ms] | Sensitivity [%] | Selectivity [%] | SCR |
|---|---|---|---|---|---|---|
| `..._data` | EI | 3.372 | 360 | 94.25 | 100 | 10.06 |
| `..._data_IBR` | EEEI | 35.940 | 4596 | 77.90 | 100 | 2.62 |
| `..._data_IBR` with EI | EI | 7.223 | 729 | 77.90 | 100 | 2.62 |
| `..._data_IBR2` | EI | 5.769 | 583 | 84.90 | 100 | 3.73 |
| `..._data_IBR3` | EI | 5.758 | 580 | 83.40 | 100 | 3.80 |

With `loadsflag=1` and `reply2='y'` the model of the converter (a voltage behind 1/1.4) gives more than 1.4 times its rated current. Do not use that option with the IBR cases.
