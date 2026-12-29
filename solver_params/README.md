# Modcell solver parameter files

Optional LP solver tuning for benchmarking. Pass a directory with `--solver-params-dir`:

```bash
mpirun -np 1 ./src/modcell3 -l gurobi --solver-params-dir=solver_params cases/ecoli-gem/ out.pop
```

## Behavior

| Situation | Result |
|---|---|
| `--solver-params-dir` not set | Built-in defaults in C++ code |
| Directory set, file missing | Info message, built-in defaults |
| Directory set, file present | Load native file; `Threads=1` forced for Gurobi/CPLEX/MOSEK |
| Solver is GLPK or Clp | Param directory ignored (no file support) |

Parameter files are loaded on top of the built-in defaults, and each LP solve sets the simplex method by phase (dual for growth, primal for non-growth). CPLEX re-applies its built-in defaults after loading, so those settings override the file.

## File layout

### Recommended profiles (`solver_params/`)

Tuned for Modcell's warm-started LP reoptimization (dual simplex, MPI-safe):

| Solver | File |
|---|---|
| Gurobi | `gurobi.prm` |
| CPLEX | `cplex.prm` |
| HiGHS | `highs.options` |
| MOSEK | `mosek.par` |

These match the built-in C++ defaults when no `--solver-params-dir` is passed.

### Vendor-minimal profiles (`solver_params/vendor/`)

Reduced profiles (single thread for Gurobi/CPLEX/MOSEK, effectively unlimited time limit, silent):

```bash
mpirun -np 1 ./src/modcell3 -l gurobi --solver-params-dir=solver_params/vendor ...
```

## GLPK

GLPK has no parameter file support. It always uses built-in settings (`tm_lim=10 s`, silent simplex, basis warm-start).
