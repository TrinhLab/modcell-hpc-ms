# Modcell solver parameter files

Optional LP solver tuning for benchmarking. Pass a directory with `--solver-params-dir`:

```bash
./modcell3 -l gurobi --solver-params-dir=/path/to/solver_params cases/ecoli-gem/ out.pop
```

## Behavior

| Situation | Result |
|---|---|
| `--solver-params-dir` not set | Built-in defaults in C++ code |
| Directory set, file missing | Info message, built-in defaults |
| Directory set, file present | Load native file; `Threads=1` forced for Gurobi/CPLEX/MOSEK |
| Solver is GLPK | Param directory ignored (no file support) |

## File layout

### Recommended profiles (`solver_params/`)

Tuned for Modcell's warm-started LP reoptimization (dual simplex, MPI-safe):

| Solver | File |
|---|---|
| Gurobi | `gurobi.prm` |
| CPLEX | `cplex.prm` |
| HiGHS | `highs.options` |
| SCIP | `scip.set` |
| MOSEK | `mosek.par` |

These match the built-in C++ defaults when no `--solver-params-dir` is passed.

### Vendor-minimal profiles (`solver_params/vendor/`)

Near-vendor defaults with only MPI safety constraints (single thread, 10 s time limit, silent):

```bash
./modcell3 -l gurobi --solver-params-dir=solver_params/vendor ...
```

## GLPK

GLPK has no parameter file support. It always uses built-in settings (`tm_lim=10 s`, silent simplex, basis warm-start).
