# LP Solver Support in ModCell-HPCms

## Overview

Unified LP abstraction with runtime selection (`-l` / `--solver`):

| Solver | Availability | Param file |
|--------|--------------|------------|
| **GLPK** | Always (default) | ignored |
| **Gurobi** | Optional | `gurobi.prm` |
| **CPLEX** | Optional | `cplex.prm` |
| **HiGHS** | Optional | `highs.options` |
| **MOSEK** | Optional | `mosek.par` |
| **Coin CLP** | Optional | ignored (built-in defaults only) |

## Usage

```bash
# From repo root; PROBLEM_DIR is a case directory (not a single .mps file)
mpirun -np 1 ./src/modcell3 -l glpk cases/ecoli-gem/ results/out.pop
mpirun -np 1 ./src/modcell3 -l gurobi cases/ecoli-gem/ results/out.pop
mpirun -np 1 ./src/modcell3 -l clp cases/ecoli-gem/ results/out.pop

# Default solver is GLPK
mpirun -np 1 ./src/modcell3 cases/ecoli-gem/ results/out.pop
```

If an optional solver was not compiled in, the run falls back to GLPK with a warning.

### Solver parameter files

```bash
mpirun -np 1 ./src/modcell3 -l gurobi --solver-params-dir=solver_params \
  cases/ecoli-gem/ results/out.pop
```

| Situation | Result |
|-----------|--------|
| `--solver-params-dir` unset | Built-in C++ defaults |
| Dir set, file missing | Info on PE 0; built-in defaults |
| Dir set, file loads | Native params; `Threads=1` forced for Gurobi/CPLEX/MOSEK |
| GLPK or Clp | Param dir ignored |

Profiles:

- `solver_params/` — reoptimization profile (matches built-in defaults)
- `solver_params/vendor/` — reduced profile (threads=1 for Gurobi/CPLEX/MOSEK, effectively unlimited time limit)

Parameter files are loaded on top of the built-in defaults, and each LP solve sets the simplex method by phase (dual for growth, primal for non-growth). CPLEX re-applies its built-in defaults after loading, so those settings override the file.

See [`solver_params/README.md`](solver_params/README.md).

### OpenMP

Fitness is OpenMP-parallel over production networks inside each MPI rank:

| Setting | Use |
|---------|-----|
| `OMP_NUM_THREADS=1` | Serial per-rank (safe baseline) |
| `OMP_NUM_THREADS=2` | Typical when each rank has ~2 cores |

Gurobi, CPLEX, and MOSEK are forced to 1 thread; HiGHS keeps its default thread setting. Keep `(MPI ranks per node) × OMP_NUM_THREADS` ≤ cores per node.

```bash
./src/modcell3 --help   # -l / --solver, --solver-params-dir
```

## Build / solver detection

```bash
cd src
make clean && make
```

Build output lists which optional solvers were found under their configured `*_DIR`. Each solver must follow the include/lib layout expected in `src/Makefile` (e.g. Gurobi 13). Configure paths in `src/Makefile` or override:

```bash
make GUROBI_DIR=/path/to/gurobi CLP_DIR=/path/to/clp
```

Variables: `GLPK_DIR` (required), `GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR`.

### Shared libraries

Dynamic solvers need their lib dirs on `LD_LIBRARY_PATH` before running:

```bash
export LD_LIBRARY_PATH=/path/to/gurobi/lib:/path/to/Clp/lib:$LD_LIBRARY_PATH
```

## Abstraction layer (source map)

| File | Role |
|------|------|
| `src/lp_solver_interface.h` | Abstract `LPSolverImpl` + C API |
| `src/lp_solver.h` / `.cpp` | Handle + factory / dispatcher |
| `src/lp_solver_{glpk,gurobi,cplex,highs,mosek,clp}.*` | Backends |
| `src/lp_solver_params.*` | Param-file loading |

Key ops: `solver_init`, `solver_create_problem`, `solver_simplex`, `solver_get_col_prim`, `solver_cache_objective` / `solver_restore_objective`, `solver_set_phase`.

## Examples

```bash
mkdir -p results

mpirun -np 1 ./src/modcell3 -l glpk \
  -a 5 -b 0 -n 100 -s 100 \
  cases/ecoli-core-fixed/ results/glpk.pop

mpirun -np 1 ./src/modcell3 -l gurobi \
  -a 5 -b 0 -n 100 -s 100 \
  --solver-params-dir=solver_params \
  cases/ecoli-core-fixed/ results/gurobi.pop

mpirun -np 1 ./src/modcell3 -l clp \
  -a 5 -b 0 -n 100 -s 100 \
  cases/ecoli-core-fixed/ results/clp.pop
```

Full CLI and math: [`documentations/USER_GUIDE.md`](documentations/USER_GUIDE.md).

## Troubleshooting

**“Warning: <Solver> not available (compiled without USE_<SOLVER>). Falling back to GLPK.”**

```bash
cd src && make clean && make   # after fixing *_DIR
```

**`error while loading shared libraries: libgurobi….so`**

```bash
export LD_LIBRARY_PATH=/path/to/solver/lib:$LD_LIBRARY_PATH
```

**Gurobi license**

```bash
gurobi_cl --license
export GRB_LICENSE_FILE=/path/to/gurobi.lic
```

## License notes

- **GLPK**: GPL
- **Gurobi / CPLEX / MOSEK**: commercial (academic licenses often available)
- ModCell-HPCms: see `LICENSE`
