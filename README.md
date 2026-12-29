# ModCell-HPCms

High-performance multi-objective strain design for metabolic engineering.

Keeps the original workflow and output format with a modern C++ codebase, MPI/OpenMP parallelism, and multi-solver LP support.

## What’s new

- **C++ codebase** — RAII containers, type-safe interfaces, `MPI_Wtime()` timing
- **Solver-agnostic LP layer** — GLPK always; optional Gurobi, CPLEX, HiGHS, MOSEK, Coin CLP (enabled at build when found under their configured `*_DIR`)
- **OpenMP + sGCP optimizations** — parallel fitness over production networks; early-exit, objective caching, and phase-dependent simplex selection for sGCP
- **HPC-ready** — MPI islands, text I/O, no Matlab runtime for `modcell3`

## Repository layout

| Path | Role |
|------|------|
| `src/` | `modcell3` source |
| `cases/` | Example / benchmark cases |
| `parent_models/` | Parent genome-scale models |
| `io/` | CSV/pop conversion and Matlab-based input generators |
| `tools/` | Post-processing helpers |
| `test/` | Test suites (`test_all.sh`, minimizer tests) |
| `benchmark/` | Benchmark scripts and analysis |
| `solver_params/` | Optional LP parameter profiles |
| `SOLVER_USAGE.md` | LP solver usage and parameter files |
| `paths` | Shell environment setup (`source paths`) |
| `documentations/` | [USER_GUIDE](documentations/USER_GUIDE.md), [codebase docs](documentations/CODEBASE_DOCUMENTATION.md), [index](documentations/DOCUMENTATION_INDEX.md) |

## Quick start

```bash
make -C src clean && make -C src
mkdir -p results
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/out.pop \
  --solver=glpk --objective_type=wgcp \
  --population_size=10 --n_generations=5 --alpha=2 --beta=1
```

Full build, CLI, examples, and math: **[documentations/USER_GUIDE.md](documentations/USER_GUIDE.md)**.  
LP solvers and parameter files: **[SOLVER_USAGE.md](SOLVER_USAGE.md)**.

### Build profiles

Run these from `src/` (or use `make -C src ...`).

| Command | Use |
|---------|-----|
| `make` | Default `-O3` build → `src/modcell3` |
| `make flags=develop` | Debug |
| `make flags=optimize` | `-O3 -march=native` |
| `make flags=portable` | Portable `-O3` (same as default) |
| `make link=static\|dynamic` | GLPK link mode (default `static`) |
| `make GLPK_DIR=/path/to/glpk` | Override GLPK root (expects `src/glpk.h` and `src/.libs/libglpk.a`) |

Optional solvers: set `GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR` in `src/Makefile` (or on the `make` command line). Each must follow the include/lib layout expected in `src/Makefile` (e.g. Gurobi 13). Missing solvers are skipped; runtime falls back to GLPK with a warning.

### Run

```bash
# Single process (still via MPI)
mpirun -np 1 ./src/modcell3 PROBLEM_DIR output.pop [options]

# Multi-island
mpirun -np 4 ./src/modcell3 PROBLEM_DIR output.pop [options]

# Solver selection
mpirun -np 1 ./src/modcell3 -l gurobi PROBLEM_DIR output.pop

# OpenMP threads per MPI rank
OMP_NUM_THREADS=2 mpirun -np 4 ./src/modcell3 ...
```

Keep `(MPI ranks per node) × OMP_NUM_THREADS` within allocated cores. Gurobi, CPLEX, and MOSEK are forced to 1 thread; HiGHS keeps its default thread setting.

### Inputs / outputs

- **In:** problem directory with a shared `cand` file and `.mps`, `.ncand`, `.param` per network. `rxnidmap.csv` maps the sGCP biomass reaction; `modelidmap.csv` is required for `--deletion_priority`
- **Out:** `.pop` population files; multi-rank MOEA runs write `output.pop_0`, `output.pop_1`, … (merge with `io/popmerge.sh`). Convert with `io/pop2csv.py` (non-dominated individuals by default) / `io/csv2pop.py`
- **Post-process:** `--minimize_modules`, `--deletion_minimizer` with `--initial_population` (see USER_GUIDE); `tools/mc_coalesce_modules.py`

### Testing

```bash
bash test/test_all.sh
bash test/test_mpi_minimizers.sh
```

## Troubleshooting

| Symptom | Fix |
|---------|-----|
| `glpk.h: No such file` | Set `GLPK_DIR` in `src/Makefile` or `make GLPK_DIR=...` |
| `mpic++: command not found` | Load/install OpenMPI or MPICH |
| Optional solver missing at runtime | Fix `*_DIR`, `make clean && make`, check `LD_LIBRARY_PATH` |

Details: [SOLVER_USAGE.md](SOLVER_USAGE.md).

## Citation

```text
Title: ModCell-HPCms: Accelerating Modular Cell Design for Biomanufacturing of Diverse Chemicals at Scale
Authors: Galib Khan and Cong T. Trinh.
Status: Manuscript under peer review
```

## License

See `LICENSE`.
