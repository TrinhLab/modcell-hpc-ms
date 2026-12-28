# ModCell-HPCms

High-performance multi-objective strain design for metabolic engineering.

Keeps the original workflow and output format with a modern C++ codebase, MPI/OpenMP parallelism, and multi-solver LP support.

## What’s new

- **C++ codebase** — RAII containers, type-safe interfaces, `MPI_Wtime()` timing
- **Solver-agnostic LP layer** — GLPK always; optional Gurobi, CPLEX, HiGHS, MOSEK, Coin CLP (auto-detected at build)
- **OpenMP + sGCP optimizations** — parallel fitness over production networks; early-exit and objective/phase caching for sGCP
- **HPC-ready** — MPI islands, text I/O, no Matlab runtime

## Repository layout

| Path | Role |
|------|------|
| `src/` | `modcell3` source |
| `cases/` | Example / benchmark cases |
| `io/` | CSV/pop conversion and generators |
| `tools/` | Post-processing helpers |
| `test/` | Test suites (`test_all.sh`, minimizer tests) |
| `benchmark/` | Benchmark scripts and analysis |
| `solver_params/` | Optional LP parameter profiles |
| `documentations/` | [USER_GUIDE](documentations/USER_GUIDE.md), [codebase docs](documentations/CODEBASE_DOCUMENTATION.md), [index](documentations/DOCUMENTATION_INDEX.md) |

## Quick start

```bash
cd src/
make clean && make
cd ..
mkdir -p results
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/out.pop \
  --solver=glpk --objective_type=wgcp \
  --population_size=10 --n_generations=5 --alpha=2 --beta=1
```

Full build, CLI, examples, and math: **[documentations/USER_GUIDE.md](documentations/USER_GUIDE.md)**.  
LP solvers and parameter files: **[SOLVER_USAGE.md](SOLVER_USAGE.md)**.

### Build profiles

| Command | Use |
|---------|-----|
| `make` | Default optimized build → `src/modcell3` |
| `make flags=develop` | Debug |
| `make flags=optimize` | `-O3 -march=native` |
| `make flags=portable` | Portable `-O3` |
| `make link=static\|dynamic` | GLPK link mode |
| `make GLPK_DIR=/path/to/glpk` | Override GLPK root |

Optional solvers: set `GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR` in `src/Makefile` (or on the `make` command line). Missing solvers are skipped; runtime falls back to GLPK with a warning.

### Run

```bash
# Single process (still via MPI)
mpirun -np 1 ./src/modcell3 PROBLEM_DIR output.pop [options]

# Multi-island
mpirun -np 4 ./src/modcell3 PROBLEM_DIR output.pop [options]

# Solver selection
./src/modcell3 -l gurobi PROBLEM_DIR output.pop

# OpenMP threads per MPI rank
OMP_NUM_THREADS=2 mpirun -np 4 ./src/modcell3 ...
```

Keep `(MPI ranks per node) × OMP_NUM_THREADS` within allocated cores. LP solvers stay single-threaded.

### Inputs / outputs

- **In:** problem directory (`.mps`, `cand`, `.ncand`, `.param` per network)
- **Out:** `.pop` population files; convert with `io/pop2csv.py` / `io/csv2pop.py`
- **Post-process:** `--minimize_modules`, `--deletion_minimizer` (see USER_GUIDE); `tools/mc_coalesce_modules`

### Testing

```bash
bash test/test_all.sh
bash test/test_mpi_minimizers.sh
bash test/test_postprocess.sh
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
