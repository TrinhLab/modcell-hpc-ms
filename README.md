# ModCell-HPC3

ModCell-HPC3 is a high-performance implementation of the ModCell2 multi-objective strain design method for many-objective metabolic engineering problems.

This version keeps the original workflow and output formats while adding a modern C++ codebase, improved maintainability, and expanded LP solver support.

## What’s New

### 1) C++ codebase modernization

- Core source migrated from C to C++ (`.cpp` + modern headers)
- Improved type safety (`nullptr`, explicit casts, cleaner interfaces)
- Modern C++ standard containers (`std::vector`, `std::string`) and RAII memory safety throughout (no manual C-style `malloc`/`free` for individuals, populations, or LP problems)
- Wall-clock timing using `MPI_Wtime()` for accurate multi-threaded timing
- Backward-compatible behavior with existing test and workflow expectations

### 2) Solver-agnostic architecture

- Unified LP abstraction with runtime solver selection
- Built-in GLPK support (default)
- Optional support (auto-detected at build time when installed):
  - Gurobi
  - CPLEX
  - HiGHS
  - SCIP
  - MOSEK
  - Coin CLP (Clp)
- Graceful fallback to GLPK when optional solvers are not compiled/available

### 3) High-performance multi-threading & sGCP optimizations

- **OpenMP Parallelization**: Production-network fitness evaluation is parallelized with OpenMP over model index `k` inside each MPI rank, providing massive speedups on multi-core systems.
- **Optimized sGCP Evaluation**: Sequential Growth-Coupled Production (sGCP) evaluation is highly optimized with:
  - **Early Exit**: Avoids the second LP solve entirely if the growth-phase product flux is zero, saving up to 50% of sGCP evaluation time.
  - **Objective Caching & Phase Setting**: Efficiently switches objective functions and simplex algorithms (dual simplex for growth, primal simplex for non-growth) without rebuilding models.

### 4) Build and deployment quality-of-life

- MPI + C++ build flow (`mpic++`)
- Build profiles for debug/optimized/portable runs
- Static or dynamic GLPK linking options
- Verification and benchmark scripts included

## Why ModCell-HPC3

- No Matlab runtime dependency
- Designed for HPC and MPI parallel execution
- Text-based inputs/outputs that are easy to automate
- Suitable for both workstation and cluster workflows

## Repository Structure

- `src/` – main ModCell-HPC3 source code
- `io/` – input/output helper tools (CSV/pop conversions, generators)
- `tools/` – post-processing and analysis helpers
- `cases/` – example and benchmark cases
- `test/` and `test_all/` – test suites and solver comparison runs
- `benchmark/` – benchmarking scripts and analysis

---

## Full Build Guide

## Prerequisites

Required:

- MPI compiler wrapper (`mpic++`)
- GLPK headers/libraries
- C++11+ compatible compiler toolchain
- `make`

Optional (for additional solver support):

- Gurobi
- CPLEX
- HiGHS
- SCIP
- MOSEK
- Coin CLP (Clp)

> Notes:
>
> - GLPK is required and always linked.
> - Additional solvers are auto-detected from paths configured in `src/Makefile`.

## Build the Main Application

From repository root:

1. Enter source directory
   - `cd src/`
2. Clean previous build
   - `make clean`
3. Build default binary
   - `make`

Output binary:

- `src/modcell3`

### Build Profiles

- Development/debug:
  - `make flags=develop`
- Optimized for current CPU:
  - `make flags=optimize`
- Portable optimized build:
  - `make flags=portable`

### GLPK Linking Mode

- Static GLPK link (default in current Makefile setup):
  - `make link=static`
- Dynamic GLPK link:
  - `make link=dynamic`

## Configure GLPK Path

Set the GLPK root in `src/Makefile`:

- `GLPK_DIR ?= /path/to/glpk-4.65`

Or override from shell when building:

- `make GLPK_DIR=/path/to/glpk-4.65`

## Optional Solver Configuration

The build system auto-detects optional solvers by checking headers/libs under paths set in `src/Makefile`.

Adjust these variables as needed:

- `GUROBI_DIR`
- `CPLEX_DIR`
- `HIGHS_DIR`
- `SCIP_DIR`
- `MOSEK_DIR`
- `CLP_DIR`

If detected, solver backends are compiled in automatically.

## Build Helper Library (libdom)

- `cd io/libdom/`
- `make`

## Verify Build

From `src/`:

- `./modcell3 --version`
- `./modcell3 --help`

Optional conversion check from repository root:

- `./verify_conversion.sh`

---

## Running ModCell-HPC3

## Single Process

- `./src/modcell3 /path/to/problem_dir output.pop [options]`

## MPI Parallel

- `mpirun -np 4 ./src/modcell3 /path/to/problem_dir output.pop [options]`

## OpenMP (within each MPI rank)

Production-network fitness evaluation is parallelized with OpenMP over model index `k`. Control thread count with `OMP_NUM_THREADS`:

- `OMP_NUM_THREADS=1` — serial behavior (safe baseline for tests and debugging)
- `OMP_NUM_THREADS=2` — typical when each MPI rank is allocated ~2 cores

Each LP solver instance is kept single-threaded (see `solver_params/`). On a node, keep `(MPI ranks per node) × OMP_NUM_THREADS` within the cores allocated to the job. With `--verbose`, rank 0 prints the OpenMP thread count at startup.

## Solver Selection at Runtime

Use `-l` or `--solver`:

- `./src/modcell3 -l glpk /path/to/problem_dir output.pop`
- `./src/modcell3 -l gurobi /path/to/problem_dir output.pop`
- `./src/modcell3 -l cplex /path/to/problem_dir output.pop`
- `./src/modcell3 -l highs /path/to/problem_dir output.pop`
- `./src/modcell3 -l scip /path/to/problem_dir output.pop`
- `./src/modcell3 -l mosek /path/to/problem_dir output.pop`
- `./src/modcell3 -l clp /path/to/problem_dir output.pop`

If an optional solver was not compiled in, execution falls back to GLPK with a warning.

---

## Input and Output

## Inputs

- LP problem files (`.mps`) for each production network
- Candidate reaction information (deletion candidates)

## Outputs

- Population `.pop` output files with design variables/objectives
- Convert and filter with:
  - `io/pop2csv.py`
  - `io/csv2pop.py`

## Solution filtering and post-processing utilities

- Minimize futile module reactions:
  - Run with `--minimize_modules`
  - See `test/min_1/test.sh`
- Minimize reaction deletions:
  - Run with `--deletion_minimizer`
  - Prioritize a specific network with `--deletion_priority STRING`
- Coalesce module variants with same deletions:
  - Use `tools/mc_coalesce_modules`
  - See `test/tools_1/test.sh`

---

## Testing

Quick test example:

- `cd test/1`
- `bash test.sh`

Broader suites:

- `test/run_all`
- `test_all/run_all_solvers.sh`

---

## Troubleshooting

### `glpk.h: No such file or directory`

Set `GLPK_DIR` correctly in `src/Makefile` or pass it in `make`.

### `mpic++: command not found`

Install/load MPI implementation (OpenMPI/MPICH).

### Link errors with GLPK

Ensure GLPK headers/libs exist at configured locations.

### Optional solver not available at runtime

Rebuild after fixing the corresponding `*_DIR` path and library install.

---

## Citation

If you use this software, please cite:

```text
Galib Khan and Cong T. Trinh.
In preparation.
```

For related studies and references, see project documentation and publications from the Trinh Lab ecosystem.

## License

See `LICENSE`.
