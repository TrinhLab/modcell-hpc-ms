# LP Solver Support in ModCell-HPC3

## Overview

ModCell-HPC3 supports multiple LP solvers through a unified abstraction layer:
- **GLPK** (default): Open-source, always available
- **Gurobi**, **CPLEX**, **HiGHS**, **SCIP**, **MOSEK**, **Coin CLP (Clp)**: Optional (compiled automatically if headers and libraries are found)

## Usage

### Specifying the Solver

Use the `--solver` or `-l` command-line option:

```bash
# Use GLPK (default)
./modcell3 -l glpk cases/ecoli-gem/ output.pop

# Use Gurobi (if compiled with Gurobi support)
./modcell3 -l gurobi cases/ecoli-gem/ output.pop

# Use Coin CLP (if compiled with CLP support)
./modcell3 -l clp cases/ecoli-gem/ output.pop

# Default is GLPK if not specified
./modcell3 cases/ecoli-gem/ output.pop
```

### Solver Parameter Files

Optional per-solver tuning via `--solver-params-dir`:

```bash
./modcell3 -l gurobi --solver-params-dir=../solver_params cases/ecoli-gem/ output.pop
```

| Solver | Param file (in the given directory) |
|---|---|
| Gurobi | `gurobi.prm` |
| CPLEX | `cplex.prm` |
| HiGHS | `highs.options` |
| SCIP | `scip.set` |
| MOSEK | `mosek.par` |
| GLPK | *(ignored — no param file support)* |
| Coin CLP (Clp) | *(ignored — no param file support)* |

**Behavior:**
- If `--solver-params-dir` is **not** set: built-in defaults in C++ are used.
- If set but the file is **missing**: built-in defaults are used (info message on PE 0).
- If set and file **loads**: native parameters are applied; `Threads=1` is always enforced for Gurobi, CPLEX, and MOSEK (MPI safety).

Example parameter sets are in [`solver_params/`](solver_params/):
- `solver_params/` — recommended reoptimization profile (matches built-in defaults)
- `solver_params/vendor/` — vendor-minimal profile (auto method, threads=1, 10 s limit)

See [`solver_params/README.md`](solver_params/README.md) for details.

### OpenMP thread count

ModCell-HPC3 is built with OpenMP and parallelizes the loop over production networks inside each MPI rank. Set `OMP_NUM_THREADS` in the job environment:

| Setting | Use |
|---|---|
| `OMP_NUM_THREADS=1` | Serial per-rank evaluation (default safe baseline) |
| `OMP_NUM_THREADS=2` | Typical when each rank uses ~2 cores |

LP solver internal threads remain at **1** (enforced in code and `solver_params/`). Ensure `(MPI ranks per node) × OMP_NUM_THREADS` does not exceed cores per node.

### View All Options

```bash
./modcell3 --help
```

Look for:
```
-l, --solver=STRING              LP solver: 'glpk' (default), 'gurobi', ...
    --solver-params-dir=DIR      Directory with solver-specific parameter files
```

## Compilation and Auto-Detection

The build system in ModCell-HPC3 features automatic detection of all available LP solvers. There is no need to specify which solver to compile manually; the `src/Makefile` checks for the presence of headers and libraries for each solver at their configured paths.

### Building the Application

Simply run:
```bash
cd src
make
```

During the build process, you will see output indicating which solvers were auto-detected and included, for example:
```text
[✓] Gurobi found: including support
[✓] CPLEX found: including support
[✓] HiGHS found: including support
[✓] SCIP found: including support
[✓] MOSEK found: including support
[✓] Clp found: including support

Building modcell3 with 6 additional solver(s)
```

If a solver's header or library is not found at the specified path, it will be skipped gracefully:
```text
[✗] MOSEK: header not found at /path/to/mosek.h - skipping
```

### Configuring Solver Paths

To configure the paths for your local installations of optional solvers, edit the corresponding `*_DIR` variables in `src/Makefile`:

- `GLPK_DIR` (Required)
- `GUROBI_DIR`
- `CPLEX_DIR`
- `HIGHS_DIR`
- `SCIP_DIR`
- `MOSEK_DIR`
- `CLP_DIR`

Alternatively, you can override these paths from the command line when compiling:
```bash
make GUROBI_DIR=/custom/path/to/gurobi CLP_DIR=/custom/path/to/clp
```

### Shared Library Paths (LD_LIBRARY_PATH)

For solvers that link dynamically (such as Gurobi, SCIP, MOSEK, or Clp), you must ensure their library directories are included in your `LD_LIBRARY_PATH` environment variable before running `modcell3`.

For example, on the UTK cluster, you can load them or set them in your environment:
```bash
export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/scipoptsuite-10.0.1/lib64:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/Clp_install/lib:$LD_LIBRARY_PATH
```

## Performance Comparison

Run the benchmark to compare solvers:

```bash
cd benchmark
./run_benchmark.sh
```

Expected improvements with Gurobi:
- **LP solving**: 2-5x faster
- **Overall runtime**: 10-30% improvement (depending on problem size)

## Technical Details

### Solver Abstraction Layer

Files:
- `src/lp_solver_interface.h` - Abstract base class (`LPSolverImpl`) and C API definitions
- `src/lp_solver.h` - Unified solver interface handle
- `src/lp_solver.cpp` - Factory pattern implementation, dispatcher to solver-specific backends
- `src/lp_solver_glpk.cpp/h`, `src/lp_solver_gurobi.cpp/h`, `src/lp_solver_clp.cpp/h`, etc. - Concrete solver implementations

Key functions:
- `solver_init()` - Initialize solver backend and load parameters
- `solver_create_problem()` - Factory function to create LP problem
- `solver_simplex()` - Solve LP
- `solver_get_col_prim()` - Retrieve primal solution value
- `solver_cache_objective()` / `solver_restore_objective()` - Cache and restore objective coefficients
- `solver_set_min_product_objective()` - Configure solver to minimize product secretion flux
- `solver_set_phase()` - Configure solver phase (growth vs non-growth)

### Memory Management

All core data structures (`Individual`, `Population`, `LPproblem`, `MCproblem`) have been fully modernized using C++ standard containers (`std::vector`, `std::string`) and RAII memory management, eliminating manual C-style `malloc`/`free` and preventing memory leaks.

## Example Test Cases

### Test with GLPK
```bash
cd test
# Run test case 1 with GLPK (default)
../src/modcell3 -a 5 -b 0 -n 100 -s 100 -l glpk \
    ../cases/ecoli-core/lac__D.mps out.pop
```

### Test with Gurobi
```bash
cd test
# Same test with Gurobi
../src/modcell3 -a 5 -b 0 -n 100 -s 100 -l gurobi \
    ../cases/ecoli-core/lac__D.mps out.pop
```

### Test with Coin CLP
```bash
cd test
# Same test with Coin CLP
../src/modcell3 -a 5 -b 0 -n 100 -s 100 -l clp \
    ../cases/ecoli-core/lac__D.mps out.pop
```

## Troubleshooting

### "Solver requested but not compiled with support"

**Solution**: Recompile after verifying that the corresponding solver's directory variable (`*_DIR`) is set correctly in `src/Makefile` and that both the headers and libraries exist at that location. Run:
```bash
cd src
make clean
make
```

### Shared library loading errors (e.g., `error while loading shared libraries: libgurobi130.so`)

**Solution**: Ensure that the directory containing the shared library is added to your `LD_LIBRARY_PATH` environment variable:
```bash
export LD_LIBRARY_PATH=/path/to/solver/lib:$LD_LIBRARY_PATH
```

### Gurobi license errors

**Solution**: Ensure Gurobi license is properly configured:
```bash
# Check license
gurobi_cl --license

# Set license file location
export GRB_LICENSE_FILE=/path/to/gurobi.lic
```

## Integration with Existing Workflows

All existing scripts and tests work unchanged:
- Default behavior uses GLPK
- No code changes required
- Simply add `-l gurobi` to use Gurobi

## License Notes

- **GLPK**: GNU General Public License (GPL)
- **Gurobi**: Commercial license required (free academic licenses available)
- ModCell-HPC3: Check project LICENSE file
