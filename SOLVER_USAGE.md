# LP Solver Support in ModCell-HPC3

## Overview

ModCell-HPC3 supports multiple LP solvers through a unified abstraction layer:
- **GLPK** (default): Open-source, always available
- **Gurobi**, **CPLEX**, **HiGHS**, **SCIP**, **MOSEK**: Optional (compiled if libraries are found)

## Usage

### Specifying the Solver

Use the `--solver` or `-l` command-line option:

```bash
# Use GLPK (default)
./modcell3 -l glpk cases/ecoli-gem/ output.pop

# Use Gurobi (if compiled with Gurobi support)
./modcell3 -l gurobi cases/ecoli-gem/ output.pop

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

## Compilation

### GLPK Only (Default)

```bash
cd src
make
```

### With Gurobi Support

```bash
cd src
make solver=gurobi
```

This will:
- Add `-DUSE_GUROBI` compiler flag
- Link against Gurobi libraries
- Enable Gurobi solver selection at runtime

**Important**: Set the library path before running:
```bash
export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64/lib:$LD_LIBRARY_PATH
```

Or add to your `.bashrc`:
```bash
echo 'export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64/lib:$LD_LIBRARY_PATH' >> ~/.bashrc
```

## Configuration

### Gurobi Path

The Makefile uses this default Gurobi path:
```makefile
GUROBI_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64
```

To use a different Gurobi installation:
```bash
make solver=gurobi GUROBI_DIR=/path/to/gurobi
```

### Solver Fallback

If Gurobi is requested but not available:
- At compile time: Falls back to GLPK automatically
- At runtime: Shows warning and uses GLPK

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
- `src/lp_solver.h` - Unified solver interface
- `src/lp_solver.cpp` - Implementation for both GLPK and Gurobi

Key functions:
- `solver_init()` - Initialize solver
- `solver_create_problem()` - Create LP problem
- `solver_simplex()` - Solve LP
- `solver_get_col_prim()` - Get solution values

### Memory Management

- GLPK: Uses native GLPK structures
- Gurobi: Uses C++ objects with automatic cleanup
- Both: Unified LPSolver structure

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

## Troubleshooting

### "Gurobi requested but not compiled with USE_GUROBI"

**Solution**: Recompile with Gurobi support:
```bash
cd src
make clean
make solver=gurobi
```

### Gurobi license errors

**Solution**: Ensure Gurobi license is properly configured:
```bash
# Check license
gurobi_cl --license

# Set license file location
export GRB_LICENSE_FILE=/path/to/gurobi.lic
```

### Linking errors with Gurobi

**Solution**: Verify Gurobi installation path in Makefile:
```bash
cd src
# Check current setting
grep GUROBI_DIR Makefile

# Use custom path
make solver=gurobi GUROBI_DIR=/your/gurobi/path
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
