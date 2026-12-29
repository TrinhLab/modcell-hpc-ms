# ModCell-HPCms Comprehensive Test Suite

This directory contains the comprehensive test suite for `modcell3`. It is designed to verify the correct compilation, execution, and logical/mathematical correctness of all 6 supported LP solvers across all core optimization and post-processing workflows.

## Design Philosophy

Because `modcell3` runs a multi-objective evolutionary algorithm (MOEA), different LP solvers can lead to different search trajectories due to minor numerical differences, floating-point tolerances, and different simplex/interior-point paths. Therefore, strict bitwise or exact value comparisons of final populations across different solvers are not mathematically sound.

Furthermore, post-processing utilities like the module minimizer and deletion minimizer are new additions and cannot be verified via legacy MATLAB scripts.

To solve this, this test suite uses a **logical and mathematical constraint verification** approach. It verifies that:
1. **Execution**: The binary runs and exits cleanly (exit code 0) for each solver and mode.
2. **Output Structure**: The generated `.pop` file is structurally valid (correct metadata, correct number of individuals, matching objectives and modules).
3. **Conversion**: The `pop2csv.py` script successfully converts the `.pop` file to `.csv`.
4. **MOEA Logical Correctness**:
   - All objectives are valid floats (not NaN, not Inf).
   - All objectives are non-negative (>= 0.0 within tolerance).
   - At least one individual in the population has a non-zero objective (verifying that the solver is successfully solving the LP and finding non-trivial solutions).
5. **Module Minimization Correctness**:
   - Deletions are completely unchanged.
   - For each individual, the number of module reactions is less than or equal to the input individual's module reaction count.
   - Output module reactions are a strict subset of input module reactions.
   - Objective values are preserved (greater than or equal to input objectives within a numerical tolerance of 1e-5).
6. **Deletion Minimization Correctness**:
   - For each individual, the number of deletions is less than or equal to the input individual's deletion count.
   - Output deletions are a strict subset of input deletions.
   - Output module reactions are a strict subset of input module reactions; every remaining module reaction must also appear in the output deletion list.
   - Objective values are preserved (greater than or equal to input objectives within a numerical tolerance of 1e-5).
   - For priority-based deletion minimization, only the prioritized model's objective is strictly preserved, allowing other objectives to decrease as intended.

This approach is **100% solver-independent**, extremely fast, and mathematically rigorous.

## Test Suite Structure

- `test_all.sh`: The main test runner script. It loops through all 6 solvers and runs the 7 test types for each.
- `test_mpi_minimizers.sh`: Checks that serial and MPI minimizer outputs match.
- `test_postprocess.sh`: Compares 1- and 8-thread post-processing output. Requires the gitignored `benchmark/run_scripts/post_process/postprocess_results.sh`.
- `verify_logical_correctness.py`: A Python script that parses `.pop` files and verifies the logical/mathematical constraints for MOEA, module minimization, and deletion minimization.
- `results/`: Directory where test logs, `.pop`, and `.csv` outputs are written.

## Supported Solvers

The test suite automatically tests all 6 solvers:
- **GLPK** (`glpk`)
- **Gurobi** (`gurobi`)
- **CPLEX** (`cplex`)
- **HiGHS** (`highs`)
- **MOSEK** (`mosek`)
- **Coin CLP** (`clp`)

If a solver is not compiled into the `modcell3` binary, the test suite automatically detects the fallback warning and marks that solver's tests as `SKIP` instead of failing.

## How to Run

To run the complete test suite, execute:

```bash
./test/test_all.sh
```

All test outputs and detailed logs are written to `test/results/`.
