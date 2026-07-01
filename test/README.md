Different types of tests for modcell-hpc3

# How to run
Either `./run_all` to run all tests or `./run_test <test_directory_name>` to run a specific one, e.g. `./run_test 1`  `./run_test io_1`

# Descriptions

## Objective tests

These are integration tests checking:
1. Objective values computed by modcell-hpc3 can be reproduced independently (by Matlab ModCell2)
2. Known cases produce expected solutions

All tests use MATLAB validation via `test_objectives` function with `initCobraToolbox(false)` for objective verification.

### sGCP Tests (Strong Goal Constraint Programming)
- 1 : Basic sGCP test with beta = 0
- 2 : Basic sGCP test with beta > 0
- 9 : sGCP test reading from an initial population (dual-run)
- 10 : sGCP test with beta = 0 + MPI (4 processes)
- 11 : sGCP test with beta > 0 + MPI (4 processes)
- 12 : sGCP test with MPI + migration topology (4 processes)

### wGCP Tests (Weak Goal Constraint Programming)
- 3 : wGCP test reading from an initial population (dual-run)
- 4 : Basic wGCP test with beta = 0 + MPI (4 processes)
- 5 : Basic wGCP test with beta > 0 + MPI (4 processes)
- 6 : wGCP test with MPI + migration topology (4 processes)
- 7 : Basic wGCP test with beta = 0
- 8 : Basic wGCP test with beta > 0

**Note:** All tests now use `MODCELLHPC3_PATH` environment variable and include `python` before `pop2csv.py` calls.

## Other tests

Test io:
- io_1 : tests csv2pop
- io_2 : tests that pop2csv correctly identifies individuals that violate constraints, duplicates, and non-dominated individuals in a .pop file

Test module minimizer:
- min_1 : Tests the module minimization mode of modcell-hpc3 with sGCP
- min_2 : Tests the module minimization mode of modcell-hpc3 with wGCP

Test tools:
- tools_1: Tests mc_coalesce_modules
- tools_2: Tests mc_dropbelowcomp

## Solver verification tests

These tests verify that all LP solvers run without crashes. No MATLAB validation is performed.

- 13: Quick solver smoke test — runs both wGCP and sGCP with all solvers (glpk, gurobi, cplex, highs, scip, mosek) on ecoli-gem. Verifies clean exit, non-empty output, successful CSV conversion, and (for SCIP) nonzero objectives matching GLPK reference output from the same seed/settings via `check_scip_objectives.py`.

  OpenMP correctness (optional): `bash test/13/test_openmp.sh` runs ecoli-gem wGCP with GLPK at `OMP_NUM_THREADS=1` vs `2` and compares CSV objectives. Run existing test 13 with `OMP_NUM_THREADS=1` to confirm the OpenMP-linked binary still passes the solver smoke suite.

  sGCP smoke (optional): `bash test/13/test_sgcp.sh` runs ecoli-gem sGCP with GLPK and asserts at least one nonzero objective (min-product phase-2 formulation).
