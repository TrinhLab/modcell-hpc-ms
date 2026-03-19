# ModCell-HPC3 Test Suite with Gurobi

This is a copy of the test suite configured to use the **Gurobi solver** instead of GLPK.

## Prerequisites

1. **Build with Gurobi support:**
   ```bash
   cd ../src
   make clean
   make solver=gurobi
   ```

2. **Set library path:**
   ```bash
   export LD_LIBRARY_PATH=/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64/lib:$LD_LIBRARY_PATH
   ```

3. **Set environment variables:**
   ```bash
   export MODCELLHPC3_PATH=/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3
   export MODCELL2_PATH=/path/to/ModCell2
   ```

## Running Tests

### Single Test
```bash
./run_test 1
```

### All Tests
```bash
./run_all
```

## Test Configuration

All test scripts in this directory automatically use `--solver=gurobi` when calling modcell3.

Compare with the regular `test/` folder results to verify Gurobi produces the same solutions.

## Expected Behavior

- Solutions should match the GLPK version (identical objectives)
- Performance should be faster (especially for larger problems)
- All test validations should pass
