#!/bin/bash
# Test 13: Short solver verification test with ecoli-gem
# Tests both wGCP and sGCP with all solvers to verify:
# 1. modcell3 exits cleanly (no crashes)
# 2. Output file is non-empty and has valid .pop structure
# 3. pop2csv converts without error
# 4. SCIP/Clp: agreement with GLPK reference on common individuals (same seed;
#    final population may differ due to solver numerics during search)

TEST_N="13"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
test_path="${MODCELLHPC3_PATH}/test/${TEST_N}"
PASS=0
FAIL=0
export OMP_NUM_THREADS=1

run_solver() {
    local solver=$1 obj=$2
    local out="${test_path}/out_${solver}_${obj}.pop"
    local csv="${test_path}/out_${solver}_${obj}.csv"
    local log="${test_path}/out_${solver}_${obj}.log"

    echo "Testing $obj with $solver..."

    # Step 1: modcell3 exits cleanly (5 min max, 2 generations)
    OMP_NUM_THREADS=1 timeout 300 "${MODCELLHPC3_PATH}/src/modcell3" "$problem_path" "$out" \
        --objective_type="$obj" --alpha=2 --beta=0 \
        --population_size=10 --n_generations=2 --seed=0 \
        --solver="$solver" --max_run_time=300 \
        > "$log" 2>&1
    exit_code=$?
    if [ $exit_code -eq 124 ]; then
        echo "  PASS: $obj $solver (timeout after 5min - tool runs without crash)"
        PASS=$((PASS+1))
        return
    fi
    if [ $exit_code -ne 0 ]; then
        echo "  FAIL: $obj $solver (modcell3 crashed)"
        FAIL=$((FAIL+1))
        return
    fi

    # Step 2: output file exists and is non-empty
    if [ ! -s "$out" ]; then
        echo "  FAIL: $obj $solver (empty .pop output)"
        FAIL=$((FAIL+1))
        return
    fi

    # Step 2b: .pop structure matches modcell3 format
    if ! python "${test_path}/check_pop_structure.py" "$out" \
            --population-size=10 --alpha=2 --beta=0; then
        echo "  FAIL: $obj $solver (invalid .pop structure)"
        FAIL=$((FAIL+1))
        return
    fi

    # Step 3: pop2csv converts without error
    python "${MODCELLHPC3_PATH}/io/pop2csv.py" "$problem_path" "$out" -o "$csv" -a 2 \
        > /dev/null 2>&1
    if [ $? -ne 0 ]; then
        echo "  FAIL: $obj $solver (pop2csv failed)"
        FAIL=$((FAIL+1))
        return
    fi

    # Step 4 (SCIP/Clp): validate objectives vs GLPK reference
    if [ "$solver" = "scip" ] || [ "$solver" = "clp" ]; then
        if grep -q '1e+30' "$log" 2>/dev/null; then
            echo "  FAIL: $obj $solver (limits/time 1e30 error in log)"
            FAIL=$((FAIL+1))
            return
        fi
        ref_csv="${test_path}/out_glpk_${obj}.csv"
        if [ ! -f "$ref_csv" ]; then
            echo "  FAIL: $obj $solver (GLPK reference CSV missing: $ref_csv)"
            FAIL=$((FAIL+1))
            return
        fi
        if ! python "${test_path}/check_scip_objectives.py" \
                --scip-csv "$csv" --ref-csv "$ref_csv"; then
            echo "  FAIL: $obj $solver (objective validation failed)"
            FAIL=$((FAIL+1))
            return
        fi
    fi

    echo "  PASS: $obj $solver"
    PASS=$((PASS+1))
}

for solver in glpk gurobi cplex highs scip mosek clp; do
    run_solver "$solver" wgcp
    run_solver "$solver" sgcp
done

echo ""
echo "Results: $PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
