#!/bin/bash
# sGCP smoke: verify nonzero objectives on ecoli-gem with GLPK after min-product phase-2 fix.

set -e

TEST_N="13"
problem_path="${MODCELLHPC3_PATH}/cases/ecoli-gem/"
test_path="${MODCELLHPC3_PATH}/test/${TEST_N}"
out="${test_path}/out_sgcp_smoke.pop"
csv="${test_path}/out_sgcp_smoke.csv"
log="${test_path}/out_sgcp_smoke.log"

echo "Running sGCP smoke (GLPK, ecoli-gem)..."
OMP_NUM_THREADS=1 timeout 300 "${MODCELLHPC3_PATH}/src/modcell3" "${problem_path}" "${out}" \
    --objective_type=sgcp --alpha=2 --beta=0 \
    --population_size=10 --n_generations=2 --seed=0 \
    --solver=glpk --max_run_time=300 \
    > "${log}" 2>&1

python "${MODCELLHPC3_PATH}/io/pop2csv.py" "${problem_path}" "${out}" -o "${csv}" -a 2 > /dev/null

python3 - "${csv}" <<'PY'
import csv, sys
path = sys.argv[1]
rows = list(csv.DictReader(open(path)))
obj_cols = [c for c in rows[0] if c != "Deletion_id"]
nz = sum(1 for r in rows for c in obj_cols if float(r[c] or 0) > 1e-6)
print(f"individuals={len(rows)} nonzero_objectives={nz}")
if nz == 0:
    sys.exit("FAIL: all sGCP objectives are zero")
print("PASS: sGCP smoke test")
PY
