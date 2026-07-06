#!/usr/bin/env python3
"""Validate SCIP objective values against a GLPK reference CSV."""

import argparse
import csv
import sys


def objective_columns(fieldnames):
    return [c for c in fieldnames if c.endswith("(objective)")]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scip-csv", required=True, help="SCIP output CSV from pop2csv")
    p.add_argument("--ref-csv", required=True, help="Reference (GLPK) CSV with same seed/settings")
    p.add_argument("--rtol", type=float, default=1e-4, help="Relative tolerance for comparison")
    return p.parse_args()


def load_rows(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        obj_cols = objective_columns(reader.fieldnames)
        rows = {row["Deletion_id"]: row for row in reader}
    return obj_cols, rows


def rel_diff(a, b):
    denom = max(abs(a), abs(b), 1e-12)
    return abs(a - b) / denom


def main():
    args = parse_args()
    scip_cols, scip_rows = load_rows(args.scip_csv)
    ref_cols, ref_rows = load_rows(args.ref_csv)

    if set(scip_cols) != set(ref_cols):
        print("ERROR: objective column sets differ between SCIP and reference CSV", file=sys.stderr)
        return 1

    scip_vals = []
    for row in scip_rows.values():
        for col in scip_cols:
            scip_vals.append(float(row[col]))

    if not scip_vals:
        print("ERROR: no objective values found in SCIP CSV", file=sys.stderr)
        return 1

    ref_vals = [float(ref_rows[did][col])
                for did in ref_rows for col in scip_cols]
    max_scip = max(scip_vals)
    max_ref = max(ref_vals) if ref_vals else 0.0

    if max_ref > args.rtol and max_scip <= 0.0:
        print(f"ERROR: GLPK reference has nonzero objectives (max={max_ref}) "
              f"but SCIP max={max_scip}", file=sys.stderr)
        return 1

    common_ids = set(scip_rows) & set(ref_rows)
    if not common_ids:
        print("ERROR: no matching Deletion_id rows between SCIP and reference CSV", file=sys.stderr)
        return 1

    mismatches = []
    for deletion_id in sorted(common_ids):
        srow = scip_rows[deletion_id]
        rrow = ref_rows[deletion_id]
        for col in scip_cols:
            sval = float(srow[col])
            rval = float(rrow[col])
            if abs(sval) <= args.rtol and abs(rval) <= args.rtol:
                continue
            if rel_diff(sval, rval) > args.rtol:
                mismatches.append((deletion_id, col, sval, rval))

    if mismatches:
        print(f"ERROR: {len(mismatches)} objective mismatch(es) vs reference (rtol={args.rtol}):",
              file=sys.stderr)
        for deletion_id, col, sval, rval in mismatches[:10]:
            print(f"  {deletion_id} {col}: scip={sval:.6f} ref={rval:.6f}", file=sys.stderr)
        if len(mismatches) > 10:
            print(f"  ... and {len(mismatches) - 10} more", file=sys.stderr)
        return 1

    print(f"OK: max SCIP objective={max_scip:.6f}, max ref={max_ref:.6f}, "
          f"compared {len(common_ids)} individual(s) across {len(scip_cols)} networks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
