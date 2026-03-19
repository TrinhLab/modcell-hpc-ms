#!/usr/bin/env python3
"""
Compute MOEA performance metrics for ModCell benchmark results.

Expects three named CSV files in results_path:
  out_modcell.csv      → modcell  (C)
  out_modcell3.csv     → modcell3 (C++ GLPK)
  out_modcell3_grb.csv → modcell3 (C++ Gurobi)

The CSVs are produced by pop2csv.py and already contain only non-dominated
solutions that are unique by genotype (Deletion_id + per-network module columns).
The reference (best) Pareto front is the union of all three cases.

Metrics:
  NSolutions  – total solutions (rows in CSV; already non-dominated, genotype-unique)
  NUSolutions – unique designs by genotype: distinct (Deletion_id, module_1, …) tuples
                (includes module reactions, unlike a pure objective-based dedup)
  UCoverage   – fraction of the objective-space reference front covered by this case
  DeltaP      – Δ_p spread indicator vs reference front (lower = more uniform)
  GD          – Generational Distance to reference front (lower = closer)

Usage:
  python calc_metrics.py <results_path>
"""

import sys
import os
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

# ── Constants ──────────────────────────────────────────────────────────────────
OBJTOL = 1e-6

CASES = [
    ("modcell",      "out_modcell.csv"),
    ("modcell3",     "out_modcell3.csv"),
    ("modcell3_grb", "out_modcell3_grb.csv"),
]

# ── Data loading ───────────────────────────────────────────────────────────────

def load_case(path: str):
    """Return (pf_array, n_solutions, n_unique_designs) from a CSV.

    pf_array        : float array of objective columns, NaN→0
    n_solutions     : total row count (already non-dominated & genotype-unique)
    n_unique_designs: distinct (Deletion_id, module_cols…) combinations —
                      counts designs with identical objectives but different
                      deletions/module assignments as separate solutions.
    """
    df = pd.read_csv(path)
    obj_cols = [c for c in df.columns if "(objective)" in c]
    mod_cols = [c for c in df.columns if "(module)"    in c]

    pf = np.nan_to_num(df[obj_cols].to_numpy(dtype=float), nan=0.0)

    # Genotype uniqueness: Deletion_id + all module assignment columns
    n_unique = df[["Deletion_id"] + mod_cols].astype(str).drop_duplicates().shape[0]

    return pf, len(pf), n_unique


def obj_unique(pf: np.ndarray, tol: float = OBJTOL) -> np.ndarray:
    """Deduplicate rows by objective value within tolerance.
    Used only for building the reference front and computing coverage metrics."""
    if len(pf) == 0:
        return pf
    _, idx = np.unique(np.round(pf / tol) * tol, axis=0, return_index=True)
    return pf[np.sort(idx)]

# ── Metrics ────────────────────────────────────────────────────────────────────

def ucoverage(pf_obj_unique: np.ndarray, best_pfu: np.ndarray) -> float:
    """Fraction of reference-front rows covered within OBJTOL (objective space)."""
    if len(pf_obj_unique) == 0 or len(best_pfu) == 0:
        return 0.0
    D = cdist(pf_obj_unique, best_pfu, metric="chebyshev")
    return float(np.any(D <= OBJTOL, axis=1).sum()) / len(best_pfu)


def gd(pf: np.ndarray, best_pf: np.ndarray) -> float:
    """Generational Distance: RMS of min-distances from PF to reference front.
    Objectives negated (minimization convention, matching MATLAB)."""
    if len(pf) == 0 or len(best_pf) == 0:
        return np.nan
    D = cdist(-pf, -best_pf, metric="euclidean")
    return float(np.sqrt(np.mean(D.min(axis=1) ** 2)))


def delta_p(pf: np.ndarray, best_pf: np.ndarray, p: int = 1) -> float:
    """Δ_p spread indicator vs reference front (objectives negated, minimization)."""
    if len(pf) < 2 or len(best_pf) == 0:
        return np.nan
    D = cdist(-pf, -best_pf, metric="euclidean").min(axis=1)
    d_mean = D.mean()
    if d_mean == 0.0:
        return 0.0
    return float(np.mean(np.maximum(0.0, D - d_mean) ** p) ** (1.0 / p) / d_mean)

# ── Main ───────────────────────────────────────────────────────────────────────

def calc_metrics(results_path: str) -> pd.DataFrame:
    loaded = []
    for name, fname in CASES:
        fpath = os.path.join(results_path, fname)
        if not os.path.exists(fpath):
            print(f"Warning: {fpath} not found, skipping.")
            continue
        pf, n_sol, n_unique = load_case(fpath)
        loaded.append((name, pf, n_sol, n_unique))
        print(f"Loaded {name}: {n_sol} solutions, {n_unique} unique designs")

    if not loaded:
        raise FileNotFoundError(f"No case files found in {results_path}")

    # Reference front: union of all fronts, deduplicated in objective space
    best_pf  = np.vstack([pf for _, pf, _, _ in loaded])
    best_pfu = obj_unique(best_pf)
    print(f"\nReference front: {len(best_pf)} total, {len(best_pfu)} unique in objective space\n")

    rows = []
    for name, pf, n_sol, n_unique in loaded:
        pfu = obj_unique(pf)   # objective-space unique front for coverage metrics
        m = {
            "NSolutions":  n_sol,
            "NUSolutions": n_unique,
            "UCoverage":   ucoverage(pfu, best_pfu),
            "DeltaP":      delta_p(pf, best_pf),
            "GD":          gd(pf, best_pf),
        }
        print(f"{name}:")
        for k, v in m.items():
            print(f"  {k}: {v:.6f}")
        rows.append({"Case": name, **m})

    out_df = pd.DataFrame(rows)
    out_path = os.path.join(results_path, "metrics.csv")
    out_df.to_csv(out_path, index=False, float_format="%.6f")
    print(f"\nMetrics written to: {out_path}")
    return out_df


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <results_path>")
        sys.exit(1)
    calc_metrics(sys.argv[1])
