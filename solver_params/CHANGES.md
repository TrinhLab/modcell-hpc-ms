# Solver Parameter Tuning: Justification

> **Note:** This is a historical record. The 10 s time limit described below has since been replaced by effectively unlimited values (`1e20`/`1e30`) for the optional solvers.

## Problem context

`ecoli-gem-148` uses the iML1515 *E. coli* GEM (~2712 reaction variables,
~1877 metabolite constraints).  ModCell solves **thousands of these LPs per
evolutionary generation** across MPI ranks.  Between solves only reaction
bounds change (gene deletions set to zero); the LP structure is otherwise
identical.  The dominant performance requirement is therefore
**warm-started LP reoptimization**, not cold-start throughput.

---

## Changes made

### 1. Presolve disabled — Gurobi, HiGHS, CPLEX

| File | Old | New |
|---|---|---|
| `gurobi.prm` | `Presolve 1` | `Presolve 0` |
| `highs.options` | `presolve = on` | `presolve = off` |
| `cplex.prm` | *(not set — default on)* | `CPX_PARAM_PREIND 0` |

**Why presolve hurts here.**
Presolve is designed for cold-start solves where the solver has no prior
information.  It transforms the LP into a reduced form before passing it to
the simplex algorithm.  In ModCell's reoptimization loop this is
counterproductive for two reasons:

1. **Basis destruction.** Dual simplex warm-starts from the prior basis.
   Presolve transforms the constraint matrix, making the prior basis
   inadmissible — the solver effectively restarts cold every call.  For
   iML1515-scale LPs (already cheap to solve), this overhead dominates.

2. **No structural benefit.** The metabolic LP is already dense and
   well-structured; the stoichiometric matrix has no block-diagonal
   redundancy that presolve could exploit.  Presolve overhead (parsing,
   reduction passes, unsolve) costs more than it saves.

Turning presolve off lets dual simplex re-enter from the prior basis after
each bound perturbation, typically converging in O(10) pivot steps rather
than re-solving from scratch.

---

### 2. Equilibration scaling added — CPLEX

| File | Added |
|---|---|
| `cplex.prm` | `CPX_PARAM_SCAIND 1` |

Metabolic stoichiometries span multiple orders of magnitude (biomass
coefficients ~0.001–0.5, exchange fluxes up to 1000).  Without scaling,
the LP matrix is poorly conditioned, increasing the risk of numerical
errors in dual simplex pivots.

- Gurobi already had `ScaleFlag 2` (aggressive row/column scaling).
- MOSEK and HiGHS scale by default.
- CPLEX's default (`SCAIND 0`) applies no scaling.  Setting `SCAIND 1`
  enables equilibration scaling (row and column norms brought to ~1),
  matching the behavior of the other solvers and making CPLEX results
  more numerically consistent.

---

## Parameters unchanged and why

| Parameter | Value | Rationale |
|---|---|---|
| `Method 1` / `CPX_PARAM_LPMETHOD 2` / `simplex_strategy=2` / `MSK_OPTIMIZER_DUAL_SIMPLEX` | dual simplex | Correct algorithm for bound-change reoptimization; primal simplex and barrier cannot warm-start effectively from a prior dual-feasible basis |
| `Threads 1` / `NUM_THREADS 1` | 1 | MPI safety — each rank owns one solver instance; multi-threaded solver inside an MPI rank causes oversubscription |
| `DualReductions 0` (Gurobi) | off | Prevents Gurobi from declaring a perturbed LP infeasible via dual reduction certificates that were valid for the prior bounds but not the current ones.  Without this, ModCell can receive spurious `INFEASIBLE` for valid deletion designs |
| `ScaleFlag 2` (Gurobi) | aggressive | Metabolic matrices are ill-conditioned; aggressive scaling is appropriate |
| `Sifting 0` (Gurobi) | off | Sifting is a specialised large-scale LP technique; unnecessary overhead for <3000-variable LPs |
| `FeasibilityTol 1e-6` / `OptimalityTol 1e-6` | Gurobi defaults | Standard tolerance for FBA; tighter values provide no meaningful benefit and increase solve time |
| `TimeLimit 10` | 10 s | Safety cap only — iML1515 LPs solve in milliseconds; the limit guards against degenerate cases in unusual deletion combinations |
| `InfUnbdInfo 0` | off | ModCell does not interrogate infeasibility rays; no need to compute them |

---

## Vendor profiles (`solver_params/vendor/`)

No changes made.  The vendor profiles correctly implement the stated policy:
**near-vendor defaults with only MPI-safety constraints** (single thread,
10 s time limit, silent output).

One deliberate deviation: `DualReductions 0` is retained in
`vendor/gurobi.prm` even though the Gurobi default is `1`.  This is a
**correctness** requirement — without it, benchmark runs with the vendor
profile can produce wrong infeasibility results, making the benchmark
results meaningless for comparison.  All other vendor settings are at
solver defaults.

---

## C++ built-in defaults (updated)

`lp_solver_gurobi.cpp`, `lp_solver_highs.cpp`, and `lp_solver_cplex.cpp`
contain `*_apply_builtin_defaults()` functions that apply when no
`--solver-params-dir` is passed.  These have been updated to match the
parameter files:

| File | Change |
|---|---|
| `lp_solver_gurobi.cpp` | `GRB_IntParam_Presolve` → `0` |
| `lp_solver_highs.cpp` | added `highs.setOptionValue("presolve", "off")` |
| `lp_solver_cplex.cpp` | added `CPX_PARAM_PREIND CPX_OFF`, `CPX_PARAM_SCAIND 1` |

The built-in path and the file-based path now produce identical solver
configurations.
