# ModCell-HPCms: Codebase Documentation

**Branch:** `main`  
**Date:** September 21, 2026  
**Binary:** `src/modcell3` 

> User-facing build/CLI/math → `[USER_GUIDE.md](USER_GUIDE.md)`  
> LP solvers → `[../SOLVER_USAGE.md](../SOLVER_USAGE.md)`  
> Index → `[DOCUMENTATION_INDEX.md](DOCUMENTATION_INDEX.md)`

---

## 1. Architecture

ModCell-HPCms runs **NSGA-II** strain design over multiple production-network LPs, with **MPI island-model** migration and optional **OpenMP** parallelism over networks inside each rank.


| Layer       | Role                                 | Sources                                                                      |
| ----------- | ------------------------------------ | ---------------------------------------------------------------------------- |
| Driver      | CLI, I/O, mode dispatch              | `modcell.cpp`, `modcell.h`                                                   |
| MOEA        | NSGA-II + MPI migration              | `moea.cpp`                                                                   |
| Fitness     | wGCP / sGCP LP evaluation, operators | `functions.cpp`                                                              |
| Init        | Allocate / randomize populations     | `init.cpp`                                                                   |
| Minimizers  | Post-MOEA deletion / module cleanup  | `deletion_minimizer.cpp`, `module_minimizer.cpp`, `mpi_minimizer_gather.cpp` |
| LP backends | Unified solver API                   | `lp_solver*.{h,cpp}`, `lp_solver_params.`*                                   |
| RNG / utils | PCG32, charlist helpers              | `pcg_basic.*`, `mcutils.h`, `utlist.h`                                       |


**Objectives**

- **wGCP**: normalized growth-phase product flux
- **sGCP**: product of normalized growth- and non-growth-phase product fluxes (early-exit if growth product ≈ 0)

---

## 2. Data structures (`modcell.h`)

### `Individual`


| Field                | Meaning                                                      |
| -------------------- | ------------------------------------------------------------ |
| `deletions`          | `vector<bool>` chassis knockouts `[n_vars]`                  |
| `modules`            | `vector<bool>` per-network module bits `[n_models * n_vars]` |
| `objectives`         | raw LP scores `[n_models]`                                   |
| `penalty_objectives` | alpha-penalized scores used for dominance                    |
| `rank`               | Pareto front index (set in environmental selection)          |
| `crowding_distance`  | NSGA-II crowding metric                                      |


### `Population`

`std::vector<Individual> indv`.

### `LPproblem`

Per-network LP state: `LPSolver *solver`, candidate column maps (`cand_col_idx`, bounds, types), product/biomass column indices, `max_prod_growth` / `max_prod_non_growth`, `no_deletion_objective`.

### `MCproblem`

Case + MOEA config: `objective_type`, `alpha`/`beta`, `n_models`, `model_names`, `lps`, `individual2id`, population/RNG/migration parameters, `print_interval`, `verbose`, `use_modules`.

### Migration enums

`MigrationPolicy::{ReplaceBottom, ReplaceSent, Random}`  
`MigrationTopology::{Ring, Random}`

### Constants (selected)


| Macro                          | Role                                     |
| ------------------------------ | ---------------------------------------- |
| `OBJ_TOL` (0.015)              | Minimizer objective tolerance            |
| `MINIMIZER_REVERT_TOL` (1e-5)  | Final non-degradation check              |
| `DUAL_TOL` / `FLUX_TOL` (1e-7) | Fast-deletion / module-skip shortcuts    |
| `OBJECTIVE_SNAP_TOL` (1e-12)   | Canonical zero for stored objectives     |
| `DEFAULT_PRINT_INTERVAL` (10)  | Progress log cadence                     |
| `MAX_MODULES` (200)            | Fixed upper bound for module bookkeeping |


---

## 3. Execution flow (`modcell.cpp`)

1. Parse CLI (`argp`); defaults: `wgcp`, `glpk`, α=5, β=0, pop=200, gens=500, …
2. `MPI_Init`; select solver via `-l` / `--solver`; `solver_init(...)`
3. `read_problem(PROBLEM_DIR)` → load `.mps` / `cand` / `.ncand` / `.param`
4. Mode:
  - default → `run_moea`
  - `--minimize_modules` → `minimize_mr` (needs `-i` population)
  - `--deletion_minimizer` → `minimize_deletions` (optional priority / fast / verify)
5. `write_population` → `.pop` (multi-rank MOEA: `OUTPUT.pop_0`, …)
6. `MPI_Finalize`

---

## 4. Algorithms

### 4.1 Fitness (`functions.cpp`)

- `calculate_objectives(mcp, indv)` — OpenMP loop over model `k`; applies bounds from deletions/modules; fills `objectives` and `penalty_objectives`
- `calculate_objective(...)` — single-network LP (growth; optional non-growth for sGCP); supports dual/flux outs for minimizer shortcuts
- `compute_no_deletion_objectives` — wild-type baselines
- `normalize_objective` — snap near-zero to `+0.0`
- `reset_lp_warm_start` — clear basis before minimizer individuals
- Genetic ops: `crossover` (two-point), `mutation`, `enforce_module_constraints`
- Dominance: `find_domination` on `penalty_objectives`

Alpha penalty (when `n_d > α`): store normalized `f_k / n_d` in `penalty_objectives` (details in USER_GUIDE §4.2).

### 4.2 NSGA-II (`moea.cpp`)

`run_moea`:

1. Evaluate initial population
2. Each generation: `selection_and_variation` → evaluate offspring → `environmental_selection` (μ+μ, non-dominated sort + crowding)
3. Optional async migration every `migration_interval` gens (`migration_initiate` / `status` / `complete`)
4. Stop on `n_generations` or `max_run_time`
5. Write population

Supporting: `tournament_k2`, `assign_crowding_distance`, `set_inf_crowding`, packed `serialize_individual` / `deserialize_individual` for MPI.

Random topology uses `do { target = … } while (target == mpi_pe)` (self-migration prevented).

### 4.3 Minimizers


| Entry                | Behavior                                                                                                                                                       |
| -------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `minimize_deletions` | Try restoring each deletion if objectives stay within `OBJ_TOL`; optional `--fast_deletions` via reduced costs; MPI work split + `gather_minimized_population` |
| `minimize_mr`        | Per-network drop futile module bits with moving baseline                                                                                                       |


---

## 5. File map

### Core


| File                       | Responsibility                        |
| -------------------------- | ------------------------------------- |
| `modcell.cpp` / `.h`       | CLI, problem I/O, orchestration       |
| `moea.cpp`                 | NSGA-II + migration + (de)serialize   |
| `functions.cpp`            | Objectives, operators, dominance      |
| `init.cpp`                 | Allocate / random / blank individuals |
| `deletion_minimizer.cpp`   | Deletion post-process                 |
| `module_minimizer.cpp`     | Module post-process                   |
| `mpi_minimizer_gather.cpp` | Rank ownership + gather               |


### LP layer


| File                                              | Role                                            |
| ------------------------------------------------- | ----------------------------------------------- |
| `lp_solver_interface.h`                           | Abstract `LPSolverImpl`                         |
| `lp_solver.h` / `.cpp`                            | Factory / C API wrapper                         |
| `lp_solver_{glpk,gurobi,cplex,highs,mosek,clp}.`* | Backends                                        |
| `lp_solver_params.*`                              | `--solver-params-dir` loading (GLPK/Clp ignore) |


### Support


| File          | Role                                   |
| ------------- | -------------------------------------- |
| `pcg_basic.*` | PCG32 RNG (`seed + mpi_pe`)            |
| `mcutils.hpp` | Charlist / string helpers              |
| `utlist.h`    | Intrusive doubly-linked lists (fronts) |


Legacy `.c` files under `src/` are historical; the build uses the `.cpp` sources.

---

## 6. Parallelism notes

- **MPI:** always initialized, even for `np=1`; islands evolve independently and migrate asynchronously
- **OpenMP:** `calculate_objectives` parallelizes over `k`; each thread uses `lps[k]` only — Gurobi, CPLEX, and MOSEK are forced to 1 thread; HiGHS keeps its default thread setting.
- Set `OMP_NUM_THREADS` so `(ranks × threads) ≤ cores`

---

## 7. Implementation map


| Concern               | Primary code               |
| --------------------- | -------------------------- |
| CLI / modes           | `modcell.cpp`              |
| wGCP / sGCP / penalty | `functions.cpp`            |
| NSGA-II loop          | `moea.cpp` → `run_moea`    |
| Migration             | `moea.cpp` → `migration_`* |
| Deletion minimizer    | `deletion_minimizer.cpp`   |
| Module minimizer      | `module_minimizer.cpp`     |
| Solver backends       | `lp_solver_*.cpp`          |


