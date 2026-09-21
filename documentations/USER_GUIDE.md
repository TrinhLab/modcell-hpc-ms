# ModCell-HPC3 User Guide

Build, run, and mathematical reference for `modcell3`.

**See also:** [`CODEBASE_DOCUMENTATION.md`](CODEBASE_DOCUMENTATION.md) (architecture), [`DOCUMENTATION_INDEX.md`](DOCUMENTATION_INDEX.md) (navigation), [`../SOLVER_USAGE.md`](../SOLVER_USAGE.md) (LP backends).

---

## Table of contents

1. [Compilation](#1-compilation)
2. [Usage](#2-usage)
3. [Examples](#3-examples)
4. [Mathematical formulations](#4-mathematical-formulations)

---

## 1. Compilation

### 1.1 Prerequisites

| Required | Optional (auto-detected at build) |
|----------|-----------------------------------|
| `mpic++` (MPI C++ wrapper) | Gurobi, CPLEX, HiGHS, MOSEK, Coin CLP |
| GLPK headers and libraries | |
| C++11+ compiler, `make` | |

GLPK is always linked. Other solvers are compiled in only if paths in `src/Makefile` resolve.

### 1.2 Build steps

```bash
cd src/
make clean
make                    # -> src/modcell3
```

| Command | Use |
|---------|-----|
| `make flags=develop` | Debug symbols |
| `make flags=optimize` | `-O3 -march=native` |
| `make flags=portable` | Portable `-O3` |
| `make link=static` | Static GLPK (default) |
| `make link=dynamic` | Dynamic GLPK |
| `make GLPK_DIR=/path/to/glpk-4.65` | Override GLPK root |

Edit `GLPK_DIR`, `GUROBI_DIR`, `CPLEX_DIR`, `HIGHS_DIR`, `MOSEK_DIR`, `CLP_DIR` in `src/Makefile` for persistent paths.

### 1.3 Verify

```bash
cd src/
./modcell3 --version
./modcell3 --help
```

MPI is required even for single-process runs (`mpirun -np 1 ...`).

### 1.4 Optional I/O library

```bash
cd io/libdom/
make
```

---

## 2. Usage

### 2.1 Command form

```text
mpirun -np <N> ./src/modcell3 PROBLEM_DIR OUTPUT.pop [OPTIONS]
```

| Argument | Description |
|----------|-------------|
| `PROBLEM_DIR` | Directory with `.mps` models, `cand`, `.ncand`, `.param` files |
| `OUTPUT.pop` | Output population path; parent directory must exist. Multi-rank runs write `OUTPUT_0.pop`, `OUTPUT_1.pop`, … |

### 2.2 Common options

| Flag | Short | Default | Meaning |
|------|-------|---------|---------|
| `--solver` | `-l` | `glpk` | LP backend: `glpk`, `gurobi`, `cplex`, `highs`, `mosek`, `clp` |
| `--solver-params-dir` | | unset | Directory of solver param files (see `SOLVER_USAGE.md`) |
| `--objective_type` | `-d` | `wgcp` | `wgcp` or `sgcp` |
| `--alpha` | `-a` | 5 | Max deletions (soft via penalty; §4.2) |
| `--beta` | `-b` | 0 | Max module reactions per network |
| `--population_size` | `-s` | 200 | Island population size |
| `--n_generations` | `-n` | 500 | Generation cap |
| `--max_run_time` | `-t` | large | Wall-clock cap (seconds) |
| `--seed` | `-r` | 0 | RNG seed; effective seed = `seed + mpi_rank` |
| `--crossover_probability` | `-c` | 0.8 | Crossover probability |
| `--mutation_probability` | `-m` | 0.05 | Mutation probability |
| `--migration_interval` | `-g` | 20 | Generations between migration attempts |
| `--migration_fraction` | `-z` | 0.1 | Fraction of population migrated |
| `--migration_policy` | `-p` | 0 | 0 replace_bottom, 1 replace_sent, 2 random |
| `--migration_topology` | `-y` | 0 | 0 ring, 1 random |
| `--print-interval` | | 10 | Log progress every N generations |
| `--initial_population` | `-i` | | Seed from `.pop` file |
| `--quiet` | `-q` | | Suppress output |

### 2.3 Modes (mutually exclusive with MOEA)

| Flag | Mode |
|------|------|
| (none) | NSGA-II MOEA (default) |
| `--minimize_modules` | Remove futile module reactions |
| `--deletion_minimizer` | Restore unnecessary deletions |
| `--deletion_priority NAME` | With deletion minimizer: only check named network |
| `--fast_deletions` | Reduced-cost shortcuts (priority mode only) |
| `--verify_fast_deletions` | Cross-check fast shortcuts against full LP |

Minimizers require `--initial_population file.pop`.

### 2.4 OpenMP

Fitness evaluation uses OpenMP over production networks inside each MPI rank:

```bash
export OMP_NUM_THREADS=2
mpirun -np 4 ./src/modcell3 ...
```

Keep `(MPI ranks) × OMP_NUM_THREADS` within allocated cores. LP solvers stay single-threaded internally.

### 2.5 Outputs

- `.pop` — deletions, modules, objectives per network
- Convert: `io/pop2csv.py`, `io/csv2pop.py`

---

## 3. Examples

### 3.1 Single-island smoke test

```bash
mkdir -p results
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/out.pop \
  --solver=glpk --objective_type=wgcp \
  --population_size=10 --n_generations=5 \
  --alpha=2 --beta=1 --seed=0
```

### 3.2 MPI island MOEA with migration

```bash
mpirun -np 4 ./src/modcell3 cases/ecoli-core-fixed/ results/out.pop \
  --solver=glpk --objective_type=wgcp \
  --population_size=50 --n_generations=200 --seed=42 \
  --alpha=2 --beta=1 \
  --migration_interval=10 --migration_fraction=0.2 \
  --migration_topology=0 --migration_policy=0
```

### 3.3 sGCP objective

```bash
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/sgcp.pop \
  --solver=glpk --objective_type=sgcp \
  --population_size=20 --n_generations=50 --alpha=2 --beta=1
```

Requires `max_prod_non_growth` and biomass column in `.param` files.

### 3.4 Deletion minimizer

```bash
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/min_del.pop \
  --solver=glpk --deletion_minimizer \
  --initial_population results/out.pop \
  --alpha=2 --beta=1
```

### 3.5 Module minimizer

```bash
mpirun -np 1 ./src/modcell3 cases/ecoli-core-fixed/ results/min_mod.pop \
  --solver=glpk --minimize_modules \
  --initial_population results/out.pop \
  --alpha=2 --beta=1
```

### 3.6 Test suites

```bash
bash test/test_all.sh              # solver-independent correctness
bash test/test_mpi_minimizers.sh   # MPI minimizer workflows
bash test/test_postprocess.sh      # post-processing helpers
```

---

## 4. Mathematical formulations

> **Preview math:** Enable `"markdown.math.enabled": true` in Cursor/VS Code. Use `$...$` / `$$...$$`. Do not use `\(...\)` / `\[...\]`.

Notation:

| Symbol | Meaning |
|--------|---------|
| $K$ | Number of production networks; index $k = 1,\ldots,K$ |
| $n$ | Number of candidate reactions; index $j$ |
| $d_j \in \{0,1\}$ | Deletion bit (1 = knocked out in chassis) |
| $m_{k,j} \in \{0,1\}$ | Module bit (1 = re-inserted for network $k$) |
| $\alpha$ | Deletion limit (`--alpha`) |
| $\beta$ | Module limit per network (`--beta`) |

Reaction $j$ is **knocked out** for network $k$ when $d_j = 1$ and $m_{k,j} = 0$.

---

### 4.1 LP objectives (wGCP and sGCP)

For network $k$, let $r_{\mathrm{pg}}$ be growth-phase product flux at the LP optimum.

Wild-type references from `.param`: $P^{\max}_k$ = `max_prod_growth`, $P^{\mathrm{ng}}_k$ = `max_prod_non_growth`.

#### wGCP

$$
f_k = \mathrm{normalize}\left(\frac{r_{\mathrm{pg}}}{P^{\max}_k}\right)
$$

#### sGCP

1. Growth phase: if $r_{\mathrm{pg}} \le 10^{-6}$, set $f_k = 0$.
2. Non-growth phase (biomass = 0): obtain $r_{\mathrm{png}}$.

$$
f_k = \mathrm{normalize}\left(\frac{r_{\mathrm{pg}}}{P^{\max}_k} \cdot \frac{r_{\mathrm{png}}}{P^{\mathrm{ng}}_k}\right)
$$

MOEA dominance uses `penalty_objectives` (§4.2), not raw $f_k$ alone, when $\alpha$ is exceeded.

---

### 4.2 Alpha penalty function

Let $n_d = \sum_j d_j$ and $f_k$ be the raw LP objective.

$$
\tilde{f}_k = \begin{cases}
f_k & n_d \le \alpha \\
\mathrm{normalize}(f_k / n_d) & n_d > \alpha
\end{cases}
$$

Stored in `penalty_objectives[k]`. When $n_d = 0$, use wild-type baseline `no_deletion_objective` (no LP solve).

---

### 4.3 Deletion minimization

Fixed baseline $f^{\mathrm{orig}}_k$. For each deletion $j$, test $d_j \leftarrow 0$.

Accept restoration if for all checked $k$:

$$
f^{\mathrm{test}}_k + \varepsilon_{\mathrm{obj}} \ge f^{\mathrm{orig}}_k, \quad \varepsilon_{\mathrm{obj}} = 0.015 \ \text{(OBJ\_TOL)}
$$

Fast mode: keep deletion if $|\pi_j| > 10^{-7}$ (DUAL_TOL). Final revert if any objective drops more than $10^{-5}$ below baseline.

---

### 4.4 Module minimization

Per network $k$, moving baseline $b_k$. Test $m_{k,j} \leftarrow 0$ for each module reaction.

Reject removal if $f^{\mathrm{test}}_k + \varepsilon_{\mathrm{obj}} < b_k$; else accept and set $b_k \leftarrow f^{\mathrm{test}}_k$.

Revert network $k$ if $f^{\mathrm{final}}_k + 10^{-5} < f^{\mathrm{orig}}_k$.

---

### 4.5 Constants reference

| Symbol | Code | Value |
|--------|------|-------|
| $\varepsilon_{\mathrm{obj}}$ | `OBJ_TOL` | 0.015 |
| (revert) | `MINIMIZER_REVERT_TOL` | $10^{-5}$ |

---

## Implementation map

| Formulation | Primary source |
|-------------|----------------|
| LP objectives | `src/functions.cpp` — `calculate_objective()` |
| Alpha penalty | `src/functions.cpp` — `calculate_objectives()` |
| Deletion minimizer | `src/deletion_minimizer.cpp` |
| Module minimizer | `src/module_minimizer.cpp` |
| NSGA-II loop | `src/moea.cpp` |
