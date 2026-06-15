# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %%
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
from scipy.interpolate import interp1d

# %matplotlib inline

# %%
try:
    BENCHMARK_DIR = Path(__file__).resolve().parent
except NameError:
    BENCHMARK_DIR = Path.cwd()
RESULTS_DIR = BENCHMARK_DIR / "results"
PLOTS_DIR = RESULTS_DIR / "analysis"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

THREE_WAY_COLORS = ["#3498db", "#e74c3c", "#2ecc71"]
THREE_WAY_LABELS = ["C\n(GLPK)", "C++\n(GLPK)", "C++\n(Gurobi)"]


def case_stem(row) -> str:
    """Match run_benchmark.sh output naming."""
    if row["program"] == "modcell":
        return (
            f"{row['objective_type']}_modcell_glpk_"
            f"{row['prob_name']}_{row['population_size']}"
        )
    return (
        f"{row['objective_type']}_modcell3_{row['solver']}_"
        f"{row['prob_name']}_{row['population_size']}"
    )


def load_cases() -> pd.DataFrame:
    """Load and annotate all benchmark cases from batch CSVs."""
    cases = pd.concat(
        [
            pd.read_csv(BENCHMARK_DIR / "cases_batch1.csv"),
            pd.read_csv(BENCHMARK_DIR / "cases_batch2.csv"),
        ],
        ignore_index=True,
    )
    cases["population_size"] = cases["population_size"].astype(int)
    cases["stem"] = cases.apply(case_stem, axis=1)
    cases["log_path"] = cases["stem"].map(lambda s: str(RESULTS_DIR / f"{s}.log"))
    cases["csv_path"] = cases["stem"].map(lambda s: str(RESULTS_DIR / f"{s}.csv"))
    cases["log_exists"] = cases["log_path"].map(lambda p: Path(p).exists())
    cases["csv_exists"] = cases["csv_path"].map(lambda p: Path(p).exists())
    return cases


cases_df = load_cases()
n_total = len(cases_df)
n_logs = cases_df["log_exists"].sum()
n_csvs = cases_df["csv_exists"].sum()
missing_logs = cases_df.loc[~cases_df["log_exists"], "stem"].tolist()

print("=" * 60)
print("BENCHMARK CASE INVENTORY")
print("=" * 60)
print(f"Cases defined:  {n_total}")
print(f"Logs found:     {n_logs}")
print(f"CSVs found:     {n_csvs}")
if missing_logs:
    print(f"Missing logs ({len(missing_logs)}):")
    for stem in missing_logs:
        print(f"  - {stem}")
else:
    print("All cases have log files.")


# %%
def extract_performance_metrics(log_file):
    """Extract final generation count for each PE from a log file."""
    generations = {}
    with open(log_file, "r") as f:
        lines = f.readlines()

    for line in lines:
        parts = line.split()
        if len(parts) >= 4 and parts[0] == "PE:" and "Generation:" in line:
            try:
                pe = int(parts[1])
                gen_value = parts[2].replace("Generation:", "")
                generation = int(gen_value)
                if pe not in generations or generation > generations[pe]:
                    generations[pe] = generation
            except (ValueError, IndexError):
                pass

    return generations


def extract_time_series(log_file):
    """Parse 'PE: X  Generation: Y  Time: Z.Zs' lines."""
    series = {}
    pattern = re.compile(r"PE:\s*(\d+)\s+Generation:\s*(\d+)\s+Time:\s*([\d.]+)s")
    with open(log_file) as f:
        for line in f:
            m = pattern.search(line)
            if m:
                pe = int(m.group(1))
                gen = int(m.group(2))
                t = float(m.group(3))
                series.setdefault(pe, []).append((t, gen))
    for pe in series:
        series[pe].sort()
    return series


def sec_per_gen(series):
    """One value per PE: total elapsed time / total generations completed."""
    vals = []
    for pts in series.values():
        t_last = pts[-1][0]
        gen_last = pts[-1][1]
        if gen_last > 0:
            vals.append(t_last / gen_last)
    return np.array(vals)


def sig_stars(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def build_summary(cases: pd.DataFrame) -> pd.DataFrame:
    """Compute per-case metrics from logs and CSVs."""
    rows = []
    raw = {}

    for _, row in cases.iterrows():
        if not row["log_exists"]:
            print(f"Warning: skipping {row['stem']} (log missing)")
            continue

        gens = extract_performance_metrics(row["log_path"])
        gen_array = np.array(list(gens.values()))
        series = extract_time_series(row["log_path"])
        spg_array = sec_per_gen(series)

        n_solutions = np.nan
        if row["csv_exists"]:
            n_solutions = len(pd.read_csv(row["csv_path"]))

        entry = {
            "stem": row["stem"],
            "program": row["program"],
            "objective_type": row["objective_type"],
            "solver": row["solver"],
            "population_size": row["population_size"],
            "prob_name": row["prob_name"],
            "gen_mean": float(gen_array.mean()) if len(gen_array) else np.nan,
            "gen_std": float(gen_array.std()) if len(gen_array) else np.nan,
            "n_cores": len(gen_array),
            "spg_mean": float(spg_array.mean()) if len(spg_array) else np.nan,
            "spg_std": float(spg_array.std()) if len(spg_array) else np.nan,
            "n_solutions": n_solutions,
        }
        rows.append(entry)
        raw[row["stem"]] = {"gen_array": gen_array, "spg_array": spg_array, "series": series}

    summary = pd.DataFrame(rows)
    summary_path = PLOTS_DIR / "summary_metrics.csv"
    summary.to_csv(summary_path, index=False)
    print(f"\nSummary metrics: {len(summary)} cases with logs")
    print(f"Saved to: {summary_path}")
    return summary, raw


summary_df, raw_data = build_summary(cases_df)

print("\n" + "=" * 60)
print("GENERATION STATISTICS (all completed cases)")
print("=" * 60)
print(
    summary_df[
        ["stem", "gen_mean", "gen_std", "n_cores", "spg_mean", "n_solutions"]
    ].to_string(index=False)
)


# %%
def _find_case(summary, program, solver, objective_type, prob_name, population_size):
    mask = (
        (summary["program"] == program)
        & (summary["solver"] == solver)
        & (summary["objective_type"] == objective_type)
        & (summary["prob_name"] == prob_name)
        & (summary["population_size"] == population_size)
    )
    hits = summary.loc[mask]
    return hits.iloc[0] if len(hits) else None


def three_way_groups(summary):
    """Yield groups with modcell/glpk, modcell3/glpk, modcell3/gurobi."""
    keys = summary[["objective_type", "prob_name", "population_size"]].drop_duplicates()
    for _, key in keys.iterrows():
        cases = [
            _find_case(
                summary, "modcell", "glpk",
                key["objective_type"], key["prob_name"], key["population_size"],
            ),
            _find_case(
                summary, "modcell3", "glpk",
                key["objective_type"], key["prob_name"], key["population_size"],
            ),
            _find_case(
                summary, "modcell3", "gurobi",
                key["objective_type"], key["prob_name"], key["population_size"],
            ),
        ]
        if all(c is not None for c in cases):
            yield key, cases


def bracket(ax, x0, x1, y, text, dy=1.5):
    ax.plot([x0, x0, x1, x1], [y, y + dy, y + dy, y], "k-", lw=1.2)
    ax.text((x0 + x1) / 2, y + dy + 0.4, text,
            ha="center", va="bottom", fontsize=10, fontweight="bold")


sns.set_style("ticks")
sns.set_context("notebook", font_scale=1.0)

for key, trio in three_way_groups(summary_df):
    stems = [c["stem"] for c in trio]
    gen_arrays = [raw_data[s]["gen_array"] for s in stems]
    means = [c["gen_mean"] for c in trio]
    stds = [c["gen_std"] for c in trio]

    _, p_cpp_vs_c = stats.ttest_ind(gen_arrays[1], gen_arrays[0])
    _, p_grb_vs_c = stats.ttest_ind(gen_arrays[2], gen_arrays[0])
    _, p_grb_vs_cpp = stats.ttest_ind(gen_arrays[2], gen_arrays[1])

    tag = f"{key['objective_type']}_{key['prob_name']}_{key['population_size']}"
    print(f"\nThree-way generations: {tag}")
    for label, c in zip(THREE_WAY_LABELS, trio):
        print(f"  {label.replace(chr(10), ' ')}: {c['gen_mean']:.1f} ± {c['gen_std']:.1f}")

    fig, ax = plt.subplots(figsize=(3, 4), facecolor="white")
    ax.set_facecolor("white")
    positions = [0, 1, 2]
    ax.bar(positions, means, yerr=stds, capsize=8,
           color=THREE_WAY_COLORS, alpha=0.6, edgecolor="black", linewidth=2)

    y_max = max(m + s for m, s in zip(means, stds))
    bracket(ax, 0, 1, y_max + 10, sig_stars(p_cpp_vs_c), dy=2)
    bracket(ax, 0, 2, y_max + 50, sig_stars(p_grb_vs_c), dy=2)
    bracket(ax, 1, 2, y_max + 90, sig_stars(p_grb_vs_cpp), dy=2)

    ax.set_ylabel("Avg. generation completed in 1 hr", fontsize=12, fontweight="bold")
    ax.set_xticks(positions)
    ax.set_xticklabels(THREE_WAY_LABELS, fontsize=11)
    ax.set_ylim(0, y_max + 100)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True, left=False, bottom=False)

    out = PLOTS_DIR / f"{tag}_three_way_generations.png"
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out}")


# %%
# Solver sweep: modcell3 gen_mean across solvers per (objective_type, prob_name, pop)
modcell3 = summary_df[summary_df["program"] == "modcell3"]
group_cols = ["objective_type", "prob_name", "population_size"]

for group_key, grp in modcell3.groupby(group_cols):
    if len(grp) < 2:
        continue

    grp = grp.sort_values("solver")
    tag = f"{group_key[0]}_{group_key[1]}_{group_key[2]}"

    fig, ax = plt.subplots(figsize=(max(4, len(grp) * 0.6), 4), facecolor="white")
    ax.set_facecolor("white")
    x = np.arange(len(grp))
    ax.bar(x, grp["gen_mean"], yerr=grp["gen_std"], capsize=6,
           color="#9b59b6", alpha=0.6, edgecolor="black", linewidth=1.5)
    ax.set_xticks(x)
    ax.set_xticklabels(grp["solver"], rotation=45, ha="right", fontsize=10)
    ax.set_ylabel("Avg. generations in 1 hr", fontsize=12, fontweight="bold")
    ax.set_title(f"{group_key[0]} / pop={group_key[2]}", fontsize=11)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

    out = PLOTS_DIR / f"{tag}_solver_generations.png"
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Solver sweep saved: {out}")


# %%
# Population size effect: gen_mean vs population_size
pop_group_cols = ["objective_type", "program", "solver", "prob_name"]

for group_key, grp in summary_df.groupby(pop_group_cols):
    if grp["population_size"].nunique() < 2:
        continue

    grp = grp.sort_values("population_size")
    obj, program, solver, prob = group_key
    tag = f"{obj}_{program}_{solver}_{prob}"

    fig, ax = plt.subplots(figsize=(4, 4), facecolor="white")
    ax.set_facecolor("white")
    ax.errorbar(
        grp["population_size"], grp["gen_mean"], yerr=grp["gen_std"],
        marker="o", capsize=6, color="#e67e22", linewidth=2, markersize=8,
    )
    ax.set_xlabel("Population size", fontsize=12, fontweight="bold")
    ax.set_ylabel("Avg. generations in 1 hr", fontsize=12, fontweight="bold")
    ax.set_title(f"{obj} / {program} / {solver}", fontsize=11)
    ax.set_xticks(sorted(grp["population_size"].unique()))
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

    out = PLOTS_DIR / f"{tag}_popsize.png"
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Popsize plot saved: {out}")


# %%
# Three-way time-per-generation comparison
for key, trio in three_way_groups(summary_df):
    stems = [c["stem"] for c in trio]
    spg_arrays = [raw_data[s]["spg_array"] for s in stems]
    means = [a.mean() for a in spg_arrays]
    stds = [a.std() for a in spg_arrays]

    _, p_cpp_vs_c = stats.ttest_ind(spg_arrays[1], spg_arrays[0])
    _, p_grb_vs_c = stats.ttest_ind(spg_arrays[2], spg_arrays[0])
    _, p_grb_vs_cpp = stats.ttest_ind(spg_arrays[2], spg_arrays[1])

    tag = f"{key['objective_type']}_{key['prob_name']}_{key['population_size']}"

    fig, ax = plt.subplots(figsize=(3, 4), facecolor="white")
    ax.set_facecolor("white")
    positions = [0, 1, 2]
    ax.bar(positions, means, yerr=stds, capsize=8,
           color=THREE_WAY_COLORS, alpha=0.6, edgecolor="black", linewidth=2)

    y_max = max(m + s for m, s in zip(means, stds))
    h1, h2, h3 = y_max + 2, y_max + 7, y_max + 12
    bracket(ax, 0, 1, h1, sig_stars(p_cpp_vs_c))
    bracket(ax, 0, 2, h2, sig_stars(p_grb_vs_c))
    bracket(ax, 1, 2, h3, sig_stars(p_grb_vs_cpp))

    ax.set_ylabel("Time per generation (s)", fontsize=12, fontweight="bold")
    ax.set_xticks(positions)
    ax.set_xticklabels(THREE_WAY_LABELS, fontsize=11)
    ax.set_ylim(0, h3 + 5)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

    out = PLOTS_DIR / f"{tag}_three_way_spg.png"
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Three-way SPG saved: {out}")


# %%
def spg_timeseries(series):
    """Per PE: (mid_time, sec_per_gen) from consecutive checkpoints."""
    out = {}
    for pe, pts in series.items():
        times = [p[0] for p in pts]
        gens = [p[1] for p in pts]
        ts, vs = [], []
        ts.append(times[0] / 2.0)
        vs.append(times[0] / gens[0])
        for i in range(1, len(pts)):
            dt = times[i] - times[i - 1]
            dg = gens[i] - gens[i - 1]
            if dg > 0:
                ts.append((times[i - 1] + times[i]) / 2.0)
                vs.append(dt / dg)
        out[pe] = (np.array(ts), np.array(vs))
    return out


def interpolate_spg_to_grid(spg_dict, t_grid):
    rows = []
    for ts, vs in spg_dict.values():
        if len(ts) < 2:
            continue
        f = interp1d(ts, vs, kind="linear", bounds_error=False,
                     fill_value=(vs[0], vs[-1]))
        rows.append(f(t_grid))
    return np.array(rows)


t_grid_s = np.linspace(30, 3600, 200)
t_min_ax = t_grid_s / 60.0

for key, trio in three_way_groups(summary_df):
    tag = f"{key['objective_type']}_{key['prob_name']}_{key['population_size']}"
    labels = ["C (GLPK)", "C++ (GLPK)", "C++ (Gurobi)"]

    fig, ax = plt.subplots(figsize=(5.5, 4), facecolor="white")
    ax.set_facecolor("white")

    for case, label, color in zip(trio, labels, THREE_WAY_COLORS):
        series = raw_data[case["stem"]]["series"]
        spg_ts = spg_timeseries(series)
        mat = interpolate_spg_to_grid(spg_ts, t_grid_s)
        if len(mat) == 0:
            continue
        mean, std = mat.mean(0), mat.std(0)
        ax.plot(t_min_ax, mean, color=color, linewidth=2.0, label=label)
        ax.fill_between(t_min_ax, mean - std, mean + std, color=color, alpha=0.18)

    ax.set_xlabel("Time (min)", fontsize=12, fontweight="bold")
    ax.set_ylabel("Time per generation (s/gen)", fontsize=12, fontweight="bold")
    ax.set_xlim(0, 60)
    ax.set_ylim(bottom=0)
    ax.set_xticks(range(0, 61, 10))
    ax.legend(fontsize=10, frameon=False)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

    out = PLOTS_DIR / f"{tag}_spg_over_time.png"
    plt.tight_layout()
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"SPG over time saved: {out}")

print(f"\nAll plots saved under: {PLOTS_DIR}")
