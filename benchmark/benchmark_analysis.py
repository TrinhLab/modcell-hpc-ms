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

# %% [markdown]
# # Benchmark analysis
#
# Combined notebook for:
# - Solution quality metrics (coverage, compatibility, Pareto fronts)
# - Runtime / sec-per-generation analysis (ecoli-gem and ecoli-gem-148)

# %% Imports
import colorsys
import glob
import os
import re
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyomo.environ as pyo
import seaborn as sns
from pyomo.opt import SolverFactory
from scipy.interpolate import interp1d
from scipy.optimize import Bounds, LinearConstraint, milp

if __name__ == "__main__":
    matplotlib.use("Agg")

warnings.filterwarnings("ignore", category=RuntimeWarning)

sns.set_style("ticks", {"font.family": "Arial"})
sns.set_context("notebook", font_scale=0.8)
sns.set_palette("pastel")

# # %matplotlib inline

# %% Paths and shared constants
BENCHMARK_DIR = Path("/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark")
FIGURES_DIR = BENCHMARK_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

RESULT_DIRS = {
    "gem": BENCHMARK_DIR / "results_gem",
    "gem_148": BENCHMARK_DIR / "results_gem_148",
}
N_PRODUCTS = {"gem": 20, "gem_148": 148}
CASE_LABELS = {"gem": "20 modules", "gem_148": "148 modules"}
CASE_ORDER = ["gem", "gem_148"]

# Shared solver display names (runtime analysis is the standard)
SOLVER_DISPLAY_NAMES = {
    "modcell-glpk": "ModCell C",
    "glpk": "GLPK",
    "cplex": "CPLEX",
    "gurobi": "Gurobi",
    "highs": "HiGHS",
    "mosek": "MOSEK",
    "clp": "COIN",
}

# Shared bar style (match runtime analysis)
BAR_EDGECOLOR = "black"
BAR_LINEWIDTH = 1.2
BAR_ALPHA = 0.8
SOLVER_TICK_ROTATION = 45
SORT_POPSIZE = 500

RUNTIME_CASES = {
    "gem": {
        "results_dir": BENCHMARK_DIR / "results_gem",
        "figures_dir": BENCHMARK_DIR / "figures/gem",
        "problem_suffix": "ecoli-gem",
        "problem_label": "ecoli-gem",
        "runtime_max_min": 30,
        "time_tick_step": 5,
        "pop_colors": {250: None, 500: None},
        "save_csv": False,
    },
    "gem_148": {
        "results_dir": BENCHMARK_DIR / "results_gem_148",
        "figures_dir": BENCHMARK_DIR / "figures/gem_148",
        "problem_suffix": "ecoli-gem-148",
        "problem_label": "ecoli-gem-148",
        "runtime_max_min": 120,
        "time_tick_step": 20,
        "pop_colors": {250: 1, 500: 2},
        "save_csv": True,
    },
}

# %% Solution quality — configuration
SOL_QUAL_CFG = {
    "thresholds": {"wgcp": 0.5, "sgcp": 0.1},
    "obj_round_decimals": 3,
    "ilp_solver": "scipy",
    "max_cover_sols": 1000,
    "figsize": (7, 8),
    "font": "Arial",
    "font_scale": 0.8,
    "palette": "pastel",
    "solver_order_sgcp": ["glpk", "clp", "cplex", "gurobi", "highs", "mosek"],
    "solver_order_wgcp": [
        "modcell-glpk", "glpk", "clp", "cplex", "gurobi", "highs", "mosek",
    ],
    "objective_order": ["sgcp", "wgcp"],
    "pop_order": [250, 500],
    "plot_metrics": ["coverage", "compat_pct"],
    "plot_n_pf": False,
    "plot_max_compat": True,
    "plot_min_cover": False,
    "ylim_pad_frac": 0.08,
    "bar_width": 0.8,
    "despine": True,
    "dpi": 300,
    "output_formats": ["svg", "png"],
    "output_stems": {
        "wgcp": FIGURES_DIR / "sol_qual_wgcp",
        "sgcp": FIGURES_DIR / "sol_qual_sgcp",
    },
    "metrics_csv": FIGURES_DIR / "sol_qual_metrics.csv",
    "agg_csv": FIGURES_DIR / "sol_qual_metrics_agg.csv",
}

POST_CSV_PAT = re.compile(
    r"^(?P<objective>sgcp|wgcp)_(?P<program>modcell3|modcell)_(?P<solver>\w+)_"
    r"(?P<problem>ecoli-gem(?:-148)?)_(?P<pop>\d+)_a(?P<alpha>\d+)_b(?P<beta>\d+)"
    r"(?:_(?P<variant>custom|vendor))?_(?P<replicate>r\d+)_post\.csv$"
)

METRIC_LABELS = {
    "coverage": "Coverage $C$",
    "n_pf": "Pareto solutions",
    "compat_pct": "Compatible modules (%)",
    "max_compat": "Max compatibility",
    "min_cover": "Min cover set size",
}

# Lower-is-better metrics sort ascending; others sort descending (higher first).
METRIC_SORT_ASCENDING = {"min_cover": True}

_ILP_SOLVER = None

# %% Solution quality — helpers
def _nan_last_sort_key(value, ascending=True):
    if pd.isna(value):
        return (1, 0.0)
    return (0, value if ascending else -value)


def sol_qual_sorted_solvers(sub, solvers, metric, sort_pop=SORT_POPSIZE):
    ascending = METRIC_SORT_ASCENDING.get(metric, False)
    def key(solver):
        row = sub[(sub["solver"] == solver) & (sub["pop"] == sort_pop)]
        val = row[f"{metric}_mean"].iloc[0] if not row.empty else np.nan
        return _nan_last_sort_key(val, ascending=ascending)
    return sorted(solvers, key=key)


def sol_qual_solver_order(objective, cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    if objective == "sgcp":
        return cfg["solver_order_sgcp"]
    return cfg["solver_order_wgcp"]


def sol_qual_solver_display(solver):
    return SOLVER_DISPLAY_NAMES.get(solver, solver)


def threshold_for(objective, cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    return cfg["thresholds"][objective]


def plot_metrics_list(cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    metrics = list(cfg["plot_metrics"])
    if cfg.get("plot_n_pf") and "n_pf" not in metrics:
        metrics.append("n_pf")
    if cfg.get("plot_max_compat") and "max_compat" not in metrics:
        metrics.append("max_compat")
    if cfg.get("plot_min_cover") and "min_cover" not in metrics:
        metrics.append("min_cover")
    return metrics


def resolve_ilp_solver(preferred=None):
    global _ILP_SOLVER
    if _ILP_SOLVER is not None:
        return _ILP_SOLVER
    preferred = SOL_QUAL_CFG["ilp_solver"] if preferred is None else preferred
    if preferred == "scipy":
        _ILP_SOLVER = "scipy"
        return "scipy"
    for name in [preferred, "glpk", "gurobi", "cplex", "cbc", "highs"]:
        try:
            opt = SolverFactory(name)
            if opt.available():
                _ILP_SOLVER = name
                return name
        except Exception:
            continue
    _ILP_SOLVER = "scipy"
    return "scipy"


def parse_post_filename(path):
    fname = Path(path).name
    m = POST_CSV_PAT.match(fname)
    if m is None:
        return None
    d = m.groupdict()
    d["pop"] = int(d["pop"])
    d["replicate"] = int(d["replicate"][1:])
    d["variant"] = d["variant"] or "—"
    if d["program"] == "modcell" and d["solver"] == "glpk":
        d["solver_label"] = "modcell-glpk"
    else:
        d["solver_label"] = d["solver"]
    d["path"] = str(path)
    return d


def objective_columns(df):
    return df.columns[df.columns.str.endswith("(objective)")].tolist()


def load_objectives(df):
    return df[objective_columns(df)].to_numpy(dtype=float)


def round_objectives(obj_matrix, decimals=None):
    decimals = SOL_QUAL_CFG["obj_round_decimals"] if decimals is None else decimals
    return np.round(obj_matrix, decimals)


def objective_tuples(obj_matrix, decimals=None):
    return {tuple(row) for row in round_objectives(obj_matrix, decimals)}


def non_dominated_mask(obj_matrix):
    n = obj_matrix.shape[0]
    if n == 0:
        return np.array([], dtype=bool)
    ge = (obj_matrix[None, :, :] >= obj_matrix[:, None, :]).all(axis=2)
    gt = (obj_matrix[None, :, :] > obj_matrix[:, None, :]).any(axis=2)
    dominates = ge & gt
    np.fill_diagonal(dominates, False)
    return ~dominates.any(axis=1)


def unique_non_dominated_points(obj_matrix, decimals=None):
    if obj_matrix.size == 0:
        return set()
    nd = obj_matrix[non_dominated_mask(obj_matrix)]
    if nd.size == 0:
        return set()
    uniq = {tuple(row): row for row in round_objectives(nd, decimals)}
    nd_rows = np.array(list(uniq.values()))
    return {tuple(row) for row in nd_rows[non_dominated_mask(nd_rows)]}


def coverage_metric(pf_points, ref_points):
    if not ref_points:
        return np.nan
    if not pf_points:
        return 0.0
    return len(pf_points & ref_points) / len(ref_points)


def compat_unique_pct(obj_matrix, threshold, n_products):
    if n_products == 0 or obj_matrix.size == 0:
        return np.nan
    return 100.0 * int((obj_matrix >= threshold).any(axis=0).sum()) / n_products


def max_compat_count(obj_matrix, threshold):
    if obj_matrix.size == 0:
        return np.nan
    return int((obj_matrix >= threshold).sum(axis=1).max())


def n_pareto_solutions(obj_matrix, decimals=None):
    return len(unique_non_dominated_points(obj_matrix, decimals))


def _min_cover_scipy(compat):
    n_designs, n_products = compat.shape
    if n_products == 0 or n_designs == 0:
        return np.nan
    res = milp(
        c=np.ones(n_designs),
        integrality=np.ones(n_designs, dtype=int),
        bounds=Bounds(np.zeros(n_designs), np.ones(n_designs)),
        constraints=LinearConstraint(-compat.astype(float).T, -np.inf, -np.ones(n_products)),
    )
    return int(np.round(res.x.sum())) if res.success else np.nan


def _min_cover_pyomo(compat, ilp_solver):
    n_designs, n_products = compat.shape
    model = pyo.ConcreteModel()
    model.I = pyo.RangeSet(n_designs)
    model.J = pyo.RangeSet(n_products)
    model.d = pyo.Param(
        model.I, model.J,
        initialize=lambda m, i, j: 1 if compat[i - 1, j - 1] else 0,
    )
    model.x = pyo.Var(model.I, within=pyo.Binary)
    model.obj = pyo.Objective(expr=sum(model.x[i] for i in model.I))
    model.coverCon = pyo.Constraint(
        model.J,
        rule=lambda m, j: sum(m.d[i, j] * m.x[i] for i in m.I) >= 1,
    )
    results = SolverFactory(ilp_solver).solve(model, tee=False)
    if results.solver.termination_condition != pyo.TerminationCondition.optimal:
        return np.nan
    return int(sum(1 for i in model.I if pyo.value(model.x[i]) > 0.5))


def min_cover_size(df, threshold, ilp_solver=None):
    ilp_solver = resolve_ilp_solver(ilp_solver)
    obj_cols = objective_columns(df)
    if not obj_cols:
        return np.nan
    cdf = df[obj_cols] >= threshold
    coverable = cdf.any(axis=0)
    if not coverable.any():
        return np.nan
    compat = cdf.loc[:, coverable.values].to_numpy(dtype=bool)
    if compat.size == 0:
        return np.nan
    if ilp_solver == "scipy":
        return _min_cover_scipy(compat)
    return _min_cover_pyomo(compat, ilp_solver)


def discover_post_csvs(results_dir):
    return [
        meta
        for path in sorted(glob.glob(str(Path(results_dir) / "*_post.csv")))
        if (meta := parse_post_filename(path)) is not None
    ]


def build_reference_fronts(records_with_points):
    refs = {}
    buckets = {}
    for rec in records_with_points:
        key = (rec["dataset"], rec["pop"], rec["objective"], rec["replicate"])
        buckets.setdefault(key, []).extend(rec["all_points"])
    for key, point_lists in buckets.items():
        refs[key] = (
            unique_non_dominated_points(np.array(list(set(point_lists))))
            if point_lists else set()
        )
    return refs


def _process_post_csv(meta, dataset_key, cfg):
    meta = dict(meta)
    meta["dataset"] = dataset_key
    path = meta["path"]
    df = pd.read_csv(path)
    obj = load_objectives(df)
    threshold = threshold_for(meta["objective"], cfg)
    pf_record = {
        **meta,
        "pf_points": unique_non_dominated_points(obj),
        "all_points": list(objective_tuples(obj)),
    }
    row = {
        "dataset": dataset_key,
        "objective": meta["objective"],
        "solver": meta["solver_label"],
        "program": meta["program"],
        "pop": meta["pop"],
        "replicate": meta["replicate"],
        "variant": meta["variant"],
        "threshold": threshold,
        "n_pf": n_pareto_solutions(obj),
        "compat_pct": compat_unique_pct(obj, threshold, N_PRODUCTS[dataset_key]),
        "max_compat": max_compat_count(obj, threshold),
        "min_cover": min_cover_size(df, threshold=threshold, ilp_solver=cfg["ilp_solver"]),
        "path": path,
    }
    return row, pf_record


def analyze_results_dir(results_dir, dataset_key, cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    metas = discover_post_csvs(results_dir)
    results = []
    with ProcessPoolExecutor(max_workers=os.cpu_count() or 8) as executor:
        futures = {
            executor.submit(_process_post_csv, meta, dataset_key, cfg): meta
            for meta in metas
        }
        for future in as_completed(futures):
            results.append(future.result())
    results.sort(key=lambda pair: pair[0]["path"])
    rows = [row for row, _ in results]
    pf_records = [rec for _, rec in results]
    refs = build_reference_fronts(pf_records)
    for row, rec in zip(rows, pf_records):
        ref_key = (rec["dataset"], rec["pop"], rec["objective"], rec["replicate"])
        row["coverage"] = coverage_metric(rec["pf_points"], refs[ref_key])
    return pd.DataFrame(rows)


def aggregate_sol_qual_metrics(metrics_df):
    metric_cols = ["coverage", "n_pf", "compat_pct", "max_compat", "min_cover"]
    agg = metrics_df.groupby(
        ["dataset", "objective", "solver", "pop"]
    )[metric_cols].agg(["mean", "std"])
    agg.columns = [f"{m}_{stat}" for m, stat in agg.columns]
    return agg.reset_index()


def apply_sol_qual_plot_style(cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    sns.set_style("ticks", {"font.family": cfg["font"]})
    sns.set_context("notebook", font_scale=cfg["font_scale"])
    sns.set_palette(cfg["palette"])


def set_dynamic_ylim(ax, values, pad_frac=None):
    pad_frac = SOL_QUAL_CFG["ylim_pad_frac"] if pad_frac is None else pad_frac
    vals = [v for v in values if pd.notna(v)]
    if not vals:
        return
    vmin, vmax = min(vals), max(vals)
    pad = (
        max(abs(vmax) * pad_frac, 0.05 * max(abs(vmax), 1.0))
        if vmin == vmax else (vmax - vmin) * pad_frac
    )
    lower = max(0, vmin - pad) if vmin >= 0 else vmin - pad
    ax.set_ylim(lower, vmax + pad)


def plot_objective_figure(agg_df, objective, cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    apply_sol_qual_plot_style(cfg)
    data = agg_df[agg_df["objective"] == objective].copy()
    if data.empty:
        raise ValueError(f"No aggregated data for objective {objective}")

    metrics = plot_metrics_list(cfg)
    fig, axes = plt.subplots(
        len(metrics), len(CASE_ORDER),
        figsize=cfg["figsize"], facecolor="white", squeeze=False,
    )
    palette = sns.color_palette(cfg["palette"])
    n_pops = len(cfg["pop_order"])
    bar_w = cfg["bar_width"] / n_pops

    for i, metric in enumerate(metrics):
        for j, case_key in enumerate(CASE_ORDER):
            ax = axes[i, j]
            sub = data[data["dataset"] == case_key].copy()
            if sub.empty:
                ax.set_visible(False)
                continue
            solvers = [
                s for s in sol_qual_solver_order(objective, cfg)
                if s in sub["solver"].values
            ]
            solvers = sol_qual_sorted_solvers(sub, solvers, metric)
            x_base = np.arange(len(solvers))
            panel_vals = []
            for pop_idx, pop in enumerate(cfg["pop_order"]):
                means = []
                for solver in solvers:
                    row = sub[(sub["solver"] == solver) & (sub["pop"] == pop)]
                    means.append(
                        row[f"{metric}_mean"].iloc[0] if not row.empty else np.nan
                    )
                panel_vals.extend(means)
                ax.bar(
                    x_base + (pop_idx - (n_pops - 1) / 2) * bar_w,
                    means,
                    width=bar_w,
                    label=str(pop),
                    color=palette[pop_idx + 2],
                    edgecolor=BAR_EDGECOLOR,
                    linewidth=BAR_LINEWIDTH,
                    alpha=BAR_ALPHA,
                )
            ax.set_xticks(x_base)
            ax.set_xticklabels(
                [sol_qual_solver_display(s) for s in solvers],
                rotation=SOLVER_TICK_ROTATION,
                ha="right",
            )
            ax.set_ylabel(METRIC_LABELS[metric])
            if i == 0:
                ax.set_title(CASE_LABELS[case_key])
            set_dynamic_ylim(ax, panel_vals)
            if i == 0 and j == 1:
                ax.legend(title="pop", loc="best", frameon=True)
            if cfg["despine"]:
                sns.despine(ax=ax)

    fig.tight_layout()
    saved = []
    for fmt in cfg["output_formats"]:
        out = f"{cfg['output_stems'][objective]}.{fmt}"
        fig.savefig(out, dpi=cfg["dpi"], bbox_inches="tight")
        saved.append(out)
    plt.close(fig)
    return fig, saved


def run_sol_qual_analysis(cfg=None):
    cfg = SOL_QUAL_CFG if cfg is None else cfg
    print(f"Using ILP solver: {resolve_ilp_solver(cfg['ilp_solver'])}")
    metrics = []
    for dataset_key, results_dir in RESULT_DIRS.items():
        print(f"Solution quality: {dataset_key} in {results_dir} ...")
        df = analyze_results_dir(results_dir, dataset_key, cfg)
        metrics.append(df)
        print(f"  {len(df)} post-processed fronts")
    metrics_df = pd.concat(metrics, ignore_index=True)
    agg_df = aggregate_sol_qual_metrics(metrics_df)
    cfg["metrics_csv"].parent.mkdir(parents=True, exist_ok=True)
    metrics_df.to_csv(cfg["metrics_csv"], index=False)
    agg_df.to_csv(cfg["agg_csv"], index=False)
    print(f"Wrote {cfg['metrics_csv']}")
    print(f"Wrote {cfg['agg_csv']}")
    figures = {}
    for objective in cfg["objective_order"]:
        fig, paths = plot_objective_figure(agg_df, objective, cfg)
        figures[objective] = {"fig": fig, "paths": paths}
        print(f"Saved figure(s) for {objective}: {paths}")
    return metrics_df, agg_df, figures

# %% Runtime analysis — configuration
INCLUDE_CUSTOM = False
RUNTIME_SOLVER_ORDER = ["glpk", "cplex", "gurobi", "highs", "mosek", "clp"]
RUNTIME_SOLVER_NAMES = SOLVER_DISPLAY_NAMES
RUNTIME_PALETTE = sns.color_palette("pastel", 10)
RUNTIME_CONTROL_COLOR = "#7F8C8D"
RUNTIME_SOLVER_COLOR = {
    "glpk": RUNTIME_PALETTE[0],
    "cplex": RUNTIME_PALETTE[1],
    "gurobi": RUNTIME_PALETTE[2],
    "highs": RUNTIME_PALETTE[3],
    "mosek": RUNTIME_PALETTE[4],
    "clp": RUNTIME_PALETTE[5],
}

# %% Runtime analysis — helpers
def build_log_filename_pat(problem_suffix):
    return re.compile(
        rf"^(?P<problem>wgcp|sgcp)_(?P<tool>modcell3?)_(?P<solver>\w+)_"
        rf"{re.escape(problem_suffix)}_(?P<popsize>\d+)_a\d+_b\d+_"
        rf"(?:(?P<variant>custom|vendor)_)?r(?P<replicate>\d+)\.log$"
    )


def extract_time_series(log_file):
    series = {}
    pattern = re.compile(r"PE:\s*(\d+)\s+Generation:\s*(\d+)\s+Time:\s*([\d.]+)s")
    with open(log_file, "r", buffering=8192) as f:
        for line in f:
            m = pattern.search(line)
            if m:
                pe = int(m.group(1))
                series.setdefault(pe, []).append((float(m.group(3)), int(m.group(2))))
    for pe_list in series.values():
        pe_list.sort()
    return series


def spg_timeseries(series):
    out = {}
    for pe, pts in series.items():
        if not pts:
            continue
        times = np.array([p[0] for p in pts], dtype=np.float64)
        gens = np.array([p[1] for p in pts], dtype=np.int32)
        ts = [times[0] / 2.0]
        vs = [times[0] / gens[0] if gens[0] > 0 else 0.0]
        if len(pts) > 1:
            dg = gens[1:] - gens[:-1]
            dt = times[1:] - times[:-1]
            valid = dg > 0
            if np.any(valid):
                ts.extend(((times[:-1] + times[1:]) / 2.0)[valid])
                vs.extend((dt / dg)[valid])
        out[pe] = (np.array(ts, dtype=np.float64), np.array(vs, dtype=np.float64))
    return out


def avg_pe_series_on_grid(pe_series, grid, x_idx=0, y_idx=1):
    rows = []
    for s in pe_series:
        x, y = s[x_idx], s[y_idx]
        if len(x) >= 2:
            f = interp1d(
                x, y, kind="linear", bounds_error=False,
                fill_value=(y[0], y[-1]), assume_sorted=True,
            )
            rows.append(f(grid))
    return np.mean(rows, axis=0) if rows else None


def runtime_get_solver_color(tool, solver, variant):
    if tool == "modcell" and solver == "glpk":
        return RUNTIME_CONTROL_COLOR
    base = RUNTIME_SOLVER_COLOR.get(solver, RUNTIME_PALETTE[-1])
    if variant == "custom":
        h, l, s = colorsys.rgb_to_hls(*np.array(base))
        return colorsys.hls_to_rgb(h, max(0, l - 0.15), s)
    return base


def parse_log_filename(path, filename_pat):
    fname = path.name if isinstance(path, Path) else os.path.basename(path)
    m = filename_pat.match(fname)
    if not m:
        return None
    d = m.groupdict()
    d["popsize"] = int(d["popsize"])
    d["replicate"] = int(d["replicate"])
    d["variant"] = d["variant"] if d["variant"] else "—"
    return d


def process_log_file(log_path, filename_pat):
    meta = parse_log_filename(log_path, filename_pat)
    if meta is None:
        return []
    series = extract_time_series(log_path)
    records = []
    for pe, pts in series.items():
        if pts and pts[-1][1] > 0:
            records.append({
                "problem": meta["problem"],
                "tool": meta["tool"],
                "solver": meta["solver"],
                "popsize": meta["popsize"],
                "variant": meta["variant"],
                "replicate": meta["replicate"],
                "pe": pe,
                "spg": pts[-1][0] / pts[-1][1],
                "log_path": str(log_path),
            })
    return records


def load_runtime_data(results_dir, filename_pat):
    log_files = list(Path(results_dir).glob("*.log"))
    print(f"Processing {len(log_files)} log files in {results_dir} ...")
    records = []
    with ProcessPoolExecutor(max_workers=os.cpu_count() or 8) as executor:
        futures = {
            executor.submit(process_log_file, lf, filename_pat): lf for lf in log_files
        }
        for future in as_completed(futures):
            try:
                records.extend(future.result())
            except Exception as e:
                print(f"Error processing {futures[future]}: {e}")
    df = pd.DataFrame(records)
    print(f"Loaded {len(df)} PE records from {df['log_path'].nunique()} log files")
    rep_df = (
        df.groupby(
            ["problem", "tool", "solver", "popsize", "variant", "replicate", "log_path"],
            as_index=False,
        )
        .agg(spg=("spg", "mean"), n_pe=("pe", "count"))
    )
    print(f"Replicate-level records: {len(rep_df)}")
    return df, rep_df


def runtime_summary_stats(rep_df, problem_label, save_csv=False):
    summary = (
        rep_df.groupby(["problem", "tool", "solver", "popsize", "variant"], as_index=False)
        .agg(spg_mean=("spg", "mean"), spg_std=("spg", "std"), n=("spg", "count"))
    )
    ctrl = summary.query("problem=='wgcp' and tool=='modcell'").set_index("popsize")[
        "spg_mean"
    ].to_dict()
    summary["speedup"] = np.nan
    if ctrl:
        mask = (summary["problem"] == "wgcp") & (summary["tool"] != "modcell")
        summary.loc[mask, "speedup"] = (
            summary.loc[mask, "popsize"].map(ctrl) / summary.loc[mask, "spg_mean"]
        )
    print("\n" + "=" * 80)
    print(f"SUMMARY STATISTICS ({problem_label}): Time per Generation (s/gen)")
    print("=" * 80)
    for problem in ["wgcp", "sgcp"]:
        print(f"\n--- {problem.upper()} ---")
        for _, row in summary[summary["problem"] == problem].iterrows():
            label = f"{row['tool']}/{row['solver']}/{row['variant']}"
            speedup = (
                f"  speedup={row['speedup']:.2f}x" if pd.notna(row["speedup"]) else ""
            )
            print(
                f"  {label:<35} {row['spg_mean']:.2f} ± {row['spg_std']:.2f} s/gen "
                f"(n={int(row['n'])} replicates){speedup}"
            )
    if save_csv:
        summary_out = summary.copy()
        summary_out.insert(0, "problem_set", problem_label)
        summary_csv = BENCHMARK_DIR / f"summary_{problem_label}.csv"
        summary_out.to_csv(summary_csv, index=False)
        print(f"\nSaved summary statistics to {summary_csv}")
        rep_out = rep_df.copy()
        rep_out.insert(0, "problem_set", problem_label)
        rep_csv = BENCHMARK_DIR / f"replicates_{problem_label}.csv"
        rep_out.to_csv(rep_csv, index=False)
        print(f"Saved replicate-level results to {rep_csv}")
    return summary


def runtime_get_config_data(df, problem, popsize, tool, solver, variant):
    q = df.query(
        "problem==@problem and popsize==@popsize and tool==@tool "
        "and solver==@solver and variant==@variant"
    )
    return q.groupby("log_path")["spg"].mean().values if len(q) else np.array([])


def runtime_get_config_log_paths(df, problem, popsize, tool, solver, variant):
    q = df.query(
        "problem==@problem and popsize==@popsize and tool==@tool "
        "and solver==@solver and variant==@variant"
    )
    return q["log_path"].unique()


def runtime_sort_configs(df, problem, configs, popsize=SORT_POPSIZE):
    """Sort solver configs by mean time/generation at popsize (fastest first)."""
    def key(cfg):
        tool, solver, variant, _ = cfg
        data = runtime_get_config_data(df, problem, popsize, tool, solver, variant)
        mean = data.mean() if len(data) else np.nan
        return _nan_last_sort_key(mean, ascending=True)
    return sorted(configs, key=key)


def runtime_get_configs_to_plot(
    df, problem, popsize, include_custom=False, sort_by_pop=SORT_POPSIZE,
):
    configs = []
    if problem == "wgcp":
        data = runtime_get_config_data(df, problem, popsize, "modcell", "glpk", "—")
        if len(data) > 0:
            configs.append(("modcell", "glpk", "—", "ModCell C"))
    data = runtime_get_config_data(df, problem, popsize, "modcell3", "glpk", "—")
    if len(data) > 0:
        configs.append(("modcell3", "glpk", "—", "GLPK"))
    for solver in RUNTIME_SOLVER_ORDER:
        if solver == "glpk":
            continue
        if len(runtime_get_config_data(df, problem, popsize, "modcell3", solver, "vendor")):
            configs.append(("modcell3", solver, "vendor", RUNTIME_SOLVER_NAMES[solver]))
        if include_custom and len(
            runtime_get_config_data(df, problem, popsize, "modcell3", solver, "custom")
        ):
            configs.append((
                "modcell3", solver, "custom", f"{RUNTIME_SOLVER_NAMES[solver]} (custom)"
            ))
    if sort_by_pop is not None:
        configs = runtime_sort_configs(df, problem, configs, popsize=sort_by_pop)
    return configs


def runtime_plot_solver_comparison(df, problem, popsize, ax, include_custom=False):
    configs = runtime_get_configs_to_plot(df, problem, popsize, include_custom)
    if not configs:
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return
    positions = np.arange(len(configs))
    means, stds, colors, labels = [], [], [], []
    for tool, solver, variant, label in configs:
        data = runtime_get_config_data(df, problem, popsize, tool, solver, variant)
        means.append(data.mean())
        stds.append(data.std())
        colors.append(runtime_get_solver_color(tool, solver, variant))
        labels.append(label)
    ax.bar(
        positions, means, yerr=stds, capsize=5, color=colors,
        alpha=BAR_ALPHA, edgecolor=BAR_EDGECOLOR, linewidth=BAR_LINEWIDTH,
    )
    ax.set_ylabel("Time/generation (s)", fontweight="bold")
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=SOLVER_TICK_ROTATION, ha="right")
    ax.set_ylim(0, max(m + s for m, s in zip(means, stds)) * 1.05)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


def runtime_replicate_mean_spg_over_time(log_path, t_grid_s):
    try:
        pe_series = list(spg_timeseries(extract_time_series(log_path)).values())
        return avg_pe_series_on_grid([(ts, vs) for ts, vs in pe_series], t_grid_s)
    except Exception as e:
        print(f"Warning: Error processing {log_path}: {e}")
        return None


def runtime_aggregate_time_series(df, problem, popsize, tool, solver, variant, t_grid_s):
    log_paths = runtime_get_config_log_paths(df, problem, popsize, tool, solver, variant)
    rows = [
        row for log_path in log_paths
        if (row := runtime_replicate_mean_spg_over_time(log_path, t_grid_s)) is not None
    ]
    if not rows:
        return None, None
    mat = np.vstack(rows)
    return mat.mean(axis=0), mat.std(axis=0)


def runtime_replicate_mean_gen_vs_time(log_path, time_grid):
    try:
        pe_series = []
        for pts in extract_time_series(log_path).values():
            if len(pts) >= 2:
                times = np.array([p[0] for p in pts], dtype=np.float64) / 60.0
                gens = np.array([p[1] for p in pts], dtype=np.int32)
                unique_times, idx = np.unique(times, return_index=True)
                unique_gens = gens[idx]
                if len(unique_times) >= 2:
                    pe_series.append((unique_times, unique_gens))
        return avg_pe_series_on_grid(pe_series, time_grid)
    except Exception as e:
        print(f"Warning: Error processing {log_path}: {e}")
        return None


def runtime_plot_gen_vs_time(df, problem, popsize, ax, runtime_max_min, include_custom=False):
    configs = runtime_get_configs_to_plot(df, problem, popsize, include_custom)
    time_common = np.linspace(0, runtime_max_min, 200)
    for tool, solver, variant, label in configs:
        log_paths = runtime_get_config_log_paths(
            df, problem, popsize, tool, solver, variant
        )
        rows = [
            row for log_path in log_paths
            if (row := runtime_replicate_mean_gen_vs_time(log_path, time_common)) is not None
        ]
        if not rows:
            continue
        mat = np.vstack(rows)
        mean_gen, std_gen = mat.mean(axis=0), mat.std(axis=0)
        color = runtime_get_solver_color(tool, solver, variant)
        linestyle = "--" if variant == "custom" else "-"
        ax.plot(time_common, mean_gen, color=color, linewidth=2, label=label, linestyle=linestyle)
        ax.fill_between(time_common, mean_gen - std_gen, mean_gen + std_gen, color=color, alpha=0.2)
    ax.set_xlabel("Time (min)", fontweight="bold")
    ax.set_ylabel("Total Generations", fontweight="bold")
    ax.set_title(f"{problem.upper()}, pop={popsize}", fontweight="bold")
    ax.set_xlim(0, runtime_max_min)
    ax.set_ylim(bottom=0)
    if ax.get_subplotspec().colspan.start == 1:
        ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


def runtime_plot_popsize_comparison(
    df, problem, ax, pop_colors, include_custom=False, log_scale=False,
    show_legend=True,
):
    popsizes = [250, 500]
    configs = runtime_get_configs_to_plot(df, problem, SORT_POPSIZE, include_custom)
    if not configs:
        ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
        return
    positions = np.arange(len(configs))
    width = 0.35
    for i, popsize in enumerate(popsizes):
        means, stds = [], []
        for tool, solver, variant, _ in configs:
            data = runtime_get_config_data(df, problem, popsize, tool, solver, variant)
            means.append(data.mean() if len(data) else 0)
            stds.append(data.std() if len(data) else 0)
        offset = -width / 2 if i == 0 else width / 2
        ax.bar(
            positions + offset, means, width, yerr=stds, capsize=5,
            color=pop_colors[popsize], label=f"{popsize}",
            edgecolor=BAR_EDGECOLOR, linewidth=BAR_LINEWIDTH, alpha=BAR_ALPHA,
        )
    ax.set_ylabel("Time/generation (s)", fontweight="bold")
    if log_scale:
        ax.set_yscale("log")
    ax.set_xticks(positions)
    ax.set_xticklabels(
        [label for *_, label in configs],
        rotation=SOLVER_TICK_ROTATION,
        ha="right",
    )
    if show_legend:
        ax.legend(title="Population", loc="best", frameon=True)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


def plot_combined_popsize_comparison(case_dfs, include_custom=INCLUDE_CUSTOM):
    """2x2: rows=wgcp/sgcp, columns=cases (20 modules | 148 modules)."""
    pop_colors = {250: RUNTIME_PALETTE[0], 500: RUNTIME_PALETTE[3]}
    problems = ["wgcp", "sgcp"]
    figsize = (8, 6)
    fig, axes = plt.subplots(2, 2, figsize=figsize, facecolor="white", squeeze=False)

    for row_idx, problem in enumerate(problems):
        for col_idx, case_key in enumerate(CASE_ORDER):
            ax = axes[row_idx, col_idx]
            ax.set_facecolor("white")
            # Legend on first-row, second-column panel only
            show_legend = row_idx == 0 and col_idx == 1
            runtime_plot_popsize_comparison(
                case_dfs[case_key],
                problem,
                ax,
                pop_colors,
                include_custom,
                log_scale=False,
                show_legend=show_legend,
            )
            if row_idx == 0:
                ax.set_title(CASE_LABELS[case_key], fontweight="bold")
            else:
                ax.set_title("")
            if col_idx == 0:
                ax.set_ylabel(f"{problem.upper()}\nTime/generation (s)", fontweight="bold")

    fig.tight_layout()
    # Save at exact figsize (no bbox_inches='tight', which changes image size)
    out_path = FIGURES_DIR / "popsize_comparison.png"
    fig.set_size_inches(figsize)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Plot saved to: {out_path}")
    return fig, out_path


def run_runtime_analysis(case_key, include_custom=INCLUDE_CUSTOM):
    case = RUNTIME_CASES[case_key]
    case["figures_dir"].mkdir(parents=True, exist_ok=True)
    filename_pat = build_log_filename_pat(case["problem_suffix"])
    df, rep_df = load_runtime_data(case["results_dir"], filename_pat)
    runtime_summary_stats(rep_df, case["problem_label"], save_csv=case["save_csv"])

    runtime_max_min = case["runtime_max_min"]
    time_ticks = range(0, runtime_max_min + 1, case["time_tick_step"])
    t_grid_s = np.linspace(60, runtime_max_min * 60, 200)
    t_min_ax = t_grid_s / 60.0
    problems = ["wgcp", "sgcp"]
    popsizes = [250, 500]
    figures_dir = case["figures_dir"]

    print("Generating solver comparison bar plots...")
    fig, axes = plt.subplots(2, 2, figsize=(6, 4), facecolor="white")
    for row_idx, problem in enumerate(problems):
        for col_idx, popsize in enumerate(popsizes):
            ax = axes[row_idx, col_idx]
            ax.set_facecolor("white")
            runtime_plot_solver_comparison(df, problem, popsize, ax, include_custom)
            ax.set_title(f"{problem.upper()}, pop={popsize}", fontweight="bold")
    fig.tight_layout()
    out_path = figures_dir / "all_solver_comparison.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Plot saved to: {out_path}")

    print("Generating time-series plots...")
    fig, axes = plt.subplots(2, 2, figsize=(6, 4), facecolor="white")
    for row_idx, problem in enumerate(problems):
        for col_idx, popsize in enumerate(popsizes):
            ax = axes[row_idx, col_idx]
            ax.set_facecolor("white")
            for tool, solver, variant, label in runtime_get_configs_to_plot(
                df, problem, popsize, include_custom
            ):
                mean_vals, std_vals = runtime_aggregate_time_series(
                    df, problem, popsize, tool, solver, variant, t_grid_s
                )
                if mean_vals is None:
                    continue
                color = runtime_get_solver_color(tool, solver, variant)
                linestyle = "--" if variant == "custom" else "-"
                ax.plot(t_min_ax, mean_vals, color=color, linewidth=1.5, label=label, linestyle=linestyle)
                ax.fill_between(
                    t_min_ax, mean_vals - std_vals, mean_vals + std_vals,
                    color=color, alpha=0.2,
                )
            ax.set_xlabel("Time (min)", fontweight="bold")
            ax.set_ylabel("Time/generation (s)", fontweight="bold")
            ax.set_title(f"{problem.upper()}, pop={popsize}", fontweight="bold")
            ax.set_xlim(0, runtime_max_min)
            ax.set_ylim(bottom=0)
            ax.set_xticks(list(time_ticks))
            legend_row = 0 if case_key == "gem" else 1
            legend_col = 0 if case_key == "gem" else 1
            if (
                ax.get_subplotspec().rowspan.start == legend_row
                and ax.get_subplotspec().colspan.start == legend_col
            ):
                ax.legend(fontsize=8, frameon=False, loc="upper right", ncol=2)
            ax.grid(False)
            sns.despine(ax=ax, top=True, right=True)
    fig.tight_layout()
    out_path = figures_dir / "all_spg_over_time.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Plot saved to: {out_path}")

    print("Generating total generation vs time plots...")
    fig, axes = plt.subplots(2, 2, figsize=(6, 6), facecolor="white")
    for row_idx, problem in enumerate(problems):
        for col_idx, popsize in enumerate(popsizes):
            ax = axes[row_idx, col_idx]
            ax.set_facecolor("white")
            runtime_plot_gen_vs_time(
                df, problem, popsize, ax, runtime_max_min, include_custom
            )
            ax.set_xticks(list(time_ticks))
    fig.tight_layout()
    out_path = figures_dir / "all_gen_vs_time.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Plot saved to: {out_path}")
    print(f"\nCase runtime plots saved under: {figures_dir}")
    return df, rep_df

# %% Solution quality analysis
# metrics_df, agg_df, sol_qual_figures = run_sol_qual_analysis()

# %% Runtime analysis — ecoli-gem (20 modules)
# runtime_df_gem, runtime_rep_gem = run_runtime_analysis("gem")

# %% Runtime analysis — ecoli-gem-148 (148 modules)
# runtime_df_gem148, runtime_rep_gem148 = run_runtime_analysis("gem_148")

# %% Combined population comparison (both cases)
# plot_combined_popsize_comparison({"gem": runtime_df_gem, "gem_148": runtime_df_gem148})

# %% Run all
if __name__ == "__main__":
    run_sol_qual_analysis()
    runtime_df_gem, _ = run_runtime_analysis("gem")
    runtime_df_gem148, _ = run_runtime_analysis("gem_148")
    plot_combined_popsize_comparison(
        {"gem": runtime_df_gem, "gem_148": runtime_df_gem148}
    )

# %%
