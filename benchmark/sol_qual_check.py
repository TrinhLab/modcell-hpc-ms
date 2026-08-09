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
#     display_name: gpyjp
#     language: python
#     name: gpy_jupyter
# ---

# %%
import re
import glob
from functools import lru_cache
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyomo.environ as pyo
import seaborn as sns
from pyomo.opt import SolverFactory
from scipy.optimize import Bounds, LinearConstraint, milp

sns.set_style("ticks", {'font.family': 'Arial'})
sns.set_context("notebook", font_scale=1.0)
sns.set_palette("pastel")

# %matplotlib inline

# %%
# define paths
BENCHMARK_DIR = Path("/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark")
RESULT_DIRS = {
    "gem": BENCHMARK_DIR / "results_gem",
    "gem_148": BENCHMARK_DIR / "results_gem_148",
}
N_PRODUCTS = {"gem": 20, "gem_148": 148}
CASE_LABELS = {"gem": "20 modules", "gem_148": "148 modules"}
CASE_ORDER = ["gem", "gem_148"]

FIGURES_DIR = BENCHMARK_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

CFG = {
    "thresholds": {"wgcp": 0.5, "sgcp": 0.1},
    "obj_round_decimals": 3,
    "ilp_solver": "scipy",
    "max_cover_sols": 1000,
    "figsize": (7, 7.5),
    "font": "Arial",
    "font_scale": 0.8,
    "palette": "pastel",
    "solver_order_sgcp": ["glpk", "clp", "cplex", "gurobi", "highs", "mosek"],
    "solver_order_wgcp": ["modcell-glpk","glpk", "clp", "cplex", "gurobi", "highs", "mosek" ],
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

SOLVER_LABELS = {
    "modcell-glpk": "Modcell C",
}


# %%
def solver_order_for(objective, cfg=None):
    cfg = CFG if cfg is None else cfg
    if objective == "sgcp":
        return cfg["solver_order_sgcp"]
    return cfg["solver_order_wgcp"]


def solver_display(solver):
    return SOLVER_LABELS.get(solver, solver)


def threshold_for(objective):
    return CFG["thresholds"][objective]


def plot_metrics_list(cfg=None):
    cfg = CFG if cfg is None else cfg
    metrics = list(cfg["plot_metrics"])
    if cfg.get("plot_n_pf") and "n_pf" not in metrics:
        metrics.append("n_pf")
    if cfg.get("plot_max_compat") and "max_compat" not in metrics:
        metrics.append("max_compat")
    if cfg.get("plot_min_cover") and "min_cover" not in metrics:
        metrics.append("min_cover")
    return metrics

sns.set_style("ticks", {"font.family": CFG["font"]})
sns.set_context("notebook", font_scale=CFG["font_scale"])
sns.set_palette(CFG["palette"])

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

_ILP_SOLVER = None


def resolve_ilp_solver(preferred=None):
    """Pick first available Pyomo solver; fall back to scipy MILP."""
    global _ILP_SOLVER
    if _ILP_SOLVER is not None:
        return _ILP_SOLVER
    preferred = CFG["ilp_solver"] if preferred is None else preferred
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

# %%
def parse_post_filename(path):
    """Parse *_post.csv filename into metadata dict."""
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
    cols = objective_columns(df)
    return df[cols].to_numpy(dtype=float)


def round_objectives(obj_matrix, decimals=None):
    decimals = CFG["obj_round_decimals"] if decimals is None else decimals
    return np.round(obj_matrix, decimals)


def objective_tuples(obj_matrix, decimals=None):
    rounded = round_objectives(obj_matrix, decimals)
    return {tuple(row) for row in rounded}


def is_dominated_max(point, others):
    """True if point is dominated under maximize-all objectives."""
    for other in others:
        if np.array_equal(point, other):
            continue
        if np.all(other >= point) and np.any(other > point):
            return True
    return False


def non_dominated_mask(obj_matrix):
    """Return boolean mask of non-dominated rows (maximize all objectives)."""
    n = obj_matrix.shape[0]
    if n == 0:
        return np.array([], dtype=bool)
    mask = np.ones(n, dtype=bool)
    for i in range(n):
        if is_dominated_max(obj_matrix[i], obj_matrix):
            mask[i] = False
    return mask


def unique_non_dominated_points(obj_matrix, decimals=None):
    """Unique non-dominated objective vectors as a set of rounded tuples."""
    if obj_matrix.size == 0:
        return set()
    nd_mask = non_dominated_mask(obj_matrix)
    nd = obj_matrix[nd_mask]
    if nd.size == 0:
        return set()
    rounded = round_objectives(nd, decimals)
    uniq = {}
    for row in rounded:
        key = tuple(row)
        uniq[key] = row
    nd_rows = np.array(list(uniq.values()))
    nd_mask2 = non_dominated_mask(nd_rows)
    return {tuple(row) for row in nd_rows[nd_mask2]}


def coverage_metric(pf_points, ref_points):
    """Fraction of reference Pareto points present in PF."""
    if not ref_points:
        return np.nan
    if not pf_points:
        return 0.0
    return len(pf_points & ref_points) / len(ref_points)


def compat_unique_pct(obj_matrix, threshold, n_products):
    """Unique products compatible on at least one design, as % of total products."""
    if n_products == 0 or obj_matrix.size == 0:
        return np.nan
    n_compat = int((obj_matrix >= threshold).any(axis=0).sum())
    return 100.0 * n_compat / n_products


def max_compat_count(obj_matrix, threshold):
    """Max # compatible products on any single design in the front."""
    if obj_matrix.size == 0:
        return np.nan
    per_design = (obj_matrix >= threshold).sum(axis=1)
    return int(per_design.max())


def n_pareto_solutions(obj_matrix, decimals=None):
    return len(unique_non_dominated_points(obj_matrix, decimals))


@lru_cache(maxsize=None)
def min_cover_size_from_path(path, threshold, ilp_solver):
    df = pd.read_csv(path)
    solver = resolve_ilp_solver(ilp_solver)
    return min_cover_size(df, threshold=threshold, ilp_solver=solver)


def _min_cover_scipy(compat):
    """Set cover via scipy MILP (minimize number of selected designs)."""
    n_designs, n_products = compat.shape
    if n_products == 0 or n_designs == 0:
        return np.nan
    c = np.ones(n_designs)
    integrality = np.ones(n_designs, dtype=int)
    lb = np.zeros(n_designs)
    ub = np.ones(n_designs)
    a_ub = -compat.astype(float).T
    b_ub = -np.ones(n_products)
    constraints = LinearConstraint(a_ub, -np.inf, b_ub)
    res = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=constraints,
    )
    if not res.success:
        return np.nan
    return int(np.round(res.x.sum()))


def _min_cover_pyomo(compat, ilp_solver):
    n_designs, n_products = compat.shape
    model = pyo.ConcreteModel()
    model.I = pyo.RangeSet(n_designs)
    model.J = pyo.RangeSet(n_products)

    def d_init(model, i, j):
        return 1 if compat[i - 1, j - 1] else 0

    model.d = pyo.Param(model.I, model.J, initialize=d_init)
    model.x = pyo.Var(model.I, within=pyo.Binary)
    model.obj = pyo.Objective(expr=sum(model.x[i] for i in model.I))

    def cover_rule(model, j):
        return sum(model.d[i, j] * model.x[i] for i in model.I) >= 1

    model.coverCon = pyo.Constraint(model.J, rule=cover_rule)

    opt = SolverFactory(ilp_solver)
    results = opt.solve(model, tee=False)
    if results.solver.termination_condition != pyo.TerminationCondition.optimal:
        return np.nan
    return int(sum(1 for i in model.I if pyo.value(model.x[i]) > 0.5))


def min_cover_size(df, threshold, ilp_solver=None):
    """Minimal set-cover cardinality (gamma_h=1), dropping never-compatible products."""
    ilp_solver = resolve_ilp_solver(ilp_solver)

    obj_cols = objective_columns(df)
    if not obj_cols:
        return np.nan

    cdf = df[obj_cols] >= threshold
    coverable = cdf.any(axis=0)
    if not coverable.any():
        return np.nan

    ncdf = cdf.loc[:, coverable.values]
    compat = ncdf.to_numpy(dtype=bool)
    if compat.size == 0:
        return np.nan

    if ilp_solver == "scipy":
        return _min_cover_scipy(compat)
    return _min_cover_pyomo(compat, ilp_solver)


def discover_post_csvs(results_dir):
    pattern = str(Path(results_dir) / "*_post.csv")
    records = []
    for path in sorted(glob.glob(pattern)):
        meta = parse_post_filename(path)
        if meta is not None:
            records.append(meta)
    return records


def build_reference_fronts(records_with_points):
    """PF* keyed by (dataset, pop, objective, replicate).

    Pool all solver solutions in each replicate group, then keep unique
    non-dominated points.
    """
    refs = {}
    buckets = {}
    for rec in records_with_points:
        key = (rec["dataset"], rec["pop"], rec["objective"], rec["replicate"])
        buckets.setdefault(key, []).extend(rec["all_points"])
    for key, point_lists in buckets.items():
        if not point_lists:
            refs[key] = set()
            continue
        pooled = np.array(list(set(point_lists)))
        refs[key] = unique_non_dominated_points(pooled)
    return refs


def analyze_results_dir(results_dir, dataset_key):
    metas = discover_post_csvs(results_dir)
    rows = []
    pf_records = []
    for meta in metas:
        meta = dict(meta)
        meta["dataset"] = dataset_key
        path = meta["path"]
        df = pd.read_csv(path)
        obj = load_objectives(df)
        n_products = N_PRODUCTS[dataset_key]
        threshold = threshold_for(meta["objective"])
        all_points = list(objective_tuples(obj))
        pf_points = unique_non_dominated_points(obj)
        pf_records.append({**meta, "pf_points": pf_points, "all_points": all_points})
        rows.append(
            {
                "dataset": dataset_key,
                "objective": meta["objective"],
                "solver": meta["solver_label"],
                "program": meta["program"],
                "pop": meta["pop"],
                "replicate": meta["replicate"],
                "variant": meta["variant"],
                "threshold": threshold,
                "n_pf": n_pareto_solutions(obj),
                "compat_pct": compat_unique_pct(obj, threshold, n_products),
                "max_compat": max_compat_count(obj, threshold),
                "min_cover": min_cover_size_from_path(
                    path, threshold, CFG["ilp_solver"]
                ),
                "path": path,
            }
        )

    refs = build_reference_fronts(pf_records)
    for row, rec in zip(rows, pf_records):
        ref_key = (rec["dataset"], rec["pop"], rec["objective"], rec["replicate"])
        row["coverage"] = coverage_metric(rec["pf_points"], refs[ref_key])

    return pd.DataFrame(rows)


def aggregate_metrics(metrics_df):
    group_cols = ["dataset", "objective", "solver", "pop"]
    metric_cols = ["coverage", "n_pf", "compat_pct", "max_compat", "min_cover"]
    agg = metrics_df.groupby(group_cols)[metric_cols].agg(["mean", "std"])
    agg.columns = [f"{m}_{stat}" for m, stat in agg.columns]
    return agg.reset_index()


def apply_plot_style():
    sns.set_style("ticks", {"font.family": CFG["font"]})
    sns.set_context("notebook", font_scale=CFG["font_scale"])
    sns.set_palette(CFG["palette"])


def set_dynamic_ylim(ax, values, pad_frac=None):
    pad_frac = CFG["ylim_pad_frac"] if pad_frac is None else pad_frac
    vals = [v for v in values if pd.notna(v)]
    if not vals:
        return
    vmin, vmax = min(vals), max(vals)
    if vmin == vmax:
        pad = max(abs(vmax) * pad_frac, 0.05 * max(abs(vmax), 1.0))
    else:
        pad = (vmax - vmin) * pad_frac
    lower = vmin - pad
    if vmin >= 0:
        lower = max(0, lower)
    ax.set_ylim(lower, vmax + pad)


def plot_objective_figure(agg_df, objective, cfg=None):
    """One figure per objective; columns = cases, rows = metrics; pop is bar series."""
    cfg = CFG if cfg is None else cfg
    apply_plot_style()

    data = agg_df[agg_df["objective"] == objective].copy()
    if data.empty:
        raise ValueError(f"No aggregated data for objective {objective}")

    data["pop"] = pd.Categorical(
        data["pop"], categories=cfg["pop_order"], ordered=True
    )

    metrics = plot_metrics_list(cfg)
    n_metrics = len(metrics)
    n_cases = len(CASE_ORDER)

    fig, axes = plt.subplots(
        n_metrics,
        n_cases,
        figsize=cfg["figsize"],
        facecolor="white",
        squeeze=False,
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

            solvers_present = [
                s for s in solver_order_for(objective, cfg) if s in sub["solver"].values
            ]
            x_base = np.arange(len(solvers_present))
            panel_vals = []
            for pop_idx, pop in enumerate(cfg["pop_order"]):
                means = []
                for solver in solvers_present:
                    row = sub[(sub["solver"] == solver) & (sub["pop"] == pop)]
                    if row.empty:
                        means.append(np.nan)
                    else:
                        means.append(row[f"{metric}_mean"].iloc[0])
                panel_vals.extend(means)
                offset = (pop_idx - (n_pops - 1) / 2) * bar_w
                ax.bar(
                    x_base + offset,
                    means,
                    width=bar_w,
                    label=str(pop),
                    color=palette[pop_idx+1],
                    edgecolor="0.3",
                    linewidth=0.5,
                )

            ax.set_xticks(x_base)
            ax.set_xticklabels(
                [solver_display(s) for s in solvers_present], rotation=45, ha="right"
            )
            ax.set_ylabel(METRIC_LABELS[metric])
            if i == 0:
                ax.set_title(CASE_LABELS[case_key])
            set_dynamic_ylim(ax, panel_vals)
            if i == 0 and j == n_cases - 1:
                ax.legend(title="pop", bbox_to_anchor=(1.02, 1), loc="upper left")
            if cfg["despine"]:
                sns.despine(ax=ax)

    fig.tight_layout()

    stem = cfg["output_stems"][objective]
    saved = []
    for fmt in cfg["output_formats"]:
        out = f"{stem}.{fmt}"
        fig.savefig(out, dpi=cfg["dpi"], bbox_inches="tight")
        saved.append(out)
    plt.close(fig)
    return fig, saved


# %%
def run_analysis(cfg=None):
    cfg = CFG if cfg is None else cfg
    solver = resolve_ilp_solver(cfg["ilp_solver"])
    print(f"Using ILP solver: {solver}")

    all_metrics = []
    for dataset_key, results_dir in RESULT_DIRS.items():
        print(f"Analyzing {dataset_key} in {results_dir} ...")
        df = analyze_results_dir(results_dir, dataset_key)
        all_metrics.append(df)
        print(f"  {len(df)} post-processed fronts")

    metrics_df = pd.concat(all_metrics, ignore_index=True)
    agg_df = aggregate_metrics(metrics_df)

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


# %%
if __name__ == "__main__":
    metrics_df, agg_df, figures = run_analysis()
