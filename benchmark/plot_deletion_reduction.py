"""Deletions per design before and after the deletion minimizer.

GLPK, wGCP, ModCell3, ecoli-gem-148 (148 modules, alpha 6, beta 2),
population size 250 and 500. Each replicate CSV is the non-dominated
unique front from pop2csv. The matching ``*_post.csv`` is that front
after deletion minimization.

The box plot pools designs from replicates r1–r3. Whiskers follow the
matplotlib rule: the last observation within 1.5 IQR of the quartiles.
Quartiles use linear interpolation.

Pareto front size is the number of designs in each CSV. The bar plot
shows the mean of that count across r1–r3. Error bars are the sample
standard deviation (ddof=1).

No random numbers are used.
"""

from __future__ import annotations

import math
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.offsetbox import HPacker

ROOT = Path(__file__).resolve().parents[1]
FIGURE_DIR = ROOT / "benchmark" / "figures"
OUT_STEM = "deletion_reduction_wgcp_glpk_modcell3"
FRONT_STEM = "pareto_front_size_wgcp_glpk_modcell3"
POP_SIZES = (250, 500)
STAGES = ("without", "with")
STAGE_LABELS = {
    "without": "Without\npost-processing",
    "with": "With deletion\nminimizer",
}
CASES = (
    {
        "case": "ecoli-gem-148",
        "n_modules": 148,
        "label": "148 modules",
        "results_dir": ROOT / "benchmark" / "results_gem_148",
        "file_stem": "wgcp_modcell3_glpk_ecoli-gem-148_{pop}_a6_b2",
        "alpha": 6,
        "beta": 2,
    },
)
FIGURE_SIZE = (4, 5)
BAR_EDGECOLOR = "black"
BAR_LINEWIDTH = 1.2
BAR_ALPHA = 0.8
GROUP_KEYS = ["case", "n_modules", "population_size", "alpha", "beta"]


def count_deletions(value: object) -> int:
    """Count comma-separated reaction ids. Blank values count as zero."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return 0
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return 0
    return sum(1 for part in text.split(",") if part.strip())


def replicate_pairs(case: dict, population_size: int) -> list[tuple[str, Path, Path]]:
    """Return (replicate, raw csv, post csv) for one case and population size."""
    stem = case["file_stem"].format(pop=population_size)
    results_dir = case["results_dir"]
    raw_paths = [
        path
        for path in sorted(results_dir.glob(f"{stem}_r*.csv"))
        if not path.stem.endswith("_post")
    ]
    if len(raw_paths) != 3:
        raise FileNotFoundError(
            f"Expected 3 replicates for {stem} in {results_dir}, found {len(raw_paths)}"
        )
    pairs: list[tuple[str, Path, Path]] = []
    for raw_path in raw_paths:
        post_path = raw_path.with_name(raw_path.stem + "_post.csv")
        if not post_path.is_file():
            raise FileNotFoundError(f"Missing post-processed CSV: {post_path}")
        pairs.append((raw_path.stem.rsplit("_", 1)[-1], raw_path, post_path))
    return pairs


def load_design_counts(
    case: dict, population_size: int, replicate: str, path: Path, stage: str,
) -> pd.DataFrame:
    """One row per design with the run identifiers and deletion count."""
    table = pd.read_csv(path, usecols=["Solution index", "Deletion_id"])
    if table.empty:
        raise ValueError(f"No designs in {path}")
    return pd.DataFrame(
        {
            "case": case["case"],
            "n_modules": case["n_modules"],
            "population_size": population_size,
            "alpha": case["alpha"],
            "beta": case["beta"],
            "replicate": replicate,
            "stage": stage,
            "solution_index": table["Solution index"].astype(int),
            "n_deletions": table["Deletion_id"].map(count_deletions).astype(int),
        }
    )


def box_stats(counts: pd.Series) -> dict[str, float]:
    """Quartiles and 1.5-IQR whiskers for one box."""
    if counts.empty:
        raise ValueError("Cannot summarize an empty deletion count")
    q1 = float(counts.quantile(0.25))
    median = float(counts.quantile(0.50))
    q3 = float(counts.quantile(0.75))
    iqr = q3 - q1
    low_fence = q1 - 1.5 * iqr
    high_fence = q3 + 1.5 * iqr
    inside = counts[(counts >= low_fence) & (counts <= high_fence)]
    n_outside = int(((counts < low_fence) | (counts > high_fence)).sum())
    return {
        "n_designs": float(counts.size),
        "q1": q1,
        "median": median,
        "q3": q3,
        "whisker_low": float(inside.min()),
        "whisker_high": float(inside.max()),
        "n_outside_whiskers": float(n_outside),
    }


def summarize_boxes(designs: pd.DataFrame) -> pd.DataFrame:
    """One row per population size and stage. Designs are pooled across seeds."""
    rows: list[dict[str, object]] = []
    keys = GROUP_KEYS + ["stage"]
    for key, group in designs.groupby(keys, sort=False):
        row: dict[str, object] = dict(zip(keys, key))
        row.update(box_stats(group["n_deletions"]))
        rows.append(row)
    summary = pd.DataFrame(rows)
    stage_order = {stage: index for index, stage in enumerate(STAGES)}
    summary["_stage"] = summary["stage"].map(stage_order)
    summary = summary.sort_values(["population_size", "_stage"]).drop(columns="_stage")
    return summary.reset_index(drop=True)


def plot_boxes(designs: pd.DataFrame, out_path: Path) -> None:
    """Box plot of deletions per design. Population size is the series."""
    colors = population_colors()
    fig, ax = plt.subplots(figsize=FIGURE_SIZE, facecolor="white", layout="constrained")
    ax.set_facecolor("white")
    sns.boxplot(
        data=designs,
        x="stage",
        y="n_deletions",
        hue="population_size",
        order=list(STAGES),
        hue_order=list(POP_SIZES),
        palette=colors,
        saturation=1,
        width=0.6,
        gap=0.15,
        linewidth=1.2,
        linecolor="black",
        fliersize=3,
        medianprops={"color": "black", "linewidth": 1.2},
        ax=ax,
    )
    ax.set_xticks(range(len(STAGES)))
    ax.set_xticklabels([STAGE_LABELS[stage] for stage in STAGES])
    ax.tick_params(axis="x", pad=4)
    ax.set_xlabel("")
    ax.set_ylabel("Deletions per design")
    ax.set_yticks(range(0, 8))
    ax.set_ylim(0, 7)
    legend = ax.legend(
        title="Population",
        frameon=True,
        loc="upper center",
        ncol=2,
        framealpha=1,
        borderpad=0.25,
        handlelength=1.2,
        columnspacing=0.8,
    )
    legend.get_title().set_fontweight("regular")
    legend.get_frame().set_edgecolor("black")
    legend.get_frame().set_linewidth(0.8)
    # Title and entries share one row so the legend stays above the boxes.
    packed = HPacker(
        pad=legend.borderpad * legend._fontsize,
        sep=0.8 * legend._fontsize,
        align="center",
        children=[legend._legend_title_box, legend._legend_handle_box],
    )
    packed.set_figure(legend.figure)
    packed.set_offset(legend._findoffset)
    legend._legend_box = packed
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)
    fig.set_size_inches(FIGURE_SIZE)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def log_run() -> None:
    """Print parameters and package versions used for this result."""
    print(f"python={platform.python_version()}")
    print(f"pandas={pd.__version__}")
    print(f"matplotlib={matplotlib.__version__}")
    print(f"seaborn={sns.__version__}")
    print("solver=glpk objective=wgcp tool=modcell3 case=ecoli-gem-148")
    print("box=designs pooled across r1-r3; whiskers=1.5 IQR")
    print("front size=designs per CSV; bar=mean across replicates; error=sample sd")
    print("font=Arial seaborn_context=notebook font_scale=1 figure_inches=4x5")


def front_size_table(designs: pd.DataFrame) -> pd.DataFrame:
    """Per-replicate front sizes, plus a mean row with the sample standard deviation."""
    counts = (
        designs.groupby(GROUP_KEYS + ["replicate", "stage"], sort=False)
        .size()
        .rename("n_designs")
        .reset_index()
    )
    mean_rows: list[dict[str, object]] = []
    for key, group in counts.groupby(GROUP_KEYS + ["stage"], sort=False):
        values = group["n_designs"].astype(float)
        row: dict[str, object] = dict(zip(GROUP_KEYS + ["stage"], key))
        row["replicate"] = "mean"
        row["n_designs"] = float(values.mean())
        row["std_n"] = float(values.std(ddof=1))
        mean_rows.append(row)
    table = pd.concat([counts, pd.DataFrame(mean_rows)], ignore_index=True)
    stage_order = {stage: index for index, stage in enumerate(STAGES)}
    table["_stage"] = table["stage"].map(stage_order)
    table["_replicate"] = table["replicate"].map(lambda name: 9 if name == "mean" else int(str(name)[1:]))
    table = table.sort_values(["population_size", "_stage", "_replicate"])
    return table.drop(columns=["_stage", "_replicate"]).reset_index(drop=True)


def population_colors() -> dict[int, tuple]:
    """Pastel colors shared by the box plot and the front-size bars."""
    palette = sns.color_palette("pastel", 4)
    return {250: palette[0], 500: palette[3]}


def plot_front_sizes(table: pd.DataFrame, out_path: Path) -> None:
    """Bars of mean Pareto front size. Population size is the series."""
    colors = population_colors()
    means_only = table.loc[table["replicate"] == "mean"]
    fig, ax = plt.subplots(figsize=FIGURE_SIZE, facecolor="white", layout="constrained")
    ax.set_facecolor("white")
    positions = np.arange(len(STAGES))
    width = 0.36
    bar_top = 0.0
    for index, population_size in enumerate(POP_SIZES):
        means: list[float] = []
        stds: list[float] = []
        for stage in STAGES:
            match = means_only.loc[
                (means_only["population_size"] == population_size)
                & (means_only["stage"] == stage)
            ]
            if len(match) != 1:
                raise ValueError(f"Expected one mean row for pop {population_size} {stage}")
            means.append(float(match.iloc[0]["n_designs"]))
            stds.append(float(match.iloc[0]["std_n"]))
        offset = (index - 0.5) * width
        ax.bar(
            positions + offset,
            means,
            width,
            yerr=stds,
            capsize=4,
            label=str(population_size),
            color=colors[population_size],
            edgecolor=BAR_EDGECOLOR,
            linewidth=BAR_LINEWIDTH,
            alpha=BAR_ALPHA,
            error_kw={"elinewidth": 1.2, "capthick": 1.2},
        )
        bar_top = max(bar_top, max(mean + std for mean, std in zip(means, stds)))
    ax.set_xticks(positions)
    ax.set_xticklabels([STAGE_LABELS[stage] for stage in STAGES])
    ax.tick_params(axis="x", pad=4)
    ax.set_ylabel("Pareto front size")
    ax.set_ylim(0, bar_top * 1.28)
    legend = ax.legend(title="Population", frameon=False, loc="upper right")
    legend.get_title().set_fontweight("regular")
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)
    fig.set_size_inches(FIGURE_SIZE)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def load_all_designs() -> pd.DataFrame:
    """Deletion counts for every case, population size, replicate, and stage."""
    frames: list[pd.DataFrame] = []
    for case in CASES:
        for population_size in POP_SIZES:
            print(
                f"case={case['case']} pop={population_size} "
                f"alpha={case['alpha']} beta={case['beta']}"
            )
            for replicate, raw_path, post_path in replicate_pairs(case, population_size):
                print(f"  {replicate} without={raw_path.name} with={post_path.name}")
                frames.append(
                    load_design_counts(case, population_size, replicate, raw_path, "without")
                )
                frames.append(
                    load_design_counts(case, population_size, replicate, post_path, "with")
                )
    return pd.concat(frames, ignore_index=True)


def main() -> None:
    sns.set_style("ticks", {"font.family": "Arial"})
    sns.set_context("notebook", font_scale=1)
    matplotlib.rcParams["font.family"] = "Arial"
    log_run()
    designs = load_all_designs()
    summary = summarize_boxes(designs)
    fronts = front_size_table(designs)

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    designs_path = FIGURE_DIR / f"{OUT_STEM}_designs.csv"
    summary_path = FIGURE_DIR / f"{OUT_STEM}.csv"
    figure_path = FIGURE_DIR / f"{OUT_STEM}.png"
    front_path = FIGURE_DIR / f"{FRONT_STEM}.csv"
    front_figure_path = FIGURE_DIR / f"{FRONT_STEM}.png"
    designs.to_csv(designs_path, index=False)
    summary.to_csv(summary_path, index=False)
    fronts.to_csv(front_path, index=False)
    plot_boxes(designs, figure_path)
    plot_front_sizes(fronts, front_figure_path)

    for _, row in summary.iterrows():
        print(
            f"pop={int(row['population_size'])} {row['stage']} "
            f"n={int(row['n_designs'])} median={row['median']:.2f} "
            f"q1={row['q1']:.2f} q3={row['q3']:.2f}"
        )
    for _, row in fronts.loc[fronts["replicate"] == "mean"].iterrows():
        print(
            f"front pop={int(row['population_size'])} {row['stage']} "
            f"mean={row['n_designs']:.1f} std={row['std_n']:.1f}"
        )
    print(f"wrote {summary_path}")
    print(f"wrote {designs_path}")
    print(f"wrote {figure_path}")
    print(f"wrote {front_path}")
    print(f"wrote {front_figure_path}")


if __name__ == "__main__":
    main()
