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
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os
import re
import colorsys
from pathlib import Path
from scipy.interpolate import interp1d
from concurrent.futures import ProcessPoolExecutor, as_completed
import warnings

warnings.filterwarnings('ignore', category=RuntimeWarning)

# %matplotlib inline

# %%
BENCHMARK_DIR = Path('/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark')
RESULTS_DIR = BENCHMARK_DIR / 'results_gem_148'
FIGURES_DIR = BENCHMARK_DIR / 'figures/gem_148'
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

PROBLEM_LABEL = 'ecoli-gem-148'
RUNTIME_MAX_MIN = 120  # 7200 s benchmark runtime for ecoli-gem-148

# Set seaborn style, context, and palette globally
sns.set_style("ticks")
sns.set_context("notebook", font_scale=1.0)

# Use a seaborn pastel palette (10 colors) for all plots
PALETTE = sns.color_palette("pastel", 10)
sns.set_palette(PALETTE)

# Toggle to include custom solver variants in plots
# Set to True to show both vendor and custom; False shows only vendor (default)
INCLUDE_CUSTOM = False

# Solver ordering and display names
SOLVER_ORDER = ['glpk', 'cplex', 'gurobi', 'highs', 'mosek', 'clp']
SOLVER_NAMES = {
    'glpk': 'GLPK',
    'cplex': 'CPLEX',
    'gurobi': 'Gurobi',
    'highs': 'HiGHS',
    'mosek': 'MOSEK',
    'clp': 'COIN',
}

# Distinct color for the control (modcell) case - not in the solver palette
CONTROL_COLOR = '#7F8C8D'  # slate gray

# Map each solver to a palette index
SOLVER_COLOR = {
    'glpk': PALETTE[0],      # blue-ish
    'cplex': PALETTE[1],     # green-ish
    'gurobi': PALETTE[2],    # purple-ish
    'highs': PALETTE[3],     # orange-ish
    'mosek': PALETTE[4],     # yellow-ish
    'clp': PALETTE[5],       # pink-ish
}


# %%
# Helper functions

def extract_time_series(log_file):
    """Parse 'PE: X  Generation: Y  Time: Z.Zs' lines. Optimized version."""
    series = {}
    pattern = re.compile(r'PE:\s*(\d+)\s+Generation:\s*(\d+)\s+Time:\s*([\d.]+)s')
    
    with open(log_file, 'r', buffering=8192) as f:
        for line in f:
            m = pattern.search(line)
            if m:
                pe = int(m.group(1))
                gen = int(m.group(2))
                time = float(m.group(3))
                if pe not in series:
                    series[pe] = []
                series[pe].append((time, gen))
    
    # Sort in-place for efficiency
    for pe_list in series.values():
        pe_list.sort()
    
    return series


def spg_timeseries(series):
    """Compute sec-per-generation for each PE. Vectorized for speed."""
    out = {}
    for pe, pts in series.items():
        if not pts:
            continue
        
        # Convert to arrays once
        times = np.array([p[0] for p in pts], dtype=np.float64)
        gens = np.array([p[1] for p in pts], dtype=np.int32)
        
        # Initial values
        ts = [times[0] / 2.0]
        vs = [times[0] / gens[0] if gens[0] > 0 else 0.0]
        
        # Vectorized difference computation
        if len(pts) > 1:
            dg = gens[1:] - gens[:-1]
            dt = times[1:] - times[:-1]
            valid = dg > 0
            
            if np.any(valid):
                ts.extend(((times[:-1] + times[1:]) / 2.0)[valid])
                vs.extend((dt / dg)[valid])
        
        out[pe] = (np.array(ts, dtype=np.float64), np.array(vs, dtype=np.float64))
    
    return out


def interpolate_to_grid(series, grid, x_idx=0, y_idx=1):
    """Interpolate a list of (x, y) series onto a common grid. Optimized."""
    if not series:
        return None
    
    rows = []
    for s in series:
        x, y = s[x_idx], s[y_idx]
        if len(x) >= 2:
            f = interp1d(x, y, kind='linear', bounds_error=False, 
                        fill_value=(y[0], y[-1]), assume_sorted=True)
            rows.append(f(grid))
    
    return np.vstack(rows) if rows else None


def get_solver_label(solver, variant):
    """Return display label for a solver/variant."""
    name = SOLVER_NAMES.get(solver, solver.upper())
    if variant == 'custom':
        return f"{name} (custom)"
    return name


def get_solver_color(tool, solver, variant):
    """Return color for tool/solver/variant. Control is gray; vendor uses main color; custom uses darker shade."""
    if tool == 'modcell' and solver == 'glpk':
        return CONTROL_COLOR
    base = SOLVER_COLOR.get(solver, PALETTE[-1])
    if variant == 'custom':
        rgb = np.array(base)
        h, l, s = colorsys.rgb_to_hls(*rgb)
        darker = colorsys.hls_to_rgb(h, max(0, l - 0.15), s)
        return tuple(darker)
    return base


# --- Filename parser ---
FILENAME_PAT = re.compile(
    r'^(?P<problem>wgcp|sgcp)_(?P<tool>modcell3?)_(?P<solver>\w+)_'
    r'ecoli-gem-148_(?P<popsize>\d+)_a\d+_b\d+_(?:(?P<variant>custom|vendor)_)?'
    r'r(?P<replicate>\d+)\.log$'
)


def parse_filename(path):
    """Parse filename to extract metadata. Optimized."""
    fname = path.name if isinstance(path, Path) else os.path.basename(path)
    m = FILENAME_PAT.match(fname)
    if not m:
        return None
    d = m.groupdict()
    d['popsize'] = int(d['popsize'])
    d['replicate'] = int(d['replicate'])
    d['variant'] = d['variant'] if d['variant'] else '—'
    return d


# --- Build DataFrame (Parallel processing for speed) ---

def process_log_file(log_path):
    """Process a single log file and return records."""
    meta = parse_filename(log_path)
    if meta is None:
        return []
    
    series = extract_time_series(log_path)
    file_records = []
    
    for pe, pts in series.items():
        if pts and pts[-1][1] > 0:
            file_records.append({
                'problem': meta['problem'],
                'tool': meta['tool'],
                'solver': meta['solver'],
                'popsize': meta['popsize'],
                'variant': meta['variant'],
                'replicate': meta['replicate'],
                'pe': pe,
                'spg': pts[-1][0] / pts[-1][1],
                'log_path': str(log_path)
            })
    
    return file_records


# Parallel processing of log files
log_files = list(RESULTS_DIR.glob('*.log'))
print(f"Processing {len(log_files)} log files...")

records = []
with ProcessPoolExecutor(max_workers=min(os.cpu_count() or 4, 8)) as executor:
    futures = {executor.submit(process_log_file, lf): lf for lf in log_files}
    for future in as_completed(futures):
        try:
            file_records = future.result()
            records.extend(file_records)
        except Exception as e:
            log_file = futures[future]
            print(f"Error processing {log_file}: {e}")

df = pd.DataFrame(records)
print(f"Loaded {len(df)} PE records from {df['log_path'].nunique()} log files")

# Replicate-level table: average spg across PEs/islands within each replicate
rep_df = (df.groupby(['problem', 'tool', 'solver', 'popsize', 'variant', 'replicate', 'log_path'], as_index=False)
            .agg(spg=('spg', 'mean'),
                 n_pe=('pe', 'count')))

print(f"Replicate-level records: {len(rep_df)} (PE-averaged within each replicate)")
print("\nConfiguration counts (replicates):")
print(rep_df.groupby(['problem', 'tool', 'solver', 'popsize', 'variant']).size().to_string())

# %%
# Summary statistics: mean/std across replicates (each replicate is PE-averaged)
summary = (rep_df.groupby(['problem', 'tool', 'solver', 'popsize', 'variant'], as_index=False)
             .agg(spg_mean=('spg', 'mean'),
                  spg_std=('spg', 'std'),
                  n=('spg', 'count')))

# Vectorized speedup calculation
ctrl = summary.query("problem=='wgcp' and tool=='modcell'").set_index('popsize')['spg_mean'].to_dict()
if ctrl:
    # Create mask for rows where speedup should be calculated
    mask = (summary['problem'] == 'wgcp') & (summary['tool'] != 'modcell')
    summary['speedup'] = np.nan
    summary.loc[mask, 'speedup'] = summary.loc[mask, 'popsize'].map(ctrl) / summary.loc[mask, 'spg_mean']
else:
    summary['speedup'] = np.nan

print("\n" + "=" * 80)
print("SUMMARY STATISTICS: Time per Generation (s/gen)")
print("Mean ± std across replicates (each replicate is PE-averaged)")
print("=" * 80)
for problem in ['wgcp', 'sgcp']:
    print(f"\n--- {problem.upper()} ---")
    sub = summary[summary['problem'] == problem]
    for _, row in sub.iterrows():
        label = f"{row['tool']}/{row['solver']}/{row['variant']}"
        speedup = f"  speedup={row['speedup']:.2f}x" if pd.notna(row['speedup']) else ""
        print(f"  {label:<35} {row['spg_mean']:.2f} ± {row['spg_std']:.2f} s/gen (n={int(row['n'])} replicates){speedup}")

# Save summary and replicate-level results to CSV
summary_out = summary.copy()
summary_out.insert(0, 'problem_set', PROBLEM_LABEL)
summary_csv = BENCHMARK_DIR / f'summary_{PROBLEM_LABEL}.csv'
summary_out.to_csv(summary_csv, index=False)
print(f"\nSaved summary statistics to {summary_csv}")

rep_out = rep_df.copy()
rep_out.insert(0, 'problem_set', PROBLEM_LABEL)
rep_csv = BENCHMARK_DIR / f'replicates_{PROBLEM_LABEL}.csv'
rep_out.to_csv(rep_csv, index=False)
print(f"Saved replicate-level results to {rep_csv}")


# %%
# Helper: collect configuration data for a given problem/popsize

def avg_pe_series_on_grid(pe_series, grid, x_idx=0, y_idx=1):
    """Interpolate PE series onto a grid and return the PE mean."""
    rows = []
    for s in pe_series:
        x, y = s[x_idx], s[y_idx]
        if len(x) >= 2:
            f = interp1d(x, y, kind='linear', bounds_error=False,
                         fill_value=(y[0], y[-1]), assume_sorted=True)
            rows.append(f(grid))
    if not rows:
        return None
    return np.mean(rows, axis=0)


def get_config_log_paths(df, problem, popsize, tool, solver, variant):
    """Return log paths for a configuration."""
    q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
    return q['log_path'].unique()


def get_config_data(df, problem, popsize, tool, solver, variant):
    """Return PE-averaged spg values, one per replicate."""
    q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
    if len(q) == 0:
        return np.array([])
    return q.groupby('log_path')['spg'].mean().values


def get_configs_to_plot(df, problem, popsize, include_custom=False):
    """Build list of configurations to plot. Vendor by default; custom only if include_custom=True."""
    configs = []
    # Control (wgcp only)
    if problem == 'wgcp':
        data = get_config_data(df, problem, popsize, 'modcell', 'glpk', '—')
        if len(data) > 0:
            configs.append(('modcell', 'glpk', '—', 'ModCell C'))
    # GLPK
    data = get_config_data(df, problem, popsize, 'modcell3', 'glpk', '—')
    if len(data) > 0:
        configs.append(('modcell3', 'glpk', '—', 'GLPK'))
    # Other solvers
    for solver in SOLVER_ORDER:
        if solver == 'glpk':
            continue
        vendor_data = get_config_data(df, problem, popsize, 'modcell3', solver, 'vendor')
        custom_data = get_config_data(df, problem, popsize, 'modcell3', solver, 'custom')
        if len(vendor_data) > 0:
            configs.append(('modcell3', solver, 'vendor', SOLVER_NAMES[solver]))
        if include_custom and len(custom_data) > 0:
            configs.append(('modcell3', solver, 'custom', f"{SOLVER_NAMES[solver]} (custom)"))
    return configs


# %%
# Bar plots: solver comparison

def plot_solver_comparison(df, problem, popsize, ax):
    configs = get_configs_to_plot(df, problem, popsize, include_custom=INCLUDE_CUSTOM)
    if not configs:
        ax.text(0.5, 0.5, "No data", ha='center', va='center', transform=ax.transAxes)
        return

    positions = np.arange(len(configs))
    means, stds, colors = [], [], []
    labels = []
    for tool, solver, variant, label in configs:
        data = get_config_data(df, problem, popsize, tool, solver, variant)
        means.append(data.mean())
        stds.append(data.std())
        colors.append(get_solver_color(tool, solver, variant))
        labels.append(label)

    ax.bar(positions, means, yerr=stds, capsize=5, color=colors, alpha=0.8,
           edgecolor='black', linewidth=1.2)
    ax.set_ylabel('Time/generation (s)', fontweight='bold')
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=90, ha='center')
    ax.set_ylim(0, max(m + s for m, s in zip(means, stds)) * 1.05)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


# Generate bar plots (2x2 grid)
print("Generating solver comparison bar plots...")
fig, axes = plt.subplots(2, 2, figsize=(6, 6), facecolor='white')
problems = ['wgcp', 'sgcp']
popsizes = [250, 500]

for row_idx, problem in enumerate(problems):
    for col_idx, popsize in enumerate(popsizes):
        ax = axes[row_idx, col_idx]
        ax.set_facecolor('white')
        plot_solver_comparison(df, problem, popsize, ax)
        ax.set_title(f'{problem.upper()}, pop={popsize}', fontweight='bold')

plt.tight_layout()
out_path = FIGURES_DIR / 'all_solver_comparison.png'
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path}")
plt.close()


# %%
# Time-series helpers

T_GRID_S = np.linspace(60, RUNTIME_MAX_MIN * 60, 200)
T_MIN_AX = T_GRID_S / 60.0
TIME_TICKS = range(0, RUNTIME_MAX_MIN + 1, 20)


def replicate_mean_spg_over_time(log_path):
    """Average spg-over-time across PEs within one replicate."""
    try:
        pe_series = [(ts, vs) for ts, vs in spg_timeseries(extract_time_series(log_path)).values()]
        return avg_pe_series_on_grid(pe_series, T_GRID_S)
    except Exception as e:
        print(f"Warning: Error processing {log_path}: {e}")
        return None


def aggregate_time_series(problem, popsize, tool, solver, variant):
    """Aggregate spg time series: PE mean within replicate, then mean/std across replicates."""
    log_paths = get_config_log_paths(df, problem, popsize, tool, solver, variant)
    if len(log_paths) == 0:
        return None, None

    rows = []
    for log_path in log_paths:
        rep_mean = replicate_mean_spg_over_time(log_path)
        if rep_mean is not None:
            rows.append(rep_mean)

    if not rows:
        return None, None

    mat = np.vstack(rows)
    return mat.mean(axis=0), mat.std(axis=0)


def make_timeseries_figure():
    fig, axes = plt.subplots(2, 2, figsize=(6, 5), facecolor='white')
    problems = ['wgcp', 'sgcp']
    popsizes = [250, 500]
    
    for row_idx, problem in enumerate(problems):
        for col_idx, popsize in enumerate(popsizes):
            ax = axes[row_idx, col_idx]
            ax.set_facecolor('white')
            plotted = []
            for tool, solver, variant, label in get_configs_to_plot(df, problem, popsize, include_custom=INCLUDE_CUSTOM):
                mean_vals, std_vals = aggregate_time_series(problem, popsize, tool, solver, variant)
                if mean_vals is not None:
                    color = get_solver_color(tool, solver, variant)
                    linestyle = '--' if variant == 'custom' else '-'
                    ax.plot(T_MIN_AX, mean_vals, color=color, linewidth=1.5, label=label, linestyle=linestyle)
                    ax.fill_between(T_MIN_AX, mean_vals - std_vals, mean_vals + std_vals,
                                    color=color, alpha=0.2)
                    plotted.append((tool, solver, variant))

            ax.set_xlabel('Time (min)', fontweight='bold')
            ax.set_ylabel('Time/generation (s)', fontweight='bold')
            ax.set_title(f'{problem.upper()}, pop={popsize}', fontweight='bold')
            ax.set_xlim(0, RUNTIME_MAX_MIN)
            ax.set_ylim(bottom=0)
            ax.set_xticks(TIME_TICKS)
            if ax.get_subplotspec().rowspan.start == 1 and ax.get_subplotspec().colspan.start == 1:
                ax.legend(fontsize=8, frameon=False, loc='upper left')
            ax.grid(False)
            sns.despine(ax=ax, top=True, right=True)
    plt.tight_layout()
    return fig


print("Generating time-series plots...")
fig = make_timeseries_figure()
out_path = FIGURES_DIR / 'all_spg_over_time.png'
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path}")
plt.close()


# %%
# Generation-based plots

def replicate_mean_gen_vs_time(log_path, time_grid):
    """Average generation-vs-time across PEs within one replicate."""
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


def plot_gen_vs_time(df, problem, popsize, ax):
    configs = get_configs_to_plot(df, problem, popsize, include_custom=INCLUDE_CUSTOM)
    time_common = np.linspace(0, RUNTIME_MAX_MIN, 200)

    for tool, solver, variant, label in configs:
        log_paths = get_config_log_paths(df, problem, popsize, tool, solver, variant)
        rows = []
        for log_path in log_paths:
            rep_mean = replicate_mean_gen_vs_time(log_path, time_common)
            if rep_mean is not None:
                rows.append(rep_mean)

        if not rows:
            continue

        mat = np.vstack(rows)
        mean_gen = mat.mean(axis=0)
        std_gen = mat.std(axis=0)
        color = get_solver_color(tool, solver, variant)
        linestyle = '--' if variant == 'custom' else '-'
        ax.plot(time_common, mean_gen, color=color, linewidth=2, label=label, linestyle=linestyle)
        ax.fill_between(time_common, mean_gen - std_gen, mean_gen + std_gen, color=color, alpha=0.2)

    ax.set_xlabel('Time (min)', fontweight='bold')
    ax.set_ylabel('Total Generations', fontweight='bold')
    ax.set_title(f'{problem.upper()}, pop={popsize}', fontweight='bold')
    ax.set_xlim(0, RUNTIME_MAX_MIN)
    ax.set_ylim(bottom=0)
    ax.set_xticks(TIME_TICKS)
    if ax.get_subplotspec().rowspan.start == 0 and ax.get_subplotspec().colspan.start == 1:
        ax.legend(fontsize=8, frameon=False, loc='upper left')
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


print("Generating total generation vs time plots...")
fig, axes = plt.subplots(2, 2, figsize=(6, 6), facecolor='white')
problems = ['wgcp', 'sgcp']
popsizes = [250, 500]

for row_idx, problem in enumerate(problems):
    for col_idx, popsize in enumerate(popsizes):
        ax = axes[row_idx, col_idx]
        ax.set_facecolor('white')
        plot_gen_vs_time(df, problem, popsize, ax)

# fig.suptitle(f'Total Generation Completed vs Time ({PROBLEM_LABEL})', fontsize=16, fontweight='bold')
plt.tight_layout(rect=[0, 0, 1, 0.96])
out_path = FIGURES_DIR / 'all_gen_vs_time.png'
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path}")
plt.close()

# %%
# Grouped bar plots: population size comparison

def plot_popsize_comparison(df, problem, ax, log_scale=False):
    popsizes = [250, 500]
    configs = get_configs_to_plot(df, problem, 250, include_custom=INCLUDE_CUSTOM)
    if not configs:
        ax.text(0.5, 0.5, "No data", ha='center', va='center', transform=ax.transAxes)
        return

    n_configs = len(configs)
    positions = np.arange(n_configs)
    width = 0.35

    pop_colors = {250: PALETTE[1], 500: PALETTE[2]}

    for i, popsize in enumerate(popsizes):
        means = []
        stds = []
        for tool, solver, variant, label in configs:
            data = get_config_data(df, problem, popsize, tool, solver, variant)
            if len(data) > 0:
                means.append(data.mean())
                stds.append(data.std())
            else:
                means.append(0)
                stds.append(0)

        offset = -width/2 if i == 0 else width/2
        ax.bar(positions + offset, means, width, yerr=stds, capsize=5,
               color=pop_colors[popsize], label=f'{popsize}',
               edgecolor='black', linewidth=1.2, alpha=0.8)

    labels = [label for _, _, _, label in configs]
    ax.set_ylabel('Time/generation (s)', fontweight='bold')
    if log_scale:
        ax.set_yscale('log')
    ax.set_xticks(positions)
    # ax.set_ylim(1,)
    ax.set_xticklabels(labels, rotation=90, ha='center')
    ax.set_title(f'{problem.upper()}', fontweight='bold')
    ax.legend(title='Population')
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

print("Generating population comparison grouped bar plots...")
fig, axes = plt.subplots(1, 2, figsize=(8, 5), facecolor='white')
problems = ['wgcp', 'sgcp']

for col_idx, problem in enumerate(problems):
    ax = axes[col_idx]
    ax.set_facecolor('white')
    plot_popsize_comparison(df, problem, ax, log_scale=False)

plt.tight_layout()
out_path_pop = FIGURES_DIR / 'popsize_comparison.png'
plt.savefig(out_path_pop, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path_pop}")
# plt.close()

print(f"\nAll plots saved under: {FIGURES_DIR}")
print(f"\nExecution complete. Total figures generated: {len(list(FIGURES_DIR.glob('*.png')))}")
