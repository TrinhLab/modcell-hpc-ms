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
import glob
import re
from scipy import stats
from scipy.interpolate import interp1d

# %matplotlib inline

# %%
RESULTS_DIR = '/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark/results_gem'
FIGURES_DIR = '/lustre/isaac24/proj/UTK0336/Modcell/modcell-hpc3/benchmark/figures/gem'
os.makedirs(FIGURES_DIR, exist_ok=True)


def extract_time_series(log_file):
    """Parse 'PE: X  Generation: Y  Time: Z.Zs' lines."""
    series = {}
    pattern = re.compile(r'PE:\s*(\d+)\s+Generation:\s*(\d+)\s+Time:\s*([\d.]+)s')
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


def spg_timeseries(series):
    """
    For each PE return a list of (mid_time, sec_per_gen) points,
    where sec_per_gen = delta_t / delta_gen between consecutive checkpoints.
    The first checkpoint uses (t, gen) directly from t=0.
    """
    out = {}
    for pe, pts in series.items():
        times = [p[0] for p in pts]
        gens = [p[1] for p in pts]
        ts, vs = [], []
        # first interval: 0 -> first checkpoint
        ts.append(times[0] / 2.0)
        vs.append(times[0] / gens[0])
        # subsequent intervals
        for i in range(1, len(pts)):
            dt = times[i] - times[i-1]
            dg = gens[i] - gens[i-1]
            if dg > 0:
                ts.append((times[i-1] + times[i]) / 2.0)
                vs.append(dt / dg)
        out[pe] = (np.array(ts), np.array(vs))
    return out


def interpolate_spg_to_grid(spg_dict, t_grid):
    """
    Interpolate each PE's (time, spg) onto t_grid.
    Hold the first value before the first point, last value after the last.
    """
    rows = []
    for ts, vs in spg_dict.values():
        if len(ts) < 2:
            continue
        f = interp1d(ts, vs, kind='linear',
                     bounds_error=False,
                     fill_value=(vs[0], vs[-1]))
        rows.append(f(t_grid))
    return np.array(rows)   # (n_PE, len(t_grid))


def sig_stars(p):
    if p < 0.001:
        return '***'
    if p < 0.01:
        return '**'
    if p < 0.05:
        return '*'
    return 'ns'


def bracket(ax, x0, x1, y, text, dy=1.5):
    ax.plot([x0, x0, x1, x1], [y, y + dy, y + dy, y], 'k-', lw=1.2)
    ax.text((x0 + x1) / 2, y + dy + 0.4, text,
            ha='center', va='bottom', fontsize=10, fontweight='bold')


# --- Filename parser ---
# Pattern A (modcell control): wgcp_modcell_glpk_ecoli-gem_250_a4_b1_r1.log
# Pattern B (modcell3 glpk):   wgcp_modcell3_glpk_ecoli-gem_250_a4_b1_r1.log
# Pattern C (modcell3 other):  wgcp_modcell3_gurobi_ecoli-gem_250_a4_b1_custom_r1.log
FILENAME_PAT = re.compile(
    r'^(?P<problem>wgcp|sgcp)_(?P<tool>modcell3?)_(?P<solver>\w+)_'
    r'ecoli-gem_(?P<popsize>\d+)_a4_b1_(?:(?P<variant>custom|vendor)_)?'
    r'r(?P<replicate>\d+)\.log$'
)


def parse_filename(path):
    """Extract metadata from filename. Returns dict or None if doesn't match."""
    fname = os.path.basename(path)
    m = FILENAME_PAT.match(fname)
    if not m:
        return None
    d = m.groupdict()
    d['popsize'] = int(d['popsize'])
    d['replicate'] = int(d['replicate'])
    d['variant'] = d['variant']  # None for GLPK and control
    return d


# --- Build DataFrame ---
records = []
for log_path in glob.glob(f'{RESULTS_DIR}/*.log'):
    meta = parse_filename(log_path)
    if meta is None:
        continue
    series = extract_time_series(log_path)
    for pe, pts in series.items():
        if pts and pts[-1][1] > 0:
            spg = pts[-1][0] / pts[-1][1]  # last_time / last_gen
            records.append({
                'problem': meta['problem'],
                'tool': meta['tool'],
                'solver': meta['solver'],
                'popsize': meta['popsize'],
                'variant': meta['variant'] if meta['variant'] else '—',
                'replicate': meta['replicate'],
                'pe': pe,
                'spg': spg,
                'log_path': log_path
            })

df = pd.DataFrame(records)
print(f"Loaded {len(df)} PE records from {df['log_path'].nunique()} log files")
print("\nConfiguration counts:")
print(df.groupby(['problem', 'tool', 'solver', 'popsize', 'variant']).size().to_string())

# %%
# Cell 2: Summary statistics table with speedup vs control

# Group by configuration
summary = (df.groupby(['problem', 'tool', 'solver', 'popsize', 'variant'])['spg']
             .agg(['mean', 'std', 'count'])
             .rename(columns={'mean': 'spg_mean', 'std': 'spg_std', 'count': 'n'})
             .reset_index())

# Calculate speedup vs modcell control (wgcp only has control)
ctrl_250 = summary.query("problem=='wgcp' and tool=='modcell' and popsize==250")['spg_mean'].values
ctrl_500 = summary.query("problem=='wgcp' and tool=='modcell' and popsize==500")['spg_mean'].values

if len(ctrl_250) > 0 and len(ctrl_500) > 0:
    ctrl_250_val = ctrl_250[0]
    ctrl_500_val = ctrl_500[0]
    summary['speedup'] = summary.apply(
        lambda r: (ctrl_250_val if r['popsize'] == 250 else ctrl_500_val) / r['spg_mean']
        if r['problem'] == 'wgcp' else np.nan, axis=1)
else:
    summary['speedup'] = np.nan

print("\n" + "=" * 80)
print("SUMMARY STATISTICS: Time per Generation (s/gen)")
print("=" * 80)
for problem in ['wgcp', 'sgcp']:
    print(f"\n--- {problem.upper()} ---")
    sub = summary[summary['problem'] == problem].copy()
    sub['display'] = sub.apply(
        lambda r: f"{r['tool']}/{r['solver']}/{r['variant']}", axis=1)
    for _, row in sub.iterrows():
        speedup_str = f"  speedup={row['speedup']:.2f}x" if not pd.isna(row['speedup']) else ""
        print(f"  {row['display']:<35} {row['spg_mean']:.2f} ± {row['spg_std']:.2f} s/gen (n={row['n']}){speedup_str}")

# %%
# Cell 3: Bar plot - wgcp pop=250 with modcell control


def get_group_data(df, problem, popsize, tool, solver, variant):
    """Get spg array for a specific configuration."""
    q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
    return q['spg'].values


def plot_solver_comparison(df, problem, popsize, ax, title_suffix=""):
    """Plot solver comparison bars on given axis."""
    # Define bar groups
    groups = []
    colors = []

    if problem == 'wgcp':
        # Control: modcell/GLPK/—
        control_data = get_group_data(df, problem, popsize, 'modcell', 'glpk', '—')
        if len(control_data) > 0:
            groups.append(('ModCell\n(control)', control_data, '#A8D5E5'))  # pastel blue

    # modcell3/GLPK/—
    glpk_data = get_group_data(df, problem, popsize, 'modcell3', 'glpk', '—')
    if len(glpk_data) > 0:
        groups.append(('GLPK', glpk_data, '#FFB3BA'))  # pastel pink

    # Other solvers: custom and vendor variants
    # Note: SCIP is optional - only included if data exists
    solver_list = ['cplex', 'gurobi', 'highs', 'mosek']
    solver_colors = ['#B5EAD7', '#C3B1E1', '#FFDAC1', '#FFF4BD']  # pastel green, purple, peach, yellow

    for solver, color in zip(solver_list, solver_colors):
        for variant in ['custom', 'vendor']:
            data = get_group_data(df, problem, popsize, 'modcell3', solver, variant)
            if len(data) > 0:
                label = f"{solver.upper()}\n({variant})"
                groups.append((label, data, color))

    if len(groups) == 0:
        ax.text(0.5, 0.5, "No data", ha='center', va='center', transform=ax.transAxes)
        return None, None

    positions = list(range(len(groups)))
    means = [g[1].mean() for g in groups]
    stds = [g[1].std() for g in groups]
    labels = [g[0] for g in groups]
    bar_colors = [g[2] for g in groups]

    bars = ax.bar(positions, means, yerr=stds, capsize=5,
                  color=bar_colors, alpha=0.7, edgecolor='black', linewidth=1.2)

    # Control reference for significance (first group if wgcp)
    control_vals = groups[0][1] if (problem == 'wgcp' and len(groups) > 0) else None

    y_top = max(m + s for m, s in zip(means, stds))

    ax.set_ylabel('Time per generation (s)', fontsize=11, fontweight='bold')
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=9, rotation=45, ha='right')
    ax.set_ylim(0, y_top * 1.05)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)

    return means, groups


# Create figure for wgcp 250
sns.set_style("ticks")
sns.set_context("notebook", font_scale=1.0)

fig, ax = plt.subplots(figsize=(7, 5), facecolor='white')
ax.set_facecolor('white')

means, groups = plot_solver_comparison(df, 'wgcp', 250, ax)
ax.set_title('Solver Comparison: wgcp, pop=250 (ecoli-gem)', fontsize=12, fontweight='bold', pad=10)

plt.tight_layout()
plt.savefig(f'{FIGURES_DIR}/wgcp_250_solver_comparison.png', dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {FIGURES_DIR}/wgcp_250_solver_comparison.png")

# %%
# Cell 4: Bar plot - wgcp pop=500 with modcell control

fig, ax = plt.subplots(figsize=(7, 5), facecolor='white')
ax.set_facecolor('white')

means, groups = plot_solver_comparison(df, 'wgcp', 500, ax)
ax.set_title('Solver Comparison: wgcp, pop=500 (ecoli-gem)', fontsize=12, fontweight='bold', pad=10)

plt.tight_layout()
plt.savefig(f'{FIGURES_DIR}/wgcp_500_solver_comparison.png', dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {FIGURES_DIR}/wgcp_500_solver_comparison.png")

# %%
# Cell 5: Bar plot - sgcp (no control, both pop sizes side-by-side)

fig, axes = plt.subplots(1, 2, figsize=(14, 5), facecolor='white')

for idx, popsize in enumerate([250, 500]):
    ax = axes[idx]
    ax.set_facecolor('white')
    means, groups = plot_solver_comparison(df, 'sgcp', popsize, ax)
    ax.set_title(f'sgcp, pop={popsize} (ecoli-gem)', fontsize=12, fontweight='bold', pad=10)

plt.tight_layout()
plt.savefig(f'{FIGURES_DIR}/sgcp_solver_comparison.png', dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {FIGURES_DIR}/sgcp_solver_comparison.png")

# %%
# Cell 6: Time-series line plots - spg over time


def aggregate_time_series(df, problem, popsize, tool, solver, variant, t_grid):
    """Aggregate spg time series across all replicates and PEs for a configuration."""
    q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
    if len(q) == 0:
        return None, None

    all_rows = []
    for log_path in q['log_path'].unique():
        series = extract_time_series(log_path)
        spg_dict = spg_timeseries(series)
        if spg_dict:
            mat = interpolate_spg_to_grid(spg_dict, t_grid)
            if mat.size > 0:
                all_rows.append(mat)

    if len(all_rows) == 0:
        return None, None

    stacked = np.vstack(all_rows)  # (n_total_PEs, len(t_grid))
    return stacked.mean(axis=0), stacked.std(axis=0)


# Time grid: 0 to 30 minutes (1800 seconds) for ecoli-gem (shorter runtime)
t_grid_s = np.linspace(60, 1800, 200)
t_min_ax = t_grid_s / 60.0

# Define configurations to plot per problem/popsize - pastel color palette
config_colors = {
    ('modcell', 'glpk', '—'): '#A8D5E5',      # pastel blue
    ('modcell3', 'glpk', '—'): '#FFB3BA',     # pastel pink
    ('modcell3', 'cplex', 'custom'): '#B5EAD7',   # pastel mint green
    ('modcell3', 'cplex', 'vendor'): '#98D9C2',   # slightly darker mint
    ('modcell3', 'gurobi', 'custom'): '#C3B1E1',  # pastel lavender
    ('modcell3', 'gurobi', 'vendor'): '#B8A9D9',  # slightly darker lavender
    ('modcell3', 'highs', 'custom'): '#FFDAC1',   # pastel peach
    ('modcell3', 'highs', 'vendor'): '#F5C6AA',  # slightly darker peach
    ('modcell3', 'mosek', 'custom'): '#FFF4BD',   # pastel yellow
    ('modcell3', 'mosek', 'vendor'): '#F9E79F',   # slightly darker yellow
    # SCIP (optional - only plotted if data exists)
    ('modcell3', 'scip', 'custom'): '#F8B195',   # pastel coral
    ('modcell3', 'scip', 'vendor'): '#F67280',   # slightly darker coral
}


def make_timeseries_figure(problem):
    """Create 2-panel figure (pop=250, pop=500) for a problem type."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), facecolor='white')

    for idx, popsize in enumerate([250, 500]):
        ax = axes[idx]
        ax.set_facecolor('white')

        plotted = []
        for (tool, solver, variant), color in config_colors.items():
            mean_vals, std_vals = aggregate_time_series(
                df, problem, popsize, tool, solver, variant, t_grid_s)
            if mean_vals is not None:
                label = f"{tool}/{solver}/{variant}" if variant != '—' else f"{tool}/{solver}"
                ax.plot(t_min_ax, mean_vals, color=color, linewidth=1.5, label=label)
                ax.fill_between(t_min_ax, mean_vals - std_vals, mean_vals + std_vals,
                                color=color, alpha=0.15)
                plotted.append(label)

        ax.set_xlabel('Time (min)', fontsize=11, fontweight='bold')
        ax.set_ylabel('Time per generation (s/gen)', fontsize=11, fontweight='bold')
        ax.set_title(f'{problem.upper()}, pop={popsize} (ecoli-gem)', fontsize=12, fontweight='bold')
        ax.set_xlim(0, 30)
        ax.set_ylim(bottom=0)
        ax.set_xticks(range(0, 31, 5))
        ax.legend(fontsize=8, frameon=False, loc='upper right')
        ax.grid(False)
        sns.despine(ax=ax, top=True, right=True)

    plt.tight_layout()
    return fig


# Generate wgcp figure
fig_wgcp = make_timeseries_figure('wgcp')
plt.savefig(f'{FIGURES_DIR}/spg_over_time_wgcp.png', dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {FIGURES_DIR}/spg_over_time_wgcp.png")

# Generate sgcp figure
fig_sgcp = make_timeseries_figure('sgcp')
plt.savefig(f'{FIGURES_DIR}/spg_over_time_sgcp.png', dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {FIGURES_DIR}/spg_over_time_sgcp.png")

# %%
# Cell 7: WGCP individual time-series plots for each configuration


def plot_individual_timeseries(df, problem, popsize, tool, solver, variant, color, ax):
    """Plot time-series for a single configuration on given axis - line plot with shaded std."""
    q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
    if len(q) == 0:
        ax.text(0.5, 0.5, "No data", ha='center', va='center', transform=ax.transAxes)
        return False

    all_series = []
    for log_path in q['log_path'].unique():
        series = extract_time_series(log_path)
        spg_dict = spg_timeseries(series)
        for pe, (ts, vs) in spg_dict.items():
            if len(ts) > 0 and len(vs) > 0:
                all_series.append((ts / 60.0, vs))  # convert to minutes

    if len(all_series) == 0:
        ax.text(0.5, 0.5, "No time data", ha='center', va='center', transform=ax.transAxes)
        return False

    # Create common time grid
    t_max = max(ts[-1] for ts, _ in all_series if len(ts) > 0)
    t_common = np.linspace(0, t_max, 200)

    # Interpolate all series onto common grid
    interpolated = []
    for ts, vs in all_series:
        if len(ts) >= 2:
            f = interp1d(ts, vs, kind='linear', bounds_error=False, fill_value=(vs[0], vs[-1]))
            interpolated.append(f(t_common))

    if len(interpolated) == 0:
        ax.text(0.5, 0.5, "No valid data", ha='center', va='center', transform=ax.transAxes)
        return False

    # Compute mean and std
    mat = np.vstack(interpolated)
    mean_spg = mat.mean(axis=0)
    std_spg = mat.std(axis=0)

    # Plot mean line with shaded std area
    ax.plot(t_common, mean_spg, color=color, linewidth=2.0)
    ax.fill_between(t_common, mean_spg - std_spg, mean_spg + std_spg,
                    color=color, alpha=0.3)

    label = f"{tool}/{solver}/{variant}" if variant != '—' else f"{tool}/{solver}"
    ax.set_title(label, fontsize=10, fontweight='bold')
    ax.set_xlabel('Time (min)', fontsize=9)
    ax.set_ylabel('Sec/gen', fontsize=9)
    ax.set_xlim(0, 30)
    ax.set_ylim(bottom=0)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)
    return True


def make_faceted_timeseries(problem, popsize):
    """Create faceted plot showing all solver configurations."""
    configs = [
        ('modcell', 'glpk', '—', '#A8D5E5'),
        ('modcell3', 'glpk', '—', '#FFB3BA'),
        ('modcell3', 'cplex', 'custom', '#B5EAD7'),
        ('modcell3', 'cplex', 'vendor', '#98D9C2'),
        ('modcell3', 'gurobi', 'custom', '#C3B1E1'),
        ('modcell3', 'gurobi', 'vendor', '#B8A9D9'),
        ('modcell3', 'highs', 'custom', '#FFDAC1'),
        ('modcell3', 'highs', 'vendor', '#F5C6AA'),
        ('modcell3', 'mosek', 'custom', '#FFF4BD'),
        ('modcell3', 'mosek', 'vendor', '#F9E79F'),
    ]

    n_configs = len(configs)
    n_cols = 3
    n_rows = (n_configs + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(12, 3 * n_rows), facecolor='white')
    axes = axes.flatten()

    for idx, (tool, solver, variant, color) in enumerate(configs):
        plot_individual_timeseries(df, problem, popsize, tool, solver, variant, color, axes[idx])

    # Hide empty subplots
    for idx in range(n_configs, len(axes)):
        axes[idx].set_visible(False)

    fig.suptitle(f'{problem.upper()}, pop={popsize} (ecoli-gem) - Time per Generation', fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    return fig


# Generate WGCP faceted plots
print("Generating WGCP faceted time-series plots...")
for popsize in [250, 500]:
    fig = make_faceted_timeseries('wgcp', popsize)
    out_path = f'{FIGURES_DIR}/wgcp_pop{popsize}_faceted_timeseries.png'
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.show()
    print(f"Plot saved to: {out_path}")
    plt.close()

# %%
# Cell 8: SGCP individual time-series plots for each configuration

print("Generating SGCP faceted time-series plots...")
for popsize in [250, 500]:
    fig = make_faceted_timeseries('sgcp', popsize)
    out_path = f'{FIGURES_DIR}/sgcp_pop{popsize}_faceted_timeseries.png'
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.show()
    print(f"Plot saved to: {out_path}")
    plt.close()

# %%
# Cell 9: WGCP Time per generation vs generation number - line plot with shaded std


def plot_spg_vs_generation(df, problem, popsize, ax):
    """Plot time per generation as function of generation number with shaded std area."""
    configs = [
        ('modcell', 'glpk', '—', '#A8D5E5', 'ModCell (control)'),
        ('modcell3', 'glpk', '—', '#FFB3BA', 'GLPK'),
        ('modcell3', 'cplex', 'custom', '#B5EAD7', 'CPLEX (custom)'),
        ('modcell3', 'cplex', 'vendor', '#98D9C2', 'CPLEX (vendor)'),
        ('modcell3', 'gurobi', 'custom', '#C3B1E1', 'Gurobi (custom)'),
        ('modcell3', 'gurobi', 'vendor', '#B8A9D9', 'Gurobi (vendor)'),
        ('modcell3', 'highs', 'custom', '#FFDAC1', 'HiGHS (custom)'),
        ('modcell3', 'highs', 'vendor', '#F5C6AA', 'HiGHS (vendor)'),
        ('modcell3', 'mosek', 'custom', '#FFF4BD', 'MOSEK (custom)'),
        ('modcell3', 'mosek', 'vendor', '#F9E79F', 'MOSEK (vendor)'),
    ]

    for tool, solver, variant, color, label in configs:
        q = df.query("problem==@problem and popsize==@popsize and tool==@tool and solver==@solver and variant==@variant")
        if len(q) == 0:
            continue

        # Collect all series with generation numbers
        all_series = []
        for log_path in q['log_path'].unique():
            series = extract_time_series(log_path)
            spg_dict = spg_timeseries(series)
            for pe, (ts, vs) in spg_dict.items():
                if len(vs) > 0:
                    # Create generation numbers (cumulative)
                    gens = np.arange(1, len(vs) + 1)
                    all_series.append((gens, vs))

        if len(all_series) == 0:
            continue

        # Create common generation grid
        max_gen = max(gens[-1] for gens, _ in all_series)
        gen_common = np.linspace(1, max_gen, 200)

        # Interpolate all series onto common grid
        interpolated = []
        for gens, vs in all_series:
            if len(gens) >= 2:
                f = interp1d(gens, vs, kind='linear', bounds_error=False, fill_value=(vs[0], vs[-1]))
                interpolated.append(f(gen_common))

        if len(interpolated) == 0:
            continue

        # Compute mean and std
        mat = np.vstack(interpolated)
        mean_spg = mat.mean(axis=0)
        std_spg = mat.std(axis=0)

        # Plot line with shaded std area
        ax.plot(gen_common, mean_spg, color=color, linewidth=2, label=label)
        ax.fill_between(gen_common, mean_spg - std_spg, mean_spg + std_spg,
                        color=color, alpha=0.2)

    ax.set_xlabel('Generation', fontsize=11, fontweight='bold')
    ax.set_ylabel('Time per generation (s)', fontsize=11, fontweight='bold')
    ax.set_title(f'{problem.upper()}, pop={popsize}', fontsize=12, fontweight='bold')
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    ax.set_ylim(bottom=0)
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)


# Create WGCP generation-based plots
print("Generating WGCP generation-based plots...")
fig, axes = plt.subplots(1, 2, figsize=(14, 5), facecolor='white')
for idx, popsize in enumerate([250, 500]):
    plot_spg_vs_generation(df, 'wgcp', popsize, axes[idx])
fig.suptitle('WGCP (ecoli-gem) - Time per Generation vs Generation', fontsize=14, fontweight='bold')
plt.tight_layout()
out_path = f'{FIGURES_DIR}/wgcp_spg_vs_generation.png'
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path}")
plt.close()

# %%
# Cell 10: SGCP Time per generation vs generation number

print("Generating SGCP generation-based plots...")
fig, axes = plt.subplots(1, 2, figsize=(14, 5), facecolor='white')
for idx, popsize in enumerate([250, 500]):
    plot_spg_vs_generation(df, 'sgcp', popsize, axes[idx])
fig.suptitle('SGCP (ecoli-gem) - Time per Generation vs Generation', fontsize=14, fontweight='bold')
plt.tight_layout()
out_path = f'{FIGURES_DIR}/sgcp_spg_vs_generation.png'
plt.savefig(out_path, dpi=300, bbox_inches='tight')
plt.show()
print(f"Plot saved to: {out_path}")
plt.close()

print(f"\nAll plots saved under: {FIGURES_DIR}")
