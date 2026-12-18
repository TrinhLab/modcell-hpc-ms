"""Phenotype spaces for ecoli-gem-148 (GLPK, ModCell3, population 250, replicate r1).

One wGCP design and one sGCP design. Panels are the modules that clear both
thresholds on those two designs: wGCP >= 0.5 and sGCP >= 0.02.

The 0.25 sGCP cutoff from the 20-network case is above every sGCP objective
here (maximum about 0.06). At wGCP >= 0.5 and sGCP > 0, the largest set one
design pair can cover is 9 modules, all of which also have sGCP >= 0.02.
There is no 10th module with a positive sGCP objective on that pair.

Case bounds differ from the 20-network case: glucose uptake at most 15,
oxygen uptake at most 2.25. The MPS biomass floor is relaxed to 0 for the
envelope only.

Run with E:\\Python_envs\\gpy312\\python.exe. No random numbers are used.
"""

from __future__ import annotations

import importlib.util
import math
import time
from pathlib import Path

import cobra
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
CASE_DIR = ROOT / "cases" / "ecoli-gem-148"
RESULTS = ROOT / "benchmark" / "results_gem_148"
FIGURE_DIR = ROOT / "benchmark" / "figures"
WGCP_CSV = RESULTS / "wgcp_modcell3_glpk_ecoli-gem-148_250_a6_b2_r1_post.csv"
SGCP_CSV = RESULTS / "sgcp_modcell3_glpk_ecoli-gem-148_250_a10_b4_r1_post.csv"
WGCP_THRESHOLD = 0.5
SGCP_THRESHOLD = 0.02
MAX_MODULES = 10
GLUCOSE_BOUNDS = (-15.0, 0.0)
OXYGEN_BOUNDS = (-2.25, 0.0)
N_COLUMNS = 5

_spec = importlib.util.spec_from_file_location(
    "plot_phenotype_space", Path(__file__).with_name("plot_phenotype_space.py")
)
pps = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pps)


def objective_frame(table: pd.DataFrame) -> tuple[list[str], np.ndarray]:
    columns = [column for column in table.columns if str(column).endswith("(objective)")]
    names = [column[: -len("(objective)")] for column in columns]
    values = table[columns].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    return names, values


def deletion_counts(table: pd.DataFrame) -> np.ndarray:
    return table["Deletion_id"].map(lambda text: len(pps.parse_rxn_list(text))).to_numpy()


def select_shared_modules(
    wgcp: pd.DataFrame, sgcp: pd.DataFrame
) -> tuple[pd.Series, pd.Series, list[str], dict[str, float], dict[str, float]]:
    """Design pair with the most modules above both thresholds, then the strongest of those."""
    names, wgcp_values = objective_frame(wgcp)
    sgcp_names, sgcp_values = objective_frame(sgcp)
    if names != sgcp_names:
        raise ValueError("wGCP and sGCP product columns differ")
    wgcp_hit = wgcp_values >= WGCP_THRESHOLD
    sgcp_hit = sgcp_values >= SGCP_THRESHOLD
    overlap = wgcp_hit.astype(int) @ sgcp_hit.astype(int).T
    best_count = int(overlap.max())
    if best_count == 0:
        raise RuntimeError("No module meets both thresholds on any design pair")
    wgcp_deletions = deletion_counts(wgcp)
    sgcp_deletions = deletion_counts(sgcp)
    wgcp_index = pd.to_numeric(wgcp["Solution index"]).to_numpy()
    sgcp_index = pd.to_numeric(sgcp["Solution index"]).to_numpy()
    chosen: tuple | None = None
    chosen_rows = (0, 0)
    for wgcp_row, sgcp_row in np.argwhere(overlap == best_count):
        mask = wgcp_hit[wgcp_row] & sgcp_hit[sgcp_row]
        score = float(wgcp_values[wgcp_row, mask].sum() + sgcp_values[sgcp_row, mask].sum())
        key = (
            score,
            -int(wgcp_deletions[wgcp_row] + sgcp_deletions[sgcp_row]),
            -int(wgcp_index[wgcp_row]),
            -int(sgcp_index[sgcp_row]),
        )
        if chosen is None or key > chosen:
            chosen = key
            chosen_rows = (int(wgcp_row), int(sgcp_row))
    wgcp_row, sgcp_row = chosen_rows
    mask = wgcp_hit[wgcp_row] & sgcp_hit[sgcp_row]
    ranked = sorted(
        (names[index] for index in np.where(mask)[0]),
        key=lambda name: -(
            float(wgcp_values[wgcp_row, names.index(name)]) + float(sgcp_values[sgcp_row, names.index(name)])
        ),
    )
    shown = ranked[:MAX_MODULES]
    wgcp_scores = {name: float(wgcp_values[wgcp_row, names.index(name)]) for name in shown}
    sgcp_scores = {name: float(sgcp_values[sgcp_row, names.index(name)]) for name in shown}
    return wgcp.iloc[wgcp_row], sgcp.iloc[sgcp_row], shown, wgcp_scores, sgcp_scores


def product_record(product_key: str, case_by_key: dict[str, str], mps_to_original: dict[str, str]) -> dict[str, object]:
    case_id = case_by_key[product_key]
    param = pps.read_param(CASE_DIR / f"{case_id}.param")
    if param["bio_rxn_name"] != pps.BIOMASS_ID:
        raise ValueError(f"{case_id}.param biomass is {param['bio_rxn_name']}")
    non_candidates = set()
    for line in (CASE_DIR / f"{case_id}.ncand").read_text().splitlines():
        if line.strip():
            non_candidates.add(mps_to_original[line.strip()])
    return {
        "product_key": product_key,
        "case_id": case_id,
        "product_id": mps_to_original[param["prod_rxn_name"]],
        "non_candidates": non_candidates,
        "max_prod_non_growth": float(param["max_prod_non_growth"]),
    }


def check_ethanol(envelope: pd.DataFrame, product_carbon: int) -> None:
    """Ethanol at minimum growth: 2 C * 30 mmol / (6 C * 15 mmol glucose)."""
    row = envelope.loc[envelope[pps.BIOMASS_ID].idxmin()]
    yield_max = float(row["carbon_yield_maximum"])
    flux_max = float(row["flux_maximum"])
    print(
        f"ethanol WT at growth {float(row[pps.BIOMASS_ID]):.4g}: "
        f"flux {flux_max:.4f}, C-yield {yield_max:.4f}, product C {product_carbon}"
    )
    if product_carbon != 2 or abs(flux_max - 30.0) > 0.5 or abs(yield_max - (2.0 / 3.0)) > 0.05:
        raise RuntimeError("Ethanol wild-type envelope failed the carbon-yield check")


def plot_figure(
    products: list[dict[str, object]],
    envelopes: dict[str, list[tuple[pd.DataFrame, pd.DataFrame]]],
    wgcp_index: int,
    sgcp_index: int,
    output_path: Path,
) -> None:
    n_products = len(products)
    rows_per_method = math.ceil(n_products / N_COLUMNS)
    fig, axes = plt.subplots(
        rows_per_method * 2, N_COLUMNS, figsize=(8, 1.55 * rows_per_method * 2 + 1.2), squeeze=False
    )
    fig.suptitle(
        f"ecoli-gem-148 pop 250    "
        f"wGCP solution {wgcp_index} (>= {WGCP_THRESHOLD:g})    "
        f"sGCP solution {sgcp_index} (>= {SGCP_THRESHOLD:g})",
        fontsize=8,
    )
    for block, method in enumerate(("wGCP", "sGCP")):
        face, edge = pps.METHOD_COLORS[method]
        for index in range(rows_per_method * N_COLUMNS):
            axis = axes[block * rows_per_method + index // N_COLUMNS][index % N_COLUMNS]
            if index >= n_products:
                axis.set_axis_off()
                continue
            wildtype_band, designed_band = envelopes[method][index]
            wildtype_rings = pps.envelope_rings(wildtype_band)
            designed_rings = pps.envelope_rings(designed_band)
            pps.draw_fill(axis, wildtype_rings, pps.WT_COLOR, 2)
            pps.draw_fill(axis, designed_rings, face, 3)
            pps.draw_outline(axis, wildtype_rings, pps.WT_EDGE, 4)
            pps.draw_outline(axis, designed_rings, edge, 5)
            axis.set_title(str(products[index]["product_key"]), fontsize=7, pad=2)
            axis.tick_params(labelsize=5, length=2, pad=1)
            pps.set_phenotype_limits(axis)
            if index % N_COLUMNS == 0:
                axis.set_ylabel("Yield (Cmol/Cmol)", fontsize=6)
            if block == 1 and index // N_COLUMNS == rows_per_method - 1 and index < n_products:
                axis.set_xlabel("Growth rate (1/h)", fontsize=6)
    fig.text(0.015, 0.72, "wGCP", rotation=90, va="center", fontsize=8)
    fig.text(0.015, 0.32, "sGCP", rotation=90, va="center", fontsize=8)
    fig.legend(
        handles=[
            Patch(facecolor=pps.WT_COLOR, edgecolor=pps.WT_EDGE, label="WT"),
            Patch(facecolor=pps.WGCP_COLOR, edgecolor=pps.WGCP_EDGE, label="wGCP"),
            Patch(facecolor=pps.SGCP_COLOR, edgecolor=pps.SGCP_EDGE, label="sGCP"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.005),
        ncol=3,
        frameon=True,
        fontsize=8,
    )
    fig.subplots_adjust(left=0.12, right=0.985, top=0.90, bottom=0.08, hspace=0.55, wspace=0.40)
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def main() -> None:
    pps.log_versions()
    print(f"wGCP threshold {WGCP_THRESHOLD}")
    print(f"sGCP threshold {SGCP_THRESHOLD}")
    print(f"glucose bounds {GLUCOSE_BOUNDS}, oxygen bounds {OXYGEN_BOUNDS}")
    started = time.perf_counter()
    wgcp_row, sgcp_row, module_names, wgcp_scores, sgcp_scores = select_shared_modules(
        pd.read_csv(WGCP_CSV), pd.read_csv(SGCP_CSV)
    )
    print(
        f"wGCP solution {int(wgcp_row['Solution index'])} deletions: {wgcp_row['Deletion_id']}"
    )
    print(
        f"sGCP solution {int(sgcp_row['Solution index'])} deletions: {sgcp_row['Deletion_id']}"
    )
    print(f"shared modules {len(module_names)}: {', '.join(module_names)}")
    mps_to_original = pps.load_reaction_map(CASE_DIR / "rxnidmap.csv")
    mapping = pd.read_csv(CASE_DIR / "modelidmap.csv")
    case_by_key = dict(zip(mapping["og_model_ids"], mapping["new_model_ids"]))
    products = [product_record(name, case_by_key, mps_to_original) for name in module_names]
    parent = cobra.io.load_json_model(pps.PARENT_JSON)
    parent.solver = "glpk"
    stoich = pps.parent_stoichiometry(parent)
    envelopes: dict[str, list[tuple[pd.DataFrame, pd.DataFrame]]] = {"wGCP": [], "sGCP": []}
    for product in products:
        network_stoich, network_bounds = pps.remap_to_original(
            *pps.parse_mps(CASE_DIR / f"{product['case_id']}.mps"), mps_to_original
        )
        wildtype, _new_ids, product_carbon = pps.build_network_model(
            parent,
            stoich,
            network_stoich,
            network_bounds,
            str(product["product_id"]),
            GLUCOSE_BOUNDS,
            OXYGEN_BOUNDS,
        )
        original_floor = pps.relax_biomass_lower_bound(wildtype)
        key = str(product["product_key"])
        print(
            f"{key}: {product['product_id']} C{product_carbon}, "
            f"wGCP {wgcp_scores[key]:.3f}, sGCP {sgcp_scores[key]:.4f}, "
            f"biomass lb {original_floor} -> 0",
            flush=True,
        )
        tick = time.perf_counter()
        wildtype_envelope = pps.compute_envelope(wildtype, str(product["product_id"]))
        pps.require_feasible(wildtype_envelope, f"{key} wild-type")
        if key == "etoh":
            check_ethanol(wildtype_envelope, product_carbon)
        for method, design in (("wGCP", wgcp_row), ("sGCP", sgcp_row)):
            envelopes[method].append(
                pps.mutant_envelope(wildtype, product, design, wildtype_envelope, method)
            )
        print(f"  envelopes {time.perf_counter() - tick:.1f}s", flush=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    figure_path = FIGURE_DIR / "phenotype_space_ecoli_gem_148_glpk_modcell3_pop250.png"
    plot_figure(
        products,
        envelopes,
        int(wgcp_row["Solution index"]),
        int(sgcp_row["Solution index"]),
        figure_path,
    )
    table_path = FIGURE_DIR / "phenotype_space_ecoli_gem_148_selected.csv"
    pd.DataFrame(
        [
            {
                "product": name,
                "wgcp_objective": wgcp_scores[name],
                "sgcp_objective": sgcp_scores[name],
                "wgcp_solution": int(wgcp_row["Solution index"]),
                "sgcp_solution": int(sgcp_row["Solution index"]),
                "wgcp_deletions": wgcp_row["Deletion_id"],
                "sgcp_deletions": sgcp_row["Deletion_id"],
            }
            for name in module_names
        ]
    ).to_csv(table_path, index=False)
    print(f"wrote {figure_path}")
    print(f"wrote {table_path}")
    print(f"elapsed {time.perf_counter() - started:.1f}s")


if __name__ == "__main__":
    main()
