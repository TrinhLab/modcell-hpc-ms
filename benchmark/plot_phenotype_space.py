"""Phenotype-space figures for ecoli-gem wGCP and sGCP (GLPK, ModCell3).

One figure per population size (500 and 250), replicate r1.

Wild-type is the production network (pathway present, no deletions).
One design is used for all 20 networks of a method: the design with the
most compatible products. Compatibility is objective >= 0.5 (wGCP) or
>= 0.25 (sGCP). Ties: higher sum of objectives, then fewer deletions,
then lower solution index.

Yield is Cmol product / Cmol glucose from cobra.flux_analysis.production_envelope.
Carbon source is glucose only. Case MPS bounds are kept (anaerobic, glucose
uptake at most 10). The MPS biomass lower bound is the ModCell growth-phase
floor; it is set to 0 for the envelope so growth can be swept from its
feasible minimum.

Run with E:\\Python_envs\\gpy312\\python.exe. No random numbers are used.
"""

from __future__ import annotations

import math
import time
from collections import defaultdict
from pathlib import Path

import cobra
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import optlang
import pandas as pd
from cobra import Metabolite, Reaction
from cobra.exceptions import Infeasible, OptimizationError
from cobra.flux_analysis import production_envelope
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
CASE_DIR = ROOT / "cases" / "ecoli-gem"
PARENT_JSON = ROOT / "parent_models" / "iML1515.json"
FIGURE_DIR = ROOT / "benchmark" / "figures"
RESULTS_DIR = ROOT / "benchmark" / "results_gem"
# Same solver, alpha, beta, and replicate. Population size is the only difference.
RUNS = (
    {
        "pop_size": 500,
        "wgcp": RESULTS_DIR / "wgcp_modcell3_glpk_ecoli-gem_500_a4_b1_r1_post.csv",
        "sgcp": RESULTS_DIR / "sgcp_modcell3_glpk_ecoli-gem_500_a8_b2_r1_post.csv",
    },
    {
        "pop_size": 250,
        "wgcp": RESULTS_DIR / "wgcp_modcell3_glpk_ecoli-gem_250_a4_b1_r1_post.csv",
        "sgcp": RESULTS_DIR / "sgcp_modcell3_glpk_ecoli-gem_250_a8_b2_r1_post.csv",
    },
)

BIOMASS_ID = "BIOMASS_Ec_iML1515_core_75p37M"
GLUCOSE_ID = "EX_glc__D_e"
OXYGEN_ID = "EX_o2_e"
N_POINTS = 25
GROWTH_XLIM = (0.0, 0.18)
YIELD_YLIM = (0.0, 1.0)
MPS_SECTIONS = {"NAME", "ROWS", "COLUMNS", "RHS", "BOUNDS", "RANGES", "ENDATA"}
WT_COLOR = "#bdbdbd"
WT_EDGE = "#636363"
WGCP_COLOR = "#fd8d3c"
WGCP_EDGE = "#d94801"
SGCP_COLOR = "#6baed6"
SGCP_EDGE = "#08519c"
METHOD_COLORS = {
    "wGCP": (WGCP_COLOR, WGCP_EDGE),
    "sGCP": (SGCP_COLOR, SGCP_EDGE),
}


def parse_rxn_list(value: object) -> list[str]:
    """Split a CSV reaction list. Empty and NaN become an empty list."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return []
    text = str(value).strip()
    if text == "" or text.lower() == "nan":
        return []
    return [part.strip() for part in text.split(",") if part.strip()]


def _section_name(text: str) -> str | None:
    tokens = text.split()
    if len(tokens) == 1 and tokens[0] in MPS_SECTIONS:
        return tokens[0]
    return None


def _add_column_entries(stoich: dict[str, dict[str, float]], text: str, path: Path, line_number: int) -> None:
    tokens = text.split()
    if tokens[0] in {"MARKER", "'MARKER'"}:
        return
    if len(tokens) < 3 or (len(tokens) - 1) % 2 != 0:
        raise ValueError(f"{path}:{line_number}: bad COLUMNS line: {text}")
    column = stoich.setdefault(tokens[0], {})
    for index in range(1, len(tokens), 2):
        row_name = tokens[index]
        value = float(tokens[index + 1])
        if row_name == "COST":
            continue
        column[row_name] = column.get(row_name, 0.0) + value


def _add_bound(lb: dict[str, float], ub: dict[str, float], text: str, path: Path, line_number: int) -> None:
    tokens = text.split()
    if len(tokens) != 4:
        raise ValueError(f"{path}:{line_number}: bad BOUNDS line: {text}")
    kind, _bound_name, column, raw_value = tokens
    value = float(raw_value)
    if kind == "LO":
        lb[column] = value
    elif kind == "UP":
        ub[column] = value
    elif kind == "FX":
        lb[column] = value
        ub[column] = value
    elif kind == "FR":
        lb[column] = -math.inf
        ub[column] = math.inf
    elif kind == "MI":
        lb[column] = -math.inf
        ub[column] = 0.0
    elif kind == "PL":
        lb[column] = 0.0
        ub[column] = math.inf
    else:
        raise ValueError(f"{path}:{line_number}: unsupported bound {kind}")


def parse_mps(path: Path) -> tuple[dict[str, dict[str, float]], dict[str, tuple[float, float]]]:
    """Read Free MPS stoichiometry and bounds. Missing bounds follow the MPS spec."""
    stoich: dict[str, dict[str, float]] = {}
    lb: dict[str, float] = {}
    ub: dict[str, float] = {}
    section = None
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            text = line.strip()
            if not text or text.startswith("*"):
                continue
            found = _section_name(text)
            if found is not None:
                section = found
                continue
            if section == "COLUMNS":
                _add_column_entries(stoich, text, path, line_number)
            elif section == "BOUNDS":
                _add_bound(lb, ub, text, path, line_number)
            elif section == "RHS":
                raise ValueError(f"{path}:{line_number}: expected b = 0, found RHS {text}")
            elif section == "RANGES":
                raise ValueError(f"{path}:{line_number}: RANGES are not supported")
    unknown = (set(lb) | set(ub)) - set(stoich)
    if unknown:
        names = ", ".join(sorted(unknown)[:5])
        raise ValueError(f"{path}: bounds for unknown columns ({names})")
    bounds = {column: (lb.get(column, 0.0), ub.get(column, math.inf)) for column in stoich}
    return stoich, bounds


def load_reaction_map(path: Path) -> dict[str, str]:
    """Map sanitized MPS reaction ids back to original ids."""
    table = pd.read_csv(path)
    mapping = dict(zip(table["new_ids"], table["all_ids"]))
    if len(mapping) != len(table):
        raise ValueError(f"Duplicate MPS ids in {path}")
    return mapping


def remap_to_original(
    stoich: dict[str, dict[str, float]],
    bounds: dict[str, tuple[float, float]],
    mps_to_original: dict[str, str],
) -> tuple[dict[str, dict[str, float]], dict[str, tuple[float, float]]]:
    original_stoich: dict[str, dict[str, float]] = {}
    original_bounds: dict[str, tuple[float, float]] = {}
    for mps_id, metabolites in stoich.items():
        if mps_id not in mps_to_original:
            raise KeyError(f"MPS reaction {mps_id} is missing from rxnidmap.csv")
        original_id = mps_to_original[mps_id]
        if original_id in original_stoich:
            raise ValueError(f"Duplicate original reaction id {original_id}")
        original_stoich[original_id] = metabolites
        original_bounds[original_id] = bounds[mps_id]
    return original_stoich, original_bounds


def read_param(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        key, value = line.split("=", 1)
        values[key] = value
    for key in ("prod_rxn_name", "bio_rxn_name", "max_prod_non_growth"):
        if key not in values:
            raise ValueError(f"{path} is missing {key}")
    return values


def select_design(table: pd.DataFrame, threshold: float) -> tuple[pd.Series, dict[str, object]]:
    """Pick the max-compatibility design. See module docstring for the tie break."""
    objective_columns = [column for column in table.columns if str(column).endswith("(objective)")]
    if len(objective_columns) != 20:
        raise ValueError(f"Expected 20 objective columns, found {len(objective_columns)}")
    values = table[objective_columns].apply(pd.to_numeric, errors="raise")
    compatibility = (values >= threshold).sum(axis=1)
    ranking = pd.DataFrame(
        {
            "compatibility": compatibility,
            "objective_sum": values.sum(axis=1),
            "n_deletions": table["Deletion_id"].map(lambda text: len(parse_rxn_list(text))),
            "solution_index": pd.to_numeric(table["Solution index"]),
        }
    ).sort_values(
        ["compatibility", "objective_sum", "n_deletions", "solution_index"],
        ascending=[False, False, True, True],
    )
    chosen = table.loc[ranking.index[0]]
    compatible = [
        column[: -len("(objective)")]
        for column in objective_columns
        if float(values.loc[ranking.index[0], column]) >= threshold
    ]
    meta = {
        "solution_index": int(ranking.iloc[0]["solution_index"]),
        "compatibility": int(ranking.iloc[0]["compatibility"]),
        "n_products": 20,
        "threshold": threshold,
        "objective_sum": float(ranking.iloc[0]["objective_sum"]),
        "n_deletions": int(ranking.iloc[0]["n_deletions"]),
        "n_tied_at_max_compatibility": int((compatibility == compatibility.max()).sum()),
        "deletions": str(chosen["Deletion_id"]),
        "compatible_products": ",".join(compatible),
    }
    return chosen, meta


def _signatures(
    stoich_by_reaction: dict[str, dict[str, float]], shared: set[str]
) -> dict[str, tuple[tuple[str, float], ...]]:
    pairs: dict[str, list[tuple[str, float]]] = defaultdict(list)
    for reaction_id in shared:
        for metabolite_id, coefficient in stoich_by_reaction[reaction_id].items():
            pairs[metabolite_id].append((reaction_id, round(coefficient, 10)))
    return {metabolite_id: tuple(sorted(items)) for metabolite_id, items in pairs.items()}


def match_metabolites(
    parent_stoich: dict[str, dict[str, float]],
    network_stoich: dict[str, dict[str, float]],
) -> dict[str, str]:
    """Match MPS row ids to parent metabolites using shared-reaction stoichiometry."""
    shared = set(parent_stoich) & set(network_stoich)
    for reaction_id in shared:
        parent_coeffs = sorted(round(value, 10) for value in parent_stoich[reaction_id].values())
        network_coeffs = sorted(round(value, 10) for value in network_stoich[reaction_id].values())
        if parent_coeffs != network_coeffs:
            raise ValueError(f"Stoichiometry mismatch for reaction {reaction_id}")
    parent_sig = _signatures(parent_stoich, shared)
    network_sig = _signatures(network_stoich, shared)
    by_parent: dict[tuple, list[str]] = defaultdict(list)
    for metabolite_id, signature in parent_sig.items():
        by_parent[signature].append(metabolite_id)
    eq_to_met: dict[str, str] = {}
    for eq_id, signature in network_sig.items():
        matches = by_parent.get(signature, [])
        if len(matches) != 1:
            raise ValueError(f"MPS row {eq_id} matched {matches}")
        eq_to_met[eq_id] = matches[0]
    if set(eq_to_met.values()) != set(parent_sig):
        raise ValueError("Metabolite match is not one-to-one")
    return eq_to_met


def _set_reaction_bounds(reaction: Reaction, bounds: tuple[float, float]) -> None:
    lower, upper = bounds
    reaction.bounds = (lower, upper)


def _metabolite_for_row(model: cobra.Model, eq_id: str, eq_to_met: dict[str, str]) -> Metabolite:
    if eq_id in eq_to_met:
        return model.metabolites.get_by_id(eq_to_met[eq_id])
    if eq_id not in model.metabolites:
        model.add_metabolites([Metabolite(eq_id, compartment="c")])
    return model.metabolites.get_by_id(eq_id)


def apply_network_stoich(
    model: cobra.Model,
    network_stoich: dict[str, dict[str, float]],
    network_bounds: dict[str, tuple[float, float]],
    eq_to_met: dict[str, str],
) -> list[str]:
    """Apply MPS bounds, drop absent reactions, and add pathway reactions."""
    absent = [reaction.id for reaction in model.reactions if reaction.id not in network_stoich]
    if absent:
        model.remove_reactions(absent, remove_orphans=False)
    new_ids: list[str] = []
    for reaction_id, row_stoich in network_stoich.items():
        if reaction_id in model.reactions:
            _set_reaction_bounds(model.reactions.get_by_id(reaction_id), network_bounds[reaction_id])
            continue
        reaction = Reaction(reaction_id)
        reaction.add_metabolites(
            {_metabolite_for_row(model, eq_id, eq_to_met): coeff for eq_id, coeff in row_stoich.items()}
        )
        lower, upper = network_bounds[reaction_id]
        reaction.lower_bound = lower
        reaction.upper_bound = upper
        model.add_reactions([reaction])
        new_ids.append(reaction_id)
    return new_ids


def _known_carbon(model: cobra.Model) -> dict[str, int]:
    known: dict[str, int] = {}
    for metabolite in model.metabolites:
        if metabolite.formula:
            known[metabolite.id] = int(round(metabolite.elements.get("C", 0)))
    return known


def infer_new_carbon(model: cobra.Model, known: dict[str, int]) -> None:
    """Fill carbon counts of pathway metabolites from element balance. Exchanges are skipped."""
    unknown = {metabolite.id for metabolite in model.metabolites if metabolite.id not in known}
    changed = True
    while changed and unknown:
        changed = False
        for reaction in model.reactions:
            missing = [metabolite for metabolite in reaction.metabolites if metabolite.id in unknown]
            if len(missing) != 1 or len(reaction.metabolites) < 2:
                continue
            target = missing[0]
            coefficient = reaction.metabolites[target]
            if coefficient == 0:
                continue
            total = 0.0
            balanced = True
            for metabolite, stoich in reaction.metabolites.items():
                if metabolite.id == target.id:
                    continue
                if metabolite.id not in known:
                    balanced = False
                    break
                total += known[metabolite.id] * stoich
            if not balanced:
                continue
            inferred = -total / coefficient
            if inferred < -1e-6 or abs(inferred - round(inferred)) > 1e-4:
                continue
            carbon_count = int(round(inferred))
            known[target.id] = carbon_count
            target.formula = f"C{carbon_count}"
            unknown.discard(target.id)
            changed = True
    if unknown:
        names = ", ".join(sorted(unknown)[:8])
        raise RuntimeError(f"Could not infer carbon counts for {names}")


def assert_new_reactions_balanced(model: cobra.Model, new_ids: list[str], known: dict[str, int]) -> None:
    for reaction_id in new_ids:
        reaction = model.reactions.get_by_id(reaction_id)
        if len(reaction.metabolites) < 2:
            continue
        total = 0.0
        for metabolite, coefficient in reaction.metabolites.items():
            if metabolite.id not in known:
                raise RuntimeError(f"{reaction_id} still has unknown carbon on {metabolite.id}")
            total += known[metabolite.id] * coefficient
        if abs(total) > 1e-4:
            raise RuntimeError(f"{reaction_id} is carbon-imbalanced by {total}")


def require_exchange_carbon(model: cobra.Model, reaction_id: str, known: dict[str, int]) -> int:
    reaction = model.reactions.get_by_id(reaction_id)
    if len(reaction.metabolites) != 1:
        raise RuntimeError(f"{reaction_id} is not a single-metabolite exchange")
    metabolite = next(iter(reaction.metabolites))
    if metabolite.id not in known:
        raise RuntimeError(f"{reaction_id} metabolite {metabolite.id} has no carbon count")
    return known[metabolite.id]


def assert_case_medium(
    model: cobra.Model,
    glucose_bounds: tuple[float, float] = (-10.0, 0.0),
    oxygen_bounds: tuple[float, float] = (0.0, 0.0),
) -> None:
    """Check exchange bounds against the case MPS. Defaults are the 20-network case."""
    glucose = model.reactions.get_by_id(GLUCOSE_ID)
    oxygen = model.reactions.get_by_id(OXYGEN_ID)
    if abs(glucose.lower_bound - glucose_bounds[0]) > 1e-8 or abs(glucose.upper_bound - glucose_bounds[1]) > 1e-8:
        raise RuntimeError(f"Glucose bounds {glucose.bounds} are not the case bounds {glucose_bounds}")
    if abs(oxygen.lower_bound - oxygen_bounds[0]) > 1e-8 or abs(oxygen.upper_bound - oxygen_bounds[1]) > 1e-8:
        raise RuntimeError(f"Oxygen bounds {oxygen.bounds} are not the case bounds {oxygen_bounds}")


def build_network_model(
    parent: cobra.Model,
    parent_stoich: dict[str, dict[str, float]],
    network_stoich: dict[str, dict[str, float]],
    network_bounds: dict[str, tuple[float, float]],
    product_id: str,
    glucose_bounds: tuple[float, float] = (-10.0, 0.0),
    oxygen_bounds: tuple[float, float] = (0.0, 0.0),
) -> tuple[cobra.Model, list[str], int]:
    """Return the production-network model, its new reaction ids, and product carbon count."""
    model = parent.copy()
    eq_to_met = match_metabolites(parent_stoich, network_stoich)
    new_ids = apply_network_stoich(model, network_stoich, network_bounds, eq_to_met)
    known = _known_carbon(model)
    infer_new_carbon(model, known)
    assert_new_reactions_balanced(model, new_ids, known)
    if require_exchange_carbon(model, GLUCOSE_ID, known) != 6:
        raise RuntimeError("Glucose carbon count is not 6")
    product_carbon = require_exchange_carbon(model, product_id, known)
    if product_carbon <= 0:
        raise RuntimeError(f"{product_id} carbon count is {product_carbon}")
    assert_case_medium(model, glucose_bounds, oxygen_bounds)
    return model, new_ids, product_carbon


def relax_biomass_lower_bound(model: cobra.Model) -> float:
    """Set the growth-phase floor to 0. Returns the MPS lower bound that was replaced."""
    biomass = model.reactions.get_by_id(BIOMASS_ID)
    original = float(biomass.lower_bound)
    biomass.lower_bound = 0.0
    return original


def apply_knockouts(model: cobra.Model, deletions: list[str], modules: list[str], non_candidates: set[str]) -> None:
    """Knock out chassis deletions. Module reactions and .ncand reactions stay active."""
    for reaction_id in modules:
        if reaction_id not in model.reactions:
            raise KeyError(f"Module reaction {reaction_id} is not in the production network")
    skip = set(modules) | non_candidates
    for reaction_id in deletions:
        if reaction_id in skip:
            continue
        if reaction_id not in model.reactions:
            raise KeyError(f"Deletion {reaction_id} is not in the production network")
        model.reactions.get_by_id(reaction_id).bounds = (0.0, 0.0)


def compute_envelope(model: cobra.Model, product_id: str) -> pd.DataFrame:
    """Min/max product yield across growth. GLPK gets 15 s so a degenerate LP cannot hang."""
    model.objective = product_id
    model.objective_direction = "max"
    model.solver.configuration.timeout = 15
    return production_envelope(
        model,
        [BIOMASS_ID],
        carbon_sources=[GLUCOSE_ID],
        points=N_POINTS,
    )


def require_feasible(envelope: pd.DataFrame, label: str) -> None:
    n_feasible = int(np.isfinite(envelope["carbon_yield_maximum"]).sum())
    if n_feasible < 2:
        raise RuntimeError(f"{label} has {n_feasible} feasible envelope points")


def check_ethanol_wildtype(envelope: pd.DataFrame, product_carbon: int) -> None:
    """Ethanol at minimum growth should match 2 C * 20 mmol / (6 C * 10 mmol glucose)."""
    row = envelope.loc[envelope[BIOMASS_ID].idxmin()]
    yield_max = float(row["carbon_yield_maximum"])
    flux_max = float(row["flux_maximum"])
    expected_yield = 2.0 / 3.0
    print(
        f"ethanol WT at growth {float(row[BIOMASS_ID]):.4g}: "
        f"flux {flux_max:.4f}, C-yield {yield_max:.4f}, product C {product_carbon}"
    )
    if product_carbon != 2 or abs(flux_max - 20.0) > 0.5 or abs(yield_max - expected_yield) > 0.05:
        raise RuntimeError("Ethanol wild-type envelope failed the carbon-yield check")


def load_products(mps_to_original: dict[str, str]) -> list[dict[str, object]]:
    mapping = pd.read_csv(CASE_DIR / "modelidmap.csv")
    products: list[dict[str, object]] = []
    for original_id, case_id in zip(mapping["og_model_ids"], mapping["new_model_ids"]):
        param = read_param(CASE_DIR / f"{case_id}.param")
        if param["bio_rxn_name"] != BIOMASS_ID:
            raise ValueError(f"{case_id}.param biomass is {param['bio_rxn_name']}")
        product_id = mps_to_original[param["prod_rxn_name"]]
        non_candidates = set()
        for line in (CASE_DIR / f"{case_id}.ncand").read_text().splitlines():
            if line.strip():
                non_candidates.add(mps_to_original[line.strip()])
        products.append(
            {
                "product_key": original_id,
                "case_id": case_id,
                "product_id": product_id,
                "non_candidates": non_candidates,
                "max_prod_non_growth": float(param["max_prod_non_growth"]),
            }
        )
    if len(products) != 20:
        raise ValueError(f"Expected 20 production networks, found {len(products)}")
    return products


def parent_stoichiometry(model: cobra.Model) -> dict[str, dict[str, float]]:
    return {
        reaction.id: {metabolite.id: coefficient for metabolite, coefficient in reaction.metabolites.items()}
        for reaction in model.reactions
    }


def blank_envelope(template: pd.DataFrame) -> pd.DataFrame:
    """Same growth grid as wild-type, with no feasible product yield."""
    blank = template.copy()
    for column in blank.columns:
        if column != BIOMASS_ID and column != "carbon_source":
            blank[column] = np.nan
    return blank


def mutant_envelope(
    wildtype: cobra.Model,
    product: dict[str, object],
    design: pd.Series,
    wildtype_envelope: pd.DataFrame,
    method: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Knock out one design on a copy. An infeasible design leaves the ModCell band empty."""
    label = str(product["product_key"])
    mutant = wildtype.copy()
    apply_knockouts(
        mutant,
        parse_rxn_list(design["Deletion_id"]),
        parse_rxn_list(design[f"{label}(module)"]),
        set(product["non_candidates"]),
    )
    try:
        designed = compute_envelope(mutant, str(product["product_id"]))
    except (Infeasible, OptimizationError) as exc:
        print(f"  {method} {label} ModCell infeasible ({exc})", flush=True)
        return wildtype_envelope, blank_envelope(wildtype_envelope)
    if int(np.isfinite(designed["carbon_yield_maximum"]).sum()) < 2:
        print(f"  {method} {label} ModCell has no envelope", flush=True)
        return wildtype_envelope, blank_envelope(wildtype_envelope)
    return wildtype_envelope, designed


def envelope_rings(envelope: pd.DataFrame) -> list[tuple[np.ndarray, np.ndarray]]:
    """Closed (growth, yield) rings. Breaks where a point is infeasible."""
    growth = envelope[BIOMASS_ID].to_numpy(dtype=float)
    low = envelope["carbon_yield_minimum"].to_numpy(dtype=float)
    high = envelope["carbon_yield_maximum"].to_numpy(dtype=float)
    finite = np.isfinite(growth) & np.isfinite(low) & np.isfinite(high)
    rings: list[tuple[np.ndarray, np.ndarray]] = []
    start: int | None = None
    for index in range(len(finite) + 1):
        ok = index < len(finite) and bool(finite[index])
        if ok and start is None:
            start = index
        elif not ok and start is not None:
            segment_growth = growth[start:index]
            segment_low = low[start:index]
            segment_high = high[start:index]
            rings.append(
                (
                    np.concatenate([segment_growth, segment_growth[::-1]]),
                    np.concatenate([segment_high, segment_low[::-1]]),
                )
            )
            start = None
    return rings


def set_phenotype_limits(axis: plt.Axes) -> None:
    axis.set_xlim(*GROWTH_XLIM)
    axis.set_ylim(*YIELD_YLIM)


def draw_fill(axis: plt.Axes, rings: list[tuple[np.ndarray, np.ndarray]], face: str, zorder: int) -> None:
    for xs, ys in rings:
        axis.fill(xs, ys, facecolor=face, edgecolor="none", alpha=0.45, linewidth=0, zorder=zorder)


def draw_outline(axis: plt.Axes, rings: list[tuple[np.ndarray, np.ndarray]], edge: str, zorder: int) -> None:
    """Border around the whole phenotype space, including the vertical ends."""
    for xs, ys in rings:
        axis.plot(
            np.append(xs, xs[0]),
            np.append(ys, ys[0]),
            color=edge,
            lw=0.7,
            solid_joinstyle="miter",
            zorder=zorder,
        )


def plot_figure(
    products: list[dict[str, object]],
    envelopes: dict[str, list[tuple[pd.DataFrame, pd.DataFrame]]],
    wgcp_meta: dict[str, object],
    sgcp_meta: dict[str, object],
    pop_size: int,
    output_path: Path,
) -> None:
    fig, axes = plt.subplots(8, 5, figsize=(8, 11), squeeze=False)
    fig.suptitle(
        f"pop {pop_size}    "
        f"wGCP solution {wgcp_meta['solution_index']} "
        f"({wgcp_meta['compatibility']}/20 objectives >= 0.5)    "
        f"sGCP solution {sgcp_meta['solution_index']} "
        f"({sgcp_meta['compatibility']}/20 objectives >= 0.25)",
        fontsize=8,
    )
    for block, method in enumerate(("wGCP", "sGCP")):
        face, edge = METHOD_COLORS[method]
        for index, product in enumerate(products):
            axis = axes[block * 4 + index // 5][index % 5]
            wildtype_band, designed_band = envelopes[method][index]
            wildtype_rings = envelope_rings(wildtype_band)
            designed_rings = envelope_rings(designed_band)
            draw_fill(axis, wildtype_rings, WT_COLOR, 2)
            draw_fill(axis, designed_rings, face, 3)
            draw_outline(axis, wildtype_rings, WT_EDGE, 4)
            draw_outline(axis, designed_rings, edge, 5)
            axis.set_title(str(product["product_key"]), fontsize=6, pad=2)
            axis.tick_params(labelsize=5, length=2, pad=1)
            set_phenotype_limits(axis)
            if index % 5 == 0:
                axis.set_ylabel("Yield (Cmol/Cmol)", fontsize=6)
            if block == 1 and index // 5 == 3:
                axis.set_xlabel("Growth rate (1/h)", fontsize=6)
    fig.text(0.015, 0.70, "wGCP", rotation=90, va="center", fontsize=8)
    fig.text(0.015, 0.30, "sGCP", rotation=90, va="center", fontsize=8)
    fig.legend(
        handles=[
            Patch(facecolor=WT_COLOR, edgecolor=WT_EDGE, label="WT"),
            Patch(facecolor=WGCP_COLOR, edgecolor=WGCP_EDGE, label="wGCP"),
            Patch(facecolor=SGCP_COLOR, edgecolor=SGCP_EDGE, label="sGCP"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.005),
        ncol=3,
        frameon=True,
        fontsize=8,
    )
    fig.subplots_adjust(left=0.12, right=0.985, top=0.94, bottom=0.055, hspace=0.55, wspace=0.40)
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def write_design_table(path: Path, rows: list[dict[str, object]]) -> None:
    pd.DataFrame(rows).to_csv(path, index=False)


def log_versions() -> None:
    print(f"cobra {cobra.__version__}")
    print(f"optlang {optlang.__version__}")
    print(f"pandas {pd.__version__}")
    print(f"numpy {np.__version__}")
    print(f"points {N_POINTS}")
    print("solver glpk")


def load_run(run: dict[str, object]) -> dict[str, object]:
    pop_size = int(run["pop_size"])
    wgcp_row, wgcp_meta = select_design(pd.read_csv(Path(run["wgcp"])), 0.5)
    sgcp_row, sgcp_meta = select_design(pd.read_csv(Path(run["sgcp"])), 0.25)
    print(
        f"pop {pop_size} wGCP solution {wgcp_meta['solution_index']} "
        f"compatibility {wgcp_meta['compatibility']}/20 "
        f"(tied at max: {wgcp_meta['n_tied_at_max_compatibility']})"
    )
    print(
        f"pop {pop_size} sGCP solution {sgcp_meta['solution_index']} "
        f"compatibility {sgcp_meta['compatibility']}/20 "
        f"(tied at max: {sgcp_meta['n_tied_at_max_compatibility']})"
    )
    return {
        "pop_size": pop_size,
        "wgcp_row": wgcp_row,
        "sgcp_row": sgcp_row,
        "wgcp_meta": wgcp_meta,
        "sgcp_meta": sgcp_meta,
        "envelopes": {"wGCP": [], "sGCP": []},
    }


def main() -> None:
    log_versions()
    started = time.perf_counter()
    mps_to_original = load_reaction_map(CASE_DIR / "rxnidmap.csv")
    products = load_products(mps_to_original)
    runs = [load_run(run) for run in RUNS]
    parent = cobra.io.load_json_model(PARENT_JSON)
    parent.solver = "glpk"
    stoich = parent_stoichiometry(parent)
    for product in products:
        case_id = str(product["case_id"])
        network_stoich, network_bounds = remap_to_original(
            *parse_mps(CASE_DIR / f"{case_id}.mps"), mps_to_original
        )
        wildtype, _new_ids, product_carbon = build_network_model(
            parent, stoich, network_stoich, network_bounds, str(product["product_id"])
        )
        original_floor = relax_biomass_lower_bound(wildtype)
        print(
            f"{product['product_key']}: product {product['product_id']} C{product_carbon}, "
            f"biomass lb {original_floor} -> 0",
            flush=True,
        )
        tick = time.perf_counter()
        wildtype_envelope = compute_envelope(wildtype, str(product["product_id"]))
        require_feasible(wildtype_envelope, f"{product['product_key']} wild-type")
        if product["product_key"] == "etoh_pdc":
            check_ethanol_wildtype(wildtype_envelope, product_carbon)
        for run in runs:
            for method, row_key in (("wGCP", "wgcp_row"), ("sGCP", "sgcp_row")):
                run["envelopes"][method].append(
                    mutant_envelope(
                        wildtype,
                        product,
                        run[row_key],
                        wildtype_envelope,
                        f"pop {run['pop_size']} {method}",
                    )
                )
        print(f"  envelopes {time.perf_counter() - tick:.1f}s", flush=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    design_rows: list[dict[str, object]] = []
    for run in runs:
        pop_size = int(run["pop_size"])
        figure_path = FIGURE_DIR / f"phenotype_space_ecoli_gem_glpk_modcell3_pop{pop_size}.png"
        plot_figure(
            products,
            run["envelopes"],
            run["wgcp_meta"],
            run["sgcp_meta"],
            pop_size,
            figure_path,
        )
        print(f"wrote {figure_path}")
        for method, meta_key in (("wGCP", "wgcp_meta"), ("sGCP", "sgcp_meta")):
            design_rows.append({"pop_size": pop_size, "method": method, **run[meta_key]})
    table_path = FIGURE_DIR / "phenotype_space_selected_designs.csv"
    write_design_table(table_path, design_rows)
    print(f"wrote {table_path}")
    print(f"elapsed {time.perf_counter() - started:.1f}s")


if __name__ == "__main__":
    main()
