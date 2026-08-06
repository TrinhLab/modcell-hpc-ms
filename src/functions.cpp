/* MOEA-algorithm-independent building blocks shared by the main NSGA-II loop and
 * the module minimizer.  Includes:
 *   - Genetic operators:  copy_individual, crossover, mutation, enforce_module_constraints
 *   - Fitness evaluation: calculate_objectives(), calculate_objective()
 *   - MOEA utilities:     find_domination(), combine_populations()
 * Note: some fields used here (rank, crowding_distance) are NSGA-II-specific but live
 * in Individual because the same struct is shared across the whole codebase.
 */

#include <cstdlib>
#include <cassert>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <memory>
#include "modcell.h"
#ifdef _OPENMP
#include <omp.h>
#endif

void copy_individual(Individual *indv_source, Individual *indv_dest);
void swap_individual(Individual *indv_a, Individual *indv_b);
void combine_populations(Population *pop1, Population *pop2, Population *combined_pop);
int find_domination(MCproblem *mcp, Individual *indv_a, Individual *indv_b);
void crossover(MCproblem *mcp, Individual *parent1, Individual *parent2, Individual *child1, Individual *child2);
void mutation(MCproblem *mcp, Individual *indv);
void enforce_module_constraints(MCproblem *mcp, Individual *indv);
void calculate_objectives(MCproblem *mcp, Individual *indv);
void calculate_objective(MCproblem *mcp, Individual *indv, int k, int *change_bound,
                       double *out_growth_flux, double *out_nongrowth_flux,
                       double *out_growth_dual);

static long g_lp_solve_count = 0;

long get_lp_solve_count() { return g_lp_solve_count; }
void reset_lp_solve_count() { g_lp_solve_count = 0; }

static void capture_candidate_flux_dual(MCproblem *mcp, LPproblem *lp,
                                        double *out_flux, double *out_dual) {
    if (!out_flux && !out_dual) return;
    for (int j = 0; j < static_cast<int>(mcp->n_vars); j++) {
        int col = lp->cand_col_idx[j];
        if (col == NOT_CANDIDATE) continue;
        if (out_flux) out_flux[j] = solver_get_col_prim(lp->solver, col);
        if (out_dual) out_dual[j] = solver_get_col_dual(lp->solver, col);
    }
}

static bool solve_lp_optimal(LPSolver *solver) {
#pragma omp atomic
    g_lp_solve_count++;
    if (solver_simplex(solver) == 0 && solver_get_status(solver) == SOLVER_OPTIMAL)
        return true;
    solver_reset_basis(solver);
    return solver_simplex(solver) == 0 && solver_get_status(solver) == SOLVER_OPTIMAL;
}

static void restore_deleted_bounds(MCproblem *mcp, LPproblem *lp, int *change_bound) {
    for (int j = 0; j < static_cast<int>(mcp->n_vars); j++)
        if (change_bound[j])
            solver_set_col_bnds(lp->solver, lp->cand_col_idx[j], lp->cand_col_type[j],
                                lp->cand_og_lb[j], lp->cand_og_ub[j]);
}

double normalize_objective(double obj)
{
    if (obj == 0.0)
        return 0.0;
    if (std::fabs(obj) < OBJECTIVE_SNAP_TOL)
        return 0.0;
    return obj;
}

void reset_lp_warm_start(MCproblem *mcp)
{
    for (int k = 0; k < static_cast<int>(mcp->n_models); k++) {
        LPproblem *lp = &(mcp->lps[k]);
        solver_adv_basis(lp->solver);
        solver_simplex(lp->solver);
    }
}


/**
 * Copy genetic information from indv_source to indv_dest.
 *
 * Copies all relevant genetic information from indv_source to indv_dest.
 * This includes the deletion status of each reaction, whether each reaction is
 * used in each module, the objectives and penalty objectives of each model,
 * and the rank and crowding distance of the individual.
 *
 * With std::vector members, this is a simple assignment (vectors handle their own size).
 *
 * @param indv_source The individual to copy from.
 * @param indv_dest The individual to copy to.
 */
void
copy_individual(Individual *indv_source, Individual *indv_dest)
{
    // Vector assignment handles copying all elements and sizes automatically
    indv_dest->deletions = indv_source->deletions;
    indv_dest->modules = indv_source->modules;
    indv_dest->objectives = indv_source->objectives;
    indv_dest->penalty_objectives = indv_source->penalty_objectives;
    
    indv_dest->rank = indv_source->rank;
    indv_dest->crowding_distance = indv_source->crowding_distance;
}


/**
 * Swap two individuals in O(1) time using move semantics.
 * This is used during migration to avoid deep copying when the source buffer
 * can be discarded.
 *
 * @param indv_a First individual to swap.
 * @param indv_b Second individual to swap.
 */
void
swap_individual(Individual *indv_a, Individual *indv_b)
{
    using std::swap;
    
    swap(indv_a->deletions, indv_b->deletions);
    swap(indv_a->modules, indv_b->modules);
    swap(indv_a->objectives, indv_b->objectives);
    swap(indv_a->penalty_objectives, indv_b->penalty_objectives);
    swap(indv_a->rank, indv_b->rank);
    swap(indv_a->crowding_distance, indv_b->crowding_distance);
}


/* Concatenate pop1 (parent) and pop2 (offspring) into combined_pop (pop1 first).
 * combined_pop must be pre-allocated with size == pop1->size + pop2->size.
 * Used in environmental_selection() before non-dominated sorting. */
void
combine_populations(Population *pop1, Population *pop2, Population *combined_pop)
{
    assert(pop1->size() == combined_pop->size()/2);
    assert(pop2->size() == combined_pop->size()/2);

    size_t it, i;

    for (it=0, i=0; i < pop1->size(); i++, it++)
        copy_individual(&(pop1->indv[i]), &(combined_pop->indv[it]));
    for (i=0; i < pop2->size(); i++, it++)
        copy_individual(&(pop2->indv[i]), &(combined_pop->indv[it]));
}

/* Pareto dominance check (all objectives are maximized).
 * Uses penalty_objectives so the alpha over-deletion penalty is respected.
 * Returns:
 *   A_DOMINATES_B  if indv_a is at least as good on all objectives and strictly
 *                  better on at least one.
 *   B_DOMINATES_A  if the reverse holds.
 *   NONDOMINATED   if neither dominates the other (including when both are equal).
 */
int
find_domination(MCproblem *mcp, Individual *indv_a, Individual *indv_b)
{
    int a_dominates_b = 1;
    int b_dominates_a = 1;

    for (size_t i=0; i < mcp->n_models; i++){
        if(indv_a->penalty_objectives[i] > indv_b->penalty_objectives[i])
            b_dominates_a = 0; // can stop if a_dominates_b==0
        if(indv_b->penalty_objectives[i] > indv_a->penalty_objectives[i])
            a_dominates_b = 0; //can stop if 2dominates1==0
    }
    if(a_dominates_b && b_dominates_a) return NONDOMINATED; /* both objective vectors are equal */
    if(a_dominates_b) return A_DOMINATES_B;
    if(b_dominates_a) return B_DOMINATES_A;
    return NONDOMINATED;
}

/* Two point binary crossover of two individuals
 *      - The crossover probability  is evaluated here and if crossoverr is not perform the childs will match the parents
 *      - Crossover on module reactions is done on each model indepently. However, the  crossover  sites are the same that in deletions, given the relation between both variables this is a better way to preserve blocks. This is tricky since it might also be good to be able to get rid of modules.
 */

// Type-safe inline functions replace macros for better debugging and type checking
inline void copy_genes_same_parent(MCproblem *mcp, Individual *parent1, Individual *parent2,
                                    Individual *child1, Individual *child2, int j) {
    child1->deletions[j] = parent1->deletions[j];
    child2->deletions[j] = parent2->deletions[j];
    if (mcp->use_modules) {
        for (size_t k = 0; k < mcp->n_models; k++) {
            child1->modules[k*mcp->n_vars + j] = parent1->modules[k*mcp->n_vars + j];
            child2->modules[k*mcp->n_vars + j] = parent2->modules[k*mcp->n_vars + j];
        }
    }
}

void
crossover(MCproblem *mcp, Individual *parent1, Individual *parent2, Individual *child1, Individual *child2)
{
    int j, k, temp, site1, site2;

    if ( static_cast<double>(pcg32_boundedrand(100))/100 <= mcp->crossover_probability)  {
        site1 = pcg32_boundedrand(mcp->n_vars);
        site2 = pcg32_boundedrand(mcp->n_vars);
        if (site1 > site2) { /* swap variables */
            temp = site1;
            site1 = site2;
            site2 = temp;
        }
        for (j=0; j < site1; j++) {
            copy_genes_same_parent(mcp, parent1, parent2, child1, child2, j);
        }
        for (j=site1; j < site2; j++){
            child1->deletions[j] = parent2->deletions[j];
            child2->deletions[j] = parent1->deletions[j];
            if (mcp->use_modules) {
                for (k=0; k < static_cast<int>(mcp->n_models); k++) {
                    child1->modules[k*mcp->n_vars + j] = parent2->modules[k*mcp->n_vars + j];
                    child2->modules[k*mcp->n_vars + j] = parent1->modules[k*mcp->n_vars + j];
                }
            }
        }
        for (j=site2; j < static_cast<int>(mcp->n_vars); j++){
            copy_genes_same_parent(mcp, parent1, parent2, child1, child2, j);
        }
    } else { /* No crossover is done */
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            copy_genes_same_parent(mcp, parent1, parent2, child1, child2, j);
        }
    }
}


/* Bit-flip mutation applied independently to the deletion array and to each
 * production network's module array.  Each array is mutated with probability
 * mutation_probability by flipping one randomly chosen bit.  The deletion array
 * and module arrays are mutated independently, so a module reaction can be toggled
 * without affecting the deletion status of the same reaction (and vice versa). */
void
mutation(MCproblem *mcp, Individual *indv)
{
    int k, site;

    if ( static_cast<double>(pcg32_boundedrand(100))/100 <= mcp->mutation_probability)  {
        site = pcg32_boundedrand(mcp->n_vars);
        indv->deletions[site] = !indv->deletions[site];
    }

    if (mcp->use_modules) {
        for (k=0; k < static_cast<int>(mcp->n_models); k++) {
            if ( static_cast<double>(pcg32_boundedrand(100))/100 <= mcp->mutation_probability)  {
                site = pcg32_boundedrand(mcp->n_vars);
                indv->modules[k*mcp->n_vars + site] = !indv->modules[k*mcp->n_vars + site];
            }
        }
    }
}


/* Repair operator: enforces two hard constraints on module reactions that crossover
 * and mutation may violate.
 *   1. A module reaction must also be a deleted reaction (a reaction can only be
 *      "re-inserted" as a module if it was first removed from the chassis).
 *      Any module that no longer has a corresponding deletion is cleared.
 *   2. Each production network may have at most beta module reactions.  If the
 *      count exceeds beta, excess modules are removed by random selection (without
 *      replacement) until the constraint is met.
 * Note: pcg32_boundedrand does not guarantee unique draws in one pass, so excess
 * removal uses rejection sampling rather than a shuffled index pick. */
void
enforce_module_constraints(MCproblem *mcp, Individual *indv)
{
    int i, j, k, n_module_rxn, module_diff, n_removed_module, target;
    int module_rxn_idx[MAX_MODULES] = {-1}, is_removed_module[MAX_MODULES] = {-1};

   /*  Removes modules that are not deletions */
    for (k=0; k < static_cast<int>(mcp->n_models); k++) {
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if ( (indv->deletions[j] == !DELETED_RXN) && (indv->modules[k*mcp->n_vars + j] == MODULE_RXN)) {
                indv->modules[k*mcp->n_vars + j] = !MODULE_RXN;
            }
        }
    }

    for (k=0; k < static_cast<int>(mcp->n_models); k++) {
        /* Identify module reactions */ //optimization: this could be merged with the above loop and likely minimize some calculations
        n_module_rxn = 0;
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->modules[k*mcp->n_vars + j] == MODULE_RXN) {
                module_rxn_idx[n_module_rxn] = j;
                n_module_rxn++;
            }
        }
        /* Randomly remove additional modules */
        module_diff = n_module_rxn - mcp->beta;
        if(module_diff > 0) {
            for (i=0; i < module_diff; i++) /* Reset removed modules */
                is_removed_module[i] = 0;
            n_removed_module = 0;
            while (module_diff != n_removed_module) {
                target = pcg32_boundedrand(module_diff);
                if (is_removed_module[target] == 0) {
                    is_removed_module[target] = 1;
                    n_removed_module++;
                    indv->modules[k*mcp->n_vars + module_rxn_idx[target]] = 0; /* apply removal */
                }
            }
        }
    }
}

void compute_no_deletion_objectives(MCproblem *mcp)
{
    Individual tmp;
    tmp.deletions.assign(mcp->n_vars, !DELETED_RXN);
    if (mcp->use_modules)
        tmp.modules.assign(mcp->n_models * mcp->n_vars, 0);
    tmp.objectives.resize(mcp->n_models);
    tmp.penalty_objectives.resize(mcp->n_models);

    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    for (int k = 0; k < static_cast<int>(mcp->n_models); k++) {
        calculate_objective(mcp, &tmp, k, change_bound.get());
        mcp->lps[k].no_deletion_objective = normalize_objective(tmp.objectives[k]);
    }
}

/* Evaluate all n_models production networks for one individual and store results
 * in indv->objectives[k] and indv->penalty_objectives[k] for k = 0..n_models-1.
 *
 * Short-circuits to the precomputed no_deletion_objective when no reactions are
 * deleted, avoiding unnecessary LP solves for the wild-type case.
 *
 * Penalty: if the total number of deletions exceeds alpha, penalty_objectives[k]
 * is set to objectives[k] / n_deletions, penalizing over-deletion.  This allows
 * individuals that violate the alpha constraint to survive in the population at
 * reduced fitness, guiding evolution toward alpha-feasible solutions.
 *
 * Notes:
 *   - The objective type (wGCP / sGCP) is read from the .param file at startup;
 *     this function dispatches to the appropriate LP formulation in calculate_objective().
 *   - Optimization opportunity: a hash table of previously evaluated designs could
 *     avoid redundant LP solves for identical individuals. */
void
calculate_objectives(MCproblem *mcp, Individual *indv)
{
    LPproblem *lp;
    int j, k, n_deletions = 0;

    /* Preliminary evaluation */
    for (j=0; j < static_cast<int>(mcp->n_vars); j++)
        if(indv->deletions[j] == DELETED_RXN)
            n_deletions++;

    if (n_deletions == 0) { /* Avoid further evaluation */
        for (k=0; k < static_cast<int>(mcp->n_models); k++) {
            lp = &(mcp->lps[k]);
            indv->objectives[k] = lp->no_deletion_objective;
            indv->penalty_objectives[k] = lp->no_deletion_objective;
        }
        return;
    }

    /* Objective calculation — parallel over k; each lps[k] has its own solver */
#pragma omp parallel if(static_cast<int>(mcp->n_models) > 1)
    {
        std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
#pragma omp for schedule(static)
        for (k = 0; k < static_cast<int>(mcp->n_models); k++) {
            calculate_objective(mcp, indv, k, change_bound.get());
            if (n_deletions > static_cast<int>(mcp->alpha))
                indv->penalty_objectives[k] = normalize_objective(indv->objectives[k] / n_deletions);
            else
                indv->penalty_objectives[k] = indv->objectives[k];
        }
    }
}

/* Compute the design objective for production network k and store it in
 * indv->objectives[k].  Temporarily modifies LP column bounds to implement the
 * reaction knockouts encoded in indv->deletions, solves the LP, reads the product
 * flux, then restores all modified bounds.
 *
 * Supports two objective types:
 *   wGCP (default): normalized product flux in the growth phase (one LP solve).
 *   sGCP: product of normalized growth-phase and non-growth-phase product fluxes,
 *         requiring two sequential LP solves per network (biomass fixed to 0 in
 *         the second solve to simulate the non-growth phase).
 *
 * change_bound[j] is 1 if reaction j's bounds should be zeroed for this individual
 * (i.e., deleted in the chassis and not re-inserted as a module for network k).
 * The array is pre-allocated by the caller to avoid a malloc per evaluation. */
void calculate_objective(MCproblem *mcp, Individual *indv, int k, int *change_bound,
                         double *out_growth_flux, double *out_nongrowth_flux,
                         double *out_growth_dual) {

    LPproblem *lp;
    int j;
    double rpg, rpng;  /* rpg: product rate in growth phase; rpng: product rate in non-growth phase */
    int orig_bio_col_type;
    double orig_bio_lb, orig_bio_ub;

    lp = &(mcp->lps[k]);

    /* Determine what bounds to change */
    for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
        change_bound[j] = 0;
        if ((lp->cand_col_idx[j] != NOT_CANDIDATE) && (indv->deletions[j] == DELETED_RXN)) {
            change_bound[j] = 1; /* Reaction deleted in the chassis */
            if(mcp->use_modules && (indv->modules[k*mcp->n_vars + j] == 1))
                    change_bound[j] = 0; /* Reaction inserted back as module */
        }
    }

    /* Block bounds for deleted reactions */
    for (j=0; j < static_cast<int>(mcp->n_vars); j++)
        if(change_bound[j])
	    solver_set_col_bnds(lp->solver, lp->cand_col_idx[j], BOUND_FIXED, 0, 0);

    /* Check if sGCP objective is requested and required data is available */
    bool use_sgcp = (mcp->objective_type == "sgcp" || mcp->objective_type == "sGCP")
                    && lp->max_prod_non_growth > 0 && lp->bio_col_idx > 0;

    if (use_sgcp) {
        /* sGCP: growth-phase product (rpg) then min product at biomass=0 (rpng) */

        solver_set_phase(lp->solver, SOLVER_PHASE_GROWTH);
        if (solve_lp_optimal(lp->solver))
            rpg = solver_get_col_prim(lp->solver, lp->prod_col_idx);
        else
            rpg = 0;

        capture_candidate_flux_dual(mcp, lp, out_growth_flux, out_growth_dual);

        if (rpg <= 0.000001) {
            indv->objectives[k] = 0.0;
            restore_deleted_bounds(mcp, lp, change_bound);
            return;
        }

        orig_bio_col_type = solver_get_col_type(lp->solver, lp->bio_col_idx);
        orig_bio_lb = solver_get_col_lb(lp->solver, lp->bio_col_idx);
        orig_bio_ub = solver_get_col_ub(lp->solver, lp->bio_col_idx);

        solver_set_col_bnds(lp->solver, lp->bio_col_idx, BOUND_FIXED, 0.0, 0.0);
        solver_set_min_product_objective(lp->solver, lp->prod_col_idx);
        solver_set_phase(lp->solver, SOLVER_PHASE_NONGROWTH);

        if (solve_lp_optimal(lp->solver))
            rpng = solver_get_col_prim(lp->solver, lp->prod_col_idx);
        else
            rpng = 0;

        capture_candidate_flux_dual(mcp, lp, out_nongrowth_flux, nullptr);

        solver_set_col_bnds(lp->solver, lp->bio_col_idx, orig_bio_col_type, orig_bio_lb, orig_bio_ub);
        solver_restore_objective(lp->solver);
        solver_set_phase(lp->solver, SOLVER_PHASE_GROWTH);

        indv->objectives[k] = (rpg / lp->max_prod_growth) * (rpng / lp->max_prod_non_growth);

    } else {
        /* wGCP: normalized product flux in growth phase */
        solver_set_phase(lp->solver, SOLVER_PHASE_GROWTH);
        if (solve_lp_optimal(lp->solver)) {
            indv->objectives[k] = solver_get_col_prim(lp->solver, lp->prod_col_idx) / lp->max_prod_growth;
            capture_candidate_flux_dual(mcp, lp, out_growth_flux, out_growth_dual);
        } else
            indv->objectives[k] = 0;
    }

    indv->objectives[k] = normalize_objective(indv->objectives[k]);
    restore_deleted_bounds(mcp, lp, change_bound);
}
