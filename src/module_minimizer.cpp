/* Removes futile module reactions that meet beta constraint but do not enhance the design objective
 * Interface is the same as main moea.c method
 */

#include <cstdlib>
#include <memory>
#include <vector>
#include "modcell.h"

void minimize_mr(MCproblem *mcp, Population *parent_population);
void minimize_mr_indv(MCproblem *mcp, Individual *indv, Individual *tindv);


/* Main method */
void
minimize_mr(MCproblem *mcp, Population *parent_population)
{
    Population *test_population = new Population();
    allocate_population(mcp, test_population, mcp->population_size);

    std::vector<int> owned = assigned_indices(static_cast<int>(mcp->population_size),
                                              mpi_pe, mpi_comm_size);
    for (int i : owned) {
        reset_lp_warm_start(mcp);
        calculate_objectives(mcp, &(parent_population->indv[i]));
        copy_individual(&(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("PE:%d Individual:%d\t", mpi_pe, i);
        minimize_mr_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]));
    }

    gather_minimized_population(mcp, parent_population, owned);

    free_population(mcp, test_population);
    delete test_population;
}

/* Minimize modules of an individual
 * Notes:
 *      - This method ignores penalty function for alpha.
 *      - Greedy sequential drop-test per module (same logic as legacy modcell).
 *      - Models are processed in parallel via OpenMP; each thread holds a private
 *        Individual copy to avoid vector<bool> bit-packing write races.
 *        Results are collected in plain int/double buffers and written back to
 *        indv sequentially after the parallel region.
 */
void
minimize_mr_indv(MCproblem *mcp, Individual *indv, Individual *tindv)
{
    const int nv = static_cast<int>(mcp->n_vars);
    const int nk = static_cast<int>(mcp->n_models);

    /* Flat int/double result buffers — written sequentially after OMP region */
    std::vector<double> result_obj(nk), result_penalty(nk);
    std::vector<int>    result_modules(static_cast<size_t>(nk * nv));

    for (int k = 0; k < nk; k++) {
        result_obj[k]     = indv->objectives[k];
        result_penalty[k] = indv->penalty_objectives[k];
        for (int j = 0; j < nv; j++)
            result_modules[k*nv + j] = indv->modules[k*nv + j] ? 1 : 0;
    }

    int original_modules = 0, new_modules = 0;

    /* Parallel over models: each thread gets its own local_tindv copy so that
     * concurrent reads/writes to modules[k*nv..] never share a packed word. */
#pragma omp parallel for schedule(dynamic) reduction(+:original_modules,new_modules)
    for (int k = 0; k < nk; k++) {
        std::unique_ptr<int[]> change_bound(new int[nv]);
        std::vector<int> orig_modules_k(nv);

        /* Thread-private scratch individual (deep copy via vector assignment) */
        Individual local_tindv;
        local_tindv.deletions          = tindv->deletions;
        local_tindv.modules            = tindv->modules;
        local_tindv.objectives         = tindv->objectives;
        local_tindv.penalty_objectives = tindv->penalty_objectives;

        double baseline_objective = indv->objectives[k];
        for (int j = 0; j < nv; j++)
            orig_modules_k[j] = indv->modules[k*nv + j] ? 1 : 0;

        double final_objective = baseline_objective;

        for (int j = 0; j < nv; j++) {
            if (indv->modules[k*nv + j] == 1) {
                local_tindv.modules[k*nv + j] = 0;
                calculate_objective(mcp, &local_tindv, k, change_bound.get());
                if (local_tindv.objectives[k] + OBJ_TOL < baseline_objective) {
                    local_tindv.modules[k*nv + j] = 1;
                } else {
                    final_objective = local_tindv.objectives[k];
                }
            }
        }

        /* Primal simplex can return spurious low objectives on degenerate LPs */
        if (final_objective + 1e-5 < baseline_objective) {
            for (int j = 0; j < nv; j++)
                local_tindv.modules[k*nv + j] = orig_modules_k[j];
            final_objective = baseline_objective;
        }

        result_obj[k]     = final_objective;
        result_penalty[k] = final_objective;
        for (int j = 0; j < nv; j++) {
            if (mcp->verbose) {
                original_modules += orig_modules_k[j];
                new_modules      += local_tindv.modules[k*nv + j] ? 1 : 0;
            }
            result_modules[k*nv + j] = local_tindv.modules[k*nv + j] ? 1 : 0;
        }
    }

    /* Write back to indv sequentially — no race risk */
    for (int k = 0; k < nk; k++) {
        indv->objectives[k]         = result_obj[k];
        indv->penalty_objectives[k] = result_penalty[k];
        for (int j = 0; j < nv; j++)
            indv->modules[k*nv + j] = result_modules[k*nv + j];
    }

    if (mcp->verbose)
        printf("Original-modules:%d\tNew-modules:%d\n", original_modules, new_modules);
}
