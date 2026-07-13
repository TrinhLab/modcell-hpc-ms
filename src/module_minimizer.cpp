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

    for (int i=0; i < static_cast<int>(mcp->population_size); i++) {
        calculate_objectives(mcp, &(parent_population->indv[i]));
        copy_individual(&(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("Individual:%d\t",i);
        minimize_mr_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]));
    }

    free_population(mcp, test_population);
    delete test_population;
}

/* Minimize modules of an individual
 * Notes:
 *      - This method ignores penalty function for alpha.
 *      - Greedy sequential drop-test per module (same logic as legacy modcell).
 */
void
minimize_mr_indv(MCproblem *mcp, Individual *indv, Individual *tindv)
{

    int j,k,original_modules=0,new_modules=0;
    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    std::vector<int> orig_modules_k;
    double final_objective, baseline_objective;

    /* Minimize modules for each objective independently */
    for (k=0; k < static_cast<int>(mcp->n_models); k++) {
        baseline_objective = indv->objectives[k];
        orig_modules_k.resize(static_cast<size_t>(mcp->n_vars));
        for (j=0; j < static_cast<int>(mcp->n_vars); j++)
            orig_modules_k[static_cast<size_t>(j)] = indv->modules[k*mcp->n_vars + j];

        final_objective = baseline_objective;
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->modules[k*mcp->n_vars + j] == 1) {
                tindv->modules[k*mcp->n_vars + j] = 0;
                calculate_objective(mcp, tindv, k, change_bound.get());
                if (tindv->objectives[k] + OBJ_TOL < baseline_objective) {
                    tindv->modules[k*mcp->n_vars + j] = 1;
                } else {
                    final_objective = tindv->objectives[k];
                }
            }
        }

        /* Primal simplex can return spurious low objectives on degenerate LPs */
        if (final_objective + 1e-5 < baseline_objective) {
            for (j=0; j < static_cast<int>(mcp->n_vars); j++)
                tindv->modules[k*mcp->n_vars + j] = orig_modules_k[static_cast<size_t>(j)];
            final_objective = baseline_objective;
        }

        indv->objectives[k] = final_objective;
        indv->penalty_objectives[k] = final_objective;
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (mcp->verbose) {
                original_modules+=orig_modules_k[static_cast<size_t>(j)];
                new_modules+=tindv->modules[k*mcp->n_vars + j];
            }
            indv->modules[k*mcp->n_vars + j]  = tindv->modules[k*mcp->n_vars + j];
        }
    }
    if (mcp->verbose) printf("Original-modules:%d\tNew-modules:%d\n",original_modules, new_modules);
}
