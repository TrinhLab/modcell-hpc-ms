/* Removes futile module reactions that meet beta constraint but do not enhance the design objective
 * Interface is the same as main moea.c method
 */

#include <cstdlib>
#include <memory>
#include "modcell.h"

void minimize_mr(MCproblem *mcp, Population *parent_population);
void minimize_mr_indv(MCproblem *mcp, Individual *indv, Individual *tindv);


/* Main method */
void
minimize_mr(MCproblem *mcp, Population *parent_population)
{
    Population *test_population = static_cast<Population*>(malloc(sizeof(Population)));
    allocate_population(mcp, test_population, mcp->population_size);

    for (int i=0; i < static_cast<int>(mcp->population_size); i++) {
        calculate_objectives(mcp, &(parent_population->indv[i])); /* Determine objectives for individual, since these are not parsed from .pop file */
        copy_individual(mcp, &(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("Individual:%d\t",i);
        minimize_mr_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]));
    }

    free_population(mcp, test_population);
}

/* Minimize modules of an individual
 * Notes:
 *      - This method ignores penalty function for alpha.
 */
void
minimize_mr_indv(MCproblem *mcp, Individual *indv, Individual *tindv)
{

    int j,k,original_modules=0,new_modules=0;
    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    double final_objective;
    /* Minimize modules for each objective independently */
    for (k=0; k < static_cast<int>(mcp->n_models); k++) {
        /* Go through each module and drop it, if objective deteriorates add it back and continue, otherwise keep it as dropped */
        final_objective = indv->objectives[k];
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->modules[k*mcp->n_vars + j] == 1) {
                tindv->modules[k*mcp->n_vars + j] = 0;
                calculate_objective(mcp, tindv, k, change_bound.get());
                if(tindv->objectives[k] + OBJ_TOL < indv->objectives[k]) {
                    tindv->modules[k*mcp->n_vars + j] = 1;
                }
                else
                    final_objective = tindv->objectives[k]; // Module was dropped so update objective
            }
        }
        /* Update final individual objective */
        indv->objectives[k] = final_objective;
        indv->penalty_objectives[k] = final_objective; /* Note penalty function is ignored */
        /* Update final individual module */
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (mcp->verbose) {
                original_modules+=indv->modules[k*mcp->n_vars + j];
                new_modules+=tindv->modules[k*mcp->n_vars + j];
            }
            indv->modules[k*mcp->n_vars + j]  = tindv->modules[k*mcp->n_vars + j];
        }
    }
    if (mcp->verbose) printf("Original-modules:%d\tNew-modules:%d\n",original_modules, new_modules);
}

