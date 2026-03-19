/* Removes futile deletions that meet alpha constraint but do not enhance the design objective
 * Interface is similar to module_minimizer.cpp method
 */

#include <cstdlib>
#include <memory>
#include "modcell.h"

void minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k);
void minimize_deletions_indv(MCproblem *mcp, Individual *indv, Individual *tindv, int priority_k);


/* Main method */
void
minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k)
{
    Population *test_population = static_cast<Population*>(malloc(sizeof(Population)));
    allocate_population(mcp, test_population, mcp->population_size);

    for (int i=0; i < static_cast<int>(mcp->population_size); i++) {
        calculate_objectives(mcp, &(parent_population->indv[i])); /* Determine objectives for individual, since these are not parsed from .pop file */
        copy_individual(mcp, &(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("Individual:%d\t",i);
        minimize_deletions_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]), priority_k);
    }

    free_population(mcp, test_population);
}

/* Minimize deletions of an individual
 * Notes:
 *      - This method tries to restore each deletion and checks if any objective deteriorates
 *        compared to the ORIGINAL objectives (constant baseline, not updated mid-loop).
 *        This avoids cascading over-restoration: if the baseline shifted down after each
 *        successful restoration, later comparisons would use a lower threshold and could
 *        incorrectly restore necessary deletions.
 *      - After all deletions are processed, objectives are recalculated once from the
 *        minimized deletion set to produce accurate output.
 */
void
minimize_deletions_indv(MCproblem *mcp, Individual *indv, Individual *tindv, int priority_k)
{
    int j,k,original_deletions=0,new_deletions=0;
    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    bool restore_deletion;

    /* Store original objectives as a fixed comparison baseline.
     * We must NOT update this during the j loop — otherwise each successful
     * restoration lowers the threshold, allowing subsequent deletions to be
     * incorrectly restored (cascading effect). */
    std::unique_ptr<double[]> orig_objectives(new double[mcp->n_models]);
    for (k=0; k < static_cast<int>(mcp->n_models); k++)
        orig_objectives[k] = indv->objectives[k];

    /* Count original deletions */
    if (mcp->verbose) {
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->deletions[j] == DELETED_RXN)
                original_deletions++;
        }
    }

    /* Go through each deletion and try to restore it */
    for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
        if (indv->deletions[j] == DELETED_RXN) {
            /* Try restoring this deletion in the test individual */
            tindv->deletions[j] = !DELETED_RXN;

            /* If a priority network is set, only check that network's objective.
             * Otherwise check all networks — a deletion is kept if it is needed
             * by ANY production network. */
            restore_deletion = true;
            if (priority_k >= 0) {
                /* Priority mode: only check the specified network */
                calculate_objective(mcp, tindv, priority_k, change_bound.get());
                if (tindv->objectives[priority_k] + OBJ_TOL < orig_objectives[priority_k])
                    restore_deletion = false;
            } else {
                /* Default: check all networks */
                for (k=0; k < static_cast<int>(mcp->n_models); k++) {
                    calculate_objective(mcp, tindv, k, change_bound.get());
                    if (tindv->objectives[k] + OBJ_TOL < orig_objectives[k]) {
                        restore_deletion = false;
                        break;
                    }
                }
            }

            if (!restore_deletion) {
                /* Restoring hurt the objective — keep this deletion */
                tindv->deletions[j] = DELETED_RXN;
            }
            /* If restore_deletion = true, tindv->deletions[j] stays !DELETED_RXN */
        }
    }

    /* Copy minimized deletions back to the individual */
    for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
        indv->deletions[j] = tindv->deletions[j];
        if (mcp->verbose && tindv->deletions[j] == DELETED_RXN)
            new_deletions++;
    }

    /* Recalculate objectives once from the final minimized deletion set */
    calculate_objectives(mcp, indv);
    for (k=0; k < static_cast<int>(mcp->n_models); k++)
        indv->penalty_objectives[k] = indv->objectives[k]; /* Penalty function is ignored */

    if (mcp->verbose) printf("Original-deletions:%d\tNew-deletions:%d\n", original_deletions, new_deletions);
}
