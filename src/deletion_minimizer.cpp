/* Removes futile deletions that meet alpha constraint but do not enhance the design objective
 * Interface is similar to module_minimizer.cpp method
 */

#include <cstdlib>
#include <cmath>
#include <memory>
#include <vector>
#include "modcell.h"
#include "lp_solver_interface.h"

void minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k,
                        int fast_deletions, int verify_fast_deletions);
void minimize_deletions_indv(MCproblem *mcp, Individual *indv, Individual *tindv, int priority_k,
                             int fast_deletions, int verify_fast_deletions);


/* Main method */
void
minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k,
                   int fast_deletions, int verify_fast_deletions)
{
    Population *test_population = new Population();
    allocate_population(mcp, test_population, mcp->population_size);

    std::vector<int> owned = assigned_indices(static_cast<int>(mcp->population_size),
                                              mpi_pe, mpi_comm_size);

    /* Parallel over individuals: each thread processes a separate indv[i].
     * minimize_deletions_indv state (duals_dirty, mismatch_count, etc.) lives
     * on the stack and is naturally thread-private.
     * calculate_objectives contains an inner OMP region; nested parallelism is
     * off by default (OMP_NESTED=false), so that inner region runs serially
     * inside each thread, which is safe and avoids oversubscription. */
    const int n_owned = static_cast<int>(owned.size());
    for (int ii = 0; ii < n_owned; ii++) {
        int i = owned[ii];
        calculate_objectives(mcp, &(parent_population->indv[i]));
        copy_individual(&(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("PE:%d Individual:%d\t", mpi_pe, i);
        minimize_deletions_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]),
                                priority_k, fast_deletions, verify_fast_deletions);
    }

    gather_minimized_population(mcp, parent_population, owned);

    free_population(mcp, test_population);
    delete test_population;
}

static bool test_restore_deletion(MCproblem *mcp, Individual *tindv, int j, int priority_k,
                                  const double *orig_objectives, int *change_bound)
{
    tindv->deletions[j] = !DELETED_RXN;

    if (priority_k >= 0) {
        calculate_objective(mcp, tindv, priority_k, change_bound);
        if (tindv->objectives[priority_k] + OBJ_TOL < orig_objectives[priority_k]) {
            tindv->deletions[j] = DELETED_RXN;
            return false;
        }
        return true;
    }
    bool keep_deleted = false;
#pragma omp parallel if(static_cast<int>(mcp->n_models) > 1)
    {
        std::unique_ptr<int[]> thread_change_bound(new int[mcp->n_vars]);
#pragma omp for schedule(dynamic)
        for (int k=0; k < static_cast<int>(mcp->n_models); k++) {
            if (keep_deleted) continue;

            calculate_objective(mcp, tindv, k, thread_change_bound.get());
            if (tindv->objectives[k] + OBJ_TOL < orig_objectives[k]) {
#pragma omp atomic write
                keep_deleted = true;
            }
        }
    }

    if (keep_deleted) {
        tindv->deletions[j] = DELETED_RXN;
        return false;
    }
    return true;
}

/* Minimize deletions of an individual */
void
minimize_deletions_indv(MCproblem *mcp, Individual *indv, Individual *tindv, int priority_k,
                        int fast_deletions, int verify_fast_deletions)
{
    int j,k,original_deletions=0,new_deletions=0;
    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    std::unique_ptr<double[]> growth_dual(new double[mcp->n_vars]());
    int mismatch_count = 0;

    std::unique_ptr<double[]> orig_objectives(new double[mcp->n_models]);
    for (k=0; k < static_cast<int>(mcp->n_models); k++)
        orig_objectives[k] = indv->objectives[k];

    if (mcp->verbose) {
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->deletions[j] == DELETED_RXN)
                original_deletions++;
        }
    }

    const bool use_fast = fast_deletions && priority_k >= 0
                          && solver_get_type() != SOLVER_SCIP;

    bool duals_dirty = true;

    for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
        if (indv->deletions[j] != DELETED_RXN)
            continue;

        if (use_fast) {
            if (duals_dirty) {
                calculate_objective(mcp, tindv, priority_k, change_bound.get(),
                                    nullptr, nullptr, growth_dual.get());
                duals_dirty = false;
            }

            if (std::fabs(growth_dual[j]) > DUAL_TOL) {
                /* Binding deletion constraint: keep deleted */
                tindv->deletions[j] = DELETED_RXN;
                continue;
            }

            if (verify_fast_deletions) {
                bool shortcut_restore = true;
                bool full_restore = test_restore_deletion(mcp, tindv, j, priority_k,
                                                          orig_objectives.get(), change_bound.get());
                if (shortcut_restore != full_restore) {
                    mismatch_count++;
                    if (mcp->verbose)
                        printf("MISMATCH: reaction=%s network=%d\n",
                               mcp->individual2id[j].c_str(), priority_k);
                }
                if (full_restore)
                    duals_dirty = true;
            } else {
                tindv->deletions[j] = !DELETED_RXN;
                duals_dirty = true;
            }
        } else {
            test_restore_deletion(mcp, tindv, j, priority_k,
                                  orig_objectives.get(), change_bound.get());
        }
    }

    if (verify_fast_deletions && mcp->verbose)
        printf("Fast deletion verify mismatches: %d\n", mismatch_count);

    for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
        indv->deletions[j] = tindv->deletions[j];
        if (mcp->verbose && tindv->deletions[j] == DELETED_RXN)
            new_deletions++;
    }

    calculate_objectives(mcp, indv);
    for (k=0; k < static_cast<int>(mcp->n_models); k++)
        indv->penalty_objectives[k] = indv->objectives[k];

    if (mcp->verbose) printf("Original-deletions:%d\tNew-deletions:%d\n", original_deletions, new_deletions);
}

