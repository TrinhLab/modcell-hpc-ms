/* Removes futile deletions that meet alpha constraint but do not enhance the design objective
 * Interface is similar to module_minimizer.cpp method
 */

#include <cstdlib>
#include <cmath>
#include <memory>
#include <vector>
#include "modcell.h"
#include "lp_solver_interface.h"

struct DeletionMinimizerStats {
    int near_zero_skip = 0;
    int objective_revert = 0;
    int empty_revert = 0;
    int futile_modules_cleared = 0;
};

void minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k,
                        int fast_deletions, int verify_fast_deletions);
void minimize_deletions_indv(MCproblem *mcp, Individual *indv, Individual *tindv, int priority_k,
                             int fast_deletions, int verify_fast_deletions,
                             DeletionMinimizerStats *stats);

static int count_deletions(const Individual *indv)
{
    int n = 0;
    for (size_t j = 0; j < indv->deletions.size(); j++)
        if (indv->deletions[j] == DELETED_RXN)
            n++;
    return n;
}

static bool all_objectives_near_zero(const double *orig_objectives, int n_models)
{
    for (int k = 0; k < n_models; k++)
        if (orig_objectives[k] >= MINIMIZER_NEAR_ZERO_TOL)
            return false;
    return true;
}

static bool objectives_degraded(MCproblem *mcp, Individual *indv,
                                const double *orig_objectives, int priority_k)
{
    if (priority_k >= 0) {
        return indv->objectives[priority_k] + MINIMIZER_REVERT_TOL < orig_objectives[priority_k];
    }
    for (int k = 0; k < static_cast<int>(mcp->n_models); k++) {
        if (indv->objectives[k] + MINIMIZER_REVERT_TOL < orig_objectives[k])
            return true;
    }
    return false;
}

static void revert_individual(Individual *indv, const std::vector<bool> &orig_deletions,
                              const double *orig_objectives, int n_models)
{
    indv->deletions = orig_deletions;
    for (int k = 0; k < n_models; k++) {
        indv->objectives[k] = orig_objectives[k];
        indv->penalty_objectives[k] = orig_objectives[k];
    }
}

static int clear_futile_modules(MCproblem *mcp, Individual *indv)
{
    if (!mcp->use_modules)
        return 0;

    int cleared = 0;
    const int nv = static_cast<int>(mcp->n_vars);
    const int nk = static_cast<int>(mcp->n_models);
    for (int j = 0; j < nv; j++) {
        if (indv->deletions[j] == DELETED_RXN)
            continue;
        for (int k = 0; k < nk; k++) {
            if (indv->modules[k * nv + j] == MODULE_RXN) {
                indv->modules[k * nv + j] = !MODULE_RXN;
                cleared++;
            }
        }
    }
    return cleared;
}

static void accumulate_stats(DeletionMinimizerStats *acc, const DeletionMinimizerStats &s)
{
    acc->near_zero_skip += s.near_zero_skip;
    acc->objective_revert += s.objective_revert;
    acc->empty_revert += s.empty_revert;
    acc->futile_modules_cleared += s.futile_modules_cleared;
}

static void print_deletion_minimizer_summary(const DeletionMinimizerStats &total)
{
    if (mpi_pe != 0)
        return;
    printf("Deletion minimizer summary: near_zero_skip=%d objective_revert=%d "
           "empty_revert=%d futile_modules_cleared=%d\n",
           total.near_zero_skip, total.objective_revert, total.empty_revert,
           total.futile_modules_cleared);
}

static void mpi_reduce_stats(DeletionMinimizerStats *local, DeletionMinimizerStats *total)
{
    int local_counts[4] = {
        local->near_zero_skip, local->objective_revert,
        local->empty_revert, local->futile_modules_cleared
    };
    int total_counts[4] = {0, 0, 0, 0};
    MPI_Reduce(local_counts, total_counts, 4, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    total->near_zero_skip = total_counts[0];
    total->objective_revert = total_counts[1];
    total->empty_revert = total_counts[2];
    total->futile_modules_cleared = total_counts[3];
}


/* Main method */
void
minimize_deletions(MCproblem *mcp, Population *parent_population, int priority_k,
                   int fast_deletions, int verify_fast_deletions)
{
    Population *test_population = new Population();
    allocate_population(mcp, test_population, mcp->population_size);

    std::vector<int> owned = assigned_indices(static_cast<int>(mcp->population_size),
                                              mpi_pe, mpi_comm_size);

    DeletionMinimizerStats local_stats;
    const int n_owned = static_cast<int>(owned.size());
    for (int ii = 0; ii < n_owned; ii++) {
        int i = owned[ii];
        reset_lp_warm_start(mcp);
        calculate_objectives(mcp, &(parent_population->indv[i]));
        copy_individual(&(parent_population->indv[i]), &(test_population->indv[i]));
        if (mcp->verbose) printf("PE:%d Individual:%d\t", mpi_pe, i);
        DeletionMinimizerStats indv_stats;
        minimize_deletions_indv(mcp, &(parent_population->indv[i]), &(test_population->indv[i]),
                                priority_k, fast_deletions, verify_fast_deletions,
                                &indv_stats);
        accumulate_stats(&local_stats, indv_stats);
    }

    gather_minimized_population(mcp, parent_population, owned);

    DeletionMinimizerStats total_stats;
    mpi_reduce_stats(&local_stats, &total_stats);
    print_deletion_minimizer_summary(total_stats);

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
                        int fast_deletions, int verify_fast_deletions,
                        DeletionMinimizerStats *stats)
{
    DeletionMinimizerStats local_stats;
    if (stats)
        *stats = local_stats;

    int j,k,original_deletions=0,new_deletions=0;
    std::unique_ptr<int[]> change_bound(new int[mcp->n_vars]);
    std::unique_ptr<double[]> growth_dual(new double[mcp->n_vars]());
    int mismatch_count = 0;

    const int n_models = static_cast<int>(mcp->n_models);
    std::vector<bool> orig_deletions = indv->deletions;
    std::unique_ptr<double[]> orig_objectives(new double[n_models]);
    for (k=0; k < n_models; k++)
        orig_objectives[k] = indv->objectives[k];

    const int orig_deletion_count = count_deletions(indv);

    if (mcp->verbose) {
        for (j=0; j < static_cast<int>(mcp->n_vars); j++) {
            if (indv->deletions[j] == DELETED_RXN)
                original_deletions++;
        }
    }

    if (all_objectives_near_zero(orig_objectives.get(), n_models)) {
        local_stats.near_zero_skip = 1;
        if (stats)
            *stats = local_stats;
        return;
    }

    const bool use_fast = fast_deletions && priority_k >= 0;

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

    bool reverted = false;
    if (objectives_degraded(mcp, indv, orig_objectives.get(), priority_k)) {
        revert_individual(indv, orig_deletions, orig_objectives.get(), n_models);
        local_stats.objective_revert = 1;
        reverted = true;
    } else if (orig_deletion_count > 0 && count_deletions(indv) == 0) {
        revert_individual(indv, orig_deletions, orig_objectives.get(), n_models);
        local_stats.empty_revert = 1;
        reverted = true;
    } else {
        for (k=0; k < n_models; k++)
            indv->penalty_objectives[k] = indv->objectives[k];
        local_stats.futile_modules_cleared = clear_futile_modules(mcp, indv);
    }

    if (mcp->verbose)
        printf("Original-deletions:%d\tNew-deletions:%d%s\n",
               original_deletions, reverted ? orig_deletion_count : new_deletions,
               reverted ? "\t(reverted)" : "");

    if (stats)
        *stats = local_stats;
}
