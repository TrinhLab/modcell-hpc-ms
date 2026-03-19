/* Core MOEA implementation: NSGA-II with island-model parallelization via MPI.
 * Relies heavily on the genetic operators and fitness functions in functions.cpp.
 * Islands exchange individuals asynchronously (non-blocking MPI_Isend/Irecv) at a
 * configurable migration interval to maintain diversity across processing elements. */

#include <cstdlib>
#include <ctime>
#include <memory>
#include <algorithm>
#include "utlist.h"
#include "modcell.h"

void run_moea(MCproblem *mcp, Population *parent_population);
void selection_and_variation(MCproblem *mcp, Population *core_population, Population *offspring_population);
void evaluate_population(MCproblem *mcp, Population *population);
void environmental_selection(MCproblem *mcp, Population *parent_population, Population *offspring_population, Population *combined_population);
Individual * tournament_k2(MCproblem *mcp, Individual *indv1, Individual *indv2);
void add_individuals(MCproblem *mcp, Population *combined_pop, Population *parent_pop, item *head_fi, unsigned int fi_size, unsigned int *individuals_added);
void set_inf_crowding(MCproblem *mcp, Population *population);
void assign_crowding_distance(MCproblem *mcp, Population *pop, item *head_fi, unsigned int fi_size);

extern int mpi_pe, mpi_comm_size;

void migration_initiate(MCproblem *mcp, Population *parent_population, Population *send_population, Population *receive_population, int *send_idx, int *receive_idx);
int migration_status(MCproblem *mcp);
void migration_complete(MCproblem *mcp, Population *parent_population, Population *receive_population, int *receive_idx);
void migration_cancel(MCproblem *mcp);

/* Macros */
#define FREE_LIST(list_head) \
    DL_FOREACH_SAFE(list_head,elt,tmp) { \
      DL_DELETE(list_head,elt); \
      free(elt); \
    };

/* Globals */
#define N_CORE_CALLS 8 /* Number of MPI messages (send and receive)*/
#define N_MODULE_CALLS 2
MPI_Request requests[N_CORE_CALLS], requests_m[N_MODULE_CALLS];
MPI_Status statuses[N_CORE_CALLS], statuses_m[N_MODULE_CALLS];

/*Function definitions */

/* Main NSGA-II evolutionary loop.  Each generation:
 *   1. selection_and_variation(): binary tournament + crossover + mutation
 *   2. evaluate_population():     LP solve for each offspring individual
 *   3. environmental_selection(): non-dominated sorting + crowding distance,
 *      keeping the best population_size individuals from parent \u222a offspring
 *   4. (optional) migration:      asynchronous island-to-island individual exchange
 *
 * Terminates when max_run_time (wall clock) or n_generations is exceeded.
 * Note: the combined population (parent \u222a offspring) is fully allocated and copied
 * rather than represented via index indirection \u2014 simple but uses 2\u00d7 population memory. */
void
run_moea(MCproblem *mcp, Population *parent_population)
{
    Population *offspring_population = static_cast<Population*>(malloc(sizeof(Population)));
    Population *combined_population = static_cast<Population*>(malloc(sizeof(Population)));
    allocate_population(mcp, offspring_population, mcp->population_size);
    allocate_population(mcp, combined_population, 2*mcp->population_size);

    Population *send_population = static_cast<Population*>(malloc(sizeof(Population)));
    Population *receive_population = static_cast<Population*>(malloc(sizeof(Population)));
    allocate_population(mcp, send_population, mcp->migration_size);
    allocate_population(mcp, receive_population, mcp->migration_size);
    // Use unique_ptr for automatic memory management - prevents leaks
    std::unique_ptr<int[]> send_idx(new int[mcp->migration_size]);
    std::unique_ptr<int[]> receive_idx(new int[mcp->migration_size]);

    unsigned int n_generations = 0;
    double run_time = 0;

    /* Avoid uninitialized individuals  */
    set_blank_population(mcp, offspring_population);
    set_blank_population(mcp, combined_population);
    set_blank_population(mcp, send_population);
    set_blank_population(mcp, receive_population);

    clock_t begin = clock();
    evaluate_population(mcp, parent_population);
    n_generations++;

    set_inf_crowding(mcp, parent_population);
    set_inf_crowding(mcp, offspring_population);

    int done = 0;
    int active_migration = 0;
    while(!done) {

        /* Core procedure */
        selection_and_variation(mcp, parent_population, offspring_population);
        evaluate_population(mcp, offspring_population);
        environmental_selection(mcp, parent_population, offspring_population, combined_population);

        /* Migration */
        if (mpi_comm_size > 1) {
            if (active_migration) {
                if (migration_status(mcp)) {
                    migration_complete(mcp, parent_population, receive_population, receive_idx.get());
                    active_migration = 0;
                    if (mcp->verbose) printf("...PE: %i end migration: %.0fs ...\n", mpi_pe, (double)(clock() - begin) / CLOCKS_PER_SEC);
                }
            }
            else if ( n_generations % mcp->migration_interval == 0)  {
                migration_initiate(mcp, parent_population, send_population, receive_population, send_idx.get(), receive_idx.get());
                active_migration = 1;
                if (mcp->verbose) printf("PE: %i Begin migration: %.0fs ...\n", mpi_pe, (double)(clock() - begin) / CLOCKS_PER_SEC);
            }
        }

        /* Local book keeping */
        n_generations++;

        run_time = (double)(clock() - begin) / CLOCKS_PER_SEC;

        if (mcp->verbose && ( (n_generations-1) % PRINT_INTERVAL == 0))
            printf("PE: %i\t Generation:%i\t Time:%.1fs\n", mpi_pe, n_generations-1, run_time);

        if (run_time > mcp->max_run_time) {
            done = 1;
            if (mcp->verbose) printf("PE: %i\t Run time limit reached \t Time:%.1fs\n", mpi_pe, run_time);
        }
        if (n_generations > mcp->n_generations) {
            done = 1;
            if (mcp->verbose) printf("PE: %i\t Generation limit reached \t Time:%.1fs\n", mpi_pe, run_time);
        }
    }

    /* Avoid errors that seem to occur when PEs desync*/
    MPI_Barrier(MPI_COMM_WORLD);
    if (mpi_pe == 0) printf("Barrier reached, writting populations...\n");

    /* Do not attempt since this can lead to errors in MPI_Cancel (maybe one of the PEs involved is finished?) Also seems to fail if a PE is far ahead of others
    if (active_migration)
        migration_cancel(mcp);
    */

    free_population(mcp, offspring_population);
    free_population(mcp, combined_population);
    free_population(mcp, send_population);
    free_population(mcp, receive_population);
    // send_idx and receive_idx automatically freed by unique_ptr
}



/* Initiate asynchronous migration: post non-blocking sends of migration_size
 * individuals to a target PE and corresponding non-blocking receives from any source.
 *
 * Each individual field (deletions, objectives, penalty_objectives, crowding_distance,
 * and optionally modules) is sent as a separate MPI_Isend/MPI_Irecv pair because MPI
 * cannot natively serialize C structs containing pointer fields.
 *
 * Policy notes:
 *   REPLACE_BOTTOM / REPLACE_SENT: the top-ranked individuals are sent, which assumes
 *     parent_population is already sorted by dominance rank from the previous
 *     environmental_selection() call.
 *   RANDOM: currently falls back to REPLACE_SENT behavior (see send_idx loop).
 *
 * Caution: because receives use MPI_ANY_SOURCE/MPI_ANY_TAG, a slow island can delay
 * migrations on other islands that happen to match its outstanding receives. */
void
migration_initiate(MCproblem *mcp, Population *parent_population, Population *send_population, Population *receive_population, int *send_idx, int *receive_idx)
{
    int target_pe;
    int i, tag = 10;
    Individual *send_indv, *recv_indv;

    /* Message passing topology */ // If it is not dynamic it can be determined outside of this method
    if (mcp->migration_topology == MIGRATION_TOPOLOGY_RING) {
        if (mpi_pe == mpi_comm_size - 1)
            target_pe = 0;
        else
            target_pe = mpi_pe + 1;
    }
    else if (mcp->migration_topology == MIGRATION_TOPOLOGY_RANDOM) {
        /* TODO: Bug — the loop condition is inverted. `while (target_pe != mpi_pe)` exits
         * when target_pe equals mpi_pe (self), so the island always migrates to itself.
         * The correct condition is `while (target_pe == mpi_pe)` to keep re-drawing
         * until a different PE is selected. */
        do {
            target_pe = (int)pcg32_boundedrand(mpi_comm_size);
        } while (target_pe != mpi_pe);
    } else { fprintf (stderr, "error: Invalid migration topology option"); exit(-1); }

    /* Determine individuals to send and receive */
    if (mcp->migration_policy == MIGRATION_POLICY_REPLACE_SENT) {
        for (i=0; i < static_cast<int>(mcp->migration_size); i++) {
            send_idx[i] = i;
            receive_idx[i] = i;
        }
    }
    else if (mcp->migration_policy == MIGRATION_POLICY_REPLACE_BOTTOM) {
        for (i=0; i < static_cast<int>(mcp->migration_size); i++) {
            send_idx[i] = i;
            receive_idx[i] = mcp->population_size - 1 - i;
        }
    }
    else if (mcp->migration_policy == MIGRATION_POLICY_RANDOM) {
        for (i=0; i < static_cast<int>(mcp->migration_size); i++) {
            send_idx[i] = i; (int)pcg32_boundedrand(mcp->population_size);
            receive_idx[i] = send_idx[i];
        }
    } else { fprintf (stderr, "error: Invalid migration policy option"); exit(-1); }


    /* Message exchange */
    for (i=0; i < static_cast<int>(mcp->migration_size); i++) {

        copy_individual(mcp,  &(parent_population->indv[send_idx[i]]), &(send_population->indv[i]));
        send_indv = &(send_population->indv[i]);
        recv_indv = &(receive_population->indv[i]);

        /* Deletions */
        MPI_Isend(send_indv->deletions, mcp->n_vars, MPI_INT, target_pe, tag, MPI_COMM_WORLD, &requests[0] );
        MPI_Irecv(recv_indv->deletions, mcp->n_vars, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &requests[1]);
        /* Objectives */
        MPI_Isend(send_indv->objectives, mcp->n_models, MPI_DOUBLE, target_pe, tag, MPI_COMM_WORLD, &requests[2]);
        MPI_Irecv(recv_indv->objectives, mcp->n_models, MPI_DOUBLE, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &requests[3]);
        /* Penalty_Objectives */
        MPI_Isend(send_indv->penalty_objectives, mcp->n_models, MPI_DOUBLE, target_pe, tag, MPI_COMM_WORLD, &requests[4]);
        MPI_Irecv(recv_indv->penalty_objectives, mcp->n_models, MPI_DOUBLE, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &requests[5]);
        /* Crowding distance */
        MPI_Isend(&(send_indv->crowding_distance), 1, MPI_DOUBLE, target_pe, tag, MPI_COMM_WORLD, &requests[6]);
        MPI_Irecv(&(recv_indv->crowding_distance), 1, MPI_DOUBLE, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &requests[7]);
        /* Module reactions */
        if (mcp->use_modules) {
            MPI_Isend(send_indv->modules, mcp->n_models * mcp->n_vars, MPI_INT, target_pe, tag, MPI_COMM_WORLD, &requests_m[0]);
            MPI_Irecv(recv_indv->modules, mcp->n_models * mcp->n_vars, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &requests_m[1]);
        }
    }
}

int
migration_status(MCproblem *mcp)
{
    int flag = 0;
    int flag_m = !mcp->use_modules; /* If using modules set it to false for it to be proven true, otherwise always true */
    MPI_Testall(N_CORE_CALLS, requests, &flag, statuses);
    if (mcp->use_modules)
        MPI_Testall(N_MODULE_CALLS, requests_m, &flag_m, statuses_m);
    return flag && flag_m;
}

void
migration_complete(MCproblem *mcp, Population *parent_population, Population *receive_population, int *receive_idx)
{
        for (int i=0; i < static_cast<int>(mcp->migration_size); i++)
            copy_individual(mcp,  &(receive_population->indv[i]), &(parent_population->indv[receive_idx[i]]));
}

void
migration_cancel(MCproblem *mcp)
{
    int i;
    for (i=0; i < N_CORE_CALLS; i++)
        MPI_Cancel(&requests[i]);
    if (mcp->use_modules)
        for (i=0; i < N_MODULE_CALLS; i++)
            MPI_Cancel(&requests_m[i]);
}


/* Create a full offspring population via:
 *   1. Binary tournament selection (tournament_k2): for each offspring pair, two pairs
 *      of candidates are drawn at random; the winner of each (by dominance, then
 *      crowding distance, then coin flip) becomes a parent.
 *   2. Two-point crossover between the two selected parents.
 *   3. Bit-flip mutation of each offspring.
 *   4. Module constraint repair (if beta > 0).
 *
 * Note: parent candidates are drawn uniformly at random with replacement, so the same
 * individual can appear in multiple tournaments.  Sampling without replacement could
 * improve diversity but is not currently implemented.
 * Post-condition: offspring_population[i].objectives are NOT evaluated here. */
void
selection_and_variation(MCproblem *mcp, Population *parent_population, Population *offspring_population)
{
    int i;
    Individual *parent1, *parent2;

    /*Tournament selection and crossover*/
    for (i=0; i < static_cast<int>(mcp->population_size); i+=2) {
        parent1 = tournament_k2(mcp, &(parent_population->indv[(int)pcg32_boundedrand(mcp->population_size)]), &(parent_population->indv[(int)pcg32_boundedrand(mcp->population_size)]));
        parent2 = tournament_k2(mcp, &(parent_population->indv[(int)pcg32_boundedrand(mcp->population_size)]), &(parent_population->indv[(int)pcg32_boundedrand(mcp->population_size)]));
        crossover(mcp, parent1, parent2, &(offspring_population->indv[i]), &(offspring_population->indv[i+1]));
    }

    /* Mutation */
    for (i=0; i < static_cast<int>(mcp->population_size); i++)
        mutation(mcp, &(offspring_population->indv[i]));

    /* Constraint enforcement */
    if (mcp->use_modules)
        for (i=0; i < static_cast<int>(mcp->population_size); i++)
            enforce_module_constraints(mcp, &(offspring_population->indv[i]));
}


/* Binary tournament: returns the better of indv1 and indv2 using NSGA-II criteria:
 *   1. Pareto dominance — the dominating individual wins.
 *   2. Crowding distance — if neither dominates, the individual in the less-crowded
 *      region of objective space (higher crowding distance) wins.
 *   3. Random 50/50 coin flip if both criteria are tied. */
Individual *
tournament_k2(MCproblem *mcp, Individual *indv1, Individual *indv2)
{
    int f = find_domination(mcp, indv1, indv2);
    if (f == A_DOMINATES_B)  return (indv1);
    if (f == B_DOMINATES_A) return(indv2);
    if (indv1->crowding_distance > indv2->crowding_distance) return(indv1);
    if (indv2->crowding_distance > indv1->crowding_distance) return(indv2);
    return (pcg32_boundedrand(2) ? indv1 : indv2);
}

/* Assign objective values to each individual */
void
evaluate_population(MCproblem *mcp, Population *population)
{
    for (int i=0; i < static_cast<int>(mcp->population_size); i++)
        calculate_objectives(mcp, &(population->indv[i]));
}

/* NSGA-II environmental selection: fills parent_pop with the best population_size
 * individuals from the combined parent \u222a offspring pool using fast non-dominated
 * sorting (FNDS) and crowding distance.
 *
 * Algorithm:
 *   1. Compute the full O(N^2) domination matrix for combined_pop.
 *   2. Identify Pareto front F1 (individuals dominated by no one).
 *   3. Add complete fronts to parent_pop in rank order (F1, F2, ...) until a front
 *      would overflow the remaining capacity.
 *   4. For the critical overflow front, sort by crowding distance (descending) and
 *      take only as many individuals as needed to fill the population.
 *
 * Uses utlist doubly-linked lists for front bookkeeping; memory freed at cleanup. */
void
environmental_selection(MCproblem *mcp, Population *parent_pop, Population *offspring_pop, Population *combined_pop)
{
    combine_populations(mcp, parent_pop, offspring_pop, combined_pop);

    int i, it1, it2, domflag, is_fi_empty;
    std::unique_ptr<int[]> domination_count(new int[combined_pop->size]());  /* keeps domination count (np, nq) of each individual */
    Individual *p = nullptr, *q = nullptr;
    item *head_sp = nullptr, *head_fi = nullptr, *head_f_next=nullptr, *node, *tmp, *elt, *ref, *elt_p, *elt_q;
    unsigned int individuals_added = 0, fi_size = 0;

    for (it1=0; it1 < static_cast<int>(combined_pop->size); it1++) {
        for (it2=0; it2 < static_cast<int>(combined_pop->size); it2++) {
            p = &(combined_pop->indv[it1]);
            q = &(combined_pop->indv[it2]);

            domflag = find_domination(mcp, p, q);
            if (domflag == A_DOMINATES_B) {
                SAFE_ALLOC(node = static_cast<item*>(malloc(sizeof *node)))
                node->index = it2;
                DL_APPEND(head_sp, node); /* add q to Sp */
            } else if (domflag == B_DOMINATES_A) {
                domination_count[it1]++;
            }
        }
        if (domination_count[it1] == 0) {
            p->rank = 1;
            SAFE_ALLOC(node = static_cast<item*>(malloc(sizeof *node)))
            node->index = it1;
            DL_APPEND(head_fi, node); /* add p to F1 */
            fi_size++;
        }
    }

    add_individuals(mcp, combined_pop, parent_pop, head_fi, fi_size, &individuals_added);
    if(individuals_added == parent_pop->size)
        goto cleanup;

    i = 1; /* Fornt N. */
    is_fi_empty = 0;
    head_f_next = nullptr;
    while (!is_fi_empty) {
        is_fi_empty = 1;
        DL_FOREACH(head_fi, elt_p) {
            DL_FOREACH_SAFE(head_sp, elt_q, tmp) {
                p = &(combined_pop->indv[elt_p->index]);
                q = &(combined_pop->indv[elt_q->index]);

                domination_count[elt_q->index]--;
                if (domination_count[elt_q->index] == 0) {
                    q->rank = i+1;
                    DL_DELETE(head_sp, elt_q);
                    DL_APPEND(head_f_next, elt_q);
                    is_fi_empty=0;
                }
            }
        }
        i +=1;

        /* Overwrite fi with f_next */
        FREE_LIST(head_fi)
        fi_size = 0;
        ref = head_fi;
        DL_FOREACH_SAFE(head_f_next, elt, tmp) {
            DL_DELETE(head_f_next, elt);
            DL_APPEND_ELEM(head_fi, ref, elt);
            ref = elt;
            fi_size++;
        }

        add_individuals(mcp, combined_pop, parent_pop, head_fi, fi_size, &individuals_added);
        if(individuals_added == parent_pop->size)
            goto cleanup;
    }

    /* Free memory */
cleanup:
    FREE_LIST(head_sp);
    FREE_LIST(head_fi);
    FREE_LIST(head_f_next);
}



/* UTLIST: "The comparison function must return an int that is negative, zero, or positive, which specifies whether the first item should sort before, equal to, or after the second item, respectively." (i.e., sort is in ascending order)
 */
Population *g_pop;
int g_k;
int
sortcmp(item *a, item *b)
{
    if (g_pop->indv[a->index].penalty_objectives[g_k] > g_pop->indv[b->index].penalty_objectives[g_k])
        return -1;
    if (g_pop->indv[a->index].penalty_objectives[g_k] < g_pop->indv[b->index].penalty_objectives[g_k])
        return 1;
    //else if (g_pop->indv[a->index].penalty_objectives[g_k] == g_pop->indv[b->index].penalty_objectives[g_k])
    return 0;
}

/* Notes:
 *   - A greater value of crowding distance is better, since the edge individuals to be preserved obtain a crowding distance of INF.
 */
int
sortcrowding(item *a, item *b)
{
    if (g_pop->indv[a->index].crowding_distance > g_pop->indv[b->index].crowding_distance)
        return -1;
    if (g_pop->indv[a->index].crowding_distance < g_pop->indv[b->index].crowding_distance)
        return  1;
    return 0;
}

/* Adds individuals and determines if crowding distance needs to be calculated
 *      - list_head is the list containing a  non-dominated front.
 *      - last_index is the index of the last individual in new_pop.
 * Notes:
 *      - Sorting a list pointer within a function causes errors when trying to free that list. The solution is to work with local copies (or to use a library other than UTLIST). That is also why this function has the crowding_distance calculation embedded instead of in a smaller function
 *      - Alternative metrics can be used instead of crowding distance, such as reference point distance.
 */

void
add_individuals(MCproblem *mcp, Population *combined_pop, Population *parent_pop, item *head_fi_og, unsigned int fi_size, unsigned int *individuals_added)
{
    assert(*individuals_added < parent_pop->size);

    item *head_fi = nullptr, *elt, *node, *tmp;

    /* Create local copy of head_fi */
    DL_FOREACH(head_fi_og, elt) {
        SAFE_ALLOC(node = static_cast<item*>(malloc(sizeof *node)))
        node->index = elt->index;
        DL_APPEND(head_fi, node);
    }

    item *elt_p;

    /* If fi size is above what is needed to fill the pop calculate crowding distance and sort fi by it*/

    if (fi_size > (parent_pop->size - *individuals_added)) {
        item  *elt, *tail_fi;
        int it;
        double fm_max, fm_min;

        DL_FOREACH(head_fi, elt) {
            combined_pop->indv[elt->index].crowding_distance = 0;
        }

        g_pop = combined_pop; /* Passes population to sort funcitons*/
        for(int k=0; k < static_cast<int>(mcp->n_models); k++) {
            g_k = k; /* Passes objective index to sortcmp() */

            DL_SORT(head_fi, sortcmp);
            DL_FOREACH(head_fi, elt) { /* get tail of the list */
                tail_fi = elt;
            }

            combined_pop->indv[head_fi->index].crowding_distance = INF;
            combined_pop->indv[tail_fi->index].crowding_distance = INF;

            fm_max = combined_pop->indv[head_fi->index].penalty_objectives[k];
            fm_min = combined_pop->indv[tail_fi->index].penalty_objectives[k];

            if (fm_max != fm_min) { /* Avoid calculating c.d. with 0 division */
                it = 0;
                DL_FOREACH(head_fi, elt) {
                    if ( (it > 0) && (it < static_cast<int>(fi_size) - 1) ){
                        combined_pop->indv[elt->index].crowding_distance = combined_pop->indv[elt->index].crowding_distance
                            + ( combined_pop->indv[elt->next->index].penalty_objectives[k]
                            - combined_pop->indv[elt->prev->index].penalty_objectives[k] )
                            / (fm_max - fm_min);
                    }
                    it++;
                }
            }
        }

        /* Sort fi_size by crowding distance */
        DL_SORT(head_fi, sortcrowding);
    }

    DL_FOREACH(head_fi, elt_p) {
        copy_individual(mcp,  &(combined_pop->indv[elt_p->index]), &(parent_pop->indv[*individuals_added]));
        *(individuals_added) +=  1;
        if (*individuals_added == parent_pop->size)
            return;
    }

    FREE_LIST(head_fi); /* free local copy of head_fi */

}

/* Makes sure that crowding distance is assigned for tournament selection */
void
set_inf_crowding(MCproblem *mcp, Population *population)
{
    for (int i=0; i < static_cast<int>(mcp->population_size); i++){
        population->indv[i].crowding_distance = INF;
    }
}


int mpi_comm_size;
int mpi_pe;
