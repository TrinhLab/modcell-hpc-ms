/* Core MOEA implementation: NSGA-II with island-model parallelization via MPI.
 * Relies heavily on the genetic operators and fitness functions in functions.cpp.
 * Islands exchange individuals asynchronously (non-blocking MPI_Isend/Irecv) at a
 * configurable migration interval to maintain diversity across processing elements. */

#include <cstdlib>
#include <ctime>
#include <memory>
#include <algorithm>
#include <vector>
#include <cstring>
#include "utlist.h"
#include "modcell.h"

void run_moea(MCproblem *mcp, Population *initial_population);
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
 * rather than represented via index indirection — simple but uses 2× population memory. */
void
run_moea(MCproblem *mcp, Population *parent_population)
{
    Population *offspring_population = new Population(mcp->population_size);
    Population *combined_population = new Population(2*mcp->population_size);
    allocate_population(mcp, offspring_population, mcp->population_size);
    allocate_population(mcp, combined_population, 2*mcp->population_size);

    Population *send_population = new Population(mcp->migration_size);
    Population *receive_population = new Population(mcp->migration_size);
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

        if (mcp->verbose && mcp->print_interval > 0
            && ((n_generations - 1) % mcp->print_interval == 0))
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
    delete offspring_population;
    delete combined_population;
    delete send_population;
    delete receive_population;
    // send_idx and receive_idx automatically freed by unique_ptr
}



/* Calculate packed buffer size for one Individual */
static size_t migration_buffer_size(MCproblem *mcp)
{
    size_t size = mcp->n_vars;                           /* deletions - 1 byte per bool */
    if (mcp->use_modules)
        size += mcp->n_models * mcp->n_vars;              /* modules - 1 byte per bool */
    size += mcp->n_models * sizeof(double);                            /* objectives */
    size += mcp->n_models * sizeof(double);                            /* penalty_objectives */
    size += sizeof(double);                                            /* crowding_distance */
    return size;
}

/* Helper to pack vector<bool> into byte buffer */
static void pack_bool_vector(const std::vector<bool> &vec, unsigned char *dest, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        dest[i] = vec[i] ? 1 : 0;
    }
}

/* Helper to unpack byte buffer into vector<bool> */
static void unpack_bool_vector(std::vector<bool> &vec, const unsigned char *src, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        vec[i] = (src[i] != 0);
    }
}

/* Serialize Individual into packed buffer */
static void serialize_individual(MCproblem *mcp, Individual *indv, std::vector<unsigned char> &buf)
{
    size_t offset = 0;
    /* deletions - pack bool vector byte by byte */
    pack_bool_vector(indv->deletions, &buf[offset], mcp->n_vars);
    offset += mcp->n_vars;
    /* modules */
    if (mcp->use_modules) {
        pack_bool_vector(indv->modules, &buf[offset], mcp->n_models * mcp->n_vars);
        offset += mcp->n_models * mcp->n_vars;
    }
    /* objectives */
    memcpy(&buf[offset], indv->objectives.data(), mcp->n_models * sizeof(double));
    offset += mcp->n_models * sizeof(double);
    /* penalty_objectives */
    memcpy(&buf[offset], indv->penalty_objectives.data(), mcp->n_models * sizeof(double));
    offset += mcp->n_models * sizeof(double);
    /* crowding_distance */
    memcpy(&buf[offset], &indv->crowding_distance, sizeof(double));
}

/* Deserialize packed buffer into Individual */
static void deserialize_individual(MCproblem *mcp, Individual *indv, const std::vector<unsigned char> &buf)
{
    size_t offset = 0;
    /* deletions - unpack byte by byte into bool vector */
    unpack_bool_vector(indv->deletions, &buf[offset], mcp->n_vars);
    offset += mcp->n_vars;
    /* modules */
    if (mcp->use_modules) {
        unpack_bool_vector(indv->modules, &buf[offset], mcp->n_models * mcp->n_vars);
        offset += mcp->n_models * mcp->n_vars;
    }
    /* objectives */
    memcpy(indv->objectives.data(), &buf[offset], mcp->n_models * sizeof(double));
    offset += mcp->n_models * sizeof(double);
    /* penalty_objectives */
    memcpy(indv->penalty_objectives.data(), &buf[offset], mcp->n_models * sizeof(double));
    offset += mcp->n_models * sizeof(double);
    /* crowding_distance */
    memcpy(&indv->crowding_distance, &buf[offset], sizeof(double));
}

/* Packed buffer migration request tracking: one request pair per migrant */
static std::vector<MPI_Request> mig_send_requests;
static std::vector<MPI_Request> mig_recv_requests;
static std::vector<std::vector<unsigned char>> mig_send_bufs;
static std::vector<std::vector<unsigned char>> mig_recv_bufs;
static int mig_target_pe = -1;
static int migration_active = 0;  /* Re-entry protection: prevents initiate() while migration in progress */

/* MPI error checking helper: abort on MPI failure to prevent silent corruption */
static void check_mpi_error(int err, const char* func, int pe)
{
    if (err != MPI_SUCCESS) {
        char err_str[MPI_MAX_ERROR_STRING];
        int err_len;
        MPI_Error_string(err, err_str, &err_len);
        fprintf(stderr, "PE %d: MPI error in %s: %s\n", pe, func, err_str);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

/* Initiate asynchronous migration: post non-blocking sends of migration_size
 * individuals to a target PE and corresponding non-blocking receives from an explicit source.
 *
 * Uses a single packed buffer per individual (deletions, modules, objectives,
 * penalty_objectives, crowding_distance) replacing the fragile per-field exchange.
 * Buffers are managed in std::vectors for RAII safety. */
void
migration_initiate(MCproblem *mcp, Population *parent_population, Population *send_population, Population *receive_population, int *send_idx, int *receive_idx)
{
    int target_pe, source_pe;
    int i;

    /* Re-entry protection: prevent initiate while previous migration still active */
    if (migration_active) {
        fprintf(stderr, "PE %d: Error: migration_initiate called with active migration\n", mpi_pe);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    migration_active = 1;

    /* Message passing topology: determine target (send) and source (recv) PEs */
    if (mcp->migration_topology == MIGRATION_TOPOLOGY_RING) {
        /* Send to next PE in ring, receive from previous */
        if (mpi_pe == mpi_comm_size - 1)
            target_pe = 0;
        else
            target_pe = mpi_pe + 1;
        if (mpi_pe == 0)
            source_pe = mpi_comm_size - 1;
        else
            source_pe = mpi_pe - 1;
    }
    else if (mcp->migration_topology == MIGRATION_TOPOLOGY_RANDOM) {
        /* Random target, receive from the PE that happens to send to us */
        do {
            target_pe = (int)pcg32_boundedrand(mpi_comm_size);
        } while (target_pe == mpi_pe);  /* FIXED: was !=, causing self-migration */
        source_pe = MPI_ANY_SOURCE;  /* Cannot know who will send to us in random topology */
    } else { fprintf (stderr, "error: Invalid migration topology option"); exit(-1); }

    mig_target_pe = target_pe;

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
            send_idx[i] = (int)pcg32_boundedrand(mcp->population_size);
            receive_idx[i] = i;  /* Receive into position i */
        }
    } else { fprintf (stderr, "error: Invalid migration policy option"); exit(-1); }

    /* Prepare packed buffers and post single-message exchange per individual */
    size_t buf_size = migration_buffer_size(mcp);
    mig_send_bufs.resize(mcp->migration_size);
    mig_recv_bufs.resize(mcp->migration_size);
    mig_send_requests.resize(mcp->migration_size);
    mig_recv_requests.resize(mcp->migration_size);

    for (i=0; i < static_cast<int>(mcp->migration_size); i++) {
        /* Copy source individual to send buffer population */
        copy_individual(&(parent_population->indv[send_idx[i]]), &(send_population->indv[i]));

        /* Allocate packed buffers */
        mig_send_bufs[i].resize(buf_size);
        mig_recv_bufs[i].resize(buf_size);

        /* Serialize */
        serialize_individual(mcp, &(send_population->indv[i]), mig_send_bufs[i]);

        /* Post single packed-buffer exchange with explicit tag per individual */
        int tag = 100 + i;  /* Unique tag per migrant to avoid message misordering */
        int err;
        err = MPI_Isend(mig_send_bufs[i].data(), static_cast<int>(buf_size), MPI_BYTE,
                        target_pe, tag, MPI_COMM_WORLD, &mig_send_requests[i]);
        check_mpi_error(err, "MPI_Isend", mpi_pe);
        err = MPI_Irecv(mig_recv_bufs[i].data(), static_cast<int>(buf_size), MPI_BYTE,
                        source_pe, tag, MPI_COMM_WORLD, &mig_recv_requests[i]);
        check_mpi_error(err, "MPI_Irecv", mpi_pe);
    }
}

int
migration_status(MCproblem *mcp)
{
    int flag_send = 0, flag_recv = 0;
    int err;
    if (mcp->migration_size == 0) return 1;
    err = MPI_Testall(static_cast<int>(mcp->migration_size), mig_send_requests.data(), &flag_send, MPI_STATUSES_IGNORE);
    check_mpi_error(err, "MPI_Testall (send)", mpi_pe);
    err = MPI_Testall(static_cast<int>(mcp->migration_size), mig_recv_requests.data(), &flag_recv, MPI_STATUSES_IGNORE);
    check_mpi_error(err, "MPI_Testall (recv)", mpi_pe);
    return flag_send && flag_recv;
}

void
migration_complete(MCproblem *mcp, Population *parent_population, Population *receive_population, int *receive_idx)
{
    /* Deserialize received buffers into receive_population, then swap to parent */
    for (int i=0; i < static_cast<int>(mcp->migration_size); i++) {
        deserialize_individual(mcp, &(receive_population->indv[i]), mig_recv_bufs[i]);
        /* Use swap (O(1)) instead of copy (O(N)) since receive buffer can be discarded */
        swap_individual(&(receive_population->indv[i]), &(parent_population->indv[receive_idx[i]]));
    }
    /* Clear migration state */
    mig_send_bufs.clear();
    mig_recv_bufs.clear();
    mig_send_requests.clear();
    mig_recv_requests.clear();
    mig_target_pe = -1;
    migration_active = 0;
}

void
migration_cancel(MCproblem *mcp)
{
    int err;
    for (size_t i=0; i < mig_send_requests.size(); i++) {
        err = MPI_Cancel(&mig_send_requests[i]);
        check_mpi_error(err, "MPI_Cancel (send)", mpi_pe);
    }
    for (size_t i=0; i < mig_recv_requests.size(); i++) {
        err = MPI_Cancel(&mig_recv_requests[i]);
        check_mpi_error(err, "MPI_Cancel (recv)", mpi_pe);
    }
    /* Clear state */
    mig_send_bufs.clear();
    mig_recv_bufs.clear();
    mig_send_requests.clear();
    mig_recv_requests.clear();
    mig_target_pe = -1;
    migration_active = 0;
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
    for (size_t i=0; i < mcp->population_size; i++)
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
    combine_populations(parent_pop, offspring_pop, combined_pop);

    int i, it1, it2, domflag, is_fi_empty;
    std::unique_ptr<int[]> domination_count(new int[combined_pop->size()]());  /* keeps domination count (np, nq) of each individual */
    Individual *p = nullptr, *q = nullptr;
    item *head_sp = nullptr, *head_fi = nullptr, *head_f_next=nullptr, *node, *tmp, *elt, *ref, *elt_p, *elt_q;
    unsigned int individuals_added = 0, fi_size = 0;

    for (it1=0; it1 < static_cast<int>(combined_pop->size()); it1++) {
        for (it2=0; it2 < static_cast<int>(combined_pop->size()); it2++) {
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
    if(individuals_added == parent_pop->size())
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
        if(individuals_added == parent_pop->size())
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
    assert(*individuals_added < parent_pop->size());

    item *head_fi = nullptr, *elt, *node, *tmp;

    /* Create local copy of head_fi */
    DL_FOREACH(head_fi_og, elt) {
        SAFE_ALLOC(node = static_cast<item*>(malloc(sizeof *node)))
        node->index = elt->index;
        DL_APPEND(head_fi, node);
    }

    item *elt_p;

    /* If fi size is above what is needed to fill the pop calculate crowding distance and sort fi by it*/

    if (fi_size > (parent_pop->size() - *individuals_added)) {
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
        copy_individual(&(combined_pop->indv[elt_p->index]), &(parent_pop->indv[*individuals_added]));
        *(individuals_added) +=  1;
        if (*individuals_added == parent_pop->size())
            return;
    }

    FREE_LIST(head_fi); /* free local copy of head_fi */

}

/* Makes sure that crowding distance is assigned for tournament selection */
void
set_inf_crowding(MCproblem *mcp, Population *population)
{
    for (size_t i=0; i < mcp->population_size; i++){
        population->indv[i].crowding_distance = INF;
    }
}


int mpi_comm_size;
int mpi_pe;
