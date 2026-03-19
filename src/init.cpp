/* Routines to allocate/free  and initialize objects */

#include <cstdlib>
#include <algorithm>
#include <memory>
#include "modcell.h"

void allocate_population(MCproblem *mcp,  Population *pop, size_t pop_size);
void allocate_individual(MCproblem *mcp,  Individual *indv);
void free_population(MCproblem *mcp, Population *pop);
void free_individual(MCproblem *mcp, Individual *indv);

void set_random_population(MCproblem *mcp, Population *pop);
void set_random_individual(MCproblem *mcp,  Individual *indv);
void set_blank_population(MCproblem *mcp, Population *pop);
void set_blank_individual(MCproblem *mcp,  Individual *indv);

/* Allocate all sub-arrays inside an MCproblem for n_models production networks
 * and n_vars candidate reactions.  Must be called before using any other MCproblem
 * fields.  Each LPproblem in mcp->lps gets its own solver instance via
 * solver_create_problem(), which creates an empty GLPK or Gurobi problem object. */
void
allocate_MCproblem(MCproblem *mcp, unsigned int n_models, size_t n_vars)
{
    mcp->n_models = n_models;
    mcp->n_vars = n_vars;

    mcp->individual2id = static_cast<char**>(malloc(n_vars * sizeof *mcp->individual2id));
    mcp->model_names = static_cast<char**>(malloc(n_models * sizeof *mcp->model_names));

    LPproblem *lp;
    mcp->lps = static_cast<LPproblem*>(malloc(n_models * sizeof(LPproblem)));
    for (int k=0; k < static_cast<int>(n_models); k++) {
        lp = &(mcp->lps[k]);
        lp->solver = solver_create_problem();
        lp->cand_col_idx = static_cast<int*>(malloc(n_vars * sizeof(*lp->cand_col_idx)));
        lp->cand_og_lb = static_cast<double*>(malloc(n_vars * sizeof(*lp->cand_og_lb)));
        lp->cand_og_ub = static_cast<double*>(malloc(n_vars * sizeof(*lp->cand_og_ub)));
        lp->cand_col_type = static_cast<int*>(malloc(n_vars * sizeof(*lp->cand_col_type)));
    }
}


/* Allocate a population of pop_size individuals.  pop->size is set to pop_size and
 * each Individual is allocated via allocate_individual(). */
void
allocate_population(MCproblem *mcp,  Population *pop, size_t pop_size)
{
    pop->size = pop_size;
    pop->indv = static_cast<Individual*>(malloc(pop->size*sizeof(Individual)));
    for (int i=0; i < static_cast<int>(pop->size); i++)
        allocate_individual(mcp, &(pop->indv[i]));
}

void
allocate_individual(MCproblem *mcp,  Individual *indv)
{
    indv->deletions = static_cast<bool*>(malloc(mcp->n_vars * sizeof(indv->deletions)));
    if (mcp->use_modules)
        indv->modules = static_cast<bool*>(malloc(mcp->n_models * mcp->n_vars * sizeof(indv->modules)));
    indv->objectives = static_cast<double*>(malloc(mcp->n_models * sizeof(indv->objectives)));
    indv->penalty_objectives = static_cast<double*>(malloc(mcp->n_models * sizeof(indv->penalty_objectives)));
}


void
free_population(MCproblem *mcp, Population *pop)
{
    for (int i=0; i < static_cast<int>(pop->size); i++)
        free_individual(mcp, &(pop->indv[i]));
    free(pop->indv);
}


void
free_individual(MCproblem *mcp, Individual *indv)
{
    free(indv->deletions);
    if (mcp->use_modules)
        free(indv->modules);
    free(indv->objectives);
    free(indv->penalty_objectives);
}


/* Sets individual variables randomly while  meeting constraints  */
void
set_random_individual(MCproblem *mcp,  Individual *indv)
{
    int i,k;
    std::unique_ptr<int[]> deleted_rxns(new int[mcp->alpha]);

    /* init deletions - use std::fill for better performance */
    std::fill(indv->deletions, indv->deletions + mcp->n_vars, !DELETED_RXN);
    for (i = 0; i < static_cast<int>(mcp->alpha); i++) {
        deleted_rxns[i] = static_cast<int>(pcg32_boundedrand(mcp->n_vars));
        indv->deletions[deleted_rxns[i]] = DELETED_RXN;
    }
    /* Initialize module reactions: insert exactly one randomly chosen module reaction
     * per production network regardless of beta.  Starting with fewer modules than
     * the maximum avoids over-modularized initial individuals and empirically leads
     * to better convergence; the MOEA can add more modules through mutation. */
    if (mcp->use_modules) {
        // Initialize all modules to !MODULE_RXN in one operation
        std::fill(indv->modules, indv->modules + mcp->n_models * mcp->n_vars, !MODULE_RXN);
        // Set one module reaction per model
        for (k = 0; k < static_cast<int>(mcp->n_models); k++) {
            indv->modules[k*mcp->n_vars + deleted_rxns[static_cast<int>(pcg32_boundedrand(mcp->alpha))]] = MODULE_RXN;
        }
     }
    calculate_objectives(mcp, indv);
}

/* Initialize an individual to the wild-type state: no deletions, no modules, and
 * objectives set to UNKNOWN_OBJ.  Used to safely initialize buffers before they
 * are filled (e.g., offspring before crossover/mutation, or MPI receive buffers
 * before migration completes). */
void
set_blank_individual(MCproblem *mcp,  Individual *indv)
{
    int k;
    /* init deletions - use std::fill for better performance */
    std::fill(indv->deletions, indv->deletions + mcp->n_vars, !DELETED_RXN);
    /* init modules */
    if (mcp->use_modules) {
        std::fill(indv->modules, indv->modules + mcp->n_models * mcp->n_vars, !MODULE_RXN);
     }
    for (k = 0; k < static_cast<int>(mcp->n_models); k++) {
        indv->objectives[k] = UNKNOWN_OBJ;
        indv->penalty_objectives[k] = UNKNOWN_OBJ;
    }
}


void
set_random_population(MCproblem *mcp, Population *pop)
{
    for (int i=0; i < static_cast<int>(pop->size); i++)
        set_random_individual(mcp, &(pop->indv[i]));
}

void
set_blank_population(MCproblem *mcp, Population *pop)
{
    for (int i=0; i < static_cast<int>(pop->size); i++)
        set_blank_individual(mcp, &(pop->indv[i]));
}
