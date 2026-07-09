#include "lp_solver_scip.h"
#include "lp_solver_params.h"
#include "scip/scipdefplugins.h"
#include <cstring>
#include <vector>

static void scip_apply_modcell_defaults(SCIP *scip) {
    SCIPsetMessagehdlrQuiet(scip, TRUE);
    SCIPsetIntParam(scip, "display/verblevel", 0);
    /* SCIP 10.x rejects limits/time > 1e20; SCIPreadProb resets to 1e30 internally */
    SCIPsetRealParam(scip, "limits/time", 1e20);
    /* Memory limit: SCIP self-aborts gracefully instead of being OOM-killed (which cascades into MPI UCX crash) */
    SCIPsetRealParam(scip, "limits/memory", 1500.0);
    /* Root node only: pure LP solving, no MIP branching overhead */
    SCIPsetLongintParam(scip, "limits/nodes", 1);
    /* Presolve off: preserves warm-start basis for reoptimization; no presolved copy per re-solve */
    SCIPsetIntParam(scip, "presolving/maxrounds", 0);
    /* Separators off: no cut-pool growth (no benefit for pure-LP FBA) */
    SCIPsetIntParam(scip, "separating/maxrounds", 0);
    SCIPsetIntParam(scip, "separating/maxroundsroot", 0);
    /* Dual simplex: warm-start friendly for bound-change reoptimization */
    SCIPsetCharParam(scip, "lp/initalgorithm", 'd');
    SCIPsetCharParam(scip, "lp/resolvealgorithm", 'd');
}

SCIPSolver::SCIPSolver() : force_fresh_solve_(false), cached_sense_(SCIP_OBJSENSE_MINIMIZE),
                           phase_(SOLVER_PHASE_GROWTH) {
    SCIP_CALL_EXC(SCIPcreate(&scip));
    SCIP_CALL_EXC(SCIPincludeDefaultPlugins(scip));

    if (const char *pf = solver_get_param_file()) {
        SCIP_RETCODE ret = SCIPreadParams(scip, pf);
        if (ret != SCIP_OKAY) {
            fprintf(stderr,
                    "Warning: failed to load SCIP params from %s; "
                    "using built-in defaults.\n",
                    pf);
        }
    }
    scip_apply_modcell_defaults(scip);

    SCIP_CALL_EXC(SCIPcreateProbBasic(scip, "modcell"));
}

SCIPSolver::~SCIPSolver() {
    /*
     * CRITICAL: Cannot throw exceptions from destructor!
     * Use direct SCIPfree without SCIP_CALL_EXC macro
     */
    if (scip) {
        SCIPfree(&scip);
    }
}

int SCIPSolver::read_mps(const char *filename) {
    /* SCIPreadProb signature: SCIPreadProb(scip, filename, extension) - 3 args, extension can be NULL */
    SCIP_CALL_EXC( SCIPreadProb(scip, filename, NULL) );
    /* SCIPreadProb resets limits/time to 1e30 (invalid in SCIP 10.x); re-apply ModCell defaults */
    scip_apply_modcell_defaults(scip);
    return 0;
}

void SCIPSolver::adv_basis() {
    /* SCIP manages its own basis */
}

void SCIPSolver::reset_basis() {
    /* Force a complete fresh solve - don't use cached solution */
    force_fresh_solve_ = true;
    /* Also free transform to ensure we start from scratch */
    SCIP_STAGE stage = SCIPgetStage(scip);
    if (stage == SCIP_STAGE_SOLVED || stage == SCIP_STAGE_SOLVING || stage == SCIP_STAGE_TRANSFORMED) {
        SCIP_CALL_EXC(SCIPfreeTransform(scip));
    }
}

int SCIPSolver::find_col(const char *name) {
    auto it = col_name_cache.find(name);
    if (it != col_name_cache.end()) {
        return it->second;
    }
    
    /* Search for variable by name */
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    for (int i = 0; i < nvars; i++) {
        if (strcmp(SCIPvarGetName(vars[i]), name) == 0) {
            col_name_cache[name] = i;
            return i;
        }
    }
    return -1;
}

void SCIPSolver::create_index() {
    /* SCIPgetVars()/SCIPvarGetName() refer to the original problem; after SCIPsolve()
     * the instance is in SOLVED stage and name lookup fails unless we reset first. */
    SCIP_STAGE stage = SCIPgetStage(scip);
    if (stage == SCIP_STAGE_SOLVED || stage == SCIP_STAGE_SOLVING) {
        SCIP_CALL_EXC(SCIPfreeTransform(scip));
    }

    col_name_cache.clear();
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    for (int i = 0; i < nvars; i++) {
        col_name_cache[SCIPvarGetName(vars[i])] = i;
    }
}

void SCIPSolver::delete_index() {
    col_name_cache.clear();
}

int SCIPSolver::get_col_type(int col_idx) {
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    if (col_idx < 0 || col_idx >= nvars) {
        return BOUND_DOUBLE;
    }
    
    SCIP_Real lb = SCIPvarGetLbGlobal(vars[col_idx]);
    SCIP_Real ub = SCIPvarGetUbGlobal(vars[col_idx]);
    
    if (lb == ub) return BOUND_FIXED;
    if (SCIPisInfinity(scip, -lb) && SCIPisInfinity(scip, ub)) return BOUND_FREE;
    if (!SCIPisInfinity(scip, -lb) && SCIPisInfinity(scip, ub)) return BOUND_LOWER;
    if (SCIPisInfinity(scip, -lb) && !SCIPisInfinity(scip, ub)) return BOUND_UPPER;
    return BOUND_DOUBLE;
}

double SCIPSolver::get_col_lb(int col_idx) {
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    if (col_idx < 0 || col_idx >= nvars) {
        return 0.0;
    }
    return SCIPvarGetLbGlobal(vars[col_idx]);
}

double SCIPSolver::get_col_ub(int col_idx) {
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    if (col_idx < 0 || col_idx >= nvars) {
        return 0.0;
    }
    return SCIPvarGetUbGlobal(vars[col_idx]);
}

void SCIPSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    /*
     * CRITICAL SCIP STAGE MANAGEMENT:
     * SCIPchgVarLbGlobal/UbGlobal are only valid in stages: PROBLEM, TRANSFORMING, TRANSFORMED, PRESOLVING, SOLVING
     * After SCIPsolve() completes, SCIP is in SCIP_STAGE_SOLVED - NOT in the allowed list!
     *
     * Modcell's EA loop repeatedly calls: solve → change bounds → re-solve
     * To support this, we must call SCIPfreeTransform() to reset SCIP back to PROBLEM stage before changing bounds.
     */
    SCIP_STAGE stage = SCIPgetStage(scip);
    if (stage == SCIP_STAGE_SOLVED || stage == SCIP_STAGE_SOLVING) {
        /* Must reset to PROBLEM stage before changing bounds */
        SCIP_CALL_EXC( SCIPfreeTransform(scip) );
    }
    
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    
    if (col_idx < 0 || col_idx >= nvars) {
        return;
    }
    
    SCIP_VAR *var = vars[col_idx];
    
    switch (bound_type) {
        case BOUND_FIXED:
            SCIP_CALL_EXC( SCIPchgVarLbGlobal(scip, var, lb) );
            SCIP_CALL_EXC( SCIPchgVarUbGlobal(scip, var, lb) );
            break;
        case BOUND_FREE:
            SCIP_CALL_EXC( SCIPchgVarLbGlobal(scip, var, -SCIPinfinity(scip)) );
            SCIP_CALL_EXC( SCIPchgVarUbGlobal(scip, var, SCIPinfinity(scip)) );
            break;
        case BOUND_LOWER:
            SCIP_CALL_EXC( SCIPchgVarLbGlobal(scip, var, lb) );
            SCIP_CALL_EXC( SCIPchgVarUbGlobal(scip, var, SCIPinfinity(scip)) );
            break;
        case BOUND_UPPER:
            SCIP_CALL_EXC( SCIPchgVarLbGlobal(scip, var, -SCIPinfinity(scip)) );
            SCIP_CALL_EXC( SCIPchgVarUbGlobal(scip, var, ub) );
            break;
        case BOUND_DOUBLE:
            SCIP_CALL_EXC( SCIPchgVarLbGlobal(scip, var, lb) );
            SCIP_CALL_EXC( SCIPchgVarUbGlobal(scip, var, ub) );
            break;
    }
}

double SCIPSolver::get_col_prim(int col_idx) {
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);

    if (col_idx < 0 || col_idx >= nvars) return 0.0;

    SCIP_VAR *var = vars[col_idx];
    SCIP_STAGE stage = SCIPgetStage(scip);

    if (stage != SCIP_STAGE_SOLVED &&
        !(stage == SCIP_STAGE_SOLVING && !force_fresh_solve_))
        return 0.0;

    /* Primary: LP relaxation at root node (pure-LP FBA) */
    if (SCIPgetLPSolstat(scip) == SCIP_LPSOLSTAT_OPTIMAL) {
        SCIP_Real lp_val = SCIPvarGetLPSol(var);
        if (lp_val != SCIP_INVALID) return (double)lp_val;
    }

    /* Fallback: stored primal solution */
    if (stage == SCIP_STAGE_SOLVED) {
        SCIP_SOL *sol = SCIPgetBestSol(scip);
        if (sol != NULL) return (double)SCIPgetSolVal(scip, sol, var);
    }

    return 0.0;
}

double SCIPSolver::get_col_dual(int col_idx) {
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);

    if (col_idx < 0 || col_idx >= nvars) return 0.0;

    SCIP_VAR *var = vars[col_idx];
    SCIP_STAGE stage = SCIPgetStage(scip);

    if (stage != SCIP_STAGE_SOLVED &&
        !(stage == SCIP_STAGE_SOLVING && !force_fresh_solve_))
        return 0.0;

    if (SCIPgetLPSolstat(scip) == SCIP_LPSOLSTAT_OPTIMAL) {
        SCIP_Real redcost = SCIPgetVarRedcost(scip, var);
        if (redcost != SCIP_INVALID) return (double)redcost;
    }

    return 0.0;
}

int SCIPSolver::simplex() {
    /* If forcing fresh solve, ensure no warm-start by freeing any existing solution state */
    if (force_fresh_solve_) {
        SCIP_STAGE stage = SCIPgetStage(scip);
        /* Free any existing solution/transform to prevent warm-start */
        if (stage == SCIP_STAGE_SOLVED || stage == SCIP_STAGE_SOLVING || stage == SCIP_STAGE_TRANSFORMED) {
            SCIP_CALL_EXC(SCIPfreeTransform(scip));
        }
    }

    const char algo = (phase_ == SOLVER_PHASE_NONGROWTH) ? 'p' : 'd';
    SCIPsetCharParam(scip, "lp/initalgorithm", algo);
    SCIPsetCharParam(scip, "lp/resolvealgorithm", algo);

    SCIP_CALL_EXC(SCIPsolve(scip));
    return (SCIPgetStatus(scip) == SCIP_STATUS_OPTIMAL) ? 0 : 1;
}

int SCIPSolver::get_status() {
    SCIP_STATUS status = SCIPgetStatus(scip);

    /* When forcing fresh solve, only accept true OPTIMAL status.
     * TIME_LIMIT with a cached solution is NOT acceptable because
     * the cached solution may be from a previous solve with different bounds. */
    if (force_fresh_solve_) {
        force_fresh_solve_ = false;  /* Reset flag after checking */
        if (status == SCIP_STATUS_OPTIMAL) return SOLVER_OPTIMAL;
        if (status == SCIP_STATUS_INFEASIBLE) return SOLVER_INFEASIBLE;
        if (status == SCIP_STATUS_UNBOUNDED || status == SCIP_STATUS_INFORUNBD)
            return SOLVER_UNBOUNDED;
        /* For fresh solve requirement: TIME_LIMIT, NODE_LIMIT, etc. are errors
         * because we need a valid solution from THIS solve, not a stale one */
        return SOLVER_ERROR;
    }

    /* Normal case: warm-start reoptimization */
    if (status == SCIP_STATUS_OPTIMAL)    return SOLVER_OPTIMAL;
    if (status == SCIP_STATUS_INFEASIBLE) return SOLVER_INFEASIBLE;
    if (status == SCIP_STATUS_UNBOUNDED || status == SCIP_STATUS_INFORUNBD)
                                          return SOLVER_UNBOUNDED;

    /* Accept time/memory limit when the LP solution is available.
     * This is safe for warm-start because the solution is from current solve. */
    if (status == SCIP_STATUS_TIMELIMIT || status == SCIP_STATUS_MEMLIMIT) {
        if (SCIPgetLPSolstat(scip) == SCIP_LPSOLSTAT_OPTIMAL ||
            SCIPgetBestSol(scip) != NULL)
            return SOLVER_OPTIMAL;
    }

    return SOLVER_ERROR;
}

const char* SCIPSolver::get_prob_name() {
    return SCIPgetProbName(scip);
}

static void scip_free_transform_if_needed(SCIP *scip) {
    SCIP_STAGE stage = SCIPgetStage(scip);
    if (stage == SCIP_STAGE_SOLVED || stage == SCIP_STAGE_SOLVING || stage == SCIP_STAGE_TRANSFORMED) {
        SCIP_CALL_EXC(SCIPfreeTransform(scip));
    }
}

void SCIPSolver::cache_objective() {
    cached_sense_ = SCIPgetObjsense(scip);
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    cached_obj_.resize(static_cast<size_t>(nvars));
    for (int i = 0; i < nvars; i++)
        cached_obj_[static_cast<size_t>(i)] = SCIPvarGetObj(vars[i]);
}

void SCIPSolver::restore_objective() {
    scip_free_transform_if_needed(scip);
    SCIPsetObjsense(scip, cached_sense_);
    SCIP_VAR **vars = SCIPgetVars(scip);
    for (size_t i = 0; i < cached_obj_.size(); i++)
        SCIP_CALL_EXC(SCIPchgVarObj(scip, vars[i], cached_obj_[i]));
}

void SCIPSolver::set_min_product_objective(int prod_col_idx) {
    scip_free_transform_if_needed(scip);
    SCIPsetObjsense(scip, SCIP_OBJSENSE_MINIMIZE);
    SCIP_VAR **vars = SCIPgetVars(scip);
    int nvars = SCIPgetNVars(scip);
    for (int i = 0; i < nvars; i++)
        SCIP_CALL_EXC(SCIPchgVarObj(scip, vars[i], (i == prod_col_idx) ? 1.0 : 0.0));
}

void SCIPSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}
