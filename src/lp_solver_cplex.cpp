#include "lp_solver_cplex.h"
#include "lp_solver_params.h"
#include <cstring>
#include <cstdlib>
#include <stdexcept>
#include <vector>

static void cplex_apply_builtin_defaults(CPXENVptr env) {
    CPXsetintparam(env, CPXPARAM_ScreenOutput, CPX_OFF);
    CPXsetintparam(env, CPXPARAM_MIP_Display, 0);
    CPXsetintparam(env, CPX_PARAM_THREADS, 1);
    CPXsetdblparam(env, CPXPARAM_TimeLimit, 1e20);
    CPXsetintparam(env, CPX_PARAM_LPMETHOD, CPX_ALG_DUAL);
    CPXsetintparam(env, CPX_PARAM_PREIND, CPX_OFF);  /* Off: warm-start reoptimization */
    CPXsetintparam(env, CPX_PARAM_SCAIND, 1);        /* Equilibration scaling for metabolic LPs */
}

static void cplex_enforce_mpi_safety(CPXENVptr env) {
    CPXsetintparam(env, CPX_PARAM_THREADS, 1);
}

CPLEXSolver::CPLEXSolver() : cold_start_next_(false), cached_sense_(CPX_MIN), phase_(SOLVER_PHASE_GROWTH) {
    int status = 0;
    env = CPXopenCPLEX(&status);
    if (!env) {
        fprintf(stderr, "CPLEX error: Cannot open CPLEX environment, status=%d\n", status);
        throw std::runtime_error("CPLEX initialization failed");
    }

    cplex_apply_builtin_defaults(env);

    if (const char *pf = solver_get_param_file()) {
        if (CPXreadcopyparam(env, const_cast<char*>(pf))) {
            fprintf(stderr,
                    "Warning: failed to load CPLEX params from %s; "
                    "using built-in defaults.\n",
                    pf);
        }
    }

    /* Re-assert after param file: CPXreadcopyparam resets unspecified params to factory defaults */
    cplex_apply_builtin_defaults(env);
    cplex_enforce_mpi_safety(env);
    
    lp = CPXcreateprob(env, &status, "modcell");
    if (!lp) {
        fprintf(stderr, "CPLEX error: Cannot create problem, status=%d\n", status);
        CPXcloseCPLEX(&env);
        throw std::runtime_error("CPLEX problem creation failed");
    }
}

CPLEXSolver::~CPLEXSolver() {
    if (lp) {
        CPXfreeprob(env, &lp);
    }
    if (env) {
        CPXcloseCPLEX(&env);
    }
}

int CPLEXSolver::read_mps(const char *filename) {
    /* CPXreadcopyprob reads MPS file - 3rd argument is file type hint (can be NULL for auto-detect) */
    if (CPXreadcopyprob(env, lp, filename, NULL)) {
        fprintf(stderr, "CPLEX error: Failed to read MPS file %s\n", filename);
        return 1;
    }
    return 0;
}

void CPLEXSolver::adv_basis() {
    /* CPLEX manages its own basis internally */
}

void CPLEXSolver::reset_basis() {
    cold_start_next_ = true;
}

int CPLEXSolver::find_col(const char *name) {
    /* CPXgetcolindex returns error code; index is returned via out-parameter */
    int col_idx = -1;
    int status = CPXgetcolindex(env, lp, name, &col_idx);
    if (status != 0) {
        return -1;  /* Column not found or error */
    }
    return col_idx;
}

void CPLEXSolver::create_index() {
    /* CPLEX maintains its own index internally */
}

void CPLEXSolver::delete_index() {
    /* No explicit index management needed for CPLEX */
}

int CPLEXSolver::get_col_type(int col_idx) {
    char ctype;
    if (CPXgetctype(env, lp, &ctype, col_idx, col_idx)) {
        return BOUND_DOUBLE;
    }
    
    double lb, ub;
    CPXgetlb(env, lp, &lb, col_idx, col_idx);
    CPXgetub(env, lp, &ub, col_idx, col_idx);
    
    if (lb == ub) return BOUND_FIXED;
    if (lb <= -1e20 && ub >= 1e20) return BOUND_FREE;
    if (lb > -1e20 && ub >= 1e20) return BOUND_LOWER;
    if (lb <= -1e20 && ub < 1e20) return BOUND_UPPER;
    return BOUND_DOUBLE;
}

double CPLEXSolver::get_col_lb(int col_idx) {
    double lb;
    if (CPXgetlb(env, lp, &lb, col_idx, col_idx)) {
        return 0.0;
    }
    return lb;
}

double CPLEXSolver::get_col_ub(int col_idx) {
    double ub;
    if (CPXgetub(env, lp, &ub, col_idx, col_idx)) {
        return 0.0;
    }
    return ub;
}

void CPLEXSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    /*
     * CPXchgbds signature: CPXchgbds(env, lp, cnt, int* indices, char* lu, double* bd)
     * - lu character: 'L' for lower bound, 'U' for upper bound (NOT 'E', 'F', 'D')
     * - For FIXED: set both lower='L' and upper='U' to same value
     * - For FREE: set lower='L' to -CPX_INFBOUND, upper='U' to +CPX_INFBOUND
     * - For DOUBLE: set both bounds separately
     */
    
    switch (bound_type) {
        case BOUND_FIXED: {
            /* Set both bounds to the same value (lb) */
            char lu_lower = 'L';
            char lu_upper = 'U';
            CPXchgbds(env, lp, 1, &col_idx, &lu_lower, &lb);
            CPXchgbds(env, lp, 1, &col_idx, &lu_upper, &lb);
            break;
        }
        case BOUND_FREE: {
            /* Set lower=-inf, upper=+inf */
            char lu_lower = 'L';
            char lu_upper = 'U';
            double lb_inf = -CPX_INFBOUND;
            double ub_inf = CPX_INFBOUND;
            CPXchgbds(env, lp, 1, &col_idx, &lu_lower, &lb_inf);
            CPXchgbds(env, lp, 1, &col_idx, &lu_upper, &ub_inf);
            break;
        }
        case BOUND_LOWER: {
            /* Set lower=lb, upper=+inf */
            char lu_lower = 'L';
            char lu_upper = 'U';
            double ub_inf = CPX_INFBOUND;
            CPXchgbds(env, lp, 1, &col_idx, &lu_lower, &lb);
            CPXchgbds(env, lp, 1, &col_idx, &lu_upper, &ub_inf);
            break;
        }
        case BOUND_UPPER: {
            /* Set lower=-inf, upper=ub */
            char lu_lower = 'L';
            char lu_upper = 'U';
            double lb_inf = -CPX_INFBOUND;
            CPXchgbds(env, lp, 1, &col_idx, &lu_lower, &lb_inf);
            CPXchgbds(env, lp, 1, &col_idx, &lu_upper, &ub);
            break;
        }
        case BOUND_DOUBLE: {
            /* Set lower=lb, upper=ub */
            char lu_lower = 'L';
            char lu_upper = 'U';
            CPXchgbds(env, lp, 1, &col_idx, &lu_lower, &lb);
            CPXchgbds(env, lp, 1, &col_idx, &lu_upper, &ub);
            break;
        }
        default:
            return;
    }
}

double CPLEXSolver::get_col_prim(int col_idx) {
    double x;
    if (CPXgetx(env, lp, &x, col_idx, col_idx)) {
        return 0.0;
    }
    return x;
}

double CPLEXSolver::get_col_dual(int col_idx) {
    double dj;
    if (CPXgetdj(env, lp, &dj, col_idx, col_idx)) {
        return 0.0;
    }
    return dj;
}

int CPLEXSolver::simplex() {
    CPXsetintparam(env, CPX_PARAM_LPMETHOD,
                   (phase_ == SOLVER_PHASE_NONGROWTH) ? CPX_ALG_PRIMAL : CPX_ALG_DUAL);
    /* Disable warm start (ADVIND) if cold-start was requested, then re-enable */
    if (cold_start_next_) {
        CPXsetintparam(env, CPX_PARAM_ADVIND, 0);
    }
    int status = CPXlpopt(env, lp);
    if (cold_start_next_) {
        CPXsetintparam(env, CPX_PARAM_ADVIND, 1);
        cold_start_next_ = false;
    }
    return status;
}

int CPLEXSolver::get_status() {
    int status = CPXgetstat(env, lp);
    
    if (status == CPX_STAT_OPTIMAL) return SOLVER_OPTIMAL;
    if (status == CPX_STAT_INFEASIBLE) return SOLVER_INFEASIBLE;
    if (status == CPX_STAT_UNBOUNDED) return SOLVER_UNBOUNDED;
    
    return SOLVER_ERROR;
}

const char* CPLEXSolver::get_prob_name() {
    /* CPXgetprobname signature: CPXgetprobname(env, lp, buf, bufspace, int* surplus_p) */
    static char name[1024];
    static char basename[1024];
    int surplus = 0;  /* Will receive the additional space needed if buffer is too small */
    int status = CPXgetprobname(env, lp, name, 1024, &surplus);
    if (status != 0) {
        basename[0] = '\0';  /* Return empty string on error */
        return basename;
    }
    
    /* Extract basename from full path (CPLEX stores full MPS filename as problem name) */
    const char *last_slash = strrchr(name, '/');
    const char *base = last_slash ? last_slash + 1 : name;
    
    /* Copy and remove .mps extension if present */
    strncpy(basename, base, 1023);
    basename[1023] = '\0';
    char *dot = strrchr(basename, '.');
    if (dot && strcmp(dot, ".mps") == 0) {
        *dot = '\0';
    }
    
    return basename;
}

void CPLEXSolver::cache_objective() {
    int n = CPXgetnumcols(env, lp);
    cached_obj_.resize(static_cast<size_t>(n));
    cached_sense_ = CPXgetobjsen(env, lp);
    if (n > 0)
        CPXgetobj(env, lp, cached_obj_.data(), 0, n - 1);
}

void CPLEXSolver::restore_objective() {
    int n = static_cast<int>(cached_obj_.size());
    if (n <= 0) return;
    CPXchgobjsen(env, lp, cached_sense_);
    CPXchgobj(env, lp, n, nullptr, cached_obj_.data());
}

void CPLEXSolver::set_min_product_objective(int prod_col_idx) {
    int n = CPXgetnumcols(env, lp);
    if (n <= 0) return;
    std::vector<double> zeros(static_cast<size_t>(n), 0.0);
    CPXchgobjsen(env, lp, CPX_MIN);
    CPXchgobj(env, lp, n, nullptr, zeros.data());
    double one = 1.0;
    CPXchgobj(env, lp, 1, &prod_col_idx, &one);
}

void CPLEXSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}
