#include "lp_solver_mosek.h"
#include "lp_solver_params.h"
#include <cstring>
#include <vector>

static void MSKAPI print_str(void *handle, const char str[]) {
    /* Silent callback */
}

static void mosek_apply_builtin_defaults(MSKtask_t task) {
    MSK_linkfunctotaskstream(task, MSK_STREAM_LOG, nullptr, print_str);
    MSK_putintparam(task, MSK_IPAR_LOG, 0);
    MSK_putintparam(task, MSK_IPAR_NUM_THREADS, 1);
    MSK_putdouparam(task, MSK_DPAR_OPTIMIZER_MAX_TIME, 1e20);
    MSK_putintparam(task, MSK_IPAR_OPTIMIZER, MSK_OPTIMIZER_DUAL_SIMPLEX);
}

static void mosek_enforce_mpi_safety(MSKtask_t task) {
    MSK_putintparam(task, MSK_IPAR_NUM_THREADS, 1);
}

MOSEKSolver::MOSEKSolver() : cold_start_next_(false),
                             cached_sense_(MSK_OBJECTIVE_SENSE_MINIMIZE),
                             phase_(SOLVER_PHASE_GROWTH) {
    MSKrescodee r = MSK_makeenv(&env, nullptr);
    if (r != MSK_RES_OK) {
        fprintf(stderr, "MOSEK error: Failed to create environment\n");
        throw std::runtime_error("MOSEK initialization failed");
    }

    r = MSK_maketask(env, 0, 0, &task);
    if (r != MSK_RES_OK) {
        fprintf(stderr, "MOSEK error: Failed to create task\n");
        MSK_deleteenv(&env);
        throw std::runtime_error("MOSEK task creation failed");
    }

    mosek_apply_builtin_defaults(task);

    if (const char *pf = solver_get_param_file()) {
        r = MSK_readparamfile(task, pf);
        if (r != MSK_RES_OK) {
            fprintf(stderr,
                    "Warning: failed to load MOSEK params from %s; "
                    "using built-in defaults.\n",
                    pf);
            mosek_apply_builtin_defaults(task);
        }
    }

    mosek_enforce_mpi_safety(task);
}

MOSEKSolver::~MOSEKSolver() {
    if (task) {
        MSK_deletetask(&task);
    }
    if (env) {
        MSK_deleteenv(&env);
    }
}

int MOSEKSolver::read_mps(const char *filename) {
    /* MSK_readdata signature: MSK_readdata(task, filename) - only 2 arguments */
    MSKrescodee r = MSK_readdata(task, filename);
    if (r != MSK_RES_OK) {
        fprintf(stderr, "MOSEK error: Failed to read MPS file %s, error code %d\n", filename, r);
        return 1;
    }
    return 0;
}

void MOSEKSolver::adv_basis() {
    /* MOSEK manages its own basis */
}

void MOSEKSolver::reset_basis() {
    cold_start_next_ = true;
}

int MOSEKSolver::find_col(const char *name) {
    /*
     * Use MOSEK's native fast lookup: MSK_getvarnameindex
     * Signature: MSK_getvarnameindex(task, somename, &asgn, &index)
     * - asgn: 0 if name not found, 1 if found
     * - index: variable index (if asgn==1)
     */
    MSKint32t asgn = 0;
    MSKint32t index = -1;
    MSKrescodee r = MSK_getvarnameindex(task, name, &asgn, &index);
    
    if (r == MSK_RES_OK && asgn == 1) {
        return index;
    }
    return -1;  /* Not found */
}

void MOSEKSolver::create_index() {
    /* MOSEK has native fast column lookup via MSK_getvarnameindex - no cache needed */
}

void MOSEKSolver::delete_index() {
    /* No cache to manage */
}

int MOSEKSolver::get_col_type(int col_idx) {
    MSKboundkeye bk;
    double bl, bu;
    MSK_getvarbound(task, col_idx, &bk, &bl, &bu);
    
    if (bk == MSK_BK_FX) return BOUND_FIXED;
    if (bk == MSK_BK_FR) return BOUND_FREE;
    if (bk == MSK_BK_LO) return BOUND_LOWER;
    if (bk == MSK_BK_UP) return BOUND_UPPER;
    return BOUND_DOUBLE;  /* MSK_BK_RA */
}

double MOSEKSolver::get_col_lb(int col_idx) {
    MSKboundkeye bk;
    double bl, bu;
    MSK_getvarbound(task, col_idx, &bk, &bl, &bu);
    return bl;
}

double MOSEKSolver::get_col_ub(int col_idx) {
    MSKboundkeye bk;
    double bl, bu;
    MSK_getvarbound(task, col_idx, &bk, &bl, &bu);
    return bu;
}

void MOSEKSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    MSKboundkeye bk;
    
    switch (bound_type) {
        case BOUND_FIXED:
            bk = MSK_BK_FX;
            break;
        case BOUND_FREE:
            bk = MSK_BK_FR;
            break;
        case BOUND_LOWER:
            bk = MSK_BK_LO;
            break;
        case BOUND_UPPER:
            bk = MSK_BK_UP;
            break;
        case BOUND_DOUBLE:
            bk = MSK_BK_RA;
            break;
        default:
            return;
    }
    
    MSK_putvarbound(task, col_idx, bk, lb, ub);
}

double MOSEKSolver::get_col_prim(int col_idx) {
    /*
     * MSK_getxx retrieves ALL variable values into an array.
     * For a single variable, use MSK_getxxslice:
     * Signature: MSK_getxxslice(task, whichsol, first, last, xx)
     * - Retrieves xx[first:last) (half-open interval, so last=first+1 for single var)
     */
    double xx = 0.0;
    MSKrescodee r = MSK_getxxslice(task, MSK_SOL_BAS, col_idx, col_idx + 1, &xx);
    if (r != MSK_RES_OK) {
        return 0.0;
    }
    return xx;
}

double MOSEKSolver::get_col_dual(int col_idx) {
    double slx = 0.0;
    double sux = 0.0;
    MSKrescodee r1 = MSK_getslxslice(task, MSK_SOL_BAS, col_idx, col_idx + 1, &slx);
    MSKrescodee r2 = MSK_getsuxslice(task, MSK_SOL_BAS, col_idx, col_idx + 1, &sux);
    if (r1 != MSK_RES_OK || r2 != MSK_RES_OK) {
        return 0.0;
    }
    return slx - sux;
}

int MOSEKSolver::simplex() {
    MSKoptimizertypee opt = (phase_ == SOLVER_PHASE_NONGROWTH)
        ? MSK_OPTIMIZER_PRIMAL_SIMPLEX
        : MSK_OPTIMIZER_DUAL_SIMPLEX;
    MSK_putintparam(task, MSK_IPAR_OPTIMIZER, opt);

    /* Disable hot-start if cold-start was requested, then re-enable */
    if (cold_start_next_) {
        MSK_putintparam(task, MSK_IPAR_SIM_HOTSTART, MSK_SIM_HOTSTART_NONE);
    }
    MSKrescodee r = MSK_optimizetrm(task, nullptr);
    if (cold_start_next_) {
        MSK_putintparam(task, MSK_IPAR_SIM_HOTSTART, MSK_SIM_HOTSTART_STATUS_KEYS);
        cold_start_next_ = false;
    }
    return r == MSK_RES_OK ? 0 : 1;
}

int MOSEKSolver::get_status() {
    MSKsolstae solsta;
    MSK_getsolsta(task, MSK_SOL_BAS, &solsta);
    
    if (solsta == MSK_SOL_STA_OPTIMAL) return SOLVER_OPTIMAL;
    if (solsta == MSK_SOL_STA_PRIM_INFEAS_CER) return SOLVER_INFEASIBLE;
    if (solsta == MSK_SOL_STA_DUAL_INFEAS_CER) return SOLVER_UNBOUNDED;
    
    return SOLVER_ERROR;
}

const char* MOSEKSolver::get_prob_name() {
    /* MSK_gettaskname signature: MSK_gettaskname(task, sizetaskname, taskname) */
    static char name[256];
    static char basename[256];
    MSKrescodee r = MSK_gettaskname(task, 256, name);
    if (r != MSK_RES_OK) {
        basename[0] = '\0';  /* Return empty string on error */
        return basename;
    }
    
    /* Extract basename from full path and remove extension */
    const char *last_slash = strrchr(name, '/');
    const char *base = last_slash ? last_slash + 1 : name;
    
    /* Copy and remove .mps extension if present */
    strncpy(basename, base, 255);
    basename[255] = '\0';
    char *dot = strrchr(basename, '.');
    if (dot && strcmp(dot, ".mps") == 0) {
        *dot = '\0';
    }
    
    /* Remove trailing spaces (MOSEK issue) */
    int len = strlen(basename);
    while (len > 0 && basename[len-1] == ' ') {
        basename[--len] = '\0';
    }
    
    return basename;
}

void MOSEKSolver::cache_objective() {
    MSK_getobjsense(task, &cached_sense_);
    MSKint32t numvar = 0;
    MSK_getnumvar(task, &numvar);
    cached_obj_.resize(static_cast<size_t>(numvar));
    for (MSKint32t j = 0; j < numvar; j++) {
        double cj = 0.0;
        MSK_getcj(task, j, &cj);
        cached_obj_[static_cast<size_t>(j)] = cj;
    }
}

void MOSEKSolver::restore_objective() {
    MSK_putobjsense(task, cached_sense_);
    for (MSKint32t j = 0; j < static_cast<MSKint32t>(cached_obj_.size()); j++)
        MSK_putcj(task, j, cached_obj_[static_cast<size_t>(j)]);
}

void MOSEKSolver::set_min_product_objective(int prod_col_idx) {
    MSKint32t numvar = 0;
    MSK_getnumvar(task, &numvar);
    MSK_putobjsense(task, MSK_OBJECTIVE_SENSE_MINIMIZE);
    for (MSKint32t j = 0; j < numvar; j++)
        MSK_putcj(task, j, (j == prod_col_idx) ? 1.0 : 0.0);
}

void MOSEKSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}
