#include "lp_solver_glpk.h"
#include <cstring>

GLPKSolver::GLPKSolver() : cached_obj_dir_(GLP_MIN), phase_(SOLVER_PHASE_GROWTH) {
    prob = glp_create_prob();
}

GLPKSolver::~GLPKSolver() {
    if (prob) glp_delete_prob(prob);
}

int GLPKSolver::read_mps(const char *filename) {
    // 1. Try reading as Free MPS format first (GLP_MPS_FILE)
    int status = glp_read_mps(prob, GLP_MPS_FILE, nullptr, filename);
    
    // 2. If Free MPS parsing fails (returns non-zero status code), fallback to Fixed MPS (GLP_MPS_DECK)
    if (status != 0) {
        // Reset the GLPK problem object to avoid leftover state from partial parsing
        if (prob) {
            glp_delete_prob(prob);
        }
        prob = glp_create_prob();
        
        // Retry reading with Fixed MPS format (GLP_MPS_DECK)
        status = glp_read_mps(prob, GLP_MPS_DECK, nullptr, filename);
    }
    
    return status;
}

void GLPKSolver::adv_basis() {
    glp_adv_basis(prob, 0);
}

void GLPKSolver::reset_basis() {
    glp_std_basis(prob);
}

int GLPKSolver::find_col(const char *name) {
    return glp_find_col(prob, name) - 1;  /* Convert to 0-based indexing */
}

void GLPKSolver::create_index() {
    glp_create_index(prob);
}

void GLPKSolver::delete_index() {
    glp_delete_index(prob);
}

int GLPKSolver::get_col_type(int col_idx) {
    int type = glp_get_col_type(prob, col_idx + 1);  /* GLPK is 1-based */
    if (type == GLP_FX) return BOUND_FIXED;
    if (type == GLP_FR) return BOUND_FREE;
    if (type == GLP_LO) return BOUND_LOWER;
    if (type == GLP_UP) return BOUND_UPPER;
    if (type == GLP_DB) return BOUND_DOUBLE;
    return BOUND_FREE;
}

double GLPKSolver::get_col_lb(int col_idx) {
    return glp_get_col_lb(prob, col_idx + 1);
}

double GLPKSolver::get_col_ub(int col_idx) {
    return glp_get_col_ub(prob, col_idx + 1);
}

void GLPKSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    int glpk_type;
    switch (bound_type) {
        case BOUND_FIXED: glpk_type = GLP_FX; break;
        case BOUND_FREE: glpk_type = GLP_FR; break;
        case BOUND_LOWER: glpk_type = GLP_LO; break;
        case BOUND_UPPER: glpk_type = GLP_UP; break;
        case BOUND_DOUBLE: glpk_type = GLP_DB; break;
        default: glpk_type = GLP_FR;
    }
    glp_set_col_bnds(prob, col_idx + 1, glpk_type, lb, ub);
}

double GLPKSolver::get_col_prim(int col_idx) {
    return glp_get_col_prim(prob, col_idx + 1);
}

double GLPKSolver::get_col_dual(int col_idx) {
    return glp_get_col_dual(prob, col_idx + 1);
}

void GLPKSolver::cache_objective() {
    int n = glp_get_num_cols(prob);
    cached_obj_.resize(static_cast<size_t>(n));
    for (int j = 1; j <= n; j++)
        cached_obj_[static_cast<size_t>(j - 1)] = glp_get_obj_coef(prob, j);
    cached_obj_dir_ = glp_get_obj_dir(prob);
}

void GLPKSolver::restore_objective() {
    for (size_t j = 0; j < cached_obj_.size(); j++)
        glp_set_obj_coef(prob, static_cast<int>(j) + 1, cached_obj_[j]);
    glp_set_obj_dir(prob, cached_obj_dir_);
}

void GLPKSolver::set_min_product_objective(int prod_col_idx) {
    int n = glp_get_num_cols(prob);
    for (int j = 1; j <= n; j++)
        glp_set_obj_coef(prob, j, 0.0);
    glp_set_obj_coef(prob, prod_col_idx + 1, 1.0);
    glp_set_obj_dir(prob, GLP_MIN);
}

void GLPKSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}

int GLPKSolver::simplex() {
    glp_smcp param;
    glp_init_smcp(&param);
    param.msg_lev = GLP_MSG_OFF;
    param.tm_lim = 10000;  /* Match legacy modcell LP_TIME_LIMIT_MILISEC */
    param.meth = GLP_PRIMAL;  /* Legacy modcell default; warm-starts better on metabolic LPs */

    int ret = glp_simplex(prob, &param);
    
    /* Retry with fresh standard basis if solver reports basis/numerical errors */
    if (ret == GLP_EBADB || ret == GLP_ESING || ret == GLP_ECOND || ret == GLP_EFAIL) {
        glp_std_basis(prob);
        ret = glp_simplex(prob, &param);
    }
    return ret;
}

int GLPKSolver::get_status() {
    int status = glp_get_status(prob);
    if (status == GLP_OPT) return SOLVER_OPTIMAL;
    if (status == GLP_INFEAS || status == GLP_NOFEAS) return SOLVER_INFEASIBLE;
    if (status == GLP_UNBND) return SOLVER_UNBOUNDED;
    return SOLVER_ERROR;
}

const char* GLPKSolver::get_prob_name() {
    return glp_get_prob_name(prob);
}
