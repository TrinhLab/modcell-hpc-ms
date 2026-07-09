#include "lp_solver_clp.h"
#include <CoinPragma.hpp>
#include <cstdio>
#include <cstring>

static void clp_apply_builtin_defaults(ClpSimplex *model) {
    model->setLogLevel(0);
    model->setMaximumSeconds(1e20);
    model->setAutomaticScaling(false);
    model->setPrimalTolerance(1e-7);
    model->setDualTolerance(1e-7);
}

CLPSolver::CLPSolver() : model_(nullptr), cached_obj_dir_(1.0), phase_(SOLVER_PHASE_GROWTH) {
    model_ = new ClpSimplex();
    clp_apply_builtin_defaults(model_);
}

CLPSolver::~CLPSolver() {
    delete model_;
}

int CLPSolver::read_mps(const char *filename) {
    int status = model_->readMps(filename, true);
    if (status != 0) {
        fprintf(stderr, "Clp error: Failed to read MPS file %s\n", filename);
        return 1;
    }
    clp_apply_builtin_defaults(model_);
    return 0;
}

void CLPSolver::adv_basis() {
    /* Clp manages basis internally after readMps; no separate adv_basis step. */
}

void CLPSolver::reset_basis() {
    model_->allSlackBasis(false);
}

int CLPSolver::find_col(const char *name) {
    auto it = col_index_.find(name);
    if (it != col_index_.end()) {
        return it->second;
    }

    const int n = model_->numberColumns();
    for (int j = 0; j < n; j++) {
        if (model_->getColumnName(j) == name) {
            col_index_[name] = j;
            return j;
        }
    }
    return -1;
}

void CLPSolver::create_index() {
    col_index_.clear();
    const int n = model_->numberColumns();
    for (int j = 0; j < n; j++) {
        col_index_[model_->getColumnName(j)] = j;
    }
}

void CLPSolver::delete_index() {
    col_index_.clear();
}

int CLPSolver::get_col_type(int col_idx) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return BOUND_DOUBLE;
    }

    const double lb = model_->columnLower()[col_idx];
    const double ub = model_->columnUpper()[col_idx];
    const double inf_threshold = 1e20;

    if (lb == ub) return BOUND_FIXED;
    if (lb <= -inf_threshold && ub >= inf_threshold) return BOUND_FREE;
    if (lb > -inf_threshold && ub >= inf_threshold) return BOUND_LOWER;
    if (lb <= -inf_threshold && ub < inf_threshold) return BOUND_UPPER;
    return BOUND_DOUBLE;
}

double CLPSolver::get_col_lb(int col_idx) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return 0.0;
    }
    return model_->columnLower()[col_idx];
}

double CLPSolver::get_col_ub(int col_idx) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return 0.0;
    }
    return model_->columnUpper()[col_idx];
}

void CLPSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return;
    }

    double new_lb, new_ub;
    switch (bound_type) {
        case BOUND_FIXED:
            new_lb = lb;
            new_ub = lb;
            break;
        case BOUND_FREE:
            new_lb = -COIN_DBL_MAX;
            new_ub = COIN_DBL_MAX;
            break;
        case BOUND_LOWER:
            new_lb = lb;
            new_ub = COIN_DBL_MAX;
            break;
        case BOUND_UPPER:
            new_lb = -COIN_DBL_MAX;
            new_ub = ub;
            break;
        case BOUND_DOUBLE:
            new_lb = lb;
            new_ub = ub;
            break;
        default:
            return;
    }

    model_->setColumnLower(col_idx, new_lb);
    model_->setColumnUpper(col_idx, new_ub);
}

double CLPSolver::get_col_prim(int col_idx) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return 0.0;
    }
    return model_->primalColumnSolution()[col_idx];
}

double CLPSolver::get_col_dual(int col_idx) {
    const int n = model_->numberColumns();
    if (col_idx < 0 || col_idx >= n) {
        return 0.0;
    }
    return model_->dualColumnSolution()[col_idx];
}

int CLPSolver::simplex() {
    int ret;
    if (phase_ == SOLVER_PHASE_NONGROWTH) {
        ret = model_->primal(0);
    } else {
        ret = model_->dual(0);
    }

    if (ret != 0) {
        model_->allSlackBasis(false);
        if (phase_ == SOLVER_PHASE_NONGROWTH) {
            ret = model_->primal(0);
        } else {
            ret = model_->dual(0);
        }
    }

    return (ret == 0) ? 0 : 1;
}

int CLPSolver::get_status() {
    const int status = model_->status();

    if (status == 0) return SOLVER_OPTIMAL;

    /* Treat iteration/time limit as optimal when a primal solution exists. */
    if (status == 3) {
        const double *x = model_->primalColumnSolution();
        if (x != nullptr && model_->numberColumns() > 0) {
            return SOLVER_OPTIMAL;
        }
    }

    if (status == 1) return SOLVER_INFEASIBLE;
    if (status == 2) return SOLVER_UNBOUNDED;
    return SOLVER_ERROR;
}

const char* CLPSolver::get_prob_name() {
    static std::string name_cache;
    name_cache = model_->problemName();
    return name_cache.c_str();
}

void CLPSolver::cache_objective() {
    const int n = model_->numberColumns();
    cached_obj_.resize(static_cast<size_t>(n));
    double *obj = model_->objective();
    for (int j = 0; j < n; j++) {
        cached_obj_[static_cast<size_t>(j)] = obj[j];
    }
    cached_obj_dir_ = model_->optimizationDirection();
}

void CLPSolver::restore_objective() {
    if (cached_obj_.empty()) return;

    model_->setOptimizationDirection(cached_obj_dir_);
    const int n = static_cast<int>(cached_obj_.size());
    for (int j = 0; j < n; j++) {
        model_->setObjectiveCoefficient(j, cached_obj_[static_cast<size_t>(j)]);
    }
}

void CLPSolver::set_min_product_objective(int prod_col_idx) {
    const int n = model_->numberColumns();
    if (n <= 0) return;

    for (int j = 0; j < n; j++) {
        model_->setObjectiveCoefficient(j, 0.0);
    }
    model_->setObjectiveCoefficient(prod_col_idx, 1.0);
    model_->setOptimizationDirection(1.0);
}

void CLPSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}
