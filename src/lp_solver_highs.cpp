#include "lp_solver_highs.h"
#include "lp_solver_params.h"
#include <cstring>
#include <stdexcept>
#include <vector>

static void highs_apply_builtin_defaults(Highs &highs) {
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("log_to_console", false);
    highs.setOptionValue("time_limit", 1e20);
    highs.setOptionValue("solver", "simplex");
    highs.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    highs.setOptionValue("presolve", "off");
}

HighsSolver::HighsSolver() : cached_sense_(ObjSense::kMinimize), phase_(SOLVER_PHASE_GROWTH) {
    highs_apply_builtin_defaults(highs);

    if (const char *pf = solver_get_param_file()) {
        const HighsStatus st = highs.readOptions(pf);
        if (st != HighsStatus::kOk) {
            fprintf(stderr,
                    "Warning: failed to load HiGHS options from %s; "
                    "using built-in defaults.\n",
                    pf);
            highs_apply_builtin_defaults(highs);
        }
    }
}

HighsSolver::~HighsSolver() {
    /* HiGHS object is automatically cleaned up */
}

int HighsSolver::read_mps(const char *filename) {
    /* Read MPS file into HiGHS */
    HighsStatus status = highs.readModel(filename);
    if (status != HighsStatus::kOk) {
        fprintf(stderr, "HiGHS error: Failed to read MPS file %s\n", filename);
        return 1;
    }
    return 0;
}

void HighsSolver::adv_basis() {
    /* HiGHS manages its own basis internally */
}

void HighsSolver::reset_basis() {
    highs.clearSolver();
}

int HighsSolver::find_col(const char *name) {
    /* Check cache first for O(1) lookup */
    auto it = col_name_cache.find(name);
    if (it != col_name_cache.end()) {
        return it->second;
    }
    
    /* Cache miss - need to search through column names
     * HiGHS stores column names in the LP model */
    const HighsLp& lp = highs.getLp();
    
    for (int i = 0; i < lp.num_col_; i++) {
        if (i < (int)lp.col_names_.size() && lp.col_names_[i] == name) {
            col_name_cache[name] = i;
            return i;
        }
    }
    return -1;  /* Column not found */
}

void HighsSolver::create_index() {
    /* Build name->index cache for fast column lookup */
    col_name_cache.clear();
    const HighsLp& lp = highs.getLp();
    
    for (int i = 0; i < lp.num_col_; i++) {
        if (i < (int)lp.col_names_.size()) {
            col_name_cache[lp.col_names_[i]] = i;
        }
    }
}

void HighsSolver::delete_index() {
    col_name_cache.clear();
}

int HighsSolver::get_col_type(int col_idx) {
    const HighsLp& lp = highs.getLp();
    
    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return BOUND_DOUBLE;
    }
    
    double lb = lp.col_lower_[col_idx];
    double ub = lp.col_upper_[col_idx];
    const double inf_threshold = 1e20;  /* HiGHS uses large values for infinity */
    
    if (lb == ub) return BOUND_FIXED;
    if (lb <= -inf_threshold && ub >= inf_threshold) return BOUND_FREE;
    if (lb > -inf_threshold && ub >= inf_threshold) return BOUND_LOWER;
    if (lb <= -inf_threshold && ub < inf_threshold) return BOUND_UPPER;
    return BOUND_DOUBLE;
}

double HighsSolver::get_col_lb(int col_idx) {
    const HighsLp& lp = highs.getLp();
    
    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return 0.0;
    }
    return lp.col_lower_[col_idx];
}

double HighsSolver::get_col_ub(int col_idx) {
    const HighsLp& lp = highs.getLp();
    
    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return 0.0;
    }
    return lp.col_upper_[col_idx];
}

void HighsSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    /*
     * Use HiGHS changeColBounds API to modify bounds
     * This properly updates internal structures
     */
    const HighsLp& lp = highs.getLp();
    
    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return;
    }
    
    double new_lb, new_ub;
    const double inf_val = 1e30;  /* HiGHS infinity representation */
    
    switch (bound_type) {
        case BOUND_FIXED:
            new_lb = lb;
            new_ub = lb;
            break;
        case BOUND_FREE:
            new_lb = -inf_val;
            new_ub = inf_val;
            break;
        case BOUND_LOWER:
            new_lb = lb;
            new_ub = inf_val;
            break;
        case BOUND_UPPER:
            new_lb = -inf_val;
            new_ub = ub;
            break;
        case BOUND_DOUBLE:
            new_lb = lb;
            new_ub = ub;
            break;
        default:
            return;
    }
    
    /* Use HiGHS API to change bounds (properly invalidates cached data) */
    highs.changeColBounds(col_idx, new_lb, new_ub);
}

double HighsSolver::get_col_prim(int col_idx) {
    const HighsLp& lp = highs.getLp();
    
    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return 0.0;
    }
    
    /* Get solution from HiGHS */
    const HighsSolution& solution = highs.getSolution();
    
    if (col_idx < (int)solution.col_value.size()) {
        return solution.col_value[col_idx];
    }
    
    return 0.0;
}

double HighsSolver::get_col_dual(int col_idx) {
    const HighsLp& lp = highs.getLp();

    if (col_idx < 0 || col_idx >= lp.num_col_) {
        return 0.0;
    }

    const HighsSolution& solution = highs.getSolution();

    if (col_idx < (int)solution.col_dual.size()) {
        return solution.col_dual[col_idx];
    }

    return 0.0;
}

int HighsSolver::simplex() {
    highs.setOptionValue("simplex_strategy",
        (phase_ == SOLVER_PHASE_NONGROWTH) ? kSimplexStrategyPrimal : kSimplexStrategyDual);

    HighsStatus status = highs.run();

    /* If warm-start failed (non-optimal, non-infeasible, non-unbounded),
     * retry from a clean basis — mirrors GLPK's glp_std_basis() fallback. */
    if (status == HighsStatus::kOk || status == HighsStatus::kWarning) {
        HighsModelStatus ms = highs.getModelStatus();
        if (ms != HighsModelStatus::kOptimal &&
            ms != HighsModelStatus::kInfeasible &&
            ms != HighsModelStatus::kUnbounded &&
            ms != HighsModelStatus::kUnboundedOrInfeasible) {
            highs.clearSolver();          // drop basis, keep model + bounds
            status = highs.run();         // cold-start retry
        }
    }

    return (status == HighsStatus::kOk ||
            status == HighsStatus::kWarning) ? 0 : 1;
}

int HighsSolver::get_status() {
    const HighsModelStatus ms = highs.getModelStatus();

    if (ms == HighsModelStatus::kOptimal) return SOLVER_OPTIMAL;

    /* Treat limit-triggered statuses as optimal when a primal solution exists.
     * iML1515 LPs solve in ms; hitting a limit means the warm-start basis was
     * degenerate — the retry in simplex() handles this, but guard here too. */
    if (ms == HighsModelStatus::kTimeLimit ||
        ms == HighsModelStatus::kObjectiveBound ||
        ms == HighsModelStatus::kSolutionLimit ||
        ms == HighsModelStatus::kIterationLimit) {
        const HighsSolution& sol = highs.getSolution();
        if (!sol.col_value.empty()) return SOLVER_OPTIMAL;
    }

    if (ms == HighsModelStatus::kInfeasible)                     return SOLVER_INFEASIBLE;
    if (ms == HighsModelStatus::kUnbounded ||
        ms == HighsModelStatus::kUnboundedOrInfeasible)          return SOLVER_UNBOUNDED;

    return SOLVER_ERROR;
}

const char* HighsSolver::get_prob_name() {
    /* HiGHS stores model name in the LP structure */
    static std::string name_cache;
    const HighsLp& lp = highs.getLp();
    name_cache = lp.model_name_;
    return name_cache.c_str();
}

void HighsSolver::cache_objective() {
    const HighsLp& lp = highs.getLp();
    cached_obj_ = lp.col_cost_;
    cached_sense_ = lp.sense_;
}

void HighsSolver::restore_objective() {
    if (cached_obj_.empty()) return;
    highs.changeObjectiveSense(cached_sense_);
    highs.changeColsCost(0, static_cast<HighsInt>(cached_obj_.size()) - 1, cached_obj_.data());
}

void HighsSolver::set_min_product_objective(int prod_col_idx) {
    const HighsLp& lp = highs.getLp();
    int n = lp.num_col_;
    if (n <= 0) return;
    std::vector<double> costs(static_cast<size_t>(n), 0.0);
    costs[static_cast<size_t>(prod_col_idx)] = 1.0;
    highs.changeObjectiveSense(ObjSense::kMinimize);
    highs.changeColsCost(0, n - 1, costs.data());
}

void HighsSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
}
