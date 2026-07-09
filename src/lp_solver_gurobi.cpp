#include "lp_solver_gurobi.h"
#include "lp_solver_params.h"
#include <cstring>
#include <vector>

static void gurobi_apply_builtin_defaults(GRBEnv *env) {
    env->set(GRB_IntParam_OutputFlag, 0);
    env->set(GRB_IntParam_LogToConsole, 0);
    env->set(GRB_IntParam_Method, 1);  /* Dual simplex */
    env->set(GRB_IntParam_Threads, 1);
    env->set(GRB_IntParam_Presolve, 0);  /* Off: warm-start reoptimization */
    env->set(GRB_DoubleParam_FeasibilityTol, 1e-6);
    env->set(GRB_DoubleParam_OptimalityTol, 1e-6);
    env->set(GRB_IntParam_ScaleFlag, 2);
    env->set(GRB_IntParam_DualReductions, 0);
    env->set(GRB_IntParam_InfUnbdInfo, 0);
    env->set(GRB_IntParam_Sifting, 0);
    env->set(GRB_DoubleParam_TimeLimit, 1e20);
}

static void gurobi_enforce_mpi_safety(GRBEnv *env) {
    env->set(GRB_IntParam_Threads, 1);
}

GurobiSolver::GurobiSolver() : cached_sense_(GRB_MINIMIZE), phase_(SOLVER_PHASE_GROWTH) {
    try {
        env = new GRBEnv(true);
        gurobi_apply_builtin_defaults(env);

        if (const char *pf = solver_get_param_file()) {
            try {
                env->readParams(pf);
            } catch (GRBException &e) {
                fprintf(stderr,
                        "Warning: failed to load Gurobi params from %s (%s); "
                        "using built-in defaults.\n",
                        pf, e.getMessage().c_str());
                gurobi_apply_builtin_defaults(env);
            }
        }

        gurobi_enforce_mpi_safety(env);
        env->start();
        model = new GRBModel(*env);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error creating solver: %s\n", e.getMessage().c_str());
        throw;
    }
}

GurobiSolver::~GurobiSolver() {
    if (model) delete model;
    if (env) delete env;
}

int GurobiSolver::read_mps(const char *filename) {
    try {
        delete model;
        model = new GRBModel(*env, filename);
        return 0;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error reading MPS: %s\n", e.getMessage().c_str());
        return 1;
    }
}

void GurobiSolver::adv_basis() {
    /* Gurobi manages its own internal basis between optimize() calls */
}

void GurobiSolver::reset_basis() {
    try {
        model->reset(1);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error resetting basis: %s\n", e.getMessage().c_str());
    }
}

int GurobiSolver::find_col(const char *name) {
    try {
        auto it = col_name_cache.find(name);
        if (it != col_name_cache.end()) {
            return it->second;
        }
        return -1;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error finding column: %s\n", e.getMessage().c_str());
        return -1;
    }
}

void GurobiSolver::create_index() {
    try {
        col_name_cache.clear();
        int ncols = model->get(GRB_IntAttr_NumVars);
        GRBVar *vars = model->getVars();
        for (int i = 0; i < ncols; i++) {
            col_name_cache[vars[i].get(GRB_StringAttr_VarName)] = i;
        }
        delete[] vars;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error creating index: %s\n", e.getMessage().c_str());
    }
}

void GurobiSolver::delete_index() {
    col_name_cache.clear();
}

int GurobiSolver::get_col_type(int col_idx) {
    try {
        GRBVar var = model->getVar(col_idx);
        double lb = var.get(GRB_DoubleAttr_LB);
        double ub = var.get(GRB_DoubleAttr_UB);
        
        if (lb == ub) return BOUND_FIXED;
        if (lb == -GRB_INFINITY && ub == GRB_INFINITY) return BOUND_FREE;
        if (lb != -GRB_INFINITY && ub == GRB_INFINITY) return BOUND_LOWER;
        if (lb == -GRB_INFINITY && ub != GRB_INFINITY) return BOUND_UPPER;
        return BOUND_DOUBLE;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting col type: %s\n", e.getMessage().c_str());
        return BOUND_FREE;
    }
}

double GurobiSolver::get_col_lb(int col_idx) {
    try {
        return model->getVar(col_idx).get(GRB_DoubleAttr_LB);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting col lb: %s\n", e.getMessage().c_str());
        return 0.0;
    }
}

double GurobiSolver::get_col_ub(int col_idx) {
    try {
        return model->getVar(col_idx).get(GRB_DoubleAttr_UB);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting col ub: %s\n", e.getMessage().c_str());
        return 0.0;
    }
}

void GurobiSolver::set_col_bnds(int col_idx, int bound_type, double lb, double ub) {
    try {
        GRBVar var = model->getVar(col_idx);
        switch (bound_type) {
            case BOUND_FIXED:
                var.set(GRB_DoubleAttr_LB, lb);
                var.set(GRB_DoubleAttr_UB, lb);
                break;
            case BOUND_FREE:
                var.set(GRB_DoubleAttr_LB, -GRB_INFINITY);
                var.set(GRB_DoubleAttr_UB, GRB_INFINITY);
                break;
            case BOUND_LOWER:
                var.set(GRB_DoubleAttr_LB, lb);
                var.set(GRB_DoubleAttr_UB, GRB_INFINITY);
                break;
            case BOUND_UPPER:
                var.set(GRB_DoubleAttr_LB, -GRB_INFINITY);
                var.set(GRB_DoubleAttr_UB, ub);
                break;
            case BOUND_DOUBLE:
                var.set(GRB_DoubleAttr_LB, lb);
                var.set(GRB_DoubleAttr_UB, ub);
                break;
        }
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error setting col bounds: %s\n", e.getMessage().c_str());
    }
}

double GurobiSolver::get_col_prim(int col_idx) {
    try {
        return model->getVar(col_idx).get(GRB_DoubleAttr_X);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting col prim: %s\n", e.getMessage().c_str());
        return 0.0;
    }
}

double GurobiSolver::get_col_dual(int col_idx) {
    try {
        return model->getVar(col_idx).get(GRB_DoubleAttr_RC);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting col dual: %s\n", e.getMessage().c_str());
        return 0.0;
    }
}

int GurobiSolver::simplex() {
    try {
        model->update();
        model->optimize();
        int status = model->get(GRB_IntAttr_Status);
        if (status == GRB_OPTIMAL) return 0;
        return 1;
    } catch (GRBException &) {
        return 1;
    }
}

int GurobiSolver::get_status() {
    try {
        int status = model->get(GRB_IntAttr_Status);
        if (status == GRB_OPTIMAL) return SOLVER_OPTIMAL;
        if (status == GRB_INFEASIBLE) return SOLVER_INFEASIBLE;
        if (status == GRB_UNBOUNDED) return SOLVER_UNBOUNDED;
        return SOLVER_ERROR;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting status: %s\n", e.getMessage().c_str());
        return SOLVER_ERROR;
    }
}

const char* GurobiSolver::get_prob_name() {
    try {
        static std::string name;
        name = model->get(GRB_StringAttr_ModelName);
        return name.c_str();
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error getting prob name: %s\n", e.getMessage().c_str());
        return "unknown";
    }
}

void GurobiSolver::cache_objective() {
    try {
        cached_sense_ = model->get(GRB_IntAttr_ModelSense);
        int n = model->get(GRB_IntAttr_NumVars);
        cached_obj_.resize(static_cast<size_t>(n));
        GRBVar *vars = model->getVars();
        for (int i = 0; i < n; i++)
            cached_obj_[static_cast<size_t>(i)] = vars[i].get(GRB_DoubleAttr_Obj);
        delete[] vars;
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error caching objective: %s\n", e.getMessage().c_str());
    }
}

void GurobiSolver::restore_objective() {
    try {
        model->set(GRB_IntAttr_ModelSense, cached_sense_);
        GRBVar *vars = model->getVars();
        for (size_t i = 0; i < cached_obj_.size(); i++)
            vars[i].set(GRB_DoubleAttr_Obj, cached_obj_[i]);
        delete[] vars;
        model->update();
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error restoring objective: %s\n", e.getMessage().c_str());
    }
}

void GurobiSolver::set_min_product_objective(int prod_col_idx) {
    try {
        int n = model->get(GRB_IntAttr_NumVars);
        GRBVar *vars = model->getVars();
        for (int i = 0; i < n; i++)
            vars[i].set(GRB_DoubleAttr_Obj, 0.0);
        vars[prod_col_idx].set(GRB_DoubleAttr_Obj, 1.0);
        delete[] vars;
        model->set(GRB_IntAttr_ModelSense, GRB_MINIMIZE);
        model->update();
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error setting min-product objective: %s\n", e.getMessage().c_str());
    }
}

void GurobiSolver::set_phase(SolverPhase phase) {
    phase_ = phase;
    try {
        env->set(GRB_IntParam_Method, (phase_ == SOLVER_PHASE_NONGROWTH) ? 0 : 1);
    } catch (GRBException &e) {
        fprintf(stderr, "Gurobi error setting phase: %s\n", e.getMessage().c_str());
    }
}
