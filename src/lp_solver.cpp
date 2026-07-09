/* LP Solver abstraction layer - supports GLPK, Gurobi, CPLEX, HiGHS, SCIP, MOSEK, Clp */
#include "lp_solver_interface.h"
#include "lp_solver_params.h"
#include "lp_solver_glpk.h"

#ifdef USE_GUROBI
#include "lp_solver_gurobi.h"
#endif

#ifdef USE_CPLEX
#include "lp_solver_cplex.h"
#endif

#ifdef USE_HIGHS
#include "lp_solver_highs.h"
#endif

#ifdef USE_SCIP
#include "lp_solver_scip.h"
#endif

#ifdef USE_MOSEK
#include "lp_solver_mosek.h"
#endif

#ifdef USE_CLP
#include "lp_solver_clp.h"
#endif

static SolverType g_solver_type = SOLVER_GLPK;
static int g_solver_verbose = 0;

void solver_init(SolverType solver_type, int verbose, const char *params_dir, int mpi_pe) {
    g_solver_type = solver_type;
    g_solver_verbose = verbose;

    solver_params_init(solver_type, params_dir, verbose, mpi_pe);
    
    if (verbose && (mpi_pe < 0 || mpi_pe == 0)) {
        switch (solver_type) {
            case SOLVER_GLPK:
                fprintf(stderr, "Using GLPK solver\n");
                break;
            case SOLVER_GUROBI:
                fprintf(stderr, "Using Gurobi solver\n");
                break;
            case SOLVER_CPLEX:
                fprintf(stderr, "Using CPLEX solver\n");
                break;
            case SOLVER_HIGHS:
                fprintf(stderr, "Using HiGHS solver\n");
                break;
            case SOLVER_SCIP:
                fprintf(stderr, "Using SCIP solver\n");
                break;
            case SOLVER_MOSEK:
                fprintf(stderr, "Using MOSEK solver\n");
                break;
            case SOLVER_CLP:
                fprintf(stderr, "Using Clp solver\n");
                break;
            default:
                fprintf(stderr, "Using unknown solver\n");
        }
    }
}

SolverType solver_get_type() {
    return g_solver_type;
}


/* Factory function to create appropriate solver implementation */
static LPSolverImpl* create_solver_impl(SolverType solver_type) {
    try {
        switch (solver_type) {
            case SOLVER_GLPK:
                return new GLPKSolver();
            
            case SOLVER_GUROBI:
#ifdef USE_GUROBI
                return new GurobiSolver();
#else
                fprintf(stderr, "Warning: Gurobi not available (compiled without USE_GUROBI). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif
            
            case SOLVER_CPLEX:
#ifdef USE_CPLEX
                return new CPLEXSolver();
#else
                fprintf(stderr, "Warning: CPLEX not available (compiled without USE_CPLEX). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif
            
            case SOLVER_HIGHS:
#ifdef USE_HIGHS
                return new HighsSolver();
#else
                fprintf(stderr, "Warning: HiGHS not available (compiled without USE_HIGHS). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif
            
            case SOLVER_SCIP:
#ifdef USE_SCIP
                return new SCIPSolver();
#else
                fprintf(stderr, "Warning: SCIP not available (compiled without USE_SCIP). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif
            
            case SOLVER_MOSEK:
#ifdef USE_MOSEK
                return new MOSEKSolver();
#else
                fprintf(stderr, "Warning: MOSEK not available (compiled without USE_MOSEK). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif

            case SOLVER_CLP:
#ifdef USE_CLP
                return new CLPSolver();
#else
                fprintf(stderr, "Warning: Clp not available (compiled without USE_CLP). Falling back to GLPK.\n");
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
#endif
            
            default:
                fprintf(stderr, "Error: Unknown solver type %d. Using GLPK.\n", solver_type);
                g_solver_type = SOLVER_GLPK;
                return new GLPKSolver();
        }
    } catch (const std::exception &e) {
        fprintf(stderr, "Error creating solver: %s. Falling back to GLPK.\n", e.what());
        g_solver_type = SOLVER_GLPK;
        try {
            return new GLPKSolver();
        } catch (...) {
            fprintf(stderr, "Fatal error: Cannot create even GLPK solver.\n");
            return nullptr;
        }
    } catch (...) {
        fprintf(stderr, "Unknown error creating solver. Falling back to GLPK.\n");
        g_solver_type = SOLVER_GLPK;
        try {
            return new GLPKSolver();
        } catch (...) {
            fprintf(stderr, "Fatal error: Cannot create even GLPK solver.\n");
            return nullptr;
        }
    }
}

LPSolver* solver_create_problem() {
    LPSolver *solver = new LPSolver();
    solver->type = g_solver_type;
    solver->impl = create_solver_impl(g_solver_type);
    
    if (!solver->impl) {
        delete solver;
        return nullptr;
    }
    
    return solver;
}

void solver_free_problem(LPSolver *solver) {
    if (!solver) return;
    
    if (solver->impl) {
        delete solver->impl;
    }
    delete solver;
}


/* Public wrapper functions that delegate to implementation */
int solver_read_mps(LPSolver *solver, const char *filename) {
    if (!solver || !solver->impl) return 1;
    return solver->impl->read_mps(filename);
}

void solver_adv_basis(LPSolver *solver) {
    if (!solver || !solver->impl) return;
    solver->impl->adv_basis();
}

int solver_find_col(LPSolver *solver, const char *name) {
    if (!solver || !solver->impl) return -1;
    return solver->impl->find_col(name);
}

void solver_create_index(LPSolver *solver) {
    if (!solver || !solver->impl) return;
    solver->impl->create_index();
}

void solver_delete_index(LPSolver *solver) {
    if (!solver || !solver->impl) return;
    solver->impl->delete_index();
}

int solver_get_col_type(LPSolver *solver, int col_idx) {
    if (!solver || !solver->impl) return BOUND_DOUBLE;
    return solver->impl->get_col_type(col_idx);
}

double solver_get_col_lb(LPSolver *solver, int col_idx) {
    if (!solver || !solver->impl) return 0.0;
    return solver->impl->get_col_lb(col_idx);
}

double solver_get_col_ub(LPSolver *solver, int col_idx) {
    if (!solver || !solver->impl) return 0.0;
    return solver->impl->get_col_ub(col_idx);
}

void solver_set_col_bnds(LPSolver *solver, int col_idx, int bound_type, double lb, double ub) {
    if (!solver || !solver->impl) return;
    solver->impl->set_col_bnds(col_idx, bound_type, lb, ub);
}

double solver_get_col_prim(LPSolver *solver, int col_idx) {
    if (!solver || !solver->impl) return 0.0;
    return solver->impl->get_col_prim(col_idx);
}

double solver_get_col_dual(LPSolver *solver, int col_idx) {
    if (!solver || !solver->impl) return 0.0;
    return solver->impl->get_col_dual(col_idx);
}

int solver_simplex(LPSolver *solver) {
    if (!solver || !solver->impl) return 1;
    return solver->impl->simplex();
}

int solver_get_status(LPSolver *solver) {
    if (!solver || !solver->impl) return SOLVER_ERROR;
    return solver->impl->get_status();
}

const char* solver_get_prob_name(LPSolver *solver) {
    if (!solver || !solver->impl) return "unknown";
    return solver->impl->get_prob_name();
}

void solver_cache_objective(LPSolver *solver) {
    if (!solver || !solver->impl) return;
    solver->impl->cache_objective();
}

void solver_restore_objective(LPSolver *solver) {
    if (!solver || !solver->impl) return;
    solver->impl->restore_objective();
}

void solver_set_min_product_objective(LPSolver *solver, int prod_col_idx) {
    if (!solver || !solver->impl) return;
    solver->impl->set_min_product_objective(prod_col_idx);
}

void solver_set_phase(LPSolver *solver, SolverPhase phase) {
    if (!solver || !solver->impl) return;
    solver->impl->set_phase(phase);
}
