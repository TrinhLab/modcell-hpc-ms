#ifndef LP_SOLVER_INTERFACE_H
#define LP_SOLVER_INTERFACE_H

#include <cstdio>
#include <string>

/* Solver status codes */
enum SolverStatus {
    SOLVER_OPTIMAL = 0,
    SOLVER_INFEASIBLE = 1,
    SOLVER_UNBOUNDED = 2,
    SOLVER_ERROR = 3
};

/* Column bound types */
enum BoundType {
    BOUND_FREE = 0,     /* -inf < x < +inf */
    BOUND_LOWER = 1,    /* lb <= x < +inf */
    BOUND_UPPER = 2,    /* -inf < x <= ub */
    BOUND_DOUBLE = 3,   /* lb <= x <= ub */
    BOUND_FIXED = 4     /* x = lb = ub */
};

/* Solver type enum */
enum SolverType {
    SOLVER_GLPK = 0,
    SOLVER_GUROBI = 1,
    SOLVER_CPLEX = 2,
    SOLVER_HIGHS = 3,
    SOLVER_SCIP = 4,
    SOLVER_MOSEK = 5,
    SOLVER_CLP   = 6
};

/* LP solve phase for sGCP (growth vs non-growth) */
enum SolverPhase {
    SOLVER_PHASE_GROWTH = 0,
    SOLVER_PHASE_NONGROWTH = 1
};

/* Abstract base class for LP solvers */
class LPSolverImpl {
public:
    virtual ~LPSolverImpl() = default;
    
    /* Problem management */
    virtual int read_mps(const char *filename) = 0;
    virtual void adv_basis() = 0;
    virtual void reset_basis() = 0;
    
    /* Column operations */
    virtual int find_col(const char *name) = 0;
    virtual void create_index() = 0;
    virtual void delete_index() = 0;
    virtual int get_col_type(int col_idx) = 0;
    virtual double get_col_lb(int col_idx) = 0;
    virtual double get_col_ub(int col_idx) = 0;
    virtual void set_col_bnds(int col_idx, int bound_type, double lb, double ub) = 0;
    virtual double get_col_prim(int col_idx) = 0;
    virtual double get_col_dual(int col_idx) = 0;
    
    /* Problem solving */
    virtual int simplex() = 0;
    virtual int get_status() = 0;

    /* Objective management (sGCP phase-2 min-product) */
    virtual void cache_objective() = 0;
    virtual void restore_objective() = 0;
    virtual void set_min_product_objective(int prod_col_idx) = 0;
    virtual void set_phase(SolverPhase phase) = 0;
    
    /* Problem info */
    virtual const char* get_prob_name() = 0;
};

/* Public C-compatible interface */
struct LPSolver {
    LPSolverImpl *impl;
    SolverType type;
};

/* Solver initialization and management */
void solver_init(SolverType solver_type, int verbose, const char *params_dir, int mpi_pe);
SolverType solver_get_type();
const char* solver_get_param_file();
LPSolver* solver_create_problem();
void solver_free_problem(LPSolver *solver);

/* Column operations — all column indices are 0-based throughout this API. */
int solver_find_col(LPSolver *solver, const char *name);
void solver_create_index(LPSolver *solver);
void solver_delete_index(LPSolver *solver);
int solver_get_col_type(LPSolver *solver, int col_idx);
double solver_get_col_lb(LPSolver *solver, int col_idx);
double solver_get_col_ub(LPSolver *solver, int col_idx);
void solver_set_col_bnds(LPSolver *solver, int col_idx, int bound_type, double lb, double ub);
double solver_get_col_prim(LPSolver *solver, int col_idx);
double solver_get_col_dual(LPSolver *solver, int col_idx);

/* Problem loading */
int solver_read_mps(LPSolver *solver, const char *filename);
void solver_adv_basis(LPSolver *solver);
void solver_reset_basis(LPSolver *solver);

/* Problem solving */
int solver_simplex(LPSolver *solver);
int solver_get_status(LPSolver *solver);

/* Objective management */
void solver_cache_objective(LPSolver *solver);
void solver_restore_objective(LPSolver *solver);
void solver_set_min_product_objective(LPSolver *solver, int prod_col_idx);
void solver_set_phase(LPSolver *solver, SolverPhase phase);

/* Problem info */
const char* solver_get_prob_name(LPSolver *solver);

/* Inline implementations */
inline void solver_reset_basis(LPSolver *solver) {
    if (solver && solver->impl) solver->impl->reset_basis();
}

#endif // LP_SOLVER_INTERFACE_H
