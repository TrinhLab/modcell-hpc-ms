#ifndef LP_SOLVER_SCIP_H
#define LP_SOLVER_SCIP_H

#include "lp_solver_interface.h"
#include "scip/scip.h"
#include <map>
#include <string>
#include <stdexcept>
#include <vector>

/* 
 * SCIP_CALL_EXC - Macro for error-checking SCIP calls that can throw exceptions
 * SCIP functions return SCIP_RETCODE - this macro checks for errors and throws.
 * WARNING: Never use this in a destructor! (C++ forbids throwing from destructors)
 */
#define SCIP_CALL_EXC(x)   do                                                                  \
                       {                                                                   \
                          SCIP_RETCODE _restat_;                                           \
                          if( (_restat_ = (x)) != SCIP_OKAY )                             \
                          {                                                                \
                             throw std::runtime_error("SCIP Error in " #x);                \
                          }                                                                \
                       }                                                                   \
                       while( FALSE )

class SCIPSolver : public LPSolverImpl {
private:
    SCIP *scip;
    std::map<std::string, int> col_name_cache;
    bool force_fresh_solve_;  // Flag to force complete re-solve (not warm-start)
    std::vector<double> cached_obj_;
    SCIP_OBJSENSE cached_sense_;
    SolverPhase phase_;

public:
    SCIPSolver();
    virtual ~SCIPSolver();
    
    virtual int read_mps(const char *filename) override;
    virtual void adv_basis() override;
    virtual void reset_basis() override;
    virtual int find_col(const char *name) override;
    virtual void create_index() override;
    virtual void delete_index() override;
    virtual int get_col_type(int col_idx) override;
    virtual double get_col_lb(int col_idx) override;
    virtual double get_col_ub(int col_idx) override;
    virtual void set_col_bnds(int col_idx, int bound_type, double lb, double ub) override;
    virtual double get_col_prim(int col_idx) override;
    virtual double get_col_dual(int col_idx) override;
    virtual int simplex() override;
    virtual int get_status() override;
    virtual const char* get_prob_name() override;
    virtual void cache_objective() override;
    virtual void restore_objective() override;
    virtual void set_min_product_objective(int prod_col_idx) override;
    virtual void set_phase(SolverPhase phase) override;
};

#endif // LP_SOLVER_SCIP_H
