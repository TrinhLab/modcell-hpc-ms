#ifndef LP_SOLVER_MOSEK_H
#define LP_SOLVER_MOSEK_H

#include "lp_solver_interface.h"
#include "mosek.h"
#include <stdexcept>

class MOSEKSolver : public LPSolverImpl {
private:
    MSKenv_t env;
    MSKtask_t task;
    bool cold_start_next_;

public:
    MOSEKSolver();
    virtual ~MOSEKSolver();
    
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
    virtual int simplex() override;
    virtual int get_status() override;
    virtual const char* get_prob_name() override;
};

#endif // LP_SOLVER_MOSEK_H
