#ifndef LP_SOLVER_PARAMS_H
#define LP_SOLVER_PARAMS_H

#include "lp_solver_interface.h"

/* Resolve and cache param file path; GLPK skips file lookup. */
void solver_params_init(SolverType solver_type, const char *params_dir,
                        int verbose, int mpi_pe);

/* Returns cached path if a param file was resolved, else NULL. */
const char* solver_get_param_file();

#endif /* LP_SOLVER_PARAMS_H */
