#include "lp_solver_params.h"
#include <cstdio>
#include <cstring>
#include <unistd.h>

static char g_solver_param_file[512];

static const char* solver_param_basename(SolverType solver_type) {
    switch (solver_type) {
        case SOLVER_GUROBI: return "gurobi.prm";
        case SOLVER_CPLEX:  return "cplex.prm";
        case SOLVER_HIGHS:  return "highs.options";
        case SOLVER_SCIP:   return "scip.set";
        case SOLVER_MOSEK:  return "mosek.par";
        case SOLVER_CLP:    return "clp.par";
        default:            return nullptr;
    }
}

void solver_params_init(SolverType solver_type, const char *params_dir,
                        int verbose, int mpi_pe) {
    g_solver_param_file[0] = '\0';

    if (!params_dir || params_dir[0] == '\0') {
        return;
    }

    if (solver_type == SOLVER_GLPK || solver_type == SOLVER_CLP) {
        if (verbose && (mpi_pe < 0 || mpi_pe == 0)) {
            fprintf(stderr,
                    "Note: %s ignores --solver-params-dir (no param file support).\n",
                    solver_type == SOLVER_GLPK ? "GLPK" : "Clp");
        }
        return;
    }

    const char *basename = solver_param_basename(solver_type);
    if (!basename) {
        return;
    }

    int n = snprintf(g_solver_param_file, sizeof(g_solver_param_file),
                     "%s/%s", params_dir, basename);
    if (n < 0 || n >= (int)sizeof(g_solver_param_file)) {
        fprintf(stderr, "Warning: solver param path too long, using built-in defaults.\n");
        g_solver_param_file[0] = '\0';
        return;
    }

    if (access(g_solver_param_file, R_OK) != 0) {
        if (verbose && (mpi_pe < 0 || mpi_pe == 0)) {
            fprintf(stderr,
                    "Solver param file not found: %s (using built-in defaults).\n",
                    g_solver_param_file);
        }
        g_solver_param_file[0] = '\0';
        return;
    }

    if (verbose && (mpi_pe < 0 || mpi_pe == 0)) {
        fprintf(stderr, "Loading solver parameters from: %s\n", g_solver_param_file);
    }
}

const char* solver_get_param_file() {
    return g_solver_param_file[0] ? g_solver_param_file : nullptr;
}
