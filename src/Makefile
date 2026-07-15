CXX=mpic++

# ============================================================================
# SOLVER PATHS - Modify these if your installations are elsewhere
# ============================================================================
GLPK_DIR ?= /nfs/home/gkhan2/ModCell/glpk-4.65
GLPK_INC = $(GLPK_DIR)/src
GLPK_LIB = $(GLPK_DIR)/src/.libs

GUROBI_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gurobi1301/linux64
GUROBI_INC = $(GUROBI_DIR)/include
GUROBI_LIB = $(GUROBI_DIR)/lib

CPLEX_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/CPLEX/cplex2212
CPLEX_INC = $(CPLEX_DIR)/cplex/include
CPLEX_LIB = $(CPLEX_DIR)/cplex/lib/x86-64_linux/static_pic

HIGHS_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/HiGHS_rebuilt
HIGHS_INC = $(HIGHS_DIR)/include/highs
HIGHS_LIB = $(HIGHS_DIR)/lib64

SCIP_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/scipoptsuite-10.0.1
SCIP_INC = $(SCIP_DIR)/include
SCIP_LIB = $(SCIP_DIR)/lib64

MOSEK_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/mosek/11.1/tools/platform/linux64x86
MOSEK_INC = $(MOSEK_DIR)/h
MOSEK_LIB = $(MOSEK_DIR)/bin

CLP_DIR ?= /lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/Clp_install
CLP_INC = $(CLP_DIR)/include/coin-or
CLP_LIB = $(CLP_DIR)/lib

# ============================================================================
# BASE CONFIGURATION (GLPK is always required)
# ============================================================================
MODCELL_V_STRING := $(shell git rev-parse HEAD | sed 's:\(.*\):\x27"\1"\x27:')
CXXFLAGS = -O3 -DMODCELL_V_STRING=$(MODCELL_V_STRING) -Wall -I$(GLPK_INC) -std=c++11
LIBS = $(GLPK_LIB)/libglpk.a -lm
SRC_EXTRA =

# ============================================================================
# AUTO-DETECT AVAILABLE SOLVERS - All found solvers will be compiled in
# ============================================================================

# Check for Gurobi (need both header and library)
GUROBI_HEADER := $(wildcard $(GUROBI_INC)/gurobi_c.h)
GUROBI_LIBSO := $(wildcard $(GUROBI_LIB)/libgurobi130.so)
ifneq ($(GUROBI_HEADER),)
ifneq ($(GUROBI_LIBSO),)
$(info [✓] Gurobi found: including support)
CXXFLAGS += -DUSE_GUROBI -I$(GUROBI_INC)
LIBS += -L$(GUROBI_LIB) -lgurobi_c++ -lgurobi130 -lpthread
SRC_EXTRA += lp_solver_gurobi.cpp
else
$(info [✗] Gurobi: header found but library missing at $(GUROBI_LIB)/libgurobi130.so - skipping)
endif
else
$(info [✗] Gurobi: header not found at $(GUROBI_INC)/gurobi_c.h - skipping)
endif

# Check for CPLEX (need both header and library)
CPLEX_HEADER := $(wildcard $(CPLEX_INC)/ilcplex/cplex.h)
CPLEX_LIBA := $(wildcard $(CPLEX_LIB)/libcplex.a)
ifneq ($(CPLEX_HEADER),)
ifneq ($(CPLEX_LIBA),)
$(info [✓] CPLEX found: including support)
CXXFLAGS += -DUSE_CPLEX -I$(CPLEX_INC)
LIBS += -L$(CPLEX_LIB) -lcplex -lpthread -ldl
SRC_EXTRA += lp_solver_cplex.cpp
else
$(info [✗] CPLEX: header found but library missing at $(CPLEX_LIB)/libcplex.a - skipping)
endif
else
$(info [✗] CPLEX: header not found at $(CPLEX_INC)/ilcplex/cplex.h - skipping)
endif

# Check for HiGHS (need both header and library)
HIGHS_HEADER := $(wildcard $(HIGHS_INC)/Highs.h)
HIGHS_LIBA := $(wildcard $(HIGHS_LIB)/libhighs.a)
ifneq ($(HIGHS_HEADER),)
ifneq ($(HIGHS_LIBA),)
$(info [✓] HiGHS found: including support)
CXXFLAGS += -DUSE_HIGHS -I$(HIGHS_INC)
LIBS += -L$(HIGHS_LIB) -lhighs -lz
SRC_EXTRA += lp_solver_highs.cpp
else
$(info [✗] HiGHS: header found but library missing at $(HIGHS_LIB)/libhighs.a - skipping)
endif
else
$(info [✗] HiGHS: header not found at $(HIGHS_INC)/Highs.h - skipping)
endif

# Check for SCIP (need both header and library)
SCIP_HEADER := $(wildcard $(SCIP_INC)/scip/scip.h)
SCIP_LIBSO := $(wildcard $(SCIP_LIB)/libscip.so)
ifneq ($(SCIP_HEADER),)
ifneq ($(SCIP_LIBSO),)
$(info [✓] SCIP found: including support)
CXXFLAGS += -DUSE_SCIP -I$(SCIP_INC)
LIBS += -L$(SCIP_LIB) -lscip -lpthread
SRC_EXTRA += lp_solver_scip.cpp
else
$(info [✗] SCIP: header found but library missing at $(SCIP_LIB)/libscip.so - skipping)
endif
else
$(info [✗] SCIP: header not found at $(SCIP_INC)/scip/scip.h - skipping)
endif

# Check for MOSEK (need both header and library)
MOSEK_HEADER := $(wildcard $(MOSEK_INC)/mosek.h)
MOSEK_LIBSO := $(wildcard $(MOSEK_LIB)/libmosek64.so)
ifneq ($(MOSEK_HEADER),)
ifneq ($(MOSEK_LIBSO),)
$(info [✓] MOSEK found: including support)
CXXFLAGS += -DUSE_MOSEK -I$(MOSEK_INC)
LIBS += -L$(MOSEK_LIB) -lmosek64 -lpthread
SRC_EXTRA += lp_solver_mosek.cpp
else
$(info [✗] MOSEK: header found but library missing at $(MOSEK_LIB)/libmosek64.so - skipping)
endif
else
$(info [✗] MOSEK: header not found at $(MOSEK_INC)/mosek.h - skipping)
endif

# Check for Clp (need both header and library)
CLP_HEADER := $(wildcard $(CLP_INC)/ClpSimplex.hpp)
CLP_LIBSO := $(wildcard $(CLP_LIB)/libClp.so)
ifneq ($(CLP_HEADER),)
ifneq ($(CLP_LIBSO),)
$(info [✓] Clp found: including support)
CXXFLAGS += -DUSE_CLP -I$(CLP_INC)
LIBS += -L$(CLP_LIB) -lClp -lOsiClp -lOsi -lCoinUtils -lpthread -Wl,-rpath,$(CLP_LIB)
SRC_EXTRA += lp_solver_clp.cpp
else
$(info [✗] Clp: header found but library missing at $(CLP_LIB)/libClp.so - skipping)
endif
else
$(info [✗] Clp: header not found at $(CLP_INC)/ClpSimplex.hpp - skipping)
endif

$(info )
$(info Building modcell3 with $(words $(SRC_EXTRA)) additional solver(s))
$(info )

ifeq ($(flags), develop)
	CXXFLAGS = -Wall -Wpedantic -g -Wextra -Wno-sign-compare -DMODCELL_V_STRING=$(MODCELL_V_STRING) -I$(GLPK_INC) -std=c++11
endif
ifeq ($(flags), optimize)
	CXXFLAGS = -O3 -march=native -Wall -DMODCELL_V_STRING=$(MODCELL_V_STRING) -I$(GLPK_INC) -std=c++11
endif

ifeq ($(flags), portable)
	CXXFLAGS = -O3 -Wall -DMODCELL_V_STRING=$(MODCELL_V_STRING) -I$(GLPK_INC) -std=c++11
endif
ifeq ($(link), dynamic)
	LIBS = -L$(GLPK_LIB) -lglpk
endif

# OpenMP: parallelize calculate_objectives() over production networks (lps[k]).
# Runtime thread count is controlled via OMP_NUM_THREADS (1 = serial behavior).
CXXFLAGS += -fopenmp
LIBS += -fopenmp

SRC_BASE = modcell.cpp functions.cpp init.cpp module_minimizer.cpp deletion_minimizer.cpp mpi_minimizer_gather.cpp moea.cpp pcg_basic.cpp lp_solver.cpp lp_solver_params.cpp lp_solver_glpk.cpp
SRC = $(SRC_BASE) $(SRC_EXTRA)
ODIR = obj

_OBJ = $(SRC:.cpp=.o)
OBJ = $(patsubst %,$(ODIR)/%,$(_OBJ))

$(ODIR)/%.o: %.cpp
	$(CXX) -c -o $@ $< $(CXXFLAGS)

modcell3: $(OBJ)
	$(CXX) -o $@ $^ $(CXXFLAGS) $(LIBS)

clean:
	rm -f $(ODIR)/*.o modcell3

.PHONY : clean
