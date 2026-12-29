/* Main file, essentially handles IO */
#pragma GCC diagnostic ignored "-Wmissing-field-initializers" /* Remove warnings about argp structures */
#include <cstring>
#include <cassert>
#include <cstdlib>
#include "mcutils.hpp"
#include "modcell.h"
#include <argp.h>
#include <error.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#if MIN_LOG
    #include <unistd.h>
    #include <sys/types.h>
    #include <sys/stat.h>
    #include <fcntl.h>
#endif


/* Macro and function declarations */
#define OPENFILER(filepath)\
    FILE *fp = nullptr;\
    if (!(fp = fopen (filepath, "r"))) {\
        fprintf (stderr, "error: file open failed '%s'\n", filepath);\
        exit(-1);\
    }

#define CLOSEFILE if (fp) fclose (fp);

#define READPARAM(id, type, sname) \
    if (fscanf(fp, #id"=%"#type"\n", &(sname->id)) !=1){ \
        fprintf (stderr, "error: parsing parameter'%s'\n", #id); \
        if (fp) fclose (fp); \
        exit(-1); \
    }


#define READMETADAT(id, type) \
    fscanf(fp, "%s\n", buff); lc++; \
    if (sscanf(buff, #id"=%"#type, &id) !=1){ \
        fprintf (stderr, "error: reading population file parameter: '%s'\n", #id); \
        if (fp) fclose (fp); \
        exit(-1); \
    }

MCproblem read_problem(const char *problem_dir);
bool is_not_candidate(Charlist *ncandfile, const char *rxnid);
char* map_rxn_id(const char *problem_dir_path, const char *model_rxn_id);
char* map_rxn_id(const char *problem_dir_path, const char *model_rxn_id);
void write_population(MCproblem *mcp, Population *pop, char *out_population_path);
void read_population(MCproblem *mcp, Population *pop, const char *population_path);
int get_rxn_idx(MCproblem *mcp, const char *rxn_id);
int get_model_idx(MCproblem *mcp, const char *model_id);

extern int mpi_pe, mpi_comm_size;

/* Function definitions */

/* CLI */
const char *argp_program_version = MODCELL_V_STRING; /* This variable is set by compiler */
const char *argp_program_bug_address = "https://github.com/trinhlab/modcell-hpc/issues";

/* Program documentation. */
static char doc[] ="Neccessary arguments:\n\t- PROBLEM_DIR: Path to problem directory with a .mps file for each production network, cand file (with a list of reaction candidates) and .ncand file for each production network with a list of fixed reactions per network.\n\t- OUTPUT_FILE: Path to output population file in .pop format. The file does not need to exist (In general it should not exist, since it would be overwritten) but the DIRECTORY containing the file MUST EXIST!\n\
\v modcell-hpc does not check argument bounds, so make sure the values you enter are valid.";

/* A description of the arguments we accept. */
static char args_doc[] = "PROBLEM_DIR OUTPUT_FILE";

/* Keys for options without short-options. */
#define OPT_MINIMIZE_MR  1            /* --minimize_mr */
#define OPT_MINIMIZE_DELETIONS  2     /* --deletion_minimizer */
#define OPT_DELETION_PRIORITY  3      /* --deletion_priority */
#define OPT_SOLVER_PARAMS_DIR  4      /* --solver-params-dir */
#define OPT_PRINT_INTERVAL  5         /* --print-interval */
#define OPT_FAST_DELETIONS  6         /* --fast_deletions */
#define OPT_VERIFY_FAST_DELETIONS  7  /* --verify_fast_deletions */

/* The options we understand. */
static struct argp_option options[] = {
  {"quiet",                     'q', 0,       0, "Don't produce any output" },
  {"initial_population",        'i', "FILE",  0, "Path to input population file in .pop format. If not included the first population will be initialized randomly" },
  {"objective_type",            'd', "STRING",    0, "Design objective. Current options are \"wgcp\", \"sGCP\" " },
  {"alpha",                     'a', "INT",       0, "Max. number of deletions" },
  {"beta",                      'b', "INT",       0, "Max. number of module reactions" },
  {"solver",                    'l', "STRING",    0, "LP solver: 'glpk' (default), 'gurobi', 'cplex', 'highs', 'mosek', or 'clp'" },
  {"solver-params-dir",         OPT_SOLVER_PARAMS_DIR, "DIR", 0, "Directory with solver-specific parameter files (gurobi.prm, cplex.prm, etc.). GLPK ignores this. If omitted or file missing, built-in defaults are used." },
  {"seed",                      'r', "INT",       0, "RNG seed. Note that actual seed will be seed + PE_number" },
  {"population_size",           's', "INT",       0, "Number of individuals" },
  {"crossover_probability",     'c', "FLOAT",       0, "Value between 0 and 1 that indicates the chances of crossover for each individual" },
  {"mutation_probability",      'm', "FLOAT",       0, "Value between 0 and 1 that indicates the chances of mutation for each individual" },
  {"migration_interval",        'g', "INT",       0, "Number of generations in between migrations. Note that since migration is asynchronous, this value indicates when migration will be initiated (assuming no migrations are pending, in such case new migration attempts will not be made until ongoing migrations are completed)" },
  {"migration_fraction",        'z', "FLOAT",     0, "Value between 0 and 1. Fraction of the population that will be transfered during migration" },
  {"migration_topology",        'y', "INT",       0, "0: Ring topology, islands communicate as a directed ring graph; 1: Random topology, each migration will send and receive from a random island other than itself." },
  {"migration_policy",          'p', "INT",       0, "0: replace_bottom, the top individuals are sent and the bottom replaced, 1, :replace_sent, the top individuals are sent and replaced; 2, random, Random individuals are sent and replaced. Option 0 maintains the sent individuals in the original population, 1 or 2 do not." },
  {"max_run_time",              't', "INT",       0, "Wall-clock run time in seconds for the main MOEA loop (allow some extra time for IO)" },
  {"n_generations",             'n', "INT",       0, "Maximum number of generations" },
  {"print-interval",            OPT_PRINT_INTERVAL, "INT", 0, "Log cumulative run time every N generations (default 10; use 1 for every generation)" },
  {"minimize_modules",               OPT_MINIMIZE_MR ,0, 0, "Run module reaction minimizer instead of MOEA"},
  {"deletion_minimizer",            OPT_MINIMIZE_DELETIONS ,0, 0, "Run deletion minimizer instead of MOEA"},
  {"deletion_priority",             OPT_DELETION_PRIORITY, "STRING", 0, "Production network name to prioritize during deletion minimization (only that network's objective is checked). Use with --deletion_minimizer."},
  {"fast_deletions",                OPT_FAST_DELETIONS, 0, 0, "Use reduced-cost shortcuts during deletion minimization (priority mode only). Use with --deletion_minimizer."},
  {"verify_fast_deletions",         OPT_VERIFY_FAST_DELETIONS, 0, 0, "Verify fast deletion shortcuts against full LP checks and report mismatches. Use with --fast_deletions."},
  { 0 }
};

/* Used by main to communicate with parse_opt. */
struct arguments
{
  char *args[2];     /* arg1 and arg2 */
  char *objective_type, *initial_population, *solver, *deletion_priority, *solver_params_dir;
  int alpha, beta, seed, max_run_time, migration_interval, population_size, verbose, n_generations, migration_policy, migration_topology, minimize_modules, minimize_deletions, fast_deletions, verify_fast_deletions, print_interval;
  float crossover_probability, mutation_probability, migration_fraction;
};

void load_parameters(MCproblem *mcp, struct arguments *arguments);

/* Parse a single option. */
static error_t
parse_opt (int key, char *arg, struct argp_state *state)
{
  /* Get the input argument from argp_parse, which we
     know is a pointer to our arguments structure. */
  struct arguments *arguments = static_cast<struct arguments*>(state->input);

  switch (key)
    {
    case 'q':
      arguments->verbose = 0;
      break;
    case 'i':
      arguments->initial_population = arg;
      break;
    case 'd':
      arguments->objective_type = arg;
      break;
    case 'a':
      arguments->alpha = atoi(arg);
      break;
    case 'b':
      arguments->beta = atoi(arg);
      break;
    case 'l':
      arguments->solver = arg;
      break;
    case 'r':
      arguments->seed = atoi(arg);
      break;
    case 's':
      arguments->population_size = atoi(arg);
      break;
    case 'c':
      arguments->crossover_probability = atof(arg);
      break;
    case 'm':
      arguments->mutation_probability = atof(arg);
      break;
    case 'g':
      arguments->migration_interval = atoi(arg);
      break;
    case 'z':
      arguments->migration_fraction = atof(arg);
      break;
    case 'y':
      arguments->migration_topology = atoi(arg);
      break;
    case 'p':
      arguments->migration_policy = atoi(arg);
      break;
    case 't':
      arguments->max_run_time = atoi(arg);
      break;
    case 'n':
      arguments->n_generations = atoi(arg);
      break;
    case OPT_PRINT_INTERVAL:
      arguments->print_interval = atoi(arg);
      break;
    case OPT_MINIMIZE_MR:
      arguments->minimize_modules = 1;
      break;
    case OPT_MINIMIZE_DELETIONS:
      arguments->minimize_deletions = 1;
      break;
    case OPT_DELETION_PRIORITY:
      arguments->deletion_priority = arg;
      break;
    case OPT_SOLVER_PARAMS_DIR:
      arguments->solver_params_dir = arg;
      break;
    case OPT_FAST_DELETIONS:
      arguments->fast_deletions = 1;
      break;
    case OPT_VERIFY_FAST_DELETIONS:
      arguments->verify_fast_deletions = 1;
      break;

    case ARGP_KEY_ARG:
      if (state->arg_num >= 2) /* Too many arguments. */
        argp_usage (state);
      arguments->args[state->arg_num] = arg;
      break;

    case ARGP_KEY_END:
      if (state->arg_num < 2) /* Not enough arguments. */
        argp_usage (state);
      break;

    default:
      return ARGP_ERR_UNKNOWN;
    }
  return 0;
}

/* Our argp parser. */
static struct argp argp = { options, parse_opt, args_doc, doc };

void
load_parameters(MCproblem *mcp, struct arguments *arguments)
{
    mcp->verbose = arguments->verbose;
    mcp->objective_type = arguments->objective_type;
    mcp->alpha = arguments->alpha;
    mcp->beta = arguments->beta;
    mcp->seed = arguments->seed;
    mcp->population_size = arguments->population_size;
    mcp->crossover_probability = arguments->crossover_probability;
    mcp->mutation_probability = arguments->mutation_probability;
    mcp->migration_interval = arguments->migration_interval;
    mcp->migration_size = (int)(arguments->migration_fraction * arguments->population_size);
    mcp->max_run_time = arguments->max_run_time;
    mcp->n_generations = arguments->n_generations;
    mcp->migration_topology = arguments->migration_topology;
    mcp->migration_policy = arguments->migration_policy;
    mcp->print_interval = (arguments->print_interval > 0)
        ? static_cast<unsigned int>(arguments->print_interval)
        : DEFAULT_PRINT_INTERVAL;
    /* Indicate if module reactions are used */
    mcp->use_modules = arguments->beta > 0;
}

/* CLI done */

MCproblem
read_problem(const char *problem_dir_path)
{
    int i,k,j,col_idx;
    unsigned int n_models = 0;
    char cand_path[256], prob_path[256], model_path[256], mparam_path[256], prod_rxn_name[256];
    Charlist cand_file={nullptr}, pd;
    MCproblem mcp;
    LPproblem *lp;

    pd = read_dir(problem_dir_path);

    /* Determine number of models and candidates*/
    for (i=0; i < static_cast<int>(pd.n); i++) {
        if(is_extension(pd.array[i], "mps"))
            n_models++;
        if(strcmp(pd.array[i], "cand") == 0) {
            set_full_path(cand_path, problem_dir_path, pd.array[i]);
            cand_file = read_file(cand_path);
        }
    }

    allocate_MCproblem(&mcp, n_models, cand_file.n);

    /* Read deletion candidate names */
    for (j=0; j < static_cast<int>(mcp.n_vars); j++)
        mcp.individual2id[j] = std::string(cand_file.array[j]);
    free_charlist(cand_file);

    #if MIN_LOG
        /* Legacy: redirects stdout to /dev/null to suppress GLPK output during MPS loading.
         * No longer needed — glp_term_hook() in solver_init() handles this cleanly.
         * MIN_LOG must remain 0; this block is kept only for historical reference. */
        int bak, new;
        fflush(stdout);
        bak = dup(1);
        new = open("/dev/null", O_WRONLY);
        dup2(new, 1);
        close(new);
    #endif

    /* Load problems */
    k=0;
    for (i=0; i < static_cast<int>(pd.n); i++) {
        if(is_extension(pd.array[i], "mps")) {
            char *model_name = remove_file_extension(pd.array[i]);
            mcp.model_names[k] = std::string(model_name);

            set_full_path(prob_path, problem_dir_path, pd.array[i]);

            lp = &(mcp.lps[k]);
            solver_read_mps(lp->solver, prob_path);
            solver_cache_objective(lp->solver);
            /* Construct an initial basis and solve once (wild-type, no deletions) so that
             * all subsequent per-individual LP evaluations start from a warm basis.
             * This significantly reduces simplex iterations across the entire MOEA run. */
            solver_adv_basis(lp->solver);
            solver_simplex(lp->solver);
            k++;
        }
    }
    free_charlist(pd);

    #if MIN_LOG
        fflush(stdout);
        dup2(bak, 1);
        close(bak);
    #endif

    /* Gather info to modify LP problems by individuals */
    for (k=0; k < static_cast<int>(mcp.n_models); k++){
        lp = &(mcp.lps[k]);
        strcpy(model_path, problem_dir_path);
        strcat(strcat(model_path, solver_get_prob_name(lp->solver)), ".ncand");
        Charlist ncandfile = read_file(model_path);

        solver_create_index(lp->solver);
        for(j=0; j < static_cast<int>(mcp.n_vars); j++) {
            col_idx = solver_find_col(lp->solver, mcp.individual2id[j].c_str()); /* If solver fails to find the column it will error */
            /* Create maps between indvidual and bounds */
            if(is_not_candidate(&ncandfile, mcp.individual2id[j].c_str()))
                lp->cand_col_idx[j] = NOT_CANDIDATE;
            else
                lp->cand_col_idx[j] = col_idx;

            /* Bound info*/
            lp->cand_col_type[j] = solver_get_col_type(lp->solver, col_idx);
            lp->cand_og_lb[j] = solver_get_col_lb(lp->solver, col_idx);
            lp->cand_og_ub[j] = solver_get_col_ub(lp->solver, col_idx);
        }

        /* Other parameters */
        strcpy(mparam_path, problem_dir_path);
        strcat(strcat(mparam_path, solver_get_prob_name(lp->solver)), ".param");

        OPENFILER(mparam_path)
            if (fscanf(fp, "prod_rxn_name=%s\n", prod_rxn_name) !=1) {
                fprintf (stderr, "error: parsing parameter prod_rxn_name\n"); exit(-1);}

        lp->prod_col_idx = solver_find_col(lp->solver, prod_rxn_name);
        READPARAM(max_prod_growth,lf,lp)
        
        /* Optional: max_prod_non_growth for sGCP objective */
        if (fscanf(fp, "max_prod_non_growth=%lf\n", &(lp->max_prod_non_growth)) != 1) {
            lp->max_prod_non_growth = -1.0; /* Mark as not available */
        }
        
        /* Optional: bio_rxn_name for sGCP objective - Map model ID to MPS ID */
        char bio_rxn_name_model[256];
        if (fscanf(fp, "bio_rxn_name=%s\n", bio_rxn_name_model) == 1) {
            /* Map model ID to MPS ID using rxnidmap.csv */
            char *bio_rxn_name_mps = map_rxn_id(problem_dir_path, bio_rxn_name_model);
            lp->bio_col_idx = solver_find_col(lp->solver, bio_rxn_name_mps);
            free(bio_rxn_name_mps);
        } else {
            lp->bio_col_idx = -1; /* Mark as not available */
        }
        
            CLOSEFILE

            /* Cleanup */
            solver_delete_index(lp->solver);
        free_charlist(ncandfile);
    }

    return mcp;
}

bool
is_not_candidate(Charlist *ncandfile, const char *rxnid)
{
    for (int i=0; i < static_cast<int>(ncandfile->n); i++)
        if(!strcmp(ncandfile->array[i], rxnid))
            return true;
    return false;
}

/* Map a model reaction ID to MPS reaction ID using rxnidmap.csv */
char* 
map_rxn_id(const char *problem_dir_path, const char *model_rxn_id)
{
    char rxnidmap_path[512];
    char line[512];
    char *mps_rxn_id = nullptr;
    FILE *fp;
    
    strcpy(rxnidmap_path, problem_dir_path);
    strcat(rxnidmap_path, "rxnidmap.csv");
    
    fp = fopen(rxnidmap_path, "r");
    if (!fp) {
        /* If rxnidmap.csv doesn't exist, assume model_rxn_id is already the MPS ID */
        return strdup(model_rxn_id);
    }
    
    /* Skip header line */
    if (fgets(line, sizeof(line), fp) == nullptr) {
        fclose(fp);
        return strdup(model_rxn_id);
    }
    
    /* Search for matching model_rxn_id */
    while (fgets(line, sizeof(line), fp)) {
        char model_id[256], mps_id[256];
        /* Parse CSV line: model_id,mps_id */
        if (sscanf(line, "%[^,],%s", model_id, mps_id) == 2) {
            if (strcmp(model_id, model_rxn_id) == 0) {
                mps_rxn_id = strdup(mps_id);
                break;
            }
        }
    }
    
    fclose(fp);
    
    /* If not found in map, use the original ID */
    if (mps_rxn_id == nullptr) {
        mps_rxn_id = strdup(model_rxn_id);
    }
    
    return mps_rxn_id;
}



void
write_population(MCproblem *mcp, Population *pop, char *out_population_path)
{
    int i,j,k;
    FILE *f;
    Individual *indv;

    if (!(f = fopen (out_population_path, "w"))) {
        fprintf (stderr, "error: file open failed '%s'.", out_population_path);
        exit(-1);
    }

    fprintf(f, "#METADATA\n");
    fprintf(f, "population_size=%d\n", mcp->population_size);
    fprintf(f, "alpha=%d\n", mcp->alpha);
    fprintf(f, "beta=%d\n", mcp->beta);

    for (i=0; i < static_cast<int>(pop->size()); i++) {
        indv = &(pop->indv[i]);
        fprintf(f, "#INDIVIDUAL\n");

        fprintf(f, "#DELETIONS\n");
        for (j=0; j < static_cast<int>(mcp->n_vars); j++)
            if ( indv->deletions[j] == DELETED_RXN )
                fprintf(f, "%s\n", mcp->individual2id[j].c_str());

        fprintf(f, "#MODULES\n");
        for (k=0; k < static_cast<int>(mcp->n_models); k++) {
            fprintf(f, "%s", mcp->model_names[k].c_str());
            for (j=0; j < static_cast<int>(mcp->n_vars); j++)
                if (mcp->use_modules)
                    if (indv->modules[k*mcp->n_vars + j] == MODULE_RXN)
                        fprintf(f, ",%s", mcp->individual2id[j].c_str());
            fprintf(f, "\n");
        }

        fprintf(f, "#OBJECTIVES\n");
        for (k=0; k < static_cast<int>(mcp->n_models); k++)
            fprintf(f, "%s,%lf\n", mcp->model_names[k].c_str(),
                    normalize_objective(indv->objectives[k]));
    }

    fprintf(f, "#ENDFILE\n");
    fclose(f);
    printf("Output population written to: %s\n",out_population_path);
}

/* Look up the MPS model name (new_model_ids) for a given original production network name
 * (og_model_ids) by reading modelidmap.csv in problem_dir_path.
 * Returns a newly malloc'd string that the caller must free, or NULL if not found.
 * File format (header + rows):  og_model_ids,new_model_ids */
char *
lookup_model_id_map(const char *problem_dir_path, const char *og_model_id)
{
    char map_path[512];
    snprintf(map_path, sizeof(map_path), "%s/modelidmap.csv", problem_dir_path);
    FILE *fp = fopen(map_path, "r");
    if (!fp) {
        fprintf(stderr, "error: could not open modelidmap.csv at '%s'\n", map_path);
        exit(-1);
    }
    char line[512];
    /* Skip header line */
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        fprintf(stderr, "error: modelidmap.csv is empty\n");
        exit(-1);
    }
    char og[256], nw[256];
    while (fgets(line, sizeof(line), fp)) {
        /* Strip trailing newline */
        line[strcspn(line, "\r\n")] = '\0';
        char *comma = strchr(line, ',');
        if (!comma) continue;
        *comma = '\0';
        strncpy(og, line,    sizeof(og)-1);  og[sizeof(og)-1] = '\0';
        strncpy(nw, comma+1, sizeof(nw)-1);  nw[sizeof(nw)-1] = '\0';
        if (strcmp(og, og_model_id) == 0) {
            fclose(fp);
            return strdup(nw);
        }
    }
    fclose(fp);
    return nullptr;
}

/* Notes: This can be replaced by a hash table, but the look up is only done during IO */
int
get_rxn_idx(MCproblem *mcp, const char *rxn_id)
{
    for (int j=0; j < static_cast<int>(mcp->n_vars); j++)
        if(mcp->individual2id[j] == rxn_id)
            return j;
    fprintf (stderr, "error: Reaction ID not found: '%s'\n", rxn_id);
    exit(-1);
}

int
get_model_idx(MCproblem *mcp, const char *model_id)
{
    for (int k=0; k < static_cast<int>(mcp->n_models); k++)
        if(mcp->model_names[k] == model_id)
            return k;
    fprintf (stderr, "error: Model ID not found: '%s'\n", model_id);
    exit(-1);
}


/* Loads a population file:
 * Notes:
 *      - Objectives could be calculated here and checked for consitency, currently objectives are not calculated until the moea procdure.
 */
void
read_population(MCproblem *mcp, Population *pop, const char *population_path)
{
    int population_size, alpha, beta;
    char buff[1000]; //TODO: Is there a way to detect overflow of this buffer?
    int lc = 0;
    bool in_deletions = false, in_modules = false;
    int indv_idx = -1, rxn_idx, model_idx;
    Individual *indv = nullptr;
    char *token, *string, *tofree = nullptr;

    FILE *fp = nullptr;
    if (!(fp = fopen (population_path, "r"))) {
        fprintf (stderr, "error: file open failed '%s'.", population_path);
        exit(-1);
    }

    /* Read metadata */
    fscanf(fp, "%s\n", buff); lc++;
    assert(strcmp(buff, "#METADATA") == 0);
    READMETADAT(population_size, d)
    READMETADAT(alpha, d)
    READMETADAT(beta, d)

    /* Deal with discrepancies between imput parameters and population file */
    if (population_size > static_cast<int>(mcp->population_size))
        printf("Population size in parameters (%i) below that of input population (%i), last individuals will be discarded\n", mcp->population_size, population_size);

    if (population_size < static_cast<int>(mcp->population_size))
        printf("Population size in parameters (%i) above that of input population (%i), missing individuals will be created randomly\n", mcp->population_size,  population_size);

    /* Currently ignoring discrepancies in alpha and beta parameters */

    /* Read individuals  */
    while (fscanf(fp, "%s\n", buff) != EOF) {
        lc++;

        if(strcmp(buff, "#INDIVIDUAL") == 0) {
            indv_idx++;
            if(indv_idx == static_cast<int>(mcp->population_size))
                break;
            indv = &(pop->indv[indv_idx]);
            set_blank_individual(mcp, indv);
            continue;
        }
        if(strcmp(buff, "#DELETIONS") == 0) {
            in_deletions = true;
            continue;
        }
        if(strcmp(buff, "#MODULES") == 0) {
            in_deletions = false;
            in_modules = true;
            continue;
        }
        if(strcmp(buff, "#OBJECTIVES") == 0) {
            in_modules = false;
            continue;
        }

        if (in_deletions) {
            rxn_idx = get_rxn_idx(mcp, buff);
            indv->deletions[rxn_idx] = DELETED_RXN;
        }

        if (in_modules && (mcp->use_modules)) {
            tofree = string = strdup(buff);
            assert(string != nullptr);
            token = strsep(&string, ",");
            model_idx = get_model_idx(mcp, token);
            while ((token = strsep(&string, ",")) != nullptr){
                rxn_idx = get_rxn_idx(mcp, token);
                indv->modules[model_idx*mcp->n_vars + rxn_idx] = MODULE_RXN;
            }
        }
    }
    if (fp) fclose(fp);
    if(tofree) free(tofree);

    /* Add extra individuals if needed */
    indv_idx++;
    while(indv_idx < static_cast<int>(mcp->population_size)){
        set_random_individual(mcp, &(pop->indv[indv_idx]));
        indv_idx++;
    }

}


int
main (int argc, char **argv)
{
    printf("Modcell version: %s\n", MODCELL_V_STRING);

    /* Parse  input */
    struct arguments arguments;

    /* Default values. */
    arguments.verbose = 1;
    arguments.initial_population = const_cast<char*>("");
    arguments.objective_type = const_cast<char*>("wgcp");
    arguments.solver = const_cast<char*>("glpk");
    arguments.solver_params_dir = const_cast<char*>("");
    arguments.alpha = 5;
    arguments.beta = 0;
    arguments.seed = 0;
    arguments.population_size = 200;
    arguments.crossover_probability = 0.8;
    arguments.mutation_probability = 0.05;
    arguments.migration_interval = 20;
    arguments.migration_fraction = 0.1;
    arguments.max_run_time = 10000000;
    arguments.n_generations = 500;
    arguments.print_interval = DEFAULT_PRINT_INTERVAL;
    arguments.migration_policy = 0;
    arguments.migration_topology = 0;
    arguments.minimize_modules = 0;
    arguments.minimize_deletions = 0;
    arguments.fast_deletions = 0;
    arguments.verify_fast_deletions = 0;
    arguments.deletion_priority = const_cast<char*>("");

    argp_parse (&argp, argc, argv, 0, 0, &arguments);

    /* Initialize MPI */
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_comm_size);
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_pe);

    if (mpi_pe == 0) printf("Comm size: %d.\n", mpi_comm_size);
#ifdef _OPENMP
    if (mpi_pe == 0 && arguments.verbose)
        printf("OpenMP threads: %d\n", omp_get_max_threads());
#endif

    /* Initialize solver based on user selection */
    SolverType solver_type = SOLVER_GLPK;
    
    if (strcmp(arguments.solver, "gurobi") == 0) {
        solver_type = SOLVER_GUROBI;
        if (mpi_pe == 0 && arguments.verbose) printf("Requesting Gurobi solver\n");
    } else if (strcmp(arguments.solver, "cplex") == 0) {
        solver_type = SOLVER_CPLEX;
        if (mpi_pe == 0 && arguments.verbose) printf("Requesting CPLEX solver\n");
    } else if (strcmp(arguments.solver, "highs") == 0) {
        solver_type = SOLVER_HIGHS;
        if (mpi_pe == 0 && arguments.verbose) printf("Requesting HiGHS solver\n");
    } else if (strcmp(arguments.solver, "mosek") == 0) {
        solver_type = SOLVER_MOSEK;
        if (mpi_pe == 0 && arguments.verbose) printf("Requesting MOSEK solver\n");
    } else if (strcmp(arguments.solver, "clp") == 0) {
        solver_type = SOLVER_CLP;
        if (mpi_pe == 0 && arguments.verbose) printf("Requesting Clp solver\n");
    } else if (strcmp(arguments.solver, "glpk") != 0 && strlen(arguments.solver) > 0) {
        if (mpi_pe == 0) fprintf(stderr, "Warning: Unknown solver '%s'. Using GLPK.\n", arguments.solver);
        solver_type = SOLVER_GLPK;
    } else {
        if (mpi_pe == 0 && arguments.verbose) printf("Using GLPK solver (default)\n");
    }
    
    solver_init(solver_type, arguments.verbose,
                arguments.solver_params_dir[0] ? arguments.solver_params_dir : nullptr,
                mpi_pe);

    /* read_problem() concatenates file names directly onto the directory path. */
    std::string problem_dir = arguments.args[0];
    if (!problem_dir.empty() && problem_dir[problem_dir.size() - 1] != '/')
        problem_dir += '/';
    MCproblem mcp = read_problem(problem_dir.c_str());
    load_parameters(&mcp, &arguments);
    compute_no_deletion_objectives(&mcp);
    fflush(stdout);

    /* Seed the global PCG32 RNG.  Adding mpi_pe to the user-supplied seed gives each
     * island a unique, deterministic random sequence so that parallel runs are
     * reproducible: the same seed with the same number of PEs always yields the same
     * result, while different PEs evolve fully independent populations. */
    pcg32_srandom(mcp.seed+mpi_pe, 54u);

    /* Intialize population */
    Population *initial_population = new Population();
    allocate_population(&mcp, initial_population, mcp.population_size);
    if (arguments.initial_population[0] == '\0') {
        if (mpi_pe == 0)  printf("(PE=0) Initial population not specified (initialize at random)\n");
        set_random_population(&mcp, initial_population);
    }
    else {
        if (mpi_pe == 0) printf("(PE=0) Reading initial population (path: %s)...", arguments.initial_population);
        read_population(&mcp, initial_population, arguments.initial_population);
        printf("done\n");
    }

    /* Run */
    if (arguments.minimize_modules)  {
        printf("Performing module minimization. MOEA will NOT run.\n");
        reset_lp_solve_count();
        minimize_mr(&mcp, initial_population);
        if (mcp.verbose) {
            long local_count = get_lp_solve_count();
            long total_count = 0;
            MPI_Reduce(&local_count, &total_count, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
            if (mpi_pe == 0)
                printf("LP solves (module minimizer): %ld\n", total_count);
        }
    }
    else if (arguments.minimize_deletions)  {
        printf("Performing deletion minimization. MOEA will NOT run.\n");
        int priority_k = -1;
        if (strlen(arguments.deletion_priority) > 0) {
            /* Map og_model_id -> new_model_id (MPS name) using modelidmap.csv */
            char *mps_model_name = lookup_model_id_map(arguments.args[0], arguments.deletion_priority);
            if (!mps_model_name) {
                fprintf(stderr, "error: '%s' not found in modelidmap.csv\n", arguments.deletion_priority);
                exit(-1);
            }
            priority_k = get_model_idx(&mcp, mps_model_name);
            printf("Deletion priority network: %s -> %s (index %d)\n", arguments.deletion_priority, mps_model_name, priority_k);
            free(mps_model_name);
        }
        if (arguments.verify_fast_deletions && !arguments.fast_deletions) {
            fprintf(stderr, "error: --verify_fast_deletions requires --fast_deletions\n");
            exit(-1);
        }
        if (arguments.fast_deletions && priority_k < 0) {
            fprintf(stderr, "error: --fast_deletions requires --deletion_priority\n");
            exit(-1);
        }
        reset_lp_solve_count();
        minimize_deletions(&mcp, initial_population, priority_k,
                           arguments.fast_deletions, arguments.verify_fast_deletions);
        if (mcp.verbose) {
            long local_count = get_lp_solve_count();
            long total_count = 0;
            MPI_Reduce(&local_count, &total_count, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
            if (mpi_pe == 0)
                printf("LP solves (deletion minimizer): %ld\n", total_count);
        }
    }
    else
        run_moea(&mcp, initial_population);

    /* Write ouput */
    char pop_path[256];
    if (arguments.minimize_modules || arguments.minimize_deletions) {
        if (mpi_pe == 0)
            write_population(&mcp, initial_population, arguments.args[1]);
    } else if (mpi_comm_size > 1) {
        sprintf(pop_path, "%s_%i", arguments.args[1], mpi_pe);
        write_population(&mcp, initial_population, pop_path);
    } else {
        write_population(&mcp, initial_population, arguments.args[1]);
    }

    /* Wait for all processes before exiting (Avoid attempts to communicate with finished processes).*/
    MPI_Barrier(MPI_COMM_WORLD);
    if (mpi_pe == 0) printf("Barrier reached, all processes exiting...\n");

    /* Cleanup */
    free_population(&mcp, initial_population);
    delete initial_population;
    MPI_Finalize();

    return(0);
}

