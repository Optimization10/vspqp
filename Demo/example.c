#include "VSPQP.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <malloc.h>

// #include <cstdlib>
#include "time.h"
#include <sys/stat.h>

#define MAX_PROBLEM_ABSOLUTE_PATH_LEN 150

#define ABS_DIFF(a, b) ( ((a) > (b)) ? ( (a) - (b) ) : ( (b) - (a) ) )
#define CAST(arg, type) ( ((type) (arg)) )
#define TRUE  1
#define FALSE 0

/* The cleanup is done in-place */
void cleanupGraphName(char *graph_name)
{
    /* Remove directories */
    char *last_slash = strrchr(graph_name, '/');
    if (last_slash != NULL)
    {
        memmove(graph_name, last_slash + 1, strlen(last_slash + 1) + 1);
    }

    /* Remove extension */
    char *last_dot = strrchr(graph_name, '.');
    if (last_dot != NULL)
    {
        *last_dot = '\0';
    }

    return ;
}

static void getColTitle
(
    char           *titleGiven,
    char         *titleToWrite
)
{
    if(*titleGiven == '\0')
    {
        strcpy(titleToWrite, "Ovi ") ;
    }
    else
    {
        if( strchr(titleGiven, ',') != NULL)
        {
            printf("\nError: No comma allowed in column title.\n") ;
            exit(1) ;
        }
        strcpy(titleToWrite, titleGiven) ;
    }
    return ;
}


int Directory_Exists(const char *path)
{
    struct stat sb ;
    return stat(path, &sb) == 0 && S_ISDIR(sb.st_mode) ;
}

typedef struct {

    VSPINT num_nodes_total ;
    VSPINT num_edges_total ;

    VSPINT num_nodes_x ;
    VSPINT num_nodes_y ;
    VSPINT num_nodes_sep ;

    VSPFLOAT percent_nodes_x ;
    VSPFLOAT percent_nodes_y ;
    VSPFLOAT percent_nodes_sep ;

    VSPFLOAT time ;
} solution_stats ;



static void Print_Aggregate_Results
(
    VSPINT           num_sep,
    VSPINT           sum_imb,
    long double         time,
    unsigned int        seed,
    VSPINT        num_graphs
)
{
    printf("\nNum Graphs  : %llu" , CAST(num_graphs, long long unsigned)) ;
    printf("\nSep  : %llu" , CAST(num_sep, long long unsigned)) ;
    printf("\nImb  : %llu" , CAST(sum_imb, long long unsigned)) ;
    printf("\nTime : %.2Lf\n\n", time) ;

    FILE *fp = fopen("output/aggregate.txt", "w") ;
    if(fp == NULL)
    {
        printf("\nError: Could not open aggregate file") ;
        return ;
    }
    
    fprintf(fp, "Num Graphs  : %llu" , CAST(num_graphs, long long unsigned)) ;
    fprintf(fp, "\nSep  : %llu" , CAST(num_sep, long long unsigned)) ;
    fprintf(fp, "\nImb  : %llu" , CAST(sum_imb, long long unsigned)) ;
    fprintf(fp, "\nTime : %.2Lf", time) ;
    fprintf(fp, "\nSeed : %llu" , CAST(seed, long long unsigned)) ;
    

    fclose(fp) ;
    return ;
}

solution_stats* compute_solution_stats
(
    VSPINT            *x,
    VSPINT            *y,
    VSPINT             n,
    VSPLONG           nz,
    VSPFLOAT        time
)
{
    /* Local vars */
    VSPINT i ;
    VSPINT num_nodes_x = 0 ;
    VSPINT num_nodes_y = 0 ;

    /* Allocate memory */
    solution_stats *stats = calloc(1, sizeof(*stats)) ;

    /* Compute number of nodes in x and y */
    for(i = 0 ; i < n ; i++) {
        num_nodes_x += x[i] ;
        num_nodes_y += y[i] ;
    }

    /* Fill out number of nodes in stats struct */
    stats->num_nodes_total = n ;
    stats->num_nodes_x     = num_nodes_x ;
    stats->num_nodes_y     = num_nodes_y ;
    stats->num_nodes_sep   = n - num_nodes_x - num_nodes_y ;

    stats->num_edges_total = nz / 2 ;

    /* Fill out percentages in stats struct */
    stats->percent_nodes_x   = (VSPFLOAT) num_nodes_x * 100 / n ;
    stats->percent_nodes_y   = (VSPFLOAT) num_nodes_y * 100 / n ;
    stats->percent_nodes_sep = (VSPFLOAT) stats->num_nodes_sep * 100 / n ;

    /* Fill out the time */
    stats->time = time ;

    return stats ;
}


void reset_file(char* name)
{
    FILE* file = fopen(name, "w") ;
    fclose(file) ;
    return ;
}


void destruct_solve_result(solve_result *result)
{
    free(result->x) ;
    free(result->y) ;
    free(result) ;

    return ;
}

static FILE *Open_Problem_File
(
    char  *problem,
    char **search_dirs,
    int    num_search_dirs
)
{
    int i ;
    char *dir, path[MAX_PROBLEM_ABSOLUTE_PATH_LEN] ;
    FILE *fp ;

    for(i = 0 ; i < num_search_dirs ; i++)
    {
        dir = search_dirs[i] ;
        snprintf(path, MAX_PROBLEM_ABSOLUTE_PATH_LEN, "%s%s", dir, problem) ;
        fp = fopen(path, "rb") ;
        if(fp != NULL)
        {
            return fp ;
        }
    }
    printf("\n\nERROR: Could not open problem %s\n\n", problem) ;
    fflush(stdout) ;
    exit(1) ;
}


/******************************************************************************/
// Read Hager6 File
/******************************************************************************/
// Input:  a file to open (absolute or relative path. Prefer absolute)
static void Read_hager6_File
(
    char     *problem,
    char    **search_dirs,
    int       num_search_dirs,

    // Output
    VSPINT    *n,
    VSPINT  **Ai,
    VSPLONG **Ap
)
{
    FILE *fp ;
    fp = Open_Problem_File(problem, search_dirs, num_search_dirs) ;

    struct timespec start, end;
    clock_gettime(CLOCK_MONOTONIC, &start);

    // Read n and nz
    int32_t ntemp ;
    int64_t nztemp ;
    unsigned long tmp ;
    tmp = fread(&ntemp, sizeof(int32_t), 1, fp) ;
    tmp = fread(&nztemp, sizeof(int64_t), 1, fp) ;
    (void) tmp ; // silence unused result warning

    int32_t *tempAi = malloc(nztemp * sizeof(int32_t)) ;
    if (!tempAi)
    {
        *Ai = NULL ;
        *Ap = NULL ;
        return ;
    } ;

    tmp = fread(tempAi, sizeof(int32_t), nztemp, fp);
    (void) tmp ; // silence unused result warning

    int64_t *tempAp = malloc((ntemp + 1) * sizeof(int64_t));
    if (!tempAp)
    {
        free(tempAi) ;
        *Ai = NULL ;
        *Ap = NULL ;
        return ;
    }  ;

    tmp = fread(tempAp, sizeof(int64_t), ntemp + 1, fp);
    (void) tmp ; // silence unused result warning

    clock_gettime(CLOCK_MONOTONIC, &end) ;
    double read_time = (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) / 1e9 ;

    fclose(fp);

    // Write n
    *n = ntemp ;

    // Convert Ai array to VSPINTs
    *Ai = malloc(nztemp * sizeof(**Ai));
    if (!*Ai)
    {
        free(tempAi);
        free(tempAp);
        // return NULL ;
    }
    for (int64_t i = 0; i < nztemp; i++) (*Ai)[i] = tempAi[i];

    // Convert Ap array to VSPLONGs
    *Ap = malloc((ntemp + 1) * sizeof(**Ap) );
    if (!*Ap)
    {
        free(Ai) ;
        free(tempAi) ;
        free(tempAp) ;
        // return NULL ;
    }
    for (int32_t i = 0 ; i <= ntemp ; i++) (*Ap)[i] = tempAp[i] ;

    // Free memory
    free(tempAi);
    free(tempAp);
}



// Input: A file where each line has at most 1000 chars

// Output: on the nth call, it returns the nth line
// On any calls after the last line has been read, the function returns NULL
// Does NOT prepend a path
// Writes the next line from the list file to the provided buffer
// If it ever reads an empty line, 
VSPINT GetNextLine(const char* fileName, char* output, size_t outputSize)
{
    // Static variables to maintain state between calls
    static FILE* fp = NULL; // File pointer for reading the file
    static VSPINT eof_reached = 0; // Flag to track EOF state

    // If EOF was reached previously, return 0
    if (eof_reached) return 0;

    // Open file if not already open
    if (fp == NULL)
    {
        // Open the file
        fp = fopen(fileName, "r");
        if (fp == NULL) return 0;
    }

    // Temporary buffer for reading a line
    char line[1001];
    // Read the next line from the file
    if (fgets(line, sizeof(line), fp) != NULL)
    {
        // Remove trailing newline
        line[strcspn(line, "\n")] = '\0';

        // Copy line to output buffer
        strncpy(output, line, outputSize - 1);

        // Ensure null-termination
        output[outputSize - 1] = '\0';

        // Return 1 to indicate success
        return 1;
    }
    else
    {
        // Close file and set EOF state
        fclose(fp);
        fp = NULL;
        eof_reached = 1;
        // Return 0 to indicate end of file
        return 0;
    }
}



// Prepend the null terminated string in buffer A to the null terminated
// string in buffer B
// Returns 1 if success, and 0 if failure (if the combined length of the strings
// exceeds sizeBufferB)
VSPINT Prepend
(
    const char      *bufferA,
    char            *bufferB,
    size_t       sizeBufferB
)
{
    size_t lenA = strlen(bufferA) ;
    size_t lenB = strlen(bufferB) ;

    if (lenA + lenB + 1 > sizeBufferB)
    {
        return 1 ;
    }

    // Shift bufferB to the right by lenA positions
    memmove(bufferB + lenA, bufferB, lenB + 1) ;

    // Copy bufferA to the beginning
    memcpy(bufferB, bufferA, lenA) ;

    return 1 ; // success
}



/******************************************************************************/

// Write the columns id,n,edges,sep,imb,time, without a newline
static void Print_Result_Columns
(
    FILE           *file,
    char           *graph_name,
    solution_stats *solStats
)
{
    char cpy_graph_name[MAX_PROBLEM_ABSOLUTE_PATH_LEN] ;
    strcpy(cpy_graph_name, graph_name) ;
    cleanupGraphName(cpy_graph_name) ;

    fprintf(file, "%s,", cpy_graph_name) ;
    fprintf(file, "%lld,", (long long) solStats->num_nodes_total) ;
    fprintf(file, "%lld,", (long long) solStats->num_edges_total) ;
    fprintf(file, "%lld,", (long long) solStats->num_nodes_sep) ;
    fprintf(file, "%lld,", (long long) labs((long long) solStats->num_nodes_x - (long long) solStats->num_nodes_y)) ;
    fprintf(file, "%.6f", solStats->time) ;
}

// Write one row of output/singletons.csv: the columns of results.csv, then what
// the singleton solution did in the solve that just finished:
//   sing_tries        times it was triggered (0 = never)
//   sing_success      1 if it found an empty separator, else 0
//   no_edges          1 if some level had no edges, else 0
//   no_edges_success  1 or 0: did it succeed at a level with no edges. Blank if
//                     no level had no edges, or if only the finest graph had
//                     none, which is solved directly
//   max_cost          cost of the heaviest vertex at a level with no edges, i.e.
//                     the size of the largest connected component (hubs removed)
//   max_cost_over_u   1 if max_cost > u, else 0. These two are blank whenever
//                     no_edges_success is
static void Write_Singletons(char *graph_name, solution_stats *solStats)
{
    static bool first_time = true ;
    FILE *file = fopen("output/singletons.csv", first_time ? "w" : "a") ;
    if(file == NULL)
    {
        printf("\nError: Could not open output/singletons.csv\n") ;
        return ;
    }
    if(first_time)
    {
        fprintf(file, "id,n,edges,sep,imb,time,"
                      "sing_tries,sing_success,no_edges,no_edges_success,"
                      "max_cost,max_cost_over_u\n") ;
        first_time = false ;
    }

    singleton_stats *s = &G_Singleton_Stats ;
    Print_Result_Columns(file, graph_name, solStats) ;
    fprintf(file, ",%d,%d,%d,", s->tries, s->success, s->no_edges) ;
    if(s->no_edges_success >= 0)
    {
        fprintf(file, "%d,%lld,%d", s->no_edges_success,
                (long long) s->max_cost, s->max_cost_over_u) ;
    }
    else fprintf(file, ",,") ;
    fprintf(file, "\n") ;
    fclose(file) ;
}

void Write_Results
(
    char           *graph_name,
    solution_stats   *solStats,
    Options           *options
)
{
    static long long unsigned count = 0 ;
    count++ ;

    FILE *file ;
    if(count == 1)
    {
        // Reset file and write column titles
        file = fopen("output/results.csv", "w") ;
        fprintf(file, "id,n,edges,sep,imb,time\n" ) ;
    }
    else
    {
        file = fopen("output/results.csv", "a") ;
    }

    /* Write data */
    Print_Result_Columns(file, graph_name, solStats) ;
    fprintf(file, "\n") ;

    fclose(file) ;
    return ;
}


int main(int argc, char** argv)
{
    mallopt(M_MMAP_MAX, 0);         // keep large arrays in the heap
    mallopt(M_TRIM_THRESHOLD, -1);  // never return freed memory to the OS


    /*------------------------------------------------------------------------*/
    // User Controls for Choosing a Problem Set
    /*------------------------------------------------------------------------*/
     
    // Text file from which to read matrix names, one per line
    char matricesList[] = "data/to-solve" ;

    char *search_dirs[] =
    {
        // Ovi's computer folders
        "/home/ovi/data/suitesparse/symmetric/",
        "/home/ovi/network-repository/",

        // hager6 folders
        "/media/hager/datafile/symmetric/",
        "/home/onechita/network-repository/"
    } ;
    int num_search_dirs = sizeof(search_dirs) / sizeof(search_dirs[0]);
    char *name ;
    
    
    /*------------------------------------------------------------------------*/
    // Reset progress file and error log
    reset_file("./output/progress.txt") ;
    reset_file("./output/errors.txt") ;
    unsigned int seed ;

    // The seed can be given on the command line, e.g. ./Demo/example 3
    seed = (argc > 1) ? (unsigned int) atoi(argv[1]) : 1 ;

    srand(seed) ;
    printf("\nSeed : %u\n\n", seed ) ;

    /* Local vars */
    VSPINT                 sum_sep ;
    VSPINT                 sum_imb ;
    long double           sum_time ;
    struct timespec     start, end ;
    long double       elapsed_time ;
    Options           *options ;
    solve_result       *result = NULL ;


    /*** Options **************************************************************/
    options = construct_options() ;
    set_default_options(options) ;

    /* Coarsening Options */
    options->attempt_second_start = FALSE ;

    /* Upper Bound */
    // options->u_ratio_coarsest = 0.48 ;  // tighten coarse levels toward 0.48
    options->tighten_u = FALSE ;           // every level uses u_ratio_finest

    /* Initial Guess */
    options->initial_guess = bisection_initial_guess ;
    // options->ub_based_on_bisection = true ;
    options->initial_project = FALSE ;
    // options->initial_project = TRUE ;
    options->try_both_covers = FALSE ;
    options->bisection_ngp = 3 ;

    /* FM METIS*/
    options->FM_Limit = 320 ;
    options->FM_sides = FM_TWO_THEN_ONE_SIDED ;  // or FM_TWO_SIDED, FM_ONE_SIDED
    // options->FM_sides = FM_TWO_SIDED ;  // or FM_TWO_SIDED, FM_ONE_SIDED

    /* Gradient Projection on the Full VSP */
    options->vsp_grad_proj = FALSE ;
    options->vsp_ngp = 3 ;

    /* Gradient Projection on the FM Subspace */
    options->use_FM_subspace_grad_proj = FALSE ;
    options->noFM = 0.2 ;

    /* Branched coarsening */
    options->branch_seed         = seed ;  // the seed sets the branches' orders
    options->branch_permute_once = false ;  // true: random order on the
                                            // first level only


    Print_Options(options, "output/opts.txt") ;
    /*** I/O ******************************************************************/
    /* 1. Set column title for results.csv */
    char name_problem[MAX_PROBLEM_ABSOLUTE_PATH_LEN] = "" ;

    VSPINT num_graphs = 0 ;
    double total_time = 0 ;

    /*--------------------------------------------------------------------*/
    // Solve all problems using flips
    /*--------------------------------------------------------------------*/
    sum_imb  = 0 ;
    sum_sep  = 0 ;
    sum_time = 0 ;

    VSPINT n, *Ai ;
    VSPLONG *Ap ;
    while(GetNextLine(matricesList, name_problem,MAX_PROBLEM_ABSOLUTE_PATH_LEN))
    {
        num_graphs++ ;
        srand(seed) ;

        // Read the problem
        Read_hager6_File(name_problem, search_dirs, num_search_dirs,&n,&Ai,&Ap);

        // Log the current problem name
        FILE *f = fopen("./output/progress.txt", "a") ;
        fprintf(f, "Starting problem: %s\n", name_problem) ;
        fclose(f) ;

        // Solve the problem
        restart_decide_reset(options->restart_decision) ;
        clock_gettime(CLOCK_REALTIME, &start) ;
        result = VSP_Solve_2(n, Ap, Ai, options, name_problem) ;
        // result = VSP_Solve(n, Ap, Ai, options, name_problem) ;
        clock_gettime(CLOCK_REALTIME, &end);


        // Compute elapsed and aggregate time
        elapsed_time = compute_elapsed_time(start, end) ;
        total_time += elapsed_time ;


        // Compute solution stats
        solution_stats *sltn_stats =
        compute_solution_stats(result->x, result->y, n, Ap[n], elapsed_time);
        sum_sep += sltn_stats->num_nodes_sep ;
        sum_imb += ABS_DIFF(sltn_stats->num_nodes_x, sltn_stats->num_nodes_y) ; 
        sum_time += elapsed_time ;

        // Write to output/results.csv
        Write_Results(name_problem, sltn_stats, options) ;

        // Write to output/singletons.csv
        Write_Singletons(name_problem, sltn_stats) ;

        // Free memory
        free(Ai) ;
        free(Ap) ;
        destruct_solve_result(result) ;
        free(sltn_stats) ;
    }
    Print_Aggregate_Results(sum_sep, sum_imb, sum_time, seed, num_graphs) ;


    /* Free memory */
    destruct_options(options) ;
    return 0 ;
}



