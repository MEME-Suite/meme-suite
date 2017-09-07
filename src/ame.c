/********************************************************************
 * FILE: ame.c
 * AUTHOR: Robert McLeay
 * CREATE DATE: 19/08/2008
 * PROJECT: MEME suite
 * COPYRIGHT: 2008, Robert McLeay
 *
 * ame is a yet unpublished algorithm that seeks to assist in
 * determining whether a given transcription factor regulates a set
 * of genes that have been found by an experimental method that
 * provides ranks, such as microarray or ChIp-chip.
 *
 *
 ********************************************************************/

#include <assert.h>
#include <stdarg.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <ctype.h>
#include <time.h>
#include <sys/stat.h>
#include <libgen.h>
#include "alphabet.h"
#include "ame.h"
#include "array.h"
#include "cisml.h"
#include "config.h"
#include "fasta-io.h"
#include "fisher_exact.h"
#include "io.h"
#include "matrix.h"
#include "motif-in.h"
#include "motif_regexp.h"
#include "projrel.h"
#include "ramen_scan.h"
#include "ranksum_test.h"
#include "regress.h"
#include "simple-getopt.h"
#include "spearman-rank-correlation.h"
#include "string-list.h"
#include "utils.h"
#include "red-black-tree.h"

VERBOSE_T verbosity = NORMAL_VERBOSE;

static const double range = 100; // used for creating PSSMs
static const int gcbins = 1; 	// used for creating PSSMs
int min_linreg_samples = 30;	// Don't trust p-value estimate below 30 samples.


/*
 * Global Variables
 */

static MOTIF_DB_T **dbs;
static rsc_motifs_t motifs;
static MATRIX_T* pssms;

static rsc_arg_t default_args;
static rsc_arg_t args;

static time_t  t0, t1; /* measuring time */
static clock_t c0, c1; /* measuring cpu_time */

static double number_of_tests = 0;	// number of multiple tests applied

static double** results;
static STRING_LIST_T* seq_ids;
static ARRAY_T* seq_fscores;
static double* factorial_array;

// maximum line length for output (set buffer size bigger than needed)
// no real global use of this, global for convenience: keep it that way
#define MAXLINE 1000
static char buffer [MAXLINE];

#define DEFAULTDIR "ame_out"

static char *default_output_dirname = DEFAULTDIR;  // default output directory name
static const char *text_filename = "ame.txt";
static const char *html_filename = "ame.html";
static const char *template_filename = "ame_template.html";

const char *pvalue_method_names[] = {"Wilcoxon rank-sum test", "Fisher's exact test", "multihg", 
  "long_multihg", "linear regression", "Spearman's correlation coefficient"};
const char *scoring_method_names[] = {"avg_odds", "max_odds", "sum_odds", 
  "total_hits"};
const char *bg_format_names[] = {"uniform", "motif", "file"};

static rsc_result_t * init_result(
    rsc_result_t *new_result, // NULL => create a new one and return it
    int db_idx,
    MOTIF_T *motif,           // motif to copy into result
    int pos,                  // P
    int neg,                  // N 
    int tp,                   // tp 
    int fp,                   // fp 
    double thresh,            // score threshold
    double log_pleft,         // p-values for left, right and both tails
    double log_pright,
    double log_pboth,
    double u,
    double rho
);

static void rsc_print_results(char *format, ...); // send output to the text file
static void final_print_results(); 	// finalise outputs and close files

static char * my_strdup(const char *s1); // returns "" string if passed a NULL pointer

/*************************************************************************
 * Initializations of parameters to defaults
 *************************************************************************/

void rsc_set_defaults() {
  default_args.alph_file = NULL;
  default_args.bg_source = NULL;
  default_args.outputdir = default_output_dirname;
  default_args.motif_sources = arraylst_create();
  default_args.selected_motifs = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, NULL);
  default_args.scan_both_strands = true; // AME scans both strands.
  default_args.scan_separately = false;
  default_args.seq_source = NULL;
  default_args.control_filename = NULL;
  default_args.commandline = NULL;
  default_args.pseudocount = 0.25;
  default_args.scoring = AVG_ODDS; 
  default_args.verbose = NORMAL_VERBOSE;
  default_args.rs_method = QUICK_RS;
  default_args.positive_list = POS_FL;
  default_args.pvalue_method = FISHER_METHOD; 
  default_args.fisher_pwm_threshold = 1;
  default_args.fisher_fasta_threshold = 1e-3;
  default_args.pvalue_threshold = 2e-4;
  default_args.evalue_report_threshold = 10.0;
  default_args.length_correction = FALSE;
  default_args.log_pwmscores = FALSE;
  default_args.log_fscores = FALSE;
  default_args.linreg_normalise = FALSE;
  default_args.linreg_switchxy = TRUE;
  default_args.clobber = TRUE;
  default_args.silent = FALSE;
  default_args.fix_partition = -1; //i.e. disabled.
  default_args.text_output = NULL;
  default_args.html_output = NULL;
  default_args.json_output = NULL;
  //Now copy the defaults into the real args
  memcpy(&args, &default_args, sizeof(rsc_arg_t));
}

/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(rsc_arg_t *args) {
  alph_release(args->alphabet);
  rbtree_destroy(args->selected_motifs);
  arraylst_destroy(NULL, args->motif_sources);
}

/*************************************************************************
 * Entry point for AME
 *************************************************************************/
int main(int argc, char *argv[]) {

  int i;

  char *version_message = "AME (Analysis of Motif Enrichment): Compiled on " __DATE__ " at " __TIME__ "\n"
      "------------------------------\n"
      "Copyright (c) Robert McLeay <r.mcleay@imb.uq.edu.au> & Timothy Bailey <t.bailey@imb.uq.edu.au>, 2009.\n\n";

  /* Record the execution start and end times */
  if (verbosity >= HIGH_VERBOSE) {
    t0 = time(NULL);
    c0 = clock();
  }

  // Initialize random number generator.
  srand_mt(0);

  rsc_set_defaults(); 		// Set default cmd line args.
  rsc_getopt(argc, argv); 	// Get command line args.

  if (args.control_filename) {
    rsc_print_results("Not in partition maximization mode. "
      "Fixing partition at the number of primary sequences (%d).\n\n", args.fix_partition);
  } else if (args.fix_partition > 0) {
    rsc_print_results("Not in partition maximization mode. "
      "Fixing partition at %i.\n\n", args.fix_partition);
  } else {
    rsc_print_results("In partition maximization mode.\n\n");
  }

  rsc_print_results("Adjusted p-value threshold for reporting results: %g\n", args.evalue_report_threshold);

  // skip this stuff if testing: don't really care if paths change or compiled on a different date
  if (!args.silent) {
    rsc_print_results("%s", version_message);
    rsc_print_results("Command line\n%s\n\n", args.commandline);
  }

  //rsc_load_motifs(); 		// Load the motifs from the file.
  rsc_load_motifs_and_background(&args); 		// Load the motifs from the file.

  rsc_scan_sequences(); 	// Load each sequence, scanning with each motif to determine score.

  if (args.pvalue_method != RANKSUM_METHOD) {
    fisher_exact_init(get_num_strings(seq_ids)); // Generate the table of log factorials
    factorial_array = fisher_exact_get_log_factorials();
  }

  rsc_get_scores(); // Do the significance tests to associate each motif with the set.

  cleanup_options(&args);

  rsc_terminate(0); //Successfully end.

  return 0; //shuts up a warning.
}

// send line unaltered to the text output
void rsc_print_results (char* format, ...) {
  va_list arg_ptrs;
  va_start(arg_ptrs, format);
  vfprintf(args.text_output, format, arg_ptrs);
  va_end(arg_ptrs);
}

static void record_result(rsc_result_t* result, double log_corrected_pvalue) {
  int i, j, len, alen;
  MATRIX_T *freqs;
  ARRAY_T *row;
  jsonwr_start_object_value(args.json_output);
  jsonwr_lng_prop(args.json_output, "db", result->db_idx);
  jsonwr_str_prop(args.json_output, "id", get_motif_id(result->motif));
  if (get_motif_id2(result->motif)[0] != '\0')
    jsonwr_str_prop(args.json_output, "alt", get_motif_id2(result->motif));
  jsonwr_lng_prop(args.json_output, "len", get_motif_length(result->motif));
  jsonwr_dbl_prop(args.json_output, "motif_evalue", get_motif_evalue(result->motif));
  jsonwr_dbl_prop(args.json_output, "motif_nsites", get_motif_nsites(result->motif));
  if (has_motif_url(result->motif)) 
    jsonwr_str_prop(args.json_output, "url", get_motif_url(result->motif));
  alen = alph_size_core(get_motif_alph(result->motif));
  len = get_motif_length(result->motif);
  freqs = get_motif_freqs(result->motif);
  jsonwr_property(args.json_output, "pwm");
  jsonwr_start_array_value(args.json_output);
  for (i = 0; i < len; i++) {
    row = get_matrix_row(i, freqs);
    jsonwr_start_array_value(args.json_output);
    for (j = 0; j < alen; j++) {
      jsonwr_dbl_value(args.json_output, get_array_item(j, row));
    }
    jsonwr_end_array_value(args.json_output);
  }
  jsonwr_end_array_value(args.json_output);
    
  // Stuff for partitioning or for optimizing over PWM in Fisher method
  jsonwr_lng_prop(args.json_output, "pos", result->pos);
  jsonwr_lng_prop(args.json_output, "neg", result->neg);
  jsonwr_lng_prop(args.json_output, "tp", result->tp);
  jsonwr_lng_prop(args.json_output, "fp", result->fp);
  jsonwr_dbl_prop(args.json_output, "score_threshold", result->thresh);

  // Stuff for all methods
  int n_motifs = motifs.num_b4_rc;
  char *corrected_pvalue = print_log_value(NULL, log_corrected_pvalue, 2);
  char *evalue = print_log_value(NULL, log_corrected_pvalue + log(n_motifs), 2);
  jsonwr_str_prop(args.json_output, "corrected_pvalue", corrected_pvalue);
  jsonwr_str_prop(args.json_output, "evalue", evalue);
  jsonwr_dbl_prop(args.json_output, "number_of_tests", number_of_tests);
  myfree(corrected_pvalue);
  myfree(evalue);

  // Extra stuff for LINREG_METHOD
  if (args.pvalue_method == LINREG_METHOD) {
    jsonwr_dbl_prop(args.json_output, "pearsons_rho", result->rho);
    jsonwr_dbl_prop(args.json_output, "m", result->log_pleft);
    jsonwr_dbl_prop(args.json_output, "b", result->log_pboth);
    jsonwr_dbl_prop(args.json_output, "mean_square_error", result->u);
  } 

  // Extra stuff for SPEARMANS_METHOD
  if (args.pvalue_method == SPEARMAN_METHOD) {
    jsonwr_dbl_prop(args.json_output, "spearmans_rho", result->rho);
  }

  jsonwr_end_object_value(args.json_output);
}

// close the output files
static void final_print_results () {
  fclose(args.text_output);
  if (args.html_output) {
    if (htmlwr_output(args.html_output) != NULL) {
      die("Expected only one replacement variable in template.\n");
    }
    htmlwr_destroy(args.html_output);
    args.html_output = NULL;
  }
}

void rsc_getopt(int argc, char *argv[]) {
  const int num_options = 25; // change this if the number of options changes
  cmdoption const motif_scan_options[] = {
    {"xalph", REQUIRED_VALUE},
    {"control", REQUIRED_VALUE},
    {"bgfile", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"pseudocount", REQUIRED_VALUE},
    {"fasta-threshold", REQUIRED_VALUE},
    {"pwm-threshold", REQUIRED_VALUE},
    {"pvalue-threshold", REQUIRED_VALUE},
    {"evalue-report-threshold", REQUIRED_VALUE},
    {"scoring", REQUIRED_VALUE},
    {"method", REQUIRED_VALUE},
    {"rsmethod", REQUIRED_VALUE},
    {"poslist", REQUIRED_VALUE},
    {"verbose", REQUIRED_VALUE},
    {"silent", NO_VALUE},
    {"length-correction", NO_VALUE},
    {"linreg-switchxy", NO_VALUE},
    {"log-fscores", NO_VALUE},
    {"log-pwmscores", NO_VALUE},
    {"normalise-affinity", NO_VALUE},
    {"fix-partition", REQUIRED_VALUE},
    {"h", NO_VALUE},
    {"help", NO_VALUE},
    {"version", NO_VALUE}
  };

  int option_index = 0;
  char* option_name = NULL;
  char* option_value = NULL;
  const char * message = NULL;
  BOOLEAN_T bad_options = FALSE;
  int i;

  if (simple_setopt(argc, argv, num_options, motif_scan_options) != NO_ERROR) {
    die("Error processing command line options: option name too long.\n");
  }

  /*
   * Now parse the command line options
   */
  //simple_getopt will return 0 when there are no more options to parse
  while(simple_getopt(&option_name, &option_value, &option_index) > 0) {
    if (args.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "ame Option: %s - %s\n",option_name, option_value);
    }
    if (strcmp(option_name, "xalph") == 0) {
      args.alph_file = option_value;
    } else if (strcmp(option_name, "control") == 0) {
      args.control_filename = option_value;
    } else if (strcmp(option_name, "bgfile") == 0) {
      args.bg_source = option_value;
    } else if (strcmp(option_name, "o") == 0) {
      args.outputdir = option_value;
    } else if (strcmp(option_name, "oc") == 0) {
      args.outputdir = option_value;
      args.clobber = TRUE;
    } else if (strcmp(option_name, "rsmethod") == 0) {
      if (strcmp(option_value,"quick")==0) {
        args.rs_method = QUICK_RS;
	DEBUG_MSG(NORMAL_VERBOSE, "Using quick ranksum calculation method.\n");
      } else if (strcmp(option_value,"better") == 0) {
        args.rs_method = BETTER_RS;
        fprintf(stderr, "More accurate ranksum calculation method not yet supported.\n");
        exit(EXIT_FAILURE);
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "pseudocount") == 0) {
      args.pseudocount = atof(option_value);
    } else if (strcmp(option_name, "pwm-threshold") == 0) {
      args.fisher_pwm_threshold = atof(option_value);
    } else if (strcmp(option_name, "fasta-threshold") == 0) {
      args.fisher_fasta_threshold = atof(option_value);
    } else if (strcmp(option_name, "pvalue-threshold") == 0) {
      args.pvalue_threshold = atof(option_value);
    } else if (strcmp(option_name, "evalue-report-threshold") == 0) {
      args.evalue_report_threshold = atof(option_value);
    } else if (strcmp(option_name, "scoring") == 0) {
      if (strcmp(option_value,"avg")==0) {
        args.scoring = AVG_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using average odds scoring.\n");
      } else if (strcmp(option_value,"sum") == 0) {
        args.scoring = SUM_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using sum of odds scoring.\n");
      } else if (strcmp(option_value,"max") == 0) {
        args.scoring = MAX_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using maximum odds scoring.\n");
      } else if (strcmp(option_value,"totalhits") == 0) {
        args.scoring = TOTAL_HITS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using total hits scoring.\n");
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "poslist") == 0) {
      if (strcmp(option_value,"fasta") == 0) {
        args.positive_list = POS_FL;
      } else if (strcmp(option_value,"pwm") == 0) {
        args.positive_list = POS_PWM;
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "method") == 0) {
      if (strcmp(option_value,"ranksum")==0) {
        args.pvalue_method = RANKSUM_METHOD;
      } else if (strcmp(option_value,"fisher") == 0) {
        args.pvalue_method = FISHER_METHOD;
      } else if (strcmp(option_value,"3dmhg") == 0) {
        args.pvalue_method = MULTIHG_METHOD;
      } else if (strcmp(option_value,"4dmhg") == 0) {
        args.pvalue_method = LONG_MULTIHG_METHOD;
      } else if (strcmp(option_value,"linreg") == 0) {
        args.pvalue_method = LINREG_METHOD;
      } else if (strcmp(option_value,"spearman") == 0) {
        args.pvalue_method = SPEARMAN_METHOD;
      } else {
        rsc_usage("Unrecognized --method value: %s\n", option_value);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "verbose") == 0) {
      args.verbose = atoi(option_value);
      verbosity = args.verbose;
      if (args.verbose <= INVALID_VERBOSE || args.verbose > DUMP_VERBOSE) {
        rsc_usage("You must specify a value for --verbose in the range [1..5].\n");
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "silent") == 0) {
      args.silent = TRUE; // omit from usage message: for generating test output
    } else if (strcmp(option_name, "length-correction") == 0) {
      args.length_correction = TRUE;
    } else if (strcmp(option_name, "log-fscores") == 0) {
      args.log_fscores = TRUE;
    } else if (strcmp(option_name, "log-pwmscores") == 0) {
      args.log_pwmscores = TRUE;
    } else if (strcmp(option_name, "normalise-affinity") == 0) {
      args.linreg_normalise = TRUE;
      DEBUG_MSG(NORMAL_VERBOSE, "Normalising per-motif scores.\n");
    } else if (strcmp(option_name, "fix-partition") == 0) {
      args.fix_partition = atoi(option_value);
    } else if (strcmp(option_name, "linreg-switchxy") == 0) {
      args.linreg_switchxy = FALSE;
    } else if (strcmp(option_name, "help") == 0 || strcmp(option_name, "h") == 0) {
      rsc_usage(NULL);
      rsc_terminate(0);
    } else if (strcmp(option_name, "version") == 0) {
      fprintf(stdout, VERSION "\n");
      exit(EXIT_SUCCESS);
    } else {
      rsc_usage("Error: %s is not a recognised option.\n", option_name);
      rsc_terminate(1);
    }

    option_index++;
  }

  if (args.pvalue_method == LINREG_METHOD || args.pvalue_method == SPEARMAN_METHOD) {
    if (args.linreg_switchxy) {
      DEBUG_MSG(NORMAL_VERBOSE, "In LR/Spearman mode, x=motif score, y=FASTA score\n");
    } else {
      //Standard mode
      DEBUG_MSG(NORMAL_VERBOSE, "In LR/Spearman mode, x=FASTA score, y=motif score\n");
    }
  }

  // Must have sequence and motif files
  if (argc < option_index + 2) {
    rsc_usage("Error: Must specify a sequence file and motif file(s).\n");
  }
  args.seq_source = argv[option_index++];

  // Record the motif file names
  for (; option_index < argc; option_index++) {
    arraylst_add(argv[option_index], args.motif_sources);
    DEBUG_FMT(NORMAL_VERBOSE, "Added %s to motif_sources which now has %d file names.\n", argv[option_index], arraylst_size(args.motif_sources));
    DEBUG_FMT(NORMAL_VERBOSE, "Motif file name is %s.\n", arraylst_get(0, args.motif_sources));
  }

  /* Now validate the options.
   *
   * Illegal combinations are:
   *   - (control or spearman) and fix-partition
   *   - control and (spearman or linreg)
   *   - sequence bg and no sequence
   *   - no motif
   *   - no sequences
   *   - each file exists.
   */

  if (args.control_filename && args.fix_partition > 0) {
    fprintf(stderr, "Error: You may not specify '--fix-partition' and '--control'.\n");
    bad_options = TRUE;
  }

  if (args.control_filename && args.pvalue_method == SPEARMAN_METHOD) {
    fprintf(stderr, "Error: You may not specify '-control' and '--method spearman'.\n");
    bad_options = TRUE;
  }

  if (args.control_filename && args.pvalue_method == LINREG_METHOD) {
    fprintf(stderr, "Error: You may not specify '--control' and '--method linreg'.\n");
    bad_options = TRUE;
  }

  if (args.control_filename && args.positive_list == POS_PWM) {
    fprintf(stderr, "Error: You may not specify '--control' and '--poslist pwm'.\n");
    bad_options = TRUE;
  }

  if (args.fix_partition > 0 && args.positive_list == POS_PWM) {
    fprintf(stderr, "Error: You may not specify '--fix_partition' and '--poslist pwm'.\n");
    bad_options = TRUE;
  }

  if (args.motif_sources == NULL) {
    fprintf(stderr, "Error: Motif file not specified.\n");
    bad_options = TRUE;
  } else {
    int i;
    int number_motif_files = arraylst_size(args.motif_sources);
    for (i = 0; i < number_motif_files; i++) {
      if (!file_exists(arraylst_get(i, args.motif_sources))) {
        fprintf(stderr, "Error: Specified motif '%s' file does not exist.\n", arraylst_get(i, args.motif_sources));
        bad_options = TRUE;
      }
    }
  }

  if (args.seq_source == NULL) {
    fprintf(stderr, "Error: Sequence file not specified.\n");
    bad_options = TRUE;
  } else if (!file_exists(args.seq_source)) {
    fprintf(stderr, "Error: Specified sequence file '%s' does not exist.\n", args.seq_source);
    bad_options = TRUE;
  }

  if (args.positive_list == POS_PWM && args.rs_method == BETTER_RS) {
    fprintf(stderr, "Error: You may not specify '--rsmethod better' with '--poslist pwm'.\n");
    bad_options = TRUE;
  }

  if ((args.pvalue_method == MULTIHG_METHOD || args.pvalue_method == LONG_MULTIHG_METHOD ) 
      && args.scoring != TOTAL_HITS) {
    fprintf(stderr, "Error: You must use '--scoring totalhits' with '--method 3dmhg' or '--method 4dmhg'.\n");
    bad_options = TRUE;
  }

  if (args.length_correction && args.scoring != TOTAL_HITS) {
    fprintf(stderr, "Error: You must use '--scoring totalhits' with '--length-correction'.\n");
    bad_options = TRUE;
  } else if (args.length_correction) {
    DEBUG_MSG(NORMAL_VERBOSE, "Enabling length correction mode for total hits scoring.\n");
  }

  if (args.log_pwmscores && args.pvalue_method != LINREG_METHOD) {
    fprintf(stderr, "Error: You may only specify '--log-pwmscores' with '--method linreg'.\n");
    bad_options = TRUE;
  }

  if (args.log_fscores && args.pvalue_method != LINREG_METHOD) {
    fprintf(stderr, "Error: You may only specify '--log-fscores' with '--method linreg'.\n");
    bad_options = TRUE;
  }

  if (bad_options) {
    rsc_usage("Type 'ame --h' to see the complete command usage message.\n");
    rsc_terminate(1);
  }

  // make enough space for all the command line args, with one space between each
  int line_length = 0;
  for (i = 0; i < argc; i++)
    line_length += strlen(i == 0 ? basename(argv[0]) : argv[i]);
  // add on argc to allow one char per word for separating space + terminal '\0'
  args.commandline = (char*) mm_malloc(sizeof(char)*(line_length+argc));
  int nextpos = 0;
  for (i = 0; i < argc; i++) {
    // been here before? put in a space before adding the next word
    if (nextpos) {
      args.commandline[nextpos] = ' ';
      nextpos ++;
    }
    char * nextword = i == 0 ? basename(argv[0]) : argv[i];
    strcpy(&args.commandline[nextpos], nextword);
    nextpos += strlen (nextword);
  }
  if (create_output_directory(args.outputdir, args.clobber, 
        args.verbose > QUIET_VERBOSE)) { // only warn in higher verbose modes
    fprintf(stderr, "Failed to create output directory `%s' or already exists\n", args.outputdir);
    exit(1);
  }
  char *path = make_path_to_file(args.outputdir, text_filename);
  args.text_output = fopen(path, "w"); //FIXME check for errors: MEME doesn't either and we at least know we have a good directory
  myfree(path);
  // setup the html output writer 
  if ((args.html_output = htmlwr_create(get_meme_data_dir(), template_filename, false))) {
    htmlwr_set_dest_name(args.html_output, args.outputdir, html_filename);
    htmlwr_replace(args.html_output, "ame_data.js", "data");
    args.json_output = htmlwr_output(args.html_output);
  } else {
    fprintf(stderr, "Failed to open html template file %s/%s.\n", get_meme_data_dir(), template_filename);
    exit(1);
  }
  // write out some information
  jsonwr_str_prop(args.json_output, "version", VERSION);
  jsonwr_str_prop(args.json_output, "revision", REVISION);
  jsonwr_str_prop(args.json_output, "release", ARCHIVE_DATE);
  jsonwr_str_array_prop(args.json_output, "cmd", argv, argc);
  // options
  jsonwr_property(args.json_output, "options");
  jsonwr_start_object_value(args.json_output);
  jsonwr_str_prop(args.json_output, "scoring", scoring_method_names[args.scoring]);
  jsonwr_str_prop(args.json_output, "rs_method", (args.rs_method ? "better" : "quick"));
  jsonwr_str_prop(args.json_output, "positive_list", (args.positive_list == POS_FL) ? "FASTA" : "MOTIF");
  jsonwr_str_prop(args.json_output, "pvalue_method", pvalue_method_names[args.pvalue_method]);
  jsonwr_dbl_prop(args.json_output, "pseudocount", args.pseudocount);
  jsonwr_dbl_prop(args.json_output, "fisher_pwm_threshold", args.fisher_pwm_threshold);
  jsonwr_dbl_prop(args.json_output, "fisher_fasta_threshold", args.fisher_fasta_threshold);
  jsonwr_dbl_prop(args.json_output, "pvalue_threshold", args.pvalue_threshold);
  jsonwr_dbl_prop(args.json_output, "evalue_report_threshold", args.evalue_report_threshold);
  jsonwr_bool_prop(args.json_output, "length_correction", args.length_correction);
  jsonwr_bool_prop(args.json_output, "log_fscores", args.log_fscores);
  jsonwr_bool_prop(args.json_output, "log_pwmscores", args.log_pwmscores);
  jsonwr_bool_prop(args.json_output, "linreg_normalise", args.linreg_normalise);
  jsonwr_bool_prop(args.json_output, "linreg_switchxy", args.linreg_switchxy);
  jsonwr_bool_prop(args.json_output, "fix_partition", (args.control_filename || args.fix_partition > 0));
  if (args.control_filename) {
    jsonwr_str_prop(args.json_output, "partition", "number of primary sequences");
  } else if (args.fix_partition > 0) {
    jsonwr_lng_prop(args.json_output, "partition", args.fix_partition);
  }
  jsonwr_end_object_value(args.json_output);
} // rsc_getopt

/*****************************************************************************
 * Print a usage message with an optional reason for failure.
 *****************************************************************************/
void rsc_usage(char *format, ...) {
  va_list argp;
  char *usage = 
    "Usage: ame [options] <sequence file> <motif file>+\n"
    "	  <sequence file> sorted sequences in FASTA format\n"
    "	  <motif> 	  motifs in MEME format\n"
    "\n"
    "     --o                       <output dir> output directory; default=ame_out\n"
    "     --oc                      <output dir> overwrite output; default=ame_out\n"
    "     --control                 <control file> control sequences in FASTA format\n"
    "     --method                  [fisher|3dmhg|4dmhg|ranksum|linreg|spearman]\n"
    "                                 statistical test; default: fisher\n"
    "     --scoring                 [avg|max|sum|totalhits] sequence scoring method;\n"
    "                                 default: avg\n"
    "     --xalph                   <alph file> motifs will be converted to this custom alphabet\n"
    "     --bgfile                  <bfile> background model file; default: motif file freqs\n"
    "     --length-correction       adjust PWM scores for sequence length;\n"
    "                                 default: don't correct for sequence length\n"
    "     --pvalue-threshold        <pvt> PWM hit threshold; default: %f\n"
    "     --evalue-report-threshold <pv> motif significance reporting threshold; default: %f\n"
    "     --pwm-threshold           <pwmt> PWM threshold for sequence to be positive\n"
    "                                 (requires --poslist pwm); default: %f\n" 
    "     --fix-partition           <int> number of sequences in positive partition;\n"
    "                                 default: unconstrained partition maximization\n"
    "     --poslist                 [fasta|pwm] partition on affinity (fasta) or motif (pwm) scores;\n"
    "                                 default: fasta\n"
    "     --fasta-threshold         <ft> minimum FASTA score for sequence to be positive;\n"
    "                                 (requires --poslist fasta); default: %f\n"
    "     --rsmethod                [better|quick] ranksum test method (requires --method ranksum);\n"
    "                                 default: quick\n"
    "     --normalise-affinity      normalize FASTA scores (requires --method linreg or spearman)\n"
    "     --linreg-switchxy         switch roles of X=FASTA scores and Y=motif scores\n"
    "     --log-fscores             regress log of FASTA scores (linreg) or log of ranks (spearman)\n"
    "     --log-pwmscores           regress on log of motif scores\n"
    "     --pseudocount             <pc> pseudocount for creating PWMs from motifs; default: %f\n"
    "     --verbose                 [1|2|3|4|5] controls program verbosity (5=maximum verbosity);\n"
    "                                 default: %d\n"
    "     --help                    print this message and exit\n"
    "     --version                 print the version and exit\n"
    "\n";

  if (format) {
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
  }
  fprintf(stderr, usage, 
    default_args.pvalue_threshold, 
    default_args.evalue_report_threshold, 
    default_args.fisher_pwm_threshold,
    default_args.fisher_fasta_threshold,
    default_args.pseudocount,
    default_args.verbose
  );

  fflush(stderr);
  exit(EXIT_FAILURE);
}

/*************************************************************************
 * Read in a motif database.
 *************************************************************************/
static MOTIF_DB_T* rsc_read_motifs(
  rsc_arg_t *args, int 
  id, 
  char* motif_source, 
  bool add_rc_motifs,
  ARRAY_T** bg
) 
{
  // vars
  int read_motifs, i;
  MOTIF_DB_T* motifdb;
  MREAD_T *mread;
  MOTIF_T *motif;
  ARRAYLST_T *motifs;
  RBTREE_T *seen;
  ALPH_T *db_alph;

  // Load the motifs and the background.
  mread = mread_create(motif_source, OPEN_MFILE, args->scan_both_strands);
  mread_set_pseudocount(mread, args->pseudocount);
  if (id == 0) { 			// Get background first time only
    if (args->bg_source) {		// background from file or --motif-- or --uniform--
      mread_set_bg_source(mread, args->bg_source);
      args->bg_source = mread_get_other_bg_src(mread);
      *bg = mread_get_background(mread);
    } else {				// background from sequences
      args->bg_source = strdup("--sequences--");
      *bg = calc_bg_from_file(args->alphabet, args->seq_source, args->scan_both_strands, false);
      mread_set_background(mread, *bg);
    }
  } else {				// Use previously read background.
    mread_set_background(mread, *bg);
  }

  if (!alph_equal(args->alphabet, mread_get_alphabet(mread))) {
    mread_set_conversion(mread, args->alphabet, *bg);
  }

  // load motifs
  read_motifs = 0;
  if (rbtree_size(args->selected_motifs) > 0) {
    motifs = arraylst_create();
    while (mread_has_motif(mread)) {
      motif = mread_next_motif(mread);
      read_motifs++;
      if (rbtree_find(args->selected_motifs, get_motif_id(motif))) {
        arraylst_add(motif, motifs);
      } else {
        DEBUG_FMT(NORMAL_VERBOSE, "Discarding motif %s in %s (not selected).\n",
            get_motif_id(motif), motif_source);
        destroy_motif(motif);
      }
    }
  } else {
    motifs = mread_load(mread, NULL);
    read_motifs = arraylst_size(motifs);    
  }
  // remove duplicate ID motifs
  seen = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, NULL);
  for (i = 0; i < arraylst_size(motifs); i++) {
    motif = (MOTIF_T*)arraylst_get(i, motifs);
    if (!rbtree_make(seen, get_motif_id(motif), NULL)) {
      DEBUG_FMT(NORMAL_VERBOSE, "Discarding motif %s in %s (non-unique ID).\n",
          get_motif_id(motif), motif_source);
      arraylst_remove(i--, motifs);
      destroy_motif(motif);
    }
  }
  rbtree_destroy(seen);

  // Add reverse complements if scanning strands separately
  if (add_rc_motifs) add_reverse_complements(motifs);

  arraylst_fit(motifs);
  if (read_motifs > 0) {
    // check the alphabet
    if (!alph_equal(args->alphabet, get_motif_alph((MOTIF_T*)arraylst_peek(motifs)))) {
      die("Expected %s alphabet motifs\n", alph_name(args->alphabet));
    }
    // get the background
    if (*bg == NULL) *bg = mread_get_background(mread);
  } else {
    fprintf(stderr, "Warning: Motif file %s contains no motifs.\n", motif_source);
  }
  // clean up motif reader
  mread_destroy(mread);
  // create motif db
  motifdb = mm_malloc(sizeof(MOTIF_DB_T));
  memset(motifdb, 0, sizeof(MOTIF_DB_T));
  motifdb->id = id;
  motifdb->source = strdup(motif_source);
  motifdb->motifs = motifs;
  return motifdb;
}

/*************************************************************************
 * Free a motif database
 *************************************************************************/
static void free_db(MOTIF_DB_T* db) {
  free(db->source);
  arraylst_destroy(destroy_motif, db->motifs);
  memset(db, 0, sizeof(MOTIF_DB_T));
  free(db);
}

/*

  Sets globals: dbs,
*/
ARRAY_T *rsc_load_motifs_and_background(
  rsc_arg_t *args
) 
{
  int i, j;
  int before_count = 0;
  int *db_sizes;
  db_sizes = mm_malloc(sizeof(int) * arraylst_size(args->motif_sources));
  ARRAYLST_T *read_motifs = arraylst_create();

  // Copied from centrimo main; could we combine them?
  // Read all the alphabets and make sure they are the same.
  DEBUG_FMT(NORMAL_VERBOSE, "Checking alphabets in %d motif files.\n", arraylst_size(args->motif_sources));
  read_motif_alphabets(args->motif_sources, args->alph_file != NULL, &(args->alphabet));

  if (!alph_has_complement(args->alphabet)) {
    if (args->scan_separately)
      rsc_usage("The option --sep cannot be used with an unstranded alphabet.");
    args->scan_both_strands = false;
  }

  // load the motifs and get the background model
  DEBUG_MSG(NORMAL_VERBOSE, "Loading motifs and getting background frequencies.\n");
  ARRAY_T *bg_freqs = NULL;
  dbs = mm_malloc(sizeof(MOTIF_DB_T*) * arraylst_size(args->motif_sources));
  ALPH_T *alph = args->alphabet;
  bool use_rc = alph_has_complement(alph);
  motifs.revcomp = use_rc;
  // write motif dbs to html data section
  jsonwr_property(args->json_output, "motif_dbs");
  jsonwr_start_array_value(args->json_output);
  // clear the motifs structure
  memset(&motifs, 0, sizeof(rsc_motifs_t));

  // loop over motif database files
  int num_motif_sources = arraylst_size(args->motif_sources);
  for (i=0; i<num_motif_sources; i++) {
    char *db_source;
    db_source = (char*) arraylst_get(i, args->motif_sources);
    dbs[i] = rsc_read_motifs(args, i, db_source, use_rc, &bg_freqs);
    // keep track of the motif counts
    int db_size = arraylst_size(dbs[i]->motifs);
    db_sizes[i] = db_size * 2; // leave space double for RC motifs
    // write motif db to html data
    jsonwr_start_object_value(args->json_output);
    jsonwr_str_prop(args->json_output, "source", db_source);
    jsonwr_lng_prop(args->json_output, "count", db_size);
    jsonwr_end_object_value(args->json_output);
  }

  // finish writing motif dbs
  jsonwr_end_array_value(args->json_output);

  // Get alphabet (from first motif database if missing) and write to json data.
  if (alph == NULL) alph = get_motif_alph((MOTIF_T*)arraylst_get(0, dbs[0]->motifs));
  jsonwr_property(args->json_output, "alphabet");
  alph_print_json(alph, args->json_output);

  // Write the background model to json data.
  jsonwr_property(args->json_output, "background");
  jsonwr_start_object_value(args->json_output);
  jsonwr_property(args->json_output, "frequencies");
  jsonwr_start_array_value(args->json_output);
  for (i = 0; i < alph_size_core(alph); i++) {
    jsonwr_dbl_value(args->json_output, get_array_item(i, bg_freqs));
  }
  jsonwr_end_array_value(args->json_output);
  jsonwr_end_object_value(args->json_output);

  // Put the motifs in a single array.
  int num_motifs_after_rc = 0;
  int count = 0;
  for (i=0; i<num_motif_sources; i++) {
    motif_list_to_array(dbs[i]->motifs, &(motifs.motifs)+num_motifs_after_rc, &count);
    num_motifs_after_rc += count;
  }
  motifs.num_b4_rc = use_rc ? num_motifs_after_rc/2 : num_motifs_after_rc;

  //free the motif dbs
  for (i=0; i<num_motif_sources; i++) {
    free_db(dbs[i]);
  }
  free(dbs);
  
  // Allocate a pssm, odds matrix and db index for each
  // including reverse complements.
  motifs.pssms = mm_malloc(sizeof(PSSM_T) * num_motifs_after_rc);
  motifs.odds = mm_malloc(sizeof(MATRIX_T*) * num_motifs_after_rc); 
  motifs.db_idx = mm_malloc(sizeof(int) * num_motifs_after_rc);
  memset(motifs.pssms, 0, sizeof(PSSM_T) * num_motifs_after_rc);
  memset(motifs.odds, 0, sizeof(MATRIX_T*) * num_motifs_after_rc);
  memset(motifs.db_idx, 0, sizeof(int) * num_motifs_after_rc);

  // Allocate our pv_lookup space if required.
  if (TOTAL_HITS == args->scoring) {
    motifs.pv_lookup = mm_malloc(sizeof(ARRAY_T*) * motifs.num_b4_rc); 
  }

  // We need to create odds matrices if we're doing AMA-type scoring
  // Or, we create PSSMs and pv_lookup tables for the totalhits style instead.
  for (i = 0, j = 0, before_count = 0; i < num_motifs_after_rc; i++) {
    // setup db index tracking
    if ((i - before_count) >= db_sizes[j]) {
      before_count += db_sizes[j];
      j++;
    }
    motifs.db_idx[i] = j;
    // create odds or log-odds matrix
    if (TOTAL_HITS == args->scoring) {
      // Build and scale PSSM for each motif
      PSSM_T *newpssm = build_motif_pssm(motif_at(motifs.motifs, i),
          motifs.bg_freqs, motifs.bg_freqs, NULL, 1.0, range, gcbins, FALSE);
      motifs.pssms[i] = *newpssm;
      // If using reverse complements check that RC matrix has same number or rows
      if (use_rc && (i % 2 != 0)) {
        assert(get_num_rows(motifs.pssms[i].matrix) == get_num_rows(motifs.pssms[i-1].matrix)); 
      }
    } else {
      //convert_to_odds_matrix(motif_at(motifs.motifs, i), motifs.bg_freqs);
      motifs.odds[i] = create_odds_matrix(motif_at(motifs.motifs, i), motifs.bg_freqs);
      // If using reverse complements check that RC matrix has same number or rows
      if (use_rc && (i % 2 != 0)) {
        assert(get_num_rows(motifs.odds[i]) == get_num_rows(motifs.odds[i-1])); 
      }
    }
  }

  // cleanup
  free(db_sizes);

  return(bg_freqs);
} // rsc_load_motifs_and_background

/*
 * TODO: This code taken from ama.c - let's rewrite it properly.
 */
void rsc_load_motifs_old() {
  ARRAYLST_T* read_motifs;
  MREAD_T *mread;
  int num_motifs_before_rc = 0;
  int num_motifs_after_rc = 0;
  int i, j, before_count, db_size;
  int *db_sizes;
  char *bg_src;
  ALPH_T *alph = NULL;
  BOOLEAN_T use_rc;

  db_sizes = mm_malloc(sizeof(int) * arraylst_size(args.motif_sources));
  before_count = 0;

#ifdef DUMMY
  if (args.alph_file != NULL) {
    alph = alph_load(args.alph_file, true);
    if (alph == NULL) exit(EXIT_FAILURE);
    switch (args.bg_format) {
      case MOTIF_BG:
        fprintf(stderr, "Warning, can't use motif background when converting motif alphabet.\n");
        args.bg_format = UNIFORM_BG; // can't use motif bg with alphabet
      case UNIFORM_BG:
        motifs.bg_freqs = get_uniform_frequencies(alph, NULL);
        break;
      case FILE_BG:
        motifs.bg_freqs = get_file_frequencies(alph, args.bg_source);
        break;
      default:
        die("Illegal bg_format value.\n");
    }
    bg_src = NULL; // make compiler happy
  } else {
    alph = NULL;
    switch (args.bg_format) {
      case UNIFORM_BG:
        bg_src = "--uniform--";
        break;
      case MOTIF_BG:
        bg_src = "--motif--";
        break;
      case FILE_BG:
        bg_src = args.bg_source;
        break;
      default:
        die("Illegal bg_format value.\n");
        bg_src = NULL; // make compiler happy
    }
  }
#endif
bg_src = NULL; // make compiler happy

  // write motif dbs to html data section
  jsonwr_property(args.json_output, "motif_dbs");
  jsonwr_start_array_value(args.json_output);
  // clear the motifs structure
  memset(&motifs, 0, sizeof(rsc_motifs_t));
  read_motifs = arraylst_create();
  for (i = 0; i < arraylst_size(args.motif_sources); i++) {
    mread = mread_create(arraylst_get(i, args.motif_sources), OPEN_MFILE, true);
    if (alph != NULL) {
      mread_set_conversion(mread, alph, motifs.bg_freqs);
    } else {
      if (i == 0) mread_set_bg_source(mread, bg_src);
      else mread_set_background(mread, motifs.bg_freqs);
    }
    mread_set_pseudocount(mread, args.pseudocount);

    mread_load(mread, read_motifs);
    if (arraylst_size(read_motifs) == 0) die("No motifs found.");
    if (motifs.bg_freqs == NULL) motifs.bg_freqs = mread_get_background(mread);

    mread_destroy(mread);
    // keep track of the motif counts
    db_size = arraylst_size(read_motifs) - before_count;
    db_sizes[i] = db_size * 2; // double for RC motifs
    before_count = arraylst_size(read_motifs);
    // write motif db to html data
    jsonwr_start_object_value(args.json_output);
    jsonwr_str_prop(args.json_output, "source", arraylst_get(i, args.motif_sources));
    jsonwr_lng_prop(args.json_output, "count", db_size);
    jsonwr_end_object_value(args.json_output);
  }
  // finish writing motif dbs
  jsonwr_end_array_value(args.json_output);
  // write background to json data
  if (alph == NULL && arraylst_size(read_motifs) > 0) {
    alph = get_motif_alph((MOTIF_T*)arraylst_get(0, read_motifs));
  }
  jsonwr_property(args.json_output, "alphabet");
  alph_print_json(alph, args.json_output);
  jsonwr_property(args.json_output, "background");
  jsonwr_start_object_value(args.json_output);
  jsonwr_property(args.json_output, "frequencies");
  jsonwr_start_array_value(args.json_output);
  for (i = 0; i < alph_size_core(alph); i++) {
    jsonwr_dbl_value(args.json_output, get_array_item(i, motifs.bg_freqs));
  }
  jsonwr_end_array_value(args.json_output);
  jsonwr_end_object_value(args.json_output);

  // reverse complement the originals adding to the original read in list
  num_motifs_before_rc = arraylst_size(read_motifs);

  // Add reverse complement motifs, interleaving with originals.
  // Check if alphabet uses RCs:
  use_rc = alph_has_complement(alph);
  if (use_rc) {
    add_reverse_complements(read_motifs);        
    motifs.revcomp = TRUE;
  }

  //Allocate array for the motifs
  motif_list_to_array(read_motifs, &(motifs.motifs), &(num_motifs_after_rc));
  motifs.num_b4_rc = num_motifs_before_rc;

  //free the list of motifs
  free_motifs(read_motifs);
  
  // check reverse complements.
  if (use_rc) {
    assert(num_motifs_after_rc / 2 == num_motifs_before_rc); 
  }

  // Allocate a pssm, odds matrix and db index for each
  // including reverse complements.
  motifs.pssms = mm_malloc(sizeof(PSSM_T) * num_motifs_after_rc);
  motifs.odds = mm_malloc(sizeof(MATRIX_T*) * num_motifs_after_rc); 
  motifs.db_idx = mm_malloc(sizeof(int) * num_motifs_after_rc);
  memset(motifs.pssms, 0, sizeof(PSSM_T) * num_motifs_after_rc);
  memset(motifs.odds, 0, sizeof(MATRIX_T*) * num_motifs_after_rc);
  memset(motifs.db_idx, 0, sizeof(int) * num_motifs_after_rc);

  // Allocate our pv_lookup space if required.
  if (TOTAL_HITS == args.scoring) {
    motifs.pv_lookup = mm_malloc(sizeof(ARRAY_T*) * num_motifs_before_rc); 
  }

  // We need to create odds matrices if we're doing AMA-type scoring
  // Or, we create PSSMs and pv_lookup tables for the totalhits style instead.
  for (i = 0, j = 0, before_count = 0; i < num_motifs_after_rc; i++) {
    // setup db index tracking
    if ((i - before_count) >= db_sizes[j]) {
      before_count += db_sizes[j];
      j++;
    }
    motifs.db_idx[i] = j;
    // create odds or log-odds matrix
    if (TOTAL_HITS == args.scoring) {
      // Build and scale PSSM for each motif
      PSSM_T *newpssm = build_motif_pssm(motif_at(motifs.motifs, i),
          motifs.bg_freqs, motifs.bg_freqs, NULL, 1.0, range, gcbins, FALSE);
      motifs.pssms[i] = *newpssm;
      // If using reverse complements check that RC matrix has same number or rows
      if (use_rc && (i % 2 != 0)) {
        assert(get_num_rows(motifs.pssms[i].matrix) == get_num_rows(motifs.pssms[i-1].matrix)); 
      }
    } else {
      //convert_to_odds_matrix(motif_at(motifs.motifs, i), motifs.bg_freqs);
      motifs.odds[i] = create_odds_matrix(motif_at(motifs.motifs, i), motifs.bg_freqs);
      // If using reverse complements check that RC matrix has same number or rows
      if (use_rc && (i % 2 != 0)) {
        assert(get_num_rows(motifs.odds[i]) == get_num_rows(motifs.odds[i-1])); 
      }
    }
  }

  // cleanup
  free(db_sizes);
}

void rsc_scan_sequences() {
  FILE* seq_file = NULL;
  FILE* control_file = NULL;
  SEQ_T* sequence = NULL;
  int i;
  int j;
  SEQ_T** seq_list;
  int num_seqs;
  int seq_len;
  //For the bdb_bg mode:
  ARRAY_T* seq_bg_freqs;
  MATRIX_T* pssm;
  MATRIX_T* rev_pssm;
  double atcontent;
  double roundatcontent;
  char atcontentstr[6];
  char keydata[16];
  double scaled_pvalue_threshold = args.pvalue_threshold;
  double avg_seq_length = 0;
  ALPH_T *alph;
  BOOLEAN_T use_rc = motifs.revcomp;

  // get the alphabet from the global motifs
  alph = NULL;
  if (motifs.num_b4_rc > 0) {
    alph = get_motif_alph(motif_at(motifs.motifs, 0));
  }
  assert(alph != NULL);

  //Open the (primary) sequence file.
  if (open_file(args.seq_source, "r", FALSE, "FASTA", "sequences", &seq_file) == 0) {
    fprintf(stderr, "Error: Couldn't open the (primary) sequences file %s.\n", args.seq_source);
    rsc_terminate(1);
  }

  //Open the control sequence file.
  if (args.control_filename &&
      open_file(args.control_filename, "r", FALSE, "FASTA", "sequences", &control_file) == 0) {
    fprintf(stderr, "Error: Couldn't open the control sequences file %s.\n", args.control_filename);
    rsc_terminate(1);
  }

  //Read in the primary sequences.
  num_seqs = 0;
  read_many_fastas(alph, seq_file, MAX_SEQ_LENGTH, &num_seqs, &seq_list);

  // Get width of widest motif.
  int max_width = 0;
  for (i=0;i<motifs.num_b4_rc;i++) {
    int imotif = use_rc ? 2*i : i;
    int w = get_motif_length(motif_at(motifs.motifs, imotif));
    if (w > max_width) max_width = w;
  }

  // Remove primary sequences that are shorter than the widest motif.
  for (i=j=0; i<num_seqs; i++) {
    int length = get_seq_length(seq_list[i]);
    if (length >= max_width) {
      seq_list[j++] = seq_list[i];
    } else {
      char *name = get_seq_name(seq_list[i]);
      DEBUG_FMT(NORMAL_VERBOSE, "Removing primary sequence %s since it is shorter (%d) than widest motif (%d)\n", 
	  name, length, max_width);
    }
  }
  if (j == 0) {
    fprintf(stderr, "Error: All control sequences are shorter than the longest motif (%d).\n", max_width);
    rsc_terminate(1);
  }
  if (j != num_seqs) {
    DEBUG_FMT(NORMAL_VERBOSE, "Warning: Removed %d primary sequence(s) that were shorter than the longest motif (%d)\n", 
        num_seqs-j, max_width);
  }
  num_seqs = j;			// too short sequences removed

  // write to html data section
  jsonwr_property(args.json_output, "sequence_db");
  jsonwr_start_object_value(args.json_output);
  jsonwr_str_prop(args.json_output, "source", args.seq_source);
  jsonwr_lng_prop(args.json_output, "count", num_seqs);
  jsonwr_end_object_value(args.json_output);

  //Read in the control sequences, appending them to the list.
  if (args.control_filename) {
    args.fix_partition = num_seqs;
    int old_num_seqs = num_seqs;
    read_many_fastas(alph, control_file, MAX_SEQ_LENGTH, &num_seqs, &seq_list);
    // Remove control sequences that are shorter than the widest motif.
    for (i=j=old_num_seqs; i<num_seqs; i++) {
      int length = get_seq_length(seq_list[i]);
      if (length >= max_width) {
	seq_list[j++] = seq_list[i];
      } else {
	char *name = get_seq_name(seq_list[i]);
	DEBUG_FMT(NORMAL_VERBOSE, "Removing control sequence %s since it is shorter (%d) than widest motif (%d)\n", 
	    name, length, max_width);
      }
    }
    if (j == old_num_seqs) {
      fprintf(stderr, "Error: All control sequences are shorter than the longest motif (%d).\n", max_width); rsc_terminate(1);
    }
    if (j != num_seqs) {
      fprintf(stderr, "Warning: Removed %d control sequence(s) that were shorter than the longest motif (%d)\n", 
	num_seqs-j, max_width);
    }
    num_seqs = j;			// too short sequences removed

    // write to html data section
    jsonwr_property(args.json_output, "control_db");
    jsonwr_start_object_value(args.json_output);
    jsonwr_str_prop(args.json_output, "source", args.control_filename);
    jsonwr_lng_prop(args.json_output, "count", num_seqs-old_num_seqs);
    jsonwr_end_object_value(args.json_output);
  }

  //Check that fix_partition value is legal.
  if (args.fix_partition > num_seqs) {
    die("'--fix-partition' value cannot be larger than the total number of input sequences.\n");
  }

  seq_ids = new_string_list();
  seq_fscores = allocate_array(num_seqs);

  // Score all the sequences using all the arrays and store in Global results[motif][seq].

  //FIXME: This is extremely memory inefficient--saving the score of every
  // sequence using every motif in one big array.

  //Allocate the required space for results
  results = mm_malloc(sizeof(double*) * motifs.num_b4_rc);
  for (i=0;i<motifs.num_b4_rc;i++) {
    results[i] = mm_malloc(sizeof(double)*num_seqs);
  }

  // Score each sequence.
  for (j=0;j<num_seqs;j++) {

    // Progress counter.
    if ((j+1)%100==0) DEBUG_FMT(NORMAL_VERBOSE, "SEQ: %d/%d\r", j+1, num_seqs);

    //copy the pointer in
    sequence = seq_list[j];
    //Store some sequence information for later
    //Note: if description is empty, the seq_fscore will be set to 0.
    add_string(get_seq_name(sequence),seq_ids);
    seq_len = get_seq_length(sequence);
    set_array_item(j,atof(get_seq_description(sequence)),seq_fscores);

    BOOLEAN_T needs_postprocessing; // ama_sequence_scan always sets this to TRUE
    // Score current sequence with each motif.
    for (i = 0;i<motifs.num_b4_rc;i++) {
      results[i][j] = 0;
      //Adjust motif_index for possible reverse complements.
      int adj_motif_index = use_rc ? i*2 : i;
      if (args.scoring == TOTAL_HITS) {
        //Configure the length correction, if any
        if (args.length_correction) {
          //Robert's backwards bonferroni (of course somebody else would have invented this)
          scaled_pvalue_threshold = exp(rsc_bonferroni_correction(log(args.pvalue_threshold), 1.0/seq_len));
        }
        results[i][j] = ramen_sequence_scan(sequence, 
            motif_at(motifs.motifs, adj_motif_index),
            use_rc ? motif_at(motifs.motifs, adj_motif_index+1) : NULL,
            &motifs.pssms[adj_motif_index],
            use_rc ? &motifs.pssms[adj_motif_index+1] : NULL,
            NULL, NULL, //no need to pass odds
            args.scoring, 0, use_rc,
            scaled_pvalue_threshold, motifs.bg_freqs);
      } else { 
        results[i][j] = ramen_sequence_scan(sequence, 
            motif_at(motifs.motifs, adj_motif_index),
            use_rc ? motif_at(motifs.motifs, adj_motif_index+1) : NULL,
            NULL, NULL, //no need to pass pssm	
            motifs.odds[adj_motif_index],
            use_rc ? motifs.odds[adj_motif_index+1] : NULL,
            args.scoring, 0, use_rc,
            0, motifs.bg_freqs);

        if (TRUE == args.linreg_normalise) {
          int k, sym, len;
          double maxscore;
          MATRIX_T *odds;

          odds = motifs.odds[adj_motif_index];
          len = get_num_rows(odds);
          for (k = 0, maxscore = 1; k < len; k++) {
            double maxp = 0;
            for (sym = 0; sym < alph_size_core(alph); sym++) {
              if (maxp < get_matrix_cell(k, sym, odds)) {
                maxp = get_matrix_cell(k, sym, odds);
              }
            }
            maxscore *= maxp;
          }
          results[i][j] /= maxscore;
          if (j == 0 && args.verbose >= HIGHER_VERBOSE)
            fprintf(stderr, "\nScaling %s down by 1 / %.4g", 
              get_motif_st_id(motif_at(motifs.motifs, adj_motif_index)), maxscore);
        } // linreg normalize
      } // not totalhits
    } // motif
  } // sequence 
  DEBUG_MSG(NORMAL_VERBOSE, "\n");

  // Write the absolute min, max and maximum of median over motifs of sequence scores in the HTML.
  double min_sequence_score = +1e300;
  double max_sequence_score = -1e300;
  double max_median_sequence_score = -1e300;
  double *all_scores = mm_malloc(sizeof(double) * num_seqs); 
  for (i=0;i<motifs.num_b4_rc;i++) {
    for (j=0;j<num_seqs;j++) {
      if (results[i][j] < min_sequence_score) min_sequence_score = results[i][j];
      if (results[i][j] > max_sequence_score) max_sequence_score = results[i][j];
      all_scores[j] = results[i][j]; 
    } // i
    // compute the median for this motif and save the largest
    qsort(all_scores, num_seqs, sizeof(double), rsc_compare_doubles);
    double median = all_scores[num_seqs/2];
    if (median > max_median_sequence_score) max_median_sequence_score = median;
  } // j
  free(all_scores);

  jsonwr_dbl_prop(args.json_output, "min_sequence_score", min_sequence_score);
  jsonwr_dbl_prop(args.json_output, "max_sequence_score", max_sequence_score);
  jsonwr_dbl_prop(args.json_output, "max_median_sequence_score", max_median_sequence_score);
} // rsc_scan_sequences

// Do significance testing using scores in Global results[][]
void rsc_get_scores(int argc, char *argv[]) {
  int i;
  int j;
  double sorted_scores[get_num_strings(seq_ids)];
  int seq_num;
  rsc_result_t** rsr;
  rsc_result_t* result;
  rsc_rank_t** rankings;

  seq_num = get_num_strings(seq_ids); //number of sequences
  //allocate space for final one result per motif array.
  rsr = mm_malloc(sizeof(rsc_result_t*)*motifs.num_b4_rc);

  // Check if all the FASTA scores (from the sequence ID's) are the same.
  // Ignore FASTA scores if a control file is given.
  bool fasta_scores = false;
  if (!args.control_filename) {
    double first_f_score = get_array_item(0, seq_fscores);
    for (j=1; j<seq_num && !fasta_scores; j++) {
      if (get_array_item(j, seq_fscores) != first_f_score) fasta_scores = true;
    }
  }

  if (! fasta_scores) {
    if (LINREG_METHOD == args.pvalue_method) {
      die("You must specify scores in the FASTA IDs of your sequences with --method linreg.\n");
    }
    DEBUG_MSG(NORMAL_VERBOSE, "Setting FASTA scores to be the input order of sequences.\n");
    rsc_print_results("Setting FASTA scores to be the input order of sequences.\n");
  }
  
  // Process each motif.
  for(i=0;i<motifs.num_b4_rc;i++) {
    double highest_score = 0; //We use this to make sure that a PWM has scored on at least 1 seq.

    // Create the list of ranks.
    rankings = mm_malloc(sizeof(rsc_rank_t*)*seq_num);
    for (j=0; j<seq_num; j++) {
      rankings[j] = mm_malloc(sizeof(rsc_rank_t));
      rankings[j]->seq_idx = j;
      rankings[j]->pwm_score = results[i][j];
      if (results[i][j] > highest_score) highest_score = results[i][j]; //keep track of the PWM high score.
      // Set FASTA score to input order if no scores were given or they were all the same.
      rankings[j]->f_score = fasta_scores ? get_array_item(j, seq_fscores) : j+1;
      rankings[j]->f_rank = j+1;	// initialize f-ranks to input sequence order
      rankings[j]->rand = drand_mt();	// random number
    }

    // Get the ranking according to the FASTA score. 
    // Don't sort if no FASTA scores were given.
    // Don't sort if a control set was given.
    if (fasta_scores) {
      qsort(rankings, seq_num, sizeof(rsc_rank_t*), rsc_compare_ranks_fasta_score);
      for (j=0; j<seq_num; j++) rankings[j]->f_rank = j+1;
    }

    // Get the ranking according to PWM score. 
    if (POS_FL == args.positive_list && 
      (args.pvalue_method == FISHER_METHOD && (args.control_filename || args.fix_partition > 0))) {
      // Break ties by putting *larger* f-ranks first so negatives come first.
      qsort (rankings, seq_num, sizeof(rsc_rank_t*), rsc_compare_ranks_pwm_score_fasta);
    } else {
      // Break ties randomly.
      qsort (rankings, seq_num, sizeof(rsc_rank_t*), rsc_compare_ranks_pwm_score_random);
    }
    for (j=0; j<seq_num; j++) rankings[j]->pwm_rank = j+1;

    // Re-sort via FASTA score if necessary.
    // Don't resort by FASTA if FISHER and fixed partition since we are
    // going to optimize over motif score.
    if (POS_FL == args.positive_list && 
      (args.pvalue_method == FISHER_METHOD && (args.control_filename || args.fix_partition > 0))) {
      // Don't re-sort via FASTA score.
      if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by motif score.\n");
    } else {
      // Re-sort via FASTA score.
      if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by FASTA score.\n");
      qsort(rankings, seq_num, sizeof(rsc_rank_t*), rsc_compare_ranks_fasta_score);
   }

    ///Debugging code.
    if (args.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "\n");
      for (j=0; j < seq_num; j++) {
        fprintf(stderr, "M2: %s - Seq: %s Rankings[%i] -\tpwm: %.8f\tprank: %i\tf: %.8f\tfrank: %i\n", 
	  get_motif_st_id(motif_at(motifs.motifs,motifs.revcomp?i*2:i)), get_nth_string(rankings[j]->seq_idx, seq_ids), j,
	  rankings[j]->pwm_score, rankings[j]->pwm_rank,
	  rankings[j]->f_score, rankings[j]->f_rank);
      }
    }

    // Describe the type of optimization.
    if (MULTIHG_METHOD != args.pvalue_method && LONG_MULTIHG_METHOD != args.pvalue_method) {
      if (FISHER_METHOD == args.pvalue_method) {
	if (args.fix_partition > 0 || args.control_filename) {
	  if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Optimizing over sequence motif score threshold.\n");
	} else {
	  if (i == 0) DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	    POS_FL == args.positive_list ? "FASTA" : "motif");
	}
      } else {
	if (i == 0 && args.fix_partition <= 0) 
	  DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	    POS_FL == args.positive_list ? "FASTA" : "motif");
      }
    }

    // Apply the selected method.
    if (highest_score > 0) {
      number_of_tests = 0;
      if (FISHER_METHOD == args.pvalue_method) {
	rsr[i] = rsc_do_fisher_test(rankings, i);
      } else if (RANKSUM_METHOD == args.pvalue_method) {
	rsr[i] = rsc_do_ranksum_test(rankings, i);
      } else if (LINREG_METHOD == args.pvalue_method || SPEARMAN_METHOD == args.pvalue_method) {
	bool use_ranks = SPEARMAN_METHOD == args.pvalue_method;
	rsr[i] = rsc_do_linreg_test(rankings, i, use_ranks);
      } else if (MULTIHG_METHOD == args.pvalue_method || LONG_MULTIHG_METHOD == args.pvalue_method) {
	rsr[i] = rsc_do_multihg_test(rankings, i);
      }
    } else {
      // If no sequence has scored at all, then we give a null result.
      rsr[i] = init_result(NULL, 
        motifs.db_idx[i], 
        motif_at(motifs.motifs, i), 
        seq_num, // pos
        0, // neg
        0, // tp
        0, // fp
        0, // thresh
        0, // log_pleft
        0, // log_pright: log_pv = log(1)
        0, // log_pboth
        0, // u
        0  // rho
      );
    }
    if (number_of_tests == 0) number_of_tests = 1;

    // Free up some space - TODO: Move this into a more appropriate place
    for (j=0; j<seq_num-1; j++) free(rankings[j]);
    free(rankings);
  }

  // Sort the results.
  qsort(rsr, motifs.num_b4_rc, sizeof(rsc_result_t*), rsc_compare_scores);

  if (LINREG_METHOD != args.pvalue_method && SPEARMAN_METHOD != args.pvalue_method) {
    int thresh = 1;
    if (args.fix_partition <= 0) thresh = seq_num;
    rsc_print_results("Motif p-values are corrected by #Motifs * "
        "#ThresholdsTested - (%i * %i = %i)\n\n",
        motifs.num_b4_rc, thresh, motifs.num_b4_rc * thresh);  
  } 

  jsonwr_property(args.json_output, "motifs");
  jsonwr_start_array_value(args.json_output);
  for (i = 0; i < motifs.num_b4_rc; ++i) {

    result = rsr[i];
    double log_corrected_pval = rsc_bonferroni_correction(result->log_pright, number_of_tests);
    double log_evalue = log_corrected_pval + log(motifs.num_b4_rc);

    if (RANKSUM_METHOD == args.pvalue_method) {
      log_evalue = rsc_bonferroni_correction(result->log_pright, number_of_tests + motifs.num_b4_rc);
      if (log_evalue <= log(args.evalue_report_threshold)) {
        rsc_print_results("%i. Ranksum p-values of motif %s %s (%s) top %i seqs ",
          i+1, 
          get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif), 
          result->pos);
        rsc_print_results("(left,right,twotailed): ");
        print_log_value(args.text_output, result->log_pleft, 2);
        rsc_print_results(" ");
        print_log_value(args.text_output, result->log_pright, 2);
        rsc_print_results(" ");
        print_log_value(args.text_output, result->log_pboth, 2);
        rsc_print_results(" ");
        rsc_print_results(" U-value: %.4g Corrected p-values: (", result->u);
        print_log_value(args.text_output, rsc_bonferroni_correction(result->log_pleft, number_of_tests), 2);
        rsc_print_results(" ");
        print_log_value(args.text_output, rsc_bonferroni_correction(result->log_pright, number_of_tests), 2); 
        rsc_print_results(" ");
        print_log_value(args.text_output, log_corrected_pval, 2);
        rsc_print_results(")\n");
        record_result(result, log_corrected_pval);
      }
    } else if (FISHER_METHOD == args.pvalue_method || MULTIHG_METHOD == args.pvalue_method
      || LONG_MULTIHG_METHOD == args.pvalue_method) {
      if (log_evalue <= log(args.evalue_report_threshold)) {
        rsc_print_results("%i. %s p-value of motif %s %s (%s) top %i seqs: ",
	  i+1, 
          args.pvalue_method==FISHER_METHOD ? "Fisher's exact test" : 
            args.pvalue_method==MULTIHG_METHOD ? "MultiHG" : "4D-MultiHG",
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
        print_log_value(args.text_output, result->log_pright, 2);
        rsc_print_results(" (Corrected p-value:");
        print_log_value(args.text_output, log_corrected_pval, 2);
        rsc_print_results(")\n");
        record_result(result, log_corrected_pval);
      }
    } else if (LINREG_METHOD == args.pvalue_method) {
      if (log_evalue <= log(args.evalue_report_threshold)) {
	rsc_print_results("%i. LinReg p-value of motif %s %s (%s) top %i seqs: ",
	  i+1,
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
	  print_log_value(args.text_output, log_corrected_pval, 2);
	  rsc_print_results(" (rho: %.3g m: %.3g b: %.3g mse: %.3g)\n",
	  result->rho, result->log_pleft, result->log_pboth, result->u);
	record_result(result, log_corrected_pval);
      }
    } else if (SPEARMAN_METHOD == args.pvalue_method) {
      if (log_evalue <= log(args.evalue_report_threshold)) {
	rsc_print_results("%i. Spearman p-value of motif %s %s (%s) top %i seqs: ",
	  i+1,
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
	  print_log_value(args.text_output, log_corrected_pval, 2);
	  rsc_print_results(" (rho: %.3g)\n", result->rho);
	record_result(result, log_corrected_pval);
       }
    }
  }
  jsonwr_end_array_value(args.json_output);
} // rsc_get_scores

/*
 * Using the linreg or spearman test,
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 * It's not self-contained, as it requires to hook into the global variables results, motifs, seq_ids.
 */
rsc_result_t *rsc_do_linreg_test(rsc_rank_t** rankings, int motif_index, bool use_ranks) {
  // Assorted vars
  int seq_num;
  int j;

  // Adjust motif_index for possible reverse complements.
  int adj_motif_index = motifs.revcomp ? motif_index*2 : motif_index;

  // Vars for the regression
  double *x;
  double *y;

  // Vars for scoring
  rsc_result_t *lowest_motif_result;

  // Allocate memory or set initial values
  seq_num = get_num_strings(seq_ids); // number of sequences
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.
  x = mm_malloc(sizeof(double)*seq_num);
  y = mm_malloc(sizeof(double)*seq_num);

  // Now we need to copy the scores into two double arrays
  // Use LOG macro so that log(0) 'works'
  // Use times -x so pearson_correlation will give significance level
  // for positive correlation coefficient.
  for (j=0; j < seq_num; j++) {
    if (args.log_fscores == TRUE) {
      x[j] = -LOG(rankings[j]->f_score);
    } else {
      x[j] = use_ranks ? rankings[j]->f_rank : -rankings[j]->f_score;
    }

    if (args.log_pwmscores == TRUE) {
      y[j] = LOG(rankings[j]->pwm_score);
    } else {
      y[j] = use_ranks ? rankings[j]->pwm_rank : rankings[j]->pwm_score;
    }

    if (args.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "Rank %i: LR F-Score %.4g (%.4g) LR motif-Score: %.4g "
          "(%.4g)\n", j, x[j], rankings[j]->f_score, y[j], 
          rankings[j]->pwm_score);
    }
  }

  // We start with a minimum of three sequences so that the data
  // is over-described.
  int min = 3;
  int max = seq_num;
  if (args.fix_partition > 0) min = args.fix_partition;
  if (min < 3) min = 3;
  if (args.fix_partition > 0) max = min;
  if (max > seq_num) max = seq_num;
  double lowest_mse = 10000;
  double lowest_log_pv = 1;
  for (j=min; j <= max; j++) {

    double m = 0;
    double b = 0;
    double rho = 0;
    double log_pv = 0;
    double mse = 0;
    if (args.linreg_switchxy) {
      if (use_ranks) {
        rho = pearson_correlation(j, y, x, NULL, NULL, NULL, &log_pv);
      } else {
        rho = pearson_correlation(j, y, x, &m, &b, &mse, &log_pv);
      }
    } else {
      if (use_ranks) {
	rho = pearson_correlation(j, x, y, NULL, NULL, NULL, &log_pv);
      } else {
	rho = pearson_correlation(j, x, y, &m, &b, &mse, &log_pv);
      }
    }

    // fix NANs
    if (isnan(mse) || isnan(rho) || log_pv > 0) {
      mse = 9999;	// smaller than initial value to make sure a value is stored in motif name
      log_pv = 0;	// smaller ""
      rho = 0;
      m = b = 0;
    }

    // Undo multiplication of -1 * X.
    m = -m;

    if (args.verbose >= HIGH_VERBOSE) {
      fprintf(stderr, "%s p-value of motif %s top %i seqs: ",
        use_ranks ? "Spearman CC" : "LinReg",
        get_motif_st_id(motif_at(motifs.motifs,adj_motif_index)), j);
      print_log_value(stderr, log_pv, 2);
      fprintf(stderr, " (m: %.4g b: %.4g rho: %.4g mse: %.4g)\n", m, b, rho, mse);
    }

    // Add to our motif list if best so far.
    if (j < min_linreg_samples) {	// not enough samples for p-values yet; optimize MSE
      if (mse < lowest_mse) {
	lowest_mse = mse;
        init_result(lowest_motif_result, motifs.db_idx[adj_motif_index], motif_at(motifs.motifs,adj_motif_index), 
	  j, // pos
	  0, // neg; non-positives ignored
	  -1, // tp
	  -1, // fp
	  0, // thresh
	  m, // log_pleft: m (slope)
	  0, // log_pright: log_pv = log(1)
	  b, // log_pboth: b (intercept)
	  mse, // u: mse
	  rho  // rho 
	);
      }
    } else {			// enough samples; optimize significance
      number_of_tests++;
      if (log_pv < lowest_log_pv) {
	lowest_log_pv = log_pv;
        init_result(
          lowest_motif_result, 
          motifs.db_idx[adj_motif_index], 
          motif_at(motifs.motifs,adj_motif_index),
	  j, // pos
	  0, // neg; non-positives ignored
	  -1, // tp
	  -1, // fp
	  0, // thresh
	  m, // log_pleft: m (slope)
	  log_pv, // log_pright: log_pv
	  b, // log_pboth: b (intercept)
	  mse, // u: mse
	  rho  // rho 
	);
      }
    }

  }

  return lowest_motif_result;
}

/*
 * Using the Ranksum test,
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 * It's not self-contained, as it requires to hook into the global variables results, motifs, seq_ids.
 */
rsc_result_t* rsc_do_ranksum_test(rsc_rank_t** rankings, int motif_index) {
  int n,na; // for rs stats test.
  double ta_obs; // for rs stats test.
  int seq_num;
  int j;
  double lowest_log_pval;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;

  //Adjust motif_index for possible reverse complements.
  int adj_motif_index = motifs.revcomp ? motif_index*2 : motif_index;

  seq_num = get_num_strings(seq_ids); //number of sequences
  n = seq_num;
  na = ta_obs = 0;
  lowest_log_pval = 0; 	// 0 is largest possible log_pval
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.

  // By default "rankings" is sorted in the original order of the sequences.
  // The top of the rankings list are considered "positives".
  for (j=0; j < seq_num; j++) {
    /* We now are not going to worry about ties for right now - instead we'll just
     * count them up.
     * We need to keep track of:
     *      int n,          number of samples
            int na,         number of positives
            double ta_obs   sum of ranks of positives
     */
    na++;
    if (POS_PWM == args.positive_list) {
      ta_obs += rankings[j]->f_rank; //We consider FASTA score to tell us what's positive
    } else {
      ta_obs += rankings[j]->pwm_rank; //We consider the PWM to tell us what's positive
    }

    // Compute p-value if at allowed partition point.
    if (args.fix_partition <= 0 || j == args.fix_partition-1) {
      if (QUICK_RS == args.rs_method) {
	// Note: 1.0 is needed to force float arithmetic to avoid overflow
	r = ranksum_from_stats(n, n - na, n*(n+1.0)/2 - ta_obs);
      } else {
	// Beware 2d array pointer arithmetic.
	// This needs to be fixed badly.
	r = ranksum_from_sets(results[adj_motif_index] + (j+1), seq_num-(j+1), 
	    results[adj_motif_index], j+1);
      }

      if (args.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "Ranksum p-values of motif %s top %i seqs "
	    "(left,right,twotailed): %g %g %g U-value: %.4g \n",
	    get_motif_st_id(motif_at(motifs.motifs,adj_motif_index)), j+1, 
	    exp(RSR_get_log_p_left(r)), exp(RSR_get_log_p_right(r)), exp(RSR_get_log_p_twotailed(r)), RSR_get_u(r));
      }

      //Add to our motif list
      number_of_tests++;
      if (lowest_log_pval >= RSR_get_log_p_right(r)) {
	lowest_log_pval = RSR_get_log_p_right(r);
	init_result(
          lowest_motif_result, 
          motifs.db_idx[adj_motif_index], 
          motif_at(motifs.motifs, adj_motif_index), 
	  j+1, // pos
	  0, // neg; non-positives ignored
	  -1, // tp
	  -1, // fp
	  0, // thresh
	  RSR_get_log_p_left(r), // log_pleft
	  RSR_get_log_p_right(r), // log_pright
	  RSR_get_log_p_twotailed(r), // log_pboth
	  RSR_get_u(r), // u
	  -2 // rho 
        );
      }
      // Exit loop if fixed partition
      if (args.fix_partition > 0) break;  
    } // possible partition

  } // rsc_do_ranksum_test

  return lowest_motif_result;
}

/*
 * Using the Fisher's exact test that the number of positives is as great as observed (one-tailed).
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 * It's not self-contained, as it requires to hook into the global variables results, motifs, seq_ids.
 */
rsc_result_t* rsc_do_fisher_test(rsc_rank_t** rankings, int motif_index) {
  int seq_num;
  int i,j;
  double lowest_log_pval;
  double log_p=0,log_pleft=0,log_pright=0,log_pboth=0;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;
  int tp,fn,fp,tn;

  //Adjust motif_index for possible reverse complements.
  int adj_motif_index = motifs.revcomp ? motif_index*2 : motif_index;

  seq_num = get_num_strings(seq_ids); 	//number of sequences
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.

  //Used for testing so that we can be sure that we've initialised this variable
  lowest_motif_result->u = 0;

  lowest_log_pval = 100;	// A large number.

  if (args.fix_partition > 0) {
    // Fixed-partition mode.
    // Positive sequences are those with low FASTA rank.
    // Sequences are sorted by motif score.
    // Find best motif threshold.
    int pos = args.fix_partition;
    int neg = seq_num - pos;
    tp = fp = 0; 		// counts
    int split = args.fix_partition;	// number of positive sequences
    for (j=0; j<seq_num; j++) {
      // Count positive and negative sequences with scores above the motif threshold
      if (rankings[j]->f_rank <= split) {
        tp++;
      } else {
        fp++;
      }
      // Add to our motif list if most signficant so far.
      log_pright = getLogFETPvalue(tp, pos, fp, neg, 0);
      number_of_tests++;
      if (lowest_log_pval >= log_pright) {
	lowest_log_pval = log_pright;
        double thresh = (POS_FL == args.positive_list) ? rankings[j]->pwm_score : rankings[j]->f_score;
	init_result(
          lowest_motif_result, 
          motifs.db_idx[adj_motif_index], 
          motif_at(motifs.motifs,adj_motif_index), 
	  pos,	// pos
	  neg,	// neg
	  tp,	// tp
	  fp, 	// fp
	  thresh, // threshold
	  0, // log_pleft
          lowest_log_pval, // log_pright
          0, // log_pboth 
          -1, // u
          -2  // rho
        );
      }
      if (args.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "M3: %s Threshold: %i tp: %i fn: %i tn: %i fp: %i P ",
	  get_motif_st_id(motif_at(motifs.motifs, adj_motif_index)), 
	  j+1, tp, pos-tp, neg-fp, fp);
	print_log_value(stderr, log_pright, 2);
        fprintf(stderr, " lowest P ");
	print_log_value(stderr, lowest_log_pval, 2);
	fprintf(stderr, "\n");
      }
    } // sequence

  } else {
    // Partition-maximization mode.
    // Loop over possible partitions.
    // Sequences are sorted by FASTA or by motif score.
    tp = fn = fp = tn = 0;	// counts
    int split;
    for (split=1; split<=seq_num-1; split++) {	// rank of split
      if (split==1) {			// initialize first time thru
	for (j=0; j<seq_num; j++) {
	  if (j < split) {
	    // Positive sequence
	    if (POS_FL == args.positive_list) {
	      (rankings[j]->pwm_score >= args.fisher_pwm_threshold) ? tp++ : fn++;
	    } else {
	      (rankings[j]->f_score <= args.fisher_fasta_threshold) ? tp++ : fn++;
	    }
	  } else {
	    // Negative sequence
	    if (POS_FL == args.positive_list) {
	      (rankings[j]->pwm_score >= args.fisher_pwm_threshold) ? fp++ : tn++;
	    } else {
	      (rankings[j]->f_score <= args.fisher_fasta_threshold) ? fp++ : tn++;
	    }
	  }
	} // sequence
      } else {			// use DP to compute next values
	j = split - 1;		// update values for this sequence
	if (POS_FL == args.positive_list) {
	  // It used to be a negative sequence:
	  (rankings[j]->pwm_score >= args.fisher_pwm_threshold) ? fp-- : tn--;
	  // It now is a positive sequence:
	  (rankings[j]->pwm_score >= args.fisher_pwm_threshold) ? tp++ : fn++;
	} else {
	  // It used to be a negative sequence:
	  (rankings[j]->f_score <= args.fisher_fasta_threshold) ? fp-- : tn--;
	  // It now is a positive sequence:
	  (rankings[j]->f_score <= args.fisher_fasta_threshold) ? tp++ : fn++;
	}
      }

      // Add to our motif list if most signficant so far.
      log_pright = getLogFETPvalue(tp, tp+fn, fp, tn+fp, 0);
      number_of_tests++;
      if (lowest_log_pval >= log_pright) {
	lowest_log_pval = log_pright;
	init_result(
          lowest_motif_result, 
          motifs.db_idx[adj_motif_index], 
          motif_at(motifs.motifs,adj_motif_index), 
	  split, // pos
	  seq_num - split, // neg
	  tp, // tp
	  fp, // fp
	  0, // threshold
	  0,
          lowest_log_pval, // log_pright
	  0,
          -1, // u
          -2  // rho
        );
      }
      if (args.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "M3: %s Threshold: %i tp: %i fn: %i tn: %i fp: %i P ",
	  get_motif_st_id(motif_at(motifs.motifs, adj_motif_index)), 
	  split, tp, fn, tn, fp);
	print_log_value(stderr, log_pright, 2);
	fprintf(stderr, "\n");
      }
    } // split
  }

  assert(lowest_motif_result != NULL);
  assert(lowest_motif_result->u != 0);
  return lowest_motif_result;
} // rsc_do_fisher_test

/*
 * Using the mHG test,
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 * It's not self-contained, as it requires to hook into the global variables results, motifs, seq_ids.
 */
rsc_result_t* rsc_do_multihg_test(rsc_rank_t** rankings, int motif_index) {
  int seq_num;
  int i,j,k;
  double lowest_log_pval;
  double log_p;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;
  int b0,b1,b2,b3;
  int n,N;
  int i0,i1,i2,i3,B0,B1,B2,B3;

  //Adjust motif_index for possible reverse complements.
  int adj_motif_index = motifs.revcomp ? motif_index*2 : motif_index;

  seq_num = get_num_strings(seq_ids); //number of sequences
  lowest_log_pval = 0; //a large number.
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.

  //Used for testing so that we can be sure that we're initialised this variable
  lowest_motif_result->u = 0;

  //Get per-class totals
  B0 = B1 = B2 = B3 = 0;
  for (i=0; i < seq_num; i++) {
    if (rankings[i]->pwm_score == 0) {
      B0++;
    } else if (rankings[i]->pwm_score == 1) {
      B1++;
    } else if (rankings[i]->pwm_score == 2) {
      B2++;
    } else {
      B3++;
    }
  }
  // If we are only 3d rather than 4d...
  if (args.pvalue_method == MULTIHG_METHOD) {
    B2+=B3;
  }

  /*
   * Do it for a fixed partition only.
   */
  if (args.fix_partition > 0) {
    int i = args.fix_partition - 1;
    /* Need to do count table:
     *
     *     a0 - above threshold, 0 hits
     *     a1 - above threshold, 1 motif hit
     *     a2 - above threshold, >=2 motif hits
     *
     */
    b0 = b1 = b2 = b3 = 0;
    for (j=0;j<=i; j++) {
      if (rankings[j]->pwm_score == 0) {
        b0++;
      } else if (rankings[j]->pwm_score == 1) {
        b1++;
      } else if (rankings[j]->pwm_score == 2) {
        b2++;
      } else {
        b3++;
      }
    }

    if (args.pvalue_method == MULTIHG_METHOD) {

      b2 += b3;
      /* Formula details:
       *
       * Please see page 31 of Robert's lab book.
       *
       *
       * The notation is the same as Eden et al. 2007.
       *
       * If we count two or more. (3>2, so we add it to B2 etc), since this
       * piece of code has a max dimension of 3.
       *
       */
      n = i+1; //n is the threshold
      N = seq_num; //total set size;
      log_p = LOGZERO;

      for (i0=b0; i0<=B0 && i0<=n; i0++) {
        for (i1=b1; i1<=B1 && i1<=n-i0; i1++) {
          for (i2=b2; i2<=B2 && i2<=n-(i0+i1); i2++) {
            log_p = LOG_SUM(log_p, //We're in log space, remember.
                (
                 (
                  factorial_array[n] - (factorial_array[i0] + 
                    factorial_array[i1] + factorial_array[i2])
                 ) + (
                   (factorial_array[N-n]) - (factorial_array[B0-i0] + 
                     factorial_array[B1-i1] + factorial_array[B2-i2])
                   )
                ) - (
                  (factorial_array[N] - (factorial_array[B0] + 
                      factorial_array[B1] + factorial_array[B2]))
                  )
                );
          }
        }
      }

    } else { // We're going to do the complicated method with four loops.

      /* Formula details:
       *
       * Please see page 31 of Robert's lab book.
       *
       *
       * The notation is the same as Eden et al. 2007.
       *
       *
       */
      n = i+1; //n is the threshold
      N = seq_num; //total set size;
      log_p = LOGZERO;

      for (i0=b0; i0<=B0 && i0<=n; i0++) {
        for (i1=b1; i1<=B1 && i1<=n-i0; i1++) {
          for (i2=b2; i2<=B2 && i2<=n-(i0+i1); i2++) {
            for (i3=b3; i3<=B3 && i3<=n-(i0+i1+i2); i3++) {
              log_p = LOG_SUM(log_p, //We're in log space, remember.
                  (
                   (
                    factorial_array[n] - (factorial_array[i0] + 
                      factorial_array[i1] + factorial_array[i2] + 
                      factorial_array[i3])
                   ) + (
                     (factorial_array[N-n]) - (factorial_array[B0-i0] + 
                       factorial_array[B1-i1] + factorial_array[B2-i2] + 
                       factorial_array[B3-i3])
                     )
                  ) - (
                    (factorial_array[N] - (factorial_array[B0] + 
                            factorial_array[B1] + factorial_array[B2]) + 
                     factorial_array[B3])
                    )
                  );
            }
          }
        }
      }
    }

    //Add to our motif list
    if (args.verbose >= HIGH_VERBOSE) {
      fprintf(stderr, "Motif: %s Threshold: %i P-value: ",
        get_motif_st_id(motif_at(motifs.motifs, adj_motif_index)), i);
      print_log_value(stderr, log_p, 2);
      fprintf(stderr, "\n");
    }
    number_of_tests++;
    lowest_log_pval = log_p;
    init_result(
      lowest_motif_result, 
      motifs.db_idx[adj_motif_index],
      motif_at(motifs.motifs, adj_motif_index), 
      i+1, // pos
      0, // neg; non-positives ignored
      -1, // tp
      -1, // fp
      0, // thresh
      lowest_motif_result->log_pleft, // log_pleft
      log_p, // log_pright
      lowest_motif_result->log_pboth, // log_pboth
      -1, // u
      -2 // rho
      );
  } else {

    //TODO: Make this not n^2
    for (i=0; i < seq_num; i++) {
      /* Need to do count table:
       *
       *     a0 - above threshold, 0 hits
       *     a1 - above threshold, 1 motif hit
       *     a2 - above threshold, >=2 motif hits
       *
       */
      b0 = b1 = b2 = b3 = 0;
      for (j=0;j<=i; j++) {
        if (rankings[j]->pwm_score == 0) {
          b0++;
        } else if (rankings[j]->pwm_score == 1) {
          b1++;
        } else if (rankings[j]->pwm_score == 2) {
          b2++;
        } else {
          b3++;
        }
      }

      if (args.pvalue_method == MULTIHG_METHOD) {

        b2 += b3;
        /* Formula details:
         *
         * Please see page 31 of Robert's lab book.
         *
         *
         * The notation is the same as Eden et al. 2007.
         *
         * If we count two or more. (3>2, so we add it to B2 etc), since this
         * piece of code has a max dimension of 3.
         *
         */
        n = i+1; //n is the threshold
        N = seq_num; //total set size;
        log_p = LOGZERO;

        for (i0=b0; i0<=B0 && i0<=n; i0++) {
          for (i1=b1; i1<=B1 && i1<=n-i0; i1++) {
            for (i2=b2; i2<=B2 && i2<=n-(i0+i1); i2++) {
              log_p = LOG_SUM(log_p, //We're in log space, remember.
                  (
                   (
                    factorial_array[n] - (factorial_array[i0] + 
                      factorial_array[i1] + factorial_array[i2])
                   ) + (
                     (factorial_array[N-n]) - (factorial_array[B0-i0] + 
                       factorial_array[B1-i1] + factorial_array[B2-i2])
                     )
                  ) - (
                    (factorial_array[N] - (factorial_array[B0] + 
                        factorial_array[B1] + factorial_array[B2]))
                    )
                  );
            }
          }
        }

      } else { // We're going to do the complicated method with four loops.

        /* Formula details:
         *
         * Please see page 31 of Robert's lab book.
         *
         *
         * The notation is the same as Eden et al. 2007.
         *
         *
         */
        n = i+1; //n is the threshold
        N = seq_num; //total set size;
        log_p = LOGZERO;

        for (i0=b0; i0<=B0 && i0<=n; i0++) {
          for (i1=b1; i1<=B1 && i1<=n-i0; i1++) {
            for (i2=b2; i2<=B2 && i2<=n-(i0+i1); i2++) {
              for (i3=b3; i3<=B3 && i3<=n-(i0+i1+i2); i3++) {
                log_p = LOG_SUM(log_p, //We're in log space, remember.
                    (
                     (
                      factorial_array[n] - (factorial_array[i0] + 
                        factorial_array[i1] + factorial_array[i2] + 
                        factorial_array[i3])
                     ) + (
                       (factorial_array[N-n]) - (factorial_array[B0-i0] + 
                         factorial_array[B1-i1] + factorial_array[B2-i2] + 
                         factorial_array[B3-i3])
                       )
                    ) - (
                      (factorial_array[N] - (factorial_array[B0] + 
                              factorial_array[B1] + factorial_array[B2]) + 
                       factorial_array[B3])
                      )
                    );
              }
            }
          }
        }

      }

      //TODO :fix below here.
      //Add to our motif list
      if (args.verbose >= HIGH_VERBOSE) {
        fprintf(stderr, "Motif: %s Threshold: %i P-value: ",
	  get_motif_st_id(motif_at(motifs.motifs, adj_motif_index)), i);
        print_log_value(stderr, log_p, 2);
        fprintf(stderr, "\n"); 
      }
      number_of_tests++;
      if (lowest_log_pval >= log_p) {
        lowest_log_pval = log_p;
        init_result(
          lowest_motif_result, 
          motifs.db_idx[adj_motif_index],
	  motif_at(motifs.motifs, adj_motif_index),
	  i+1,			// pos
	  0,		 	// neg; non-positives are ignored
	  -1, 			// tp
	  -1, 			// fp
          0,			// thresh
	  lowest_motif_result->log_pleft, // log_pleft
	  log_p, // log_pright
	  lowest_motif_result->log_pboth, // log_pboth
          -1, // u
	  -2 // rho
        );
      }

    }
  }

  assert(lowest_motif_result != NULL);
  assert(lowest_motif_result->u != 0);
  return lowest_motif_result;
} // rsc_do_multihg_test

void rsc_terminate(int status) {
  /* Display time of execution */
  if (verbosity >= HIGH_VERBOSE) {
    t1 = time(NULL);
    c1 = clock();
    fprintf (stderr, "Elapsed wall clock time: %ld seconds\n", (long)(t1 - t0));
    fprintf (stderr, "Elapsed CPU time:        %f seconds\n", 
        (float)(c1 - c0) / CLOCKS_PER_SEC);
  }
  // don't risk closing the files if something went wrong: 
  //  should be more specific on when not to do this
  if (!status && args.seq_source) final_print_results();
  exit(status);
}

/*
 * COMPARISON METHODS FOLLOW
 */

int rsc_compare_scores (const void *a, const void *b)
{
  rsc_result_t r1 = **(rsc_result_t**)a;
  rsc_result_t r2 = **(rsc_result_t**)b;
  if (r2.log_pright - r1.log_pright < 0.0) {
    return 1;
  } else if (r2.log_pright - r1.log_pright > 0.0){
    return -1;
  } else {
    return 0;
  }
  //This compares it in reverse order
  //  return (int) (r2.pright - r1.pright);
}

//This compares it in reverse order
int rsc_compare_mse (const void *a, const void *b)
{
  rsc_result_t r1 = **(rsc_result_t**)a;
  rsc_result_t r2 = **(rsc_result_t**)b;
  if (r2.log_pboth - r1.log_pboth < 0.0) {
    return 1;
  } else if (r2.log_pboth - r1.log_pboth > 0.0){
    return -1;
  } else {
    return 0;
  }
}

//This does it in reverse order
int rsc_compare_doubles (const void *a, const void *b)
{
  return (int) (*(double *)b - *(double *)a);
}

// This compares it smallest first.
// Breaks ties by preserving sequence order.
int rsc_compare_ranks_fasta_score (const void *a, const void *b) {
  rsc_rank_t r1 = **(rsc_rank_t**)a;
  rsc_rank_t r2 = **(rsc_rank_t**)b;

  if (r2.f_score - r1.f_score < 0.0) {
    return 1;
  } else if (r2.f_score - r1.f_score > 0.0){
    return -1;
  } else {
    // keeps sequence order if all scores are the same
    // so that input order of sequences matters
    return(r2.seq_idx - r1.seq_idx);
  }
}

//This compares it largest first, breaking ties randomly.
int rsc_compare_ranks_pwm_score_random (const void *a, const void *b) {
  rsc_rank_t r1 = **(rsc_rank_t**)a;
  rsc_rank_t r2 = **(rsc_rank_t**)b;

  if (r1.pwm_score - r2.pwm_score < 0.0) {
    return 1;
  } else if (r1.pwm_score - r2.pwm_score > 0.0) {
    return -1;
  } else if (r2.rand - r1.rand < 0.0) {
    return 1;
  } else if (r2.rand - r1.rand > 0.0) {
    return -1;
  } else {
    // Just in case 2 random numbers are the same!
    return(r2.seq_idx - r1.seq_idx);
  }
}

// This compares it largest first, putting *larger* FASTA ranks 
// first so that runs of equal PWM have negatives first.
int rsc_compare_ranks_pwm_score_fasta (const void *a, const void *b) {
  rsc_rank_t r1 = **(rsc_rank_t**)a;
  rsc_rank_t r2 = **(rsc_rank_t**)b;

  if (r1.pwm_score - r2.pwm_score < 0.0) {
    return 1;
  } else if (r1.pwm_score - r2.pwm_score > 0.0){
    return -1;
  } else {
    // breaks ties putting *larger* FASTA ranks first
    // so that runs of equal PWM have negatives first
    return(r2.f_rank - r1.f_rank);
  }
}

/*
 * DEBUGGING METHODS FOLLOW.
 */

void rsc_dump_motif_freqs(MOTIF_T* m, MATRIX_T* freqs) {
  int i, j;
  ALPH_T *alph;

  alph = get_motif_alph(m);
  if (freqs == NULL) freqs = get_motif_freqs(m);
  // print alphabet headers
  rsc_print_results("%s", get_motif_st_id(m));
  for (j = 0; j < alph_size_core(alph); j++) {
    rsc_print_results("\t%c", alph_char(alph, j));
  }
  rsc_print_results("\n");
  // print matrix freqs
  for (i = 0; i < get_num_rows(freqs); i++) {
    rsc_print_results("%s", get_motif_st_id(m));
    for (j = 0; j < alph_size_core(alph); j++) {
      rsc_print_results("\t%.4f", get_matrix_cell(i, j,freqs));
    }
    rsc_print_results("\n");
  }
}

unsigned long long choose(unsigned n, unsigned k) {
  unsigned i;
  long double accum;

  if (k > n)
    return 0;

  if (k > n/2)
    k = n-k; // faster

  accum = 1;
  for (i = 1; i <= k; i++)
    accum = accum * (n-k+i) / i;

  return accum + 0.5; // avoid rounding error
}

long double logchoose(unsigned n, unsigned k) {
  unsigned i;
  long double accum;

  if (k > n)
    return 0;

  if (k > n/2)
    k = n-k; // faster

  accum = 0;
  for (i = 1; i <= k; i++)
    accum += log((n-k+i) / i);

  return accum; // avoid rounding error
}

// if lgo_p too small, the power forumula rounds to 0
double rsc_bonferroni_correction(double log_p, double numtests) {
  return LOGEV(log(numtests), log_p);
}

// copy a string into new memory of exactly the right size; create a "" string
// if the original is a NULL pointer
char * my_strdup(const char *s1) {
  if (s1) {
    return strdup (s1);
  } else {
    char * newstr = mm_malloc(sizeof(char));
    newstr[0] = '\0';
    return newstr;
  }
}

// create a new instance of a result, with a given motif and initial values
// if a non-null pointer is passed in, use its value, otherwise pass overwrite
// the location pointed to by new_result; in either case return new_result
rsc_result_t *init_result(rsc_result_t *new_result,
    int db_idx,
    MOTIF_T *motif,
    int pos,
    int neg,
    int tp,
    int fp,
    double thresh,
    double log_pleft,
    double log_pright,
    double log_pboth,
    double u,
    double rho
) {
  if (!new_result) new_result = mm_malloc(sizeof(rsc_result_t));
  new_result->db_idx = db_idx;
  new_result->motif = duplicate_motif(motif);
  new_result->pos = pos;
  new_result->neg = neg;
  new_result->tp = tp;
  new_result->fp = fp;
  new_result->thresh = thresh;
  new_result->log_pleft = log_pleft;
  new_result->log_pright = log_pright;
  new_result->log_pboth = log_pboth;
  new_result->u = u;
  new_result->rho = rho;
  return new_result;
}
