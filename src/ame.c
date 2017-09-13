/********************************************************************
 * FILE: ame.c
 * AUTHOR: Robert McLeay & Timothy L. Bailey
 * CREATE DATE: 19/08/2008
 * PROJECT: MEME suite
 * COPYRIGHT: 2008-2017, Robert McLeay & Timothy L. Bailey
 *
 * AME seeks to assist in
 * determining whether a given transcription factor regulates a set
 * of genes that have been found by an experimental method that
 * provides ranks, such as microarray or ChIP-chip.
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
#include "motif-db.h"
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

#define MIN_LINREG_SAMPLES 30		// Don't trust p-value estimate below 30 samples.
#define NO_WARNING 0
#define DUPLICATE_WARNING 1
#define MARGIN_WARNING 2

// Options struct.
typedef struct  {
  ALPH_T *alphapbet; // Alphabet; not really an option
  char* alph_file; // file containing xalph
  ALPH_T *alphabet; // the alphabet
  char* bg_source; //file to get base freqs from
  char* outputdir; // where to send outputs
  ARRAYLST_T *motif_sources; //filenames of the motif library
  bool scan_both_strands; // scan both strands
  bool scan_separately; // scan strands separately
  char* seq_source; //(primary) input sequences in fasta format
  char* control_filename; //control input sequences in fasta format
  char* commandline; // command line with path stripped from program name
  float pseudocount; //add to the motif frequency counts
  int scoring; //AVG_ODDS or MAX_ODDS
  int verbose;
  int rs_method; //QUICK_RS or BETTER_RS
  int positive_list; //POS_FL or POS_PWM
  int pvalue_method; //RANKSUM_METHOD or FISHER_METHOD
  double fisher_pwm_threshold;
  double fisher_fasta_threshold;
  double pvalue_threshold; //threshold for the mhg test with pwms.
  double evalue_report_threshold; //threshold for reporting a motif in output.
  bool length_correction;
  bool log_fscores;
  bool log_pwmscores;
  bool linreg_normalise;
  bool linreg_switchxy;
  bool clobber; // true if we can replace existing output directory
  bool silent; // suppress version and command line output; for testing: discourage in normal use
  char* linreg_dump_dir;
  int fix_partition;
  ARRAYLST_T *include_patterns; // Wildcard patterns of motif names to include
  ARRAYLST_T *exclude_patterns; // Wildcard patterns of motif names to exclude
  // derived from command line:
  FILE *text_output;
  HTMLWR_T *html_output;
  JSONWR_T *json_output;
} rsc_option_t;

typedef struct {
  int db_idx;
  MOTIF_T *motif;
  int pos;
  int neg;
  int tp;
  int fp;
  double thresh;
  double log_pleft;
  double log_pright;
  double log_pboth;
  double u;
  double rho;
} rsc_result_t;

typedef struct {
  int seq_idx;
  int f_rank;
  double f_score;
  int pwm_rank;
  double pwm_score;
  double rand;
} rsc_rank_t;

/*
 * Global Variables
 */
static rsc_option_t default_options;
static rsc_option_t options;

static time_t  t0; /* measuring time */
static clock_t c0; /* measuring cpu_time */

static double number_of_tests = 0;	// number of multiple tests applied

static double* factorial_array;

#define DEFAULTDIR "ame_out"
static const char *TEXT_FILENAME = "ame.tsv";
static const char *HTML_FILENAME = "ame.html";
static const char *TEMPLATE_FILENAME = "ame_template.html";

const char *PVALUE_METHOD_NAMES[] = {"Wilcoxon rank-sum test", "Fisher's exact test", "multihg", 
  "long_multihg", "linear regression", "Spearman's correlation coefficient"};
const char *SCORING_METHOD_NAMES[] = {"avg_odds", "max_odds", "sum_odds", 
  "total_hits"};

/*************************************************************************
 * Initializations of parameters to defaults
 *************************************************************************/

void rsc_set_defaults() {
  default_options.alphabet = NULL;
  default_options.alph_file = NULL;
  default_options.bg_source = NULL;
  default_options.outputdir = DEFAULTDIR;
  default_options.motif_sources = arraylst_create();
  default_options.scan_both_strands = true; // AME scans both strands.
  default_options.scan_separately = false;
  default_options.seq_source = NULL;
  default_options.control_filename = NULL;
  default_options.commandline = NULL;
  default_options.pseudocount = 0.25;
  default_options.scoring = AVG_ODDS; 
  default_options.verbose = NORMAL_VERBOSE;
  default_options.rs_method = QUICK_RS;
  default_options.positive_list = POS_FL;
  default_options.pvalue_method = FISHER_METHOD; 
  default_options.fisher_pwm_threshold = 1;
  default_options.fisher_fasta_threshold = 1e-3;
  default_options.pvalue_threshold = 2e-4;
  default_options.evalue_report_threshold = 10.0;
  default_options.length_correction = false;
  default_options.log_pwmscores = false;
  default_options.log_fscores = false;
  default_options.linreg_normalise = false;
  default_options.linreg_switchxy = true;
  default_options.clobber = true;
  default_options.silent = false;
  default_options.fix_partition = -1; //i.e. disabled.
  options.include_patterns = arraylst_create();
  options.exclude_patterns = arraylst_create();
  default_options.text_output = NULL;
  default_options.html_output = NULL;
  default_options.json_output = NULL;
  //Now copy the defaults into the real options
  memcpy(&options, &default_options, sizeof(rsc_option_t));
}


/***********************************************************************
* Print the contents or a result instance for debug.
***********************************************************************/
void print_rsr(rsc_result_t *rsr){
  fprintf(stderr, "db_idx %d motif %s pos %d neg %d tp %d fp %d\n", 
    rsr->db_idx, get_motif_st_id(rsr->motif), rsr->pos, rsr->neg, rsr->tp, rsr->fp);
  fprintf(stderr, "thresh %g log_pleft %g log_pright %g log_pboth %g u %g rho %g\n",
    rsr->thresh, rsr->log_pleft, rsr->log_pright, rsr->log_pboth, rsr->u, rsr->rho);
}

/***********************************************************************
* Create a new instance of a result, with a given motif and initial values
* if a non-null pointer is passed in, use its value, otherwise pass overwrite
* the location pointed to by new_result; in either case return new_result
***********************************************************************/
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

/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(rsc_option_t *options) {
  alph_release(options->alphabet);
  arraylst_destroy(NULL, options->include_patterns);
  arraylst_destroy(NULL, options->exclude_patterns);
  arraylst_destroy(NULL, options->motif_sources);
}

/*************************************************************************
 * Setup the JSON writer and output a lot of pre-calculation data
 *************************************************************************/
static void start_json(
  rsc_option_t *options, 
  int argc, 
  char** argv, 
  ARRAY_T* bg_freqs, 
  SEQ_T** sequences, 
  int num_seqs, 
  int num_skipped, 
  int neg_num_seqs, 
  int neg_num_skipped, 
  ARRAYLST_T* dbs
) {
  int i;
  MOTIF_DB_T* db;

  // setup the html output writer 
  if ((options->html_output = htmlwr_create(get_meme_data_dir(), TEMPLATE_FILENAME, false))) {
    htmlwr_set_dest_name(options->html_output, options->outputdir, HTML_FILENAME);
    htmlwr_replace(options->html_output, "ame_data.js", "data");
    options->json_output = htmlwr_output(options->html_output);
    if (options->json_output == NULL) die("Template does not contain data section.\n");
  } else {
    DEBUG_MSG(QUIET_VERBOSE, "Failed to open HTML template file.\n");
    options->html_output = NULL;
    options->json_output = NULL;
  }

  // write out some information
  jsonwr_str_prop(options->json_output, "version", VERSION);
  jsonwr_str_prop(options->json_output, "revision", REVISION);
  jsonwr_str_prop(options->json_output, "release", ARCHIVE_DATE);
  jsonwr_str_prop(options->json_output, "program", "AME");
  //jsonwr_str_array_prop(options.json_output, "cmd", argv, argc);
  jsonwr_args_prop(options->json_output, "cmd", argc, argv);
  // options
  jsonwr_property(options->json_output, "options");
  jsonwr_start_object_value(options->json_output);
  jsonwr_str_prop(options->json_output, "scoring", SCORING_METHOD_NAMES[options->scoring]);
  jsonwr_str_prop(options->json_output, "rs_method", (options->rs_method ? "better" : "quick"));
  jsonwr_str_prop(options->json_output, "positive_list", (options->positive_list == POS_FL) ? "FASTA" : "MOTIF");
  jsonwr_str_prop(options->json_output, "pvalue_method", PVALUE_METHOD_NAMES[options->pvalue_method]);
  jsonwr_dbl_prop(options->json_output, "pseudocount", options->pseudocount);
  jsonwr_dbl_prop(options->json_output, "fisher_pwm_threshold", options->fisher_pwm_threshold);
  jsonwr_dbl_prop(options->json_output, "fisher_fasta_threshold", options->fisher_fasta_threshold);
  jsonwr_dbl_prop(options->json_output, "pvalue_threshold", options->pvalue_threshold);
  jsonwr_dbl_prop(options->json_output, "evalue_report_threshold", options->evalue_report_threshold);
  jsonwr_bool_prop(options->json_output, "length_correction", options->length_correction);
  jsonwr_bool_prop(options->json_output, "log_fscores", options->log_fscores);
  jsonwr_bool_prop(options->json_output, "log_pwmscores", options->log_pwmscores);
  jsonwr_bool_prop(options->json_output, "linreg_normalise", options->linreg_normalise);
  jsonwr_bool_prop(options->json_output, "linreg_switchxy", options->linreg_switchxy);
  jsonwr_bool_prop(options->json_output, "fix_partition", (options->control_filename || options->fix_partition > 0));
  if (options->control_filename) {
    jsonwr_str_prop(options->json_output, "partition", "number of primary sequences");
  } else if (options->fix_partition > 0) {
    jsonwr_lng_prop(options->json_output, "partition", options->fix_partition);
  }
  jsonwr_end_object_value(options->json_output);

  // output the motif dbs
  jsonwr_property(options->json_output, "motif_dbs");
  jsonwr_start_array_value(options->json_output);
  for (i = 0; i < arraylst_size(options->motif_sources); i++) {
    db = arraylst_get(i, dbs);
    jsonwr_start_object_value(options->json_output);
    jsonwr_str_prop(options->json_output, "source", db->source);
    jsonwr_lng_prop(options->json_output, "count", arraylst_size(db->motifs));
    jsonwr_end_object_value(options->json_output);
  }

  // Output the sequence databases
  jsonwr_property(options->json_output, "sequence_db");
  jsonwr_start_object_value(options->json_output);
  jsonwr_str_prop(options->json_output, "source", options->seq_source);
  jsonwr_lng_prop(options->json_output, "count", num_seqs);
  jsonwr_lng_prop(options->json_output, "skipped", num_skipped);
  jsonwr_end_object_value(options->json_output);
  if (options->control_filename) {
    jsonwr_property(options->json_output, "control_db");
    jsonwr_start_object_value(options->json_output);
    jsonwr_str_prop(options->json_output, "source", options->control_filename);
    jsonwr_lng_prop(options->json_output, "count", neg_num_seqs);
    jsonwr_lng_prop(options->json_output, "skipped", neg_num_skipped);
    jsonwr_end_object_value(options->json_output);
  }

  // start the motif array
  jsonwr_property(options->json_output, "motifs");
  jsonwr_start_array_value(options->json_output);

} // start_json

/*************************************************************************
 * Read all the sequences into an array of SEQ_T *.
 *************************************************************************/
static void rsc_read_sequences(
  int max_width,		// ignore sequences shorter than this
  ALPH_T *alph,			// sequence alphabet
  char *seq_source,		// sequence file name
  char *type,			// for error messages
  int *num_seqs,		// IN/OUT the total number of sequences (all files so far)
  int *num_skipped,		// IN/OUT the total number of sequences skipped (this file)
  SEQ_T ***sequences		// IN/OUT sequences read (all files so far)
) {

  // Open the sequence file.
  FILE *seq_file = NULL;
  if (open_file(seq_source, "r", false, "FASTA", "sequences", &seq_file) == 0) {
    die("Couldn't open the %ssequence file '%s'.\n", type, seq_source);
  }

  // Read in the sequences.
  int old_num_seqs = *num_seqs;
  read_many_fastas(alph, seq_file, MAX_SEQ_LENGTH, num_seqs, sequences);

  // Remove the new sequences that are too short.
  int i, j;
  for (i=j=old_num_seqs; i < *num_seqs; i++) {
    int length = get_seq_length((*sequences)[i]);
    if (length < max_width) {
      char *name = get_seq_name((*sequences[i]));
      DEBUG_FMT(NORMAL_VERBOSE, "Removing %ssequence '%s' from file '%s' because it is shorter (%d) than widest motif (%d)\n", 
	type, name, seq_source, length, max_width);
    } else {
      sequences[j++] = sequences[i];
    }
  }

  if (j == 0) die("All %ssequences are shorter than the longest motif (%d).\n", max_width);

  if (j != *num_seqs) {
    DEBUG_FMT(NORMAL_VERBOSE, "Warning: Removed %d primary sequence(s) that were shorter than the longest motif (%d)\n", 
      *num_seqs-j, max_width);
  }
  *num_skipped = *num_seqs - j;	// number of sequences skipped (from this file)
  *num_seqs = j;		// number of sequences saved (from all files)

} // rsc_read_sequences

// send line unaltered to the text output
void rsc_print_results (char* format, ...) {
  va_list arg_ptrs;
  va_start(arg_ptrs, format);
  vfprintf(options.text_output, format, arg_ptrs);
  va_end(arg_ptrs);
}

static void record_result(rsc_result_t* result, double log_corrected_pvalue, int n_motifs) {
  int i, j, len, alen;
  MATRIX_T *freqs;
  ARRAY_T *row;
  jsonwr_start_object_value(options.json_output);
  jsonwr_lng_prop(options.json_output, "db", result->db_idx);
  jsonwr_str_prop(options.json_output, "id", get_motif_id(result->motif));
  if (get_motif_id2(result->motif)[0] != '\0')
    jsonwr_str_prop(options.json_output, "alt", get_motif_id2(result->motif));
  jsonwr_lng_prop(options.json_output, "len", get_motif_length(result->motif));
  jsonwr_dbl_prop(options.json_output, "motif_evalue", get_motif_evalue(result->motif));
  jsonwr_dbl_prop(options.json_output, "motif_nsites", get_motif_nsites(result->motif));
  if (has_motif_url(result->motif)) 
    jsonwr_str_prop(options.json_output, "url", get_motif_url(result->motif));
  alen = alph_size_core(get_motif_alph(result->motif));
  len = get_motif_length(result->motif);
  freqs = get_motif_freqs(result->motif);
  jsonwr_property(options.json_output, "pwm");
  jsonwr_start_array_value(options.json_output);
  for (i = 0; i < len; i++) {
    row = get_matrix_row(i, freqs);
    jsonwr_start_array_value(options.json_output);
    for (j = 0; j < alen; j++) {
      jsonwr_dbl_value(options.json_output, get_array_item(j, row));
    }
    jsonwr_end_array_value(options.json_output);
  }
  jsonwr_end_array_value(options.json_output);
    
  // Stuff for partitioning or for optimizing over PWM in Fisher method
  jsonwr_lng_prop(options.json_output, "pos", result->pos);
  jsonwr_lng_prop(options.json_output, "neg", result->neg);
  jsonwr_lng_prop(options.json_output, "tp", result->tp);
  jsonwr_lng_prop(options.json_output, "fp", result->fp);
  jsonwr_dbl_prop(options.json_output, "score_threshold", result->thresh);

  // Stuff for all methods
  char *corrected_pvalue = print_log_value(NULL, log_corrected_pvalue, 2);
  char *evalue = print_log_value(NULL, log_corrected_pvalue + log(n_motifs), 2);
  jsonwr_str_prop(options.json_output, "corrected_pvalue", corrected_pvalue);
  jsonwr_str_prop(options.json_output, "evalue", evalue);
  jsonwr_dbl_prop(options.json_output, "number_of_tests", number_of_tests);
  myfree(corrected_pvalue);
  myfree(evalue);

  // Extra stuff for LINREG_METHOD
  if (options.pvalue_method == LINREG_METHOD) {
    jsonwr_dbl_prop(options.json_output, "pearsons_rho", result->rho);
    jsonwr_dbl_prop(options.json_output, "m", result->log_pleft);
    jsonwr_dbl_prop(options.json_output, "b", result->log_pboth);
    jsonwr_dbl_prop(options.json_output, "mean_square_error", result->u);
  } 

  // Extra stuff for SPEARMANS_METHOD
  if (options.pvalue_method == SPEARMAN_METHOD) {
    jsonwr_dbl_prop(options.json_output, "spearmans_rho", result->rho);
  }

  jsonwr_end_object_value(options.json_output);
}

// close the output files
static void final_print_results () {
  fclose(options.text_output);
  if (options.html_output) {
    if (htmlwr_output(options.html_output) != NULL) {
      die("Expected only one replacement variable in template.\n");
    }
    htmlwr_destroy(options.html_output);
    options.html_output = NULL;
  }
}

void rsc_terminate(int status) {
  /* Display time of execution */
  if (verbosity >= HIGH_VERBOSE) {
    time_t t1 = time(NULL);
    clock_t c1 = clock();
    fprintf (stderr, "Elapsed wall clock time: %ld seconds\n", (long)(t1 - t0));
    fprintf (stderr, "Elapsed CPU time:        %g seconds\n", 
      (float)(c1 - c0) / CLOCKS_PER_SEC);
  }
  // don't risk closing the files if something went wrong: 
  //  should be more specific on when not to do this
  if (!status && options.seq_source) final_print_results();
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
    "     --pvalue-threshold        <pvt> PWM hit threshold; default: %g\n"
    "     --evalue-report-threshold <pv> motif significance reporting threshold; default: %g\n"
    "     --pwm-threshold           <pwmt> PWM threshold for sequence to be positive\n"
    "                                 (requires --poslist pwm); default: %g\n" 
    "     --fix-partition           <int> number of sequences in positive partition;\n"
    "                                 default: unconstrained partition maximization\n"
    "     --poslist                 [fasta|pwm] partition on affinity (fasta) or motif (pwm) scores;\n"
    "                                 default: fasta\n"
    "     --fasta-threshold         <ft> minimum FASTA score for sequence to be positive;\n"
    "                                 (requires --poslist fasta); default: %g\n"
    "     --rsmethod                [better|quick] ranksum test method (requires --method ranksum);\n"
    "                                 default: quick\n"
    "     --normalise-affinity      normalize FASTA scores (requires --method linreg or spearman)\n"
    "     --linreg-switchxy         switch roles of X=FASTA scores and Y=motif scores\n"
    "     --log-fscores             regress log of FASTA scores (linreg) or log of ranks (spearman)\n"
    "     --log-pwmscores           regress on log of motif scores\n"
    "     --pseudocount             <pc> pseudocount for creating PWMs from motifs; default: %g\n"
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
    default_options.pvalue_threshold, 
    default_options.evalue_report_threshold, 
    default_options.fisher_pwm_threshold,
    default_options.fisher_fasta_threshold,
    default_options.pseudocount,
    default_options.verbose
  );

  fflush(stderr);
  exit(EXIT_FAILURE);
}

/*****************************************************************************
* Get and process the command line options.
*****************************************************************************/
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
  bool bad_options = false;
  int i;

  if (simple_setopt(argc, argv, num_options, motif_scan_options) != NO_ERROR) {
    die("Error processing command line options: option name too long.\n");
  }

  /*
   * Now parse the command line options
   */
  //simple_getopt will return 0 when there are no more options to parse
  while(simple_getopt(&option_name, &option_value, &option_index) > 0) {
    if (options.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "ame Option: %s - %s\n",option_name, option_value);
    }
    if (strcmp(option_name, "xalph") == 0) {
      options.alph_file = option_value;
    } else if (strcmp(option_name, "control") == 0) {
      options.control_filename = option_value;
    } else if (strcmp(option_name, "bgfile") == 0) {
      options.bg_source = option_value;
    } else if (strcmp(option_name, "o") == 0) {
      options.outputdir = option_value;
    } else if (strcmp(option_name, "oc") == 0) {
      options.outputdir = option_value;
      options.clobber = true;
    } else if (strcmp(option_name, "rsmethod") == 0) {
      if (strcmp(option_value,"quick")==0) {
        options.rs_method = QUICK_RS;
	DEBUG_MSG(NORMAL_VERBOSE, "Using quick ranksum calculation method.\n");
      } else if (strcmp(option_value,"better") == 0) {
        options.rs_method = BETTER_RS;
        fprintf(stderr, "More accurate ranksum calculation method not yet supported.\n");
        exit(EXIT_FAILURE);
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "pseudocount") == 0) {
      options.pseudocount = atof(option_value);
    } else if (strcmp(option_name, "pwm-threshold") == 0) {
      options.fisher_pwm_threshold = atof(option_value);
    } else if (strcmp(option_name, "fasta-threshold") == 0) {
      options.fisher_fasta_threshold = atof(option_value);
    } else if (strcmp(option_name, "pvalue-threshold") == 0) {
      options.pvalue_threshold = atof(option_value);
    } else if (strcmp(option_name, "evalue-report-threshold") == 0) {
      options.evalue_report_threshold = atof(option_value);
    } else if (strcmp(option_name, "scoring") == 0) {
      if (strcmp(option_value,"avg")==0) {
        options.scoring = AVG_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using average odds scoring.\n");
      } else if (strcmp(option_value,"sum") == 0) {
        options.scoring = SUM_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using sum of odds scoring.\n");
      } else if (strcmp(option_value,"max") == 0) {
        options.scoring = MAX_ODDS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using maximum odds scoring.\n");
      } else if (strcmp(option_value,"totalhits") == 0) {
        options.scoring = TOTAL_HITS;
        DEBUG_MSG(NORMAL_VERBOSE, "Using total hits scoring.\n");
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "poslist") == 0) {
      if (strcmp(option_value,"fasta") == 0) {
        options.positive_list = POS_FL;
      } else if (strcmp(option_value,"pwm") == 0) {
        options.positive_list = POS_PWM;
      } else {
        rsc_usage(NULL);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "method") == 0) {
      if (strcmp(option_value,"ranksum")==0) {
        options.pvalue_method = RANKSUM_METHOD;
      } else if (strcmp(option_value,"fisher") == 0) {
        options.pvalue_method = FISHER_METHOD;
      } else if (strcmp(option_value,"3dmhg") == 0) {
        options.pvalue_method = MULTIHG_METHOD;
      } else if (strcmp(option_value,"4dmhg") == 0) {
        options.pvalue_method = LONG_MULTIHG_METHOD;
      } else if (strcmp(option_value,"linreg") == 0) {
        options.pvalue_method = LINREG_METHOD;
      } else if (strcmp(option_value,"spearman") == 0) {
        options.pvalue_method = SPEARMAN_METHOD;
      } else {
        rsc_usage("Unrecognized --method value: %s\n", option_value);
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "verbose") == 0) {
      options.verbose = atoi(option_value);
      verbosity = options.verbose;
      if (options.verbose <= INVALID_VERBOSE || options.verbose > DUMP_VERBOSE) {
        rsc_usage("You must specify a value for --verbose in the range [1..5].\n");
        rsc_terminate(1);
      }
    } else if (strcmp(option_name, "silent") == 0) {
      options.silent = true; // omit from usage message: for generating test output
    } else if (strcmp(option_name, "length-correction") == 0) {
      options.length_correction = true;
    } else if (strcmp(option_name, "log-fscores") == 0) {
      options.log_fscores = true;
    } else if (strcmp(option_name, "log-pwmscores") == 0) {
      options.log_pwmscores = true;
    } else if (strcmp(option_name, "normalise-affinity") == 0) {
      options.linreg_normalise = true;
      DEBUG_MSG(NORMAL_VERBOSE, "Normalising per-motif scores.\n");
    } else if (strcmp(option_name, "fix-partition") == 0) {
      options.fix_partition = atoi(option_value);
    } else if (strcmp(option_name, "linreg-switchxy") == 0) {
      options.linreg_switchxy = false;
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

  if (options.pvalue_method == LINREG_METHOD || options.pvalue_method == SPEARMAN_METHOD) {
    if (options.linreg_switchxy) {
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
  options.seq_source = argv[option_index++];

  // Record the motif file names
  for (; option_index < argc; option_index++) {
    arraylst_add(argv[option_index], options.motif_sources);
    DEBUG_FMT(NORMAL_VERBOSE, "Added %s to motif_sources which now has %d file names.\n", argv[option_index], arraylst_size(options.motif_sources));
    DEBUG_FMT(NORMAL_VERBOSE, "Motif file name is %s.\n", arraylst_get(0, options.motif_sources));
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

  if (! (options.pvalue_method == LINREG_METHOD || options.pvalue_method == SPEARMAN_METHOD) ) {
    if (options.linreg_normalise) {
      fprintf(stderr, "Error: '--normalise-affinity' requires '--method linreg' or '--method spearman'.\n");
      bad_options = true;
    }
  }

  if (options.control_filename && options.fix_partition > 0) {
    fprintf(stderr, "Error: You may not specify '--fix-partition' and '--control'.\n");
    bad_options = true;
  }

  if (options.control_filename && options.pvalue_method == SPEARMAN_METHOD) {
    fprintf(stderr, "Error: You may not specify '-control' and '--method spearman'.\n");
    bad_options = true;
  }

  if (options.control_filename && options.pvalue_method == LINREG_METHOD) {
    fprintf(stderr, "Error: You may not specify '--control' and '--method linreg'.\n");
    bad_options = true;
  }

  if (options.control_filename && options.positive_list == POS_PWM) {
    fprintf(stderr, "Error: You may not specify '--control' and '--poslist pwm'.\n");
    bad_options = true;
  }

  if (options.fix_partition > 0 && options.positive_list == POS_PWM) {
    fprintf(stderr, "Error: You may not specify '--fix_partition' and '--poslist pwm'.\n");
    bad_options = true;
  }

  if (options.motif_sources == NULL) {
    fprintf(stderr, "Error: Motif file not specified.\n");
    bad_options = true;
  } else {
    int i;
    int number_motif_files = arraylst_size(options.motif_sources);
    for (i = 0; i < number_motif_files; i++) {
      if (!file_exists(arraylst_get(i, options.motif_sources))) {
        fprintf(stderr, "Error: Specified motif '%s' file does not exist.\n", arraylst_get(i, options.motif_sources));
        bad_options = true;
      }
    }
  }

  if (options.seq_source == NULL) {
    fprintf(stderr, "Error: Sequence file not specified.\n");
    bad_options = true;
  } else if (!file_exists(options.seq_source)) {
    fprintf(stderr, "Error: Specified sequence file '%s' does not exist.\n", options.seq_source);
    bad_options = true;
  }

  if (options.positive_list == POS_PWM && options.rs_method == BETTER_RS) {
    fprintf(stderr, "Error: You may not specify '--rsmethod better' with '--poslist pwm'.\n");
    bad_options = true;
  }

  if ((options.pvalue_method == MULTIHG_METHOD || options.pvalue_method == LONG_MULTIHG_METHOD ) 
      && options.scoring != TOTAL_HITS) {
    fprintf(stderr, "Error: You must use '--scoring totalhits' with '--method 3dmhg' or '--method 4dmhg'.\n");
    bad_options = true;
  }

  if (options.length_correction && options.scoring != TOTAL_HITS) {
    fprintf(stderr, "Error: You must use '--scoring totalhits' with '--length-correction'.\n");
    bad_options = true;
  } else if (options.length_correction) {
    DEBUG_MSG(NORMAL_VERBOSE, "Enabling length correction mode for total hits scoring.\n");
  }

  if (options.log_pwmscores && options.pvalue_method != LINREG_METHOD) {
    fprintf(stderr, "Error: You may only specify '--log-pwmscores' with '--method linreg'.\n");
    bad_options = true;
  }

  if (options.log_fscores && options.pvalue_method != LINREG_METHOD) {
    fprintf(stderr, "Error: You may only specify '--log-fscores' with '--method linreg'.\n");
    bad_options = true;
  }

  if (bad_options) {
    rsc_usage("Type 'ame --h' to see the complete command usage message.\n");
    rsc_terminate(1);
  }

  // make enough space for all the command line options, with one space between each
  int line_length = 0;
  for (i = 0; i < argc; i++)
    line_length += strlen(i == 0 ? basename(argv[0]) : argv[i]);
  // add on argc to allow one char per word for separating space + terminal '\0'
  options.commandline = (char*) mm_malloc(sizeof(char)*(line_length+argc));
  int nextpos = 0;
  for (i = 0; i < argc; i++) {
    // been here before? put in a space before adding the next word
    if (nextpos) {
      options.commandline[nextpos] = ' ';
      nextpos ++;
    }
    char * nextword = i == 0 ? basename(argv[0]) : argv[i];
    strcpy(&options.commandline[nextpos], nextword);
    nextpos += strlen (nextword);
  }

  if (create_output_directory(options.outputdir, options.clobber, 
     options.verbose > QUIET_VERBOSE)) { // only warn in higher verbose modes
    die("Failed to create output directory `%s' or already exists.\n", options.outputdir);
  }
  char *path = make_path_to_file(options.outputdir, TEXT_FILENAME);
  options.text_output = fopen(path, "w"); //FIXME check for errors: MEME doesn't either and we at least know we have a good directory
  myfree(path);


} // rsc_getopt

/*************************************************************************
 * Correct a p-value for multiple tests.
 * If log_p is too small, the power forumula rounds to 0.
 *************************************************************************/
double rsc_bonferroni_correction(double log_p, double numtests) {
  return LOGEV(log(numtests), log_p);
}

/*************************************************************************
 * Read in the motif databases.
 *************************************************************************/
ARRAYLST_T *rsc_load_motifs_and_background(
  rsc_option_t *options,	// ame options
  bool separate_namespaces,	// keep motif DB namespaces separate
  ARRAY_T **background,		// OUT the background
  int *max_width		// OUT maximum motif width
) 
{
  int i, n_motifs=0;
  ARRAYLST_T *dbs = arraylst_create_sized(arraylst_size(options->motif_sources));
  RBTREE_T *motif_names = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, NULL);

  ALPH_T *alph = options->alphabet;
  assert(alph != NULL);
  bool use_rc = alph_has_complement(alph);

  bool stdin_used = false;	// set if path is "-"
  *max_width = 0;		// maximum motif width
  for (i = 0; i < arraylst_size(options->motif_sources); i++) {

    // Get the name of the next motif db.
    char *motif_source = (char*) arraylst_get(i, options->motif_sources);
    DEBUG_FMT(NORMAL_VERBOSE, "Loading motifs from file '%s'\n", motif_source);

    // Load the motifs from this file.
    MOTIF_DB_T *db = read_motifs_and_background(
      i, 			// id of DB file
      motif_source,		// motif file name (or special word)
      "Query motifs",		// type of database for error messages
      NULL,			// get one motif by name
      NULL,			// get one motif by index
      options->include_patterns,// get set of motifs by name (or NULL)
      options->exclude_patterns,// exclude this set of motifs by name (or NULL)
      true,			// allow motifs with zero probability entries
      false,			// don't create RC copies, appended
      options->pseudocount,	// multiply times background model
      false,			// set_trim
      0,			// trim_bit_threshold
      (i == 0),			// get background
      &(options->bg_source),	// may be changed
      true, 			// make bg symmetrical if alph complementable
      background,		// will be set if id==0
      options->seq_source,	// sequence file name
      alph,			// sequence alphabet
      true,			// set motif conversion alphabet
      false,			// don't remove extension from name
      false,			// don't remove ".meme" extension from name
      false,			// don't replace underscores in name
      &stdin_used		// IN/OUT check and set if path is "-"
    );

    // Get maximum motif width and check for motif name uniqueness across all DBs.
    int warn_type = NO_WARNING;
    for (int i=0; i<arraylst_size(db->motifs); i++) {
      MOTIF_T *motif = arraylst_get(i, db->motifs);
      if (! separate_namespaces) {
	bool created;
	RBNODE_T *node = rbtree_lookup(motif_names, get_motif_id(motif), true, &created);
	if (!created) {
	  clump_motif_db_warning(&warn_type, DUPLICATE_WARNING, "Warning: The following "
	    "duplicate motifs in '%s' were excluded:\n  ", motif_source, get_motif_id(motif));
	  destroy_motif(motif);
	  db->loaded--;
	  db->excluded++;
	  continue;
	}
      } // namespaces
      // Get width of widest motif.
      int w = get_motif_length(motif);
      if (w > *max_width) *max_width = w;
    }

    // Add DBs to the list of DBs
    arraylst_add(db, dbs);

    // Number of motifs found.
    n_motifs += arraylst_size(db->motifs);

    if (warn_type && verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
  } // motif_files

  // Check that we found suitable motifs.
  if (n_motifs == 0) die("No acceptable motifs found.");

  // Cleanup
  rbtree_destroy(motif_names);

  return(dbs);

#ifdef FIXME
  int i, j;
  int before_count = 0;
  int *db_sizes;
  db_sizes = mm_malloc(sizeof(int) * arraylst_size(options->motif_sources));
  ARRAYLST_T *read_motifs = arraylst_create();

  // load the motifs and get the background model
  DEBUG_MSG(NORMAL_VERBOSE, "Loading motifs and getting background frequencies.\n");
  ARRAY_T *bg_freqs = NULL;
  dbs = mm_malloc(sizeof(MOTIF_DB_T*) * arraylst_size(options->motif_sources));
  ALPH_T *alph = options->alphabet;
  bool use_rc = alph_has_complement(alph);
  motifs.revcomp = use_rc;
  // write motif dbs to html data section
  jsonwr_property(options->json_output, "motif_dbs");
  jsonwr_start_array_value(options->json_output);
  // clear the motifs structure
  memset(&motifs, 0, sizeof(rsc_motifs_t));

  // load the motifs and get the background model
  DEBUG_MSG(NORMAL_VERBOSE, "Loading motifs and getting background model.\n");
  int num_motif_sources = arraylst_size(options->motif_sources);
  for (i=0; i<num_motif_sources; i++) {
    char *db_source;
    db_source = (char*) arraylst_get(i, options->motif_sources);
    dbs[i] = rsc_read_motifs(options, i, db_source, use_rc, &bg_freqs);
    // keep track of the motif counts
    int db_size = arraylst_size(dbs[i]->motifs);
    db_sizes[i] = db_size * 2; // leave space double for RC motifs
    // write motif db to html data
    jsonwr_start_object_value(options->json_output);
    jsonwr_str_prop(options->json_output, "source", db_source);
    jsonwr_lng_prop(options->json_output, "count", db_size);
    jsonwr_end_object_value(options->json_output);
  }

  // finish writing motif dbs
  jsonwr_end_array_value(options->json_output);

#endif

  jsonwr_property(options->json_output, "alphabet");
  alph_print_json(alph, options->json_output);

  // Write the background model to json data.
  jsonwr_property(options->json_output, "background");
  jsonwr_start_object_value(options->json_output);
  jsonwr_property(options->json_output, "frequencies");
  jsonwr_start_array_value(options->json_output);
  for (i = 0; i < alph_size_core(alph); i++) {
    jsonwr_dbl_value(options->json_output, get_array_item(i, background));
  }
  jsonwr_end_array_value(options->json_output);
  jsonwr_end_object_value(options->json_output);

  // Put the motifs in a single array.
  int num_motifs_after_rc = 0;
  int count = 0;
#ifdef FIXME
  for (i=0; i<num_motif_sources; i++) {
    motif_list_to_array(dbs[i]->motifs, &(motifs.motifs)+num_motifs_after_rc, &count);
    num_motifs_after_rc += count;
  }
  motifs.num_b4_rc = use_rc ? num_motifs_after_rc/2 : num_motifs_after_rc;

  //free the motif dbs
  for (i=0; i<num_motif_sources; i++) {
    destroy_motif_db(dbs[i]);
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
  if (TOTAL_HITS == options->scoring) {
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
    if (TOTAL_HITS == options->scoring) {
      // Build and scale PSSM for each motif
      PSSM_T *newpssm = build_motif_pssm(motif_at(motifs.motifs, i),
          motifs.bg_freqs, motifs.bg_freqs, NULL, 1.0, range, gcbins, false);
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

#endif

} // rsc_load_motifs_and_background

/*************************************************************************
 * Make a PSSM for AME.
 *************************************************************************/
static PSSM_T* rsc_make_pssm(
  bool use_log_odds,		// type of PSSM to make; true->log-odds, false->_odds
  ARRAY_T* bg_freqs,		// background model
  MOTIF_T *motif		// motif (contains frequencies)
) {
  PSSM_T *pssm;
  // Build PSSM for motif and tables for p-value calculation.
  pssm = build_motif_pssm(
    motif,		// motif frequencies p_ia (IN)
    bg_freqs,		// background frequencies b_a for pssm (IN)
    bg_freqs,		// background frequencies b_a for p-values (IN)
    NULL,		// Distribution of priors. May be NULL (IN)
    0,			// Scale factor for non-specific priors. Unused if prior_dist is NULL.
    100,		// range of scaled scores is [0..w*range]
    0,			// no GC bins
    ! use_log_odds	// no_log
  );
  return pssm;
} // rsc_make_pssm

/*************************************************************************
 * Calculate the odds score for each motif-sized window at each
 * site in the sequence using the given nucleotide frequencies.
 *
 * This function is a lightweight version based on the one contained in
 * motiph-scoring. Several calculations that are unnecessary for gomo
 * have been removed in order to speed up the process
 *************************************************************************/
static double rsc_score_sequence(
  SEQ_T *seq,		// sequence to scan (IN)
  MOTIF_T *motif,	// motif (IN)
  PSSM_T *pssm,		// PSSM (may be odds or scaled log-odds (IN)
  int method,		// method used for scoring (IN)
  double threshold,	// threshold to use in TOTAL_HITS mode
  ARRAY_T *bg_freqs	// background model
) {
  assert(seq != NULL);
  assert(motif != NULL);

  ALPH_T *alphabet = get_motif_alph(motif);
  int asize = get_pssm_alphsize(pssm);
  int w = get_pssm_w(pssm);

  char* raw_seq = get_raw_sequence(seq);
  int seq_length = get_seq_length(seq);

  int max_index = seq_length - get_motif_length(motif);
  if (max_index < 0) max_index = 0;
  double *scores = (double*) mm_malloc(sizeof(double)*max_index);

  // For each site in the sequence
  int seq_index;
  for (seq_index = 0; seq_index < max_index; seq_index++) {
    double score = (method == TOTAL_HITS) ? 0 : 1;

    // For each site in the motif window
    int motif_position, aindex;
    for (motif_position = 0; motif_position < w; motif_position++) {
      char c = raw_seq[seq_index + motif_position];

      // Skip gaps and ambiguous characters.
      if (c == '-' || c == '.') break;
      aindex = alph_index(alphabet, c);
      if (aindex >= asize) break;

      if (method == TOTAL_HITS) {
        // log-odds
        score += get_pssm_score(motif_position, aindex, pssm);
      } else {
        // odds
        score *= get_pssm_score(motif_position, aindex, pssm);
      }
    }
    scores[seq_index] = score;
  }

  // return odds as requested (MAX or AVG scoring)
  double requested_odds = 0.0;
  if (method == AVG_ODDS){
    for (seq_index = 0; seq_index < max_index; seq_index++) {
      requested_odds += scores[seq_index];
    }
    requested_odds /= max_index + 1;
  } else if (method == MAX_ODDS){
    for (seq_index = 0; seq_index < max_index; seq_index++) {
      if (scores[seq_index] > requested_odds){
        requested_odds = scores[seq_index];
      }
    }
  } else if (method == SUM_ODDS) {
    for (seq_index = 0; seq_index < max_index; seq_index++) {
      requested_odds += scores[seq_index];
    }
  } else if (method == TOTAL_HITS) {
    for (seq_index = 0; seq_index < max_index; seq_index++) {
      if (scores[seq_index] >= get_pssm_pv_length(pssm)) scores[seq_index] = get_pssm_pv_length(pssm)-1;
      double pvalue = get_pssm_pv((int)scores[seq_index], pssm);
      if (pvalue < threshold) requested_odds++; 	// It's a hit.
      DEBUG_FMT(HIGHER_VERBOSE, "Window Data: %s\t%s\t%i\t%g\t%g\t%g\n",
        get_seq_name(seq), get_motif_id(motif), seq_index, scores[seq_index], pvalue, threshold);
    }
  } else {
    die("Unknown value for --scoring in rsc_score_sequence.");
  }

  myfree(scores);

  return(requested_odds);
} // rsc_score_sequence

/*************************************************************************
 * Scan a sequence with the given motif (and its RC).
 *************************************************************************/
double rsc_sequence_scan(
    SEQ_T* sequence,    // the sequence to scan INPUT
    MOTIF_T* motif,     // the motif to scan with INPUT
    MOTIF_T* rc_motif,	// the RC motif
    PSSM_T* pssm,	// the PSSM
    PSSM_T* rc_pssm,	// the RC PSSM
    int scoring,        // the scoring function to apply AVG_ODDS, MAX_ODDS or TOTAL_HITS
    bool scan_both_strands, //Should we scan with both motifs and combine scores
    double threshold,   // Threshold to use in TOTAL_HITS mode with a PWM
    ARRAY_T* bg_freqs   //background model
) {
 // Score the forward strand.
  double score = rsc_score_sequence(
    sequence,
    motif,
    pssm,
    scoring,
    threshold,
    bg_freqs
  );
  // Score the reverse strand.
  if (scan_both_strands) {
    double rc_score = rsc_score_sequence(
      sequence,
      rc_motif,
      rc_pssm,
      scoring,
      threshold,
      bg_freqs
    );
    if (scoring == AVG_ODDS){
      score = (score + rc_score)/2.0;
    } else if (scoring == MAX_ODDS){
      score = max(score, rc_score);
    } else if (scoring == SUM_ODDS){
      score = score + rc_score;
    } else if (scoring == TOTAL_HITS) {
      score = score + rc_score;
    } else {
      die("Unknown value for --scoring in rsc_sequence_scan.");
    }
  } // both strands

  return(score);
} // rsc_sequence_scan


/*************************************************************************
 * Scan the sequences with the given motif.  Returns the list of scores.
 *************************************************************************/
double *rsc_scan_sequences(
  int num_seqs,		// the number of sequences
  SEQ_T **seq_list,	// the sequences
  ARRAY_T *bg_freqs,	// background model
  MOTIF_T *motif,	// the motif
  PSSM_T *pssm,		// the PSSM
  MOTIF_T *rc_motif,	// the reverse complement motif (or NULL)
  PSSM_T *rc_pssm 	// the reverse complement PSSM (or NULL)
) {
  int i;
  bool use_rc = rc_motif != NULL;
  double scaled_pvalue_threshold = options.pvalue_threshold;
  double *scores = mm_malloc(sizeof(double) * num_seqs);  // list of sequence scores

  // Score each sequence.
  for (i=0; i<num_seqs; i++) {
    SEQ_T *sequence = seq_list[i];
    int seq_len = get_seq_length(sequence);

    // Progress counter.
    if ((i+1)%100==0) DEBUG_FMT(NORMAL_VERBOSE, "SEQ: %d/%d\r", i+1, num_seqs);

    if (options.scoring == TOTAL_HITS && options.length_correction) {
      // Robert's backwards bonferroni (of course somebody else would have invented this)
      scaled_pvalue_threshold = exp(rsc_bonferroni_correction(log(options.pvalue_threshold), 1.0/seq_len));
    }

    // Score the sequence.
    scores[i] = rsc_sequence_scan(
      sequence,	// the sequence to scan INPUT
      motif,		// the motif to scan with INPUT
      rc_motif,	// the RC motif
      pssm,		// the PSSM
      rc_pssm,	// the RC PSSM
      options.scoring,// the scoring function to apply AVG_ODDS, MAX_ODDS or TOTAL_HITS
      use_rc, 	// Should we scan with both motifs and combine scores
      scaled_pvalue_threshold,	// Threshold to use in TOTAL_HITS mode with a PWM
      bg_freqs	//background model
    );

    if (options.scoring != TOTAL_HITS && options.linreg_normalise) {
      // Get the maximum odds score in the PSSM and use it to normalize the scores.
      double maxscore = 1;
      int w = get_pssm_w(pssm);
      int asize = get_pssm_alphsize(pssm);
      for (int k = 0; k < w; k++) {
	double maxp = 0;
	for (int sym = 0; sym < asize; sym++) {
          double entry = get_pssm_score(k, sym, pssm);
	  if (maxp < entry) maxp = entry;
	}
	maxscore *= maxp;
      }
      scores[i] /= maxscore;
      if (i==0) DEBUG_FMT(NORMAL_VERBOSE, "Scaling scores for motif '%s' by 1 / %.4g\n", 
        get_motif_st_id(motif), maxscore);
    } // linreg normalize

    char *seq_name = get_seq_name(sequence);
  } // sequence
  return(scores);
} // rsc_scan_sequences

#ifdef FIXME
  FILE* control_file = NULL;
  SEQ_T* sequence = NULL;
  int i;
  int j;
  // For the bdb_bg mode:
  ARRAY_T* seq_bg_freqs;
  MATRIX_T* pssm;
  MATRIX_T* rc_pssm;
  double atcontent;
  double roundatcontent;
  char atcontentstr[6];
  char keydata[16];
  double scaled_pvalue_threshold = options.pvalue_threshold;
  double avg_seq_length = 0;
  bool use_rc = motifs.revcomp;

  seq_ids = new_string_list();
  seq_fscores = allocate_array(num_seqs);

  // Score each sequence.
  for (j=0;j<num_seqs;j++) {

    // Progress counter.
    if ((j+1)%100==0) DEBUG_FMT(NORMAL_VERBOSE, "SEQ: %d/%d\r", j+1, num_seqs);

    //copy the pointer in
    sequence = seq_list[j];
    //Store some sequence information for later
    //Note: if description is empty, the seq_fscore will be set to 0.
    add_string(get_seq_name(sequence),seq_ids);
    int seq_len = get_seq_length(sequence);
    set_array_item(j,atof(get_seq_description(sequence)),seq_fscores);

    // Score current sequence with each motif.
    for (i = 0;i<motifs.num_b4_rc;i++) {
      results[i][j] = 0;
      // Adjust motif_index for possible reverse complements.
      int adj_motif_index = use_rc ? i*2 : i;
      if (options.scoring == TOTAL_HITS) {
        // Configure the length correction, if any
        if (options.length_correction) {
          // Robert's backwards bonferroni (of course somebody else would have invented this)
          scaled_pvalue_threshold = exp(rsc_bonferroni_correction(log(options.pvalue_threshold), 1.0/seq_len));
        }
        results[i][j] = ramen_sequence_scan(sequence, 
            motif_at(motifs.motifs, adj_motif_index),
            use_rc ? motif_at(motifs.motifs, adj_motif_index+1) : NULL,
            &motifs.pssms[adj_motif_index],
            use_rc ? &motifs.pssms[adj_motif_index+1] : NULL,
            NULL, NULL, //no need to pass odds
            options.scoring, 0, use_rc,
            scaled_pvalue_threshold, motifs.bg_freqs);
      } else { 
        results[i][j] = ramen_sequence_scan(sequence, 
            motif_at(motifs.motifs, adj_motif_index),
            use_rc ? motif_at(motifs.motifs, adj_motif_index+1) : NULL,
            NULL, NULL, //no need to pass pssm	
            motifs.odds[adj_motif_index],
            use_rc ? motifs.odds[adj_motif_index+1] : NULL,
            options.scoring, 0, use_rc,
            0, motifs.bg_freqs);

        if (true == options.linreg_normalise) {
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
          if (j == 0 && options.verbose >= HIGHER_VERBOSE)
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

  jsonwr_dbl_prop(options.json_output, "min_sequence_score", min_sequence_score);
  jsonwr_dbl_prop(options.json_output, "max_sequence_score", max_sequence_score);
  jsonwr_dbl_prop(options.json_output, "max_median_sequence_score", max_median_sequence_score);

} // rsc_scan_sequences
#endif

/*
 * Using the linreg or spearman test,
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 */
rsc_result_t *rsc_do_linreg_test(
  rsc_rank_t** rankings, 
  int num_seqs,
  int db_id,
  MOTIF_T *motif,
  bool use_ranks
) {
  // Assorted vars
  int i;

  // Vars for the regression
  double *x;
  double *y;

  // Vars for scoring
  rsc_result_t *lowest_motif_result;

  // Allocate memory or set initial values.
  // Allocate space, as a ptr to this will go in the array later.
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); 
  //that's why we don't free it in this loop.
  x = mm_malloc(sizeof(double)*num_seqs);
  y = mm_malloc(sizeof(double)*num_seqs);

  // Now we need to copy the scores into two double arrays
  // Use LOG macro so that log(0) 'works'
  // Use times -x so pearson_correlation will give significance level
  // for positive correlation coefficient.
  for (i=0; i < num_seqs; i++) {
    if (options.log_fscores == true) {
      x[i] = -LOG(rankings[i]->f_score);
    } else {
      x[i] = use_ranks ? rankings[i]->f_rank : -rankings[i]->f_score;
    }

    if (options.log_pwmscores == true) {
      y[i] = LOG(rankings[i]->pwm_score);
    } else {
      y[i] = use_ranks ? rankings[i]->pwm_rank : rankings[i]->pwm_score;
    }

    if (options.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "Rank %i: LR F-Score %.4g (%.4g) LR motif-Score: %.4g "
	"(%.4g)\n", i, x[i], rankings[i]->f_score, y[i], 
	rankings[i]->pwm_score);
    }
  }

  // We start with a minimum of three sequences so that the data
  // is over-described.
  int min = 3;
  int max = num_seqs;
  if (options.fix_partition > 0) min = options.fix_partition;
  if (min < 3) min = 3;
  if (options.fix_partition > 0) max = min;
  if (max > num_seqs) max = num_seqs;
  double lowest_mse = 10000;
  double lowest_log_pv = 1;
  for (i=min; i <= max; i++) {

    double m = 0;
    double b = 0;
    double rho = 0;
    double log_pv = 0;
    double mse = 0;
    if (options.linreg_switchxy) {
      if (use_ranks) {
        rho = pearson_correlation(i, y, x, NULL, NULL, NULL, &log_pv);
      } else {
        rho = pearson_correlation(i, y, x, &m, &b, &mse, &log_pv);
      }
    } else {
      if (use_ranks) {
	rho = pearson_correlation(i, x, y, NULL, NULL, NULL, &log_pv);
      } else {
	rho = pearson_correlation(i, x, y, &m, &b, &mse, &log_pv);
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

    if (options.verbose >= HIGH_VERBOSE) {
      fprintf(stderr, "%s p-value of motif '%s' top %i seqs: ",
        use_ranks ? "Spearman CC" : "LinReg", get_motif_st_id(motif), i);
      print_log_value(stderr, log_pv, 2);
      fprintf(stderr, " (m: %.4g b: %.4g rho: %.4g mse: %.4g)\n", m, b, rho, mse);
    }

    // Add to our motif list if best so far.
    if (i < MIN_LINREG_SAMPLES) {	// not enough samples for p-values yet; optimize MSE
      if (mse < lowest_mse) {
	lowest_mse = mse;
        init_result(
          lowest_motif_result, 
          db_id, 
          motif, 
	  i, // pos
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
          db_id,
          motif,
	  i, // pos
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
} // do_linreg_test

/*
 * Using the Ranksum test,
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 */
rsc_result_t* rsc_do_ranksum_test(
  rsc_rank_t** rankings, 
  int num_seqs,
  double *scores,			// the sequence scores
  int db_id,
  MOTIF_T *motif
) {
  int n,na; // for rs stats test.
  double ta_obs; // for rs stats test.
  int i;
  double lowest_log_pval;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;

  n = num_seqs;
  na = ta_obs = 0;
  lowest_log_pval = 0; 	// 0 is largest possible log_pval
  //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); 

  // By default "rankings" is sorted in the original order of the sequences.
  // The top of the rankings list are considered "positives".
  for (i=0; i < num_seqs; i++) {
    /* We now are not going to worry about ties for right now - instead we'll just
     * count them up.
     * We need to keep track of:
     *      int n,          number of samples
            int na,         number of positives
            double ta_obs   sum of ranks of positives
     */
    na++;
    if (POS_PWM == options.positive_list) {
      ta_obs += rankings[i]->f_rank; // We consider FASTA score to tell us what's positive
    } else {
      ta_obs += rankings[i]->pwm_rank; // We consider the PWM to tell us what's positive
    }

    // Compute p-value if at allowed partition point.
    if (options.fix_partition <= 0 || i == options.fix_partition-1) {
      if (QUICK_RS == options.rs_method) {
	// Note: 1.0 is needed to force float arithmetic to avoid overflow
	r = ranksum_from_stats(n, n - na, n*(n+1.0)/2 - ta_obs);
      } else {
	r = ranksum_from_sets(scores+i+1, num_seqs-(i+1), scores, i+1);
      }

      if (options.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "Ranksum p-values of motif '%s' top %i seqs "
	    "(left,right,twotailed): %g %g %g U-value: %.4g \n",
	    get_motif_st_id(motif), i+1,
	    exp(RSR_get_log_p_left(r)), exp(RSR_get_log_p_right(r)), exp(RSR_get_log_p_twotailed(r)), RSR_get_u(r));
      }

      //Add to our motif list
      number_of_tests++;
      if (lowest_log_pval >= RSR_get_log_p_right(r)) {
	lowest_log_pval = RSR_get_log_p_right(r);
	init_result(
          lowest_motif_result, 
          db_id,
          motif,
	  i+1, // pos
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
      if (options.fix_partition > 0) break;  
    } // possible partition

  } // rsc_do_ranksum_test

  return lowest_motif_result;
}

/*
 * Using the Fisher's exact test that the number of positives is as great as observed (one-tailed).
 *
 * This method returns the lowest scoring subdivision of a set of sequences for a given motif.
 */
rsc_result_t *rsc_do_fisher_test(
  rsc_rank_t** rankings, 
  int num_seqs,
  int db_id,
  MOTIF_T *motif
) {
  int i;
  double lowest_log_pval;
  double log_p=0,log_pleft=0,log_pright=0,log_pboth=0;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;
  int tp,fn,fp,tn;

  // Allocate space, as a ptr to this will go in the array later.
  // That's why we don't free it in this loop.
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); 

  //Used for testing so that we can be sure that we've initialised this variable
  lowest_motif_result->u = 0;

  lowest_log_pval = 100;	// A large number.

  if (options.fix_partition > 0) {
    // Fixed-partition mode.
    // Positive sequences are those with low FASTA rank.
    // Sequences are sorted by motif score.
    // Find best motif threshold.
    int pos = options.fix_partition;
    int neg = num_seqs - pos;
    tp = fp = 0; 		// counts
    int split = options.fix_partition;	// number of positive sequences
    for (i=0; i<num_seqs; i++) {
      // Count positive and negative sequences with scores above the motif threshold
      if (rankings[i]->f_rank <= split) {
        tp++;
      } else {
        fp++;
      }
      // Add to our motif list if most signficant so far.
      log_pright = getLogFETPvalue(tp, pos, fp, neg, false);
      number_of_tests++;
      if (lowest_log_pval >= log_pright) {
	lowest_log_pval = log_pright;
        double thresh = (POS_FL == options.positive_list) ? rankings[i]->pwm_score : rankings[i]->f_score;
	init_result(
          lowest_motif_result, 
          db_id,
          motif,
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
      if (options.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "M3: %s Threshold: %i tp: %i fn: %i tn: %i fp: %i P ",
	  get_motif_st_id(motif), i+1, tp, pos-tp, neg-fp, fp);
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
    for (split=1; split<=num_seqs-1; split++) {	// rank of split
      if (split==1) {			// initialize first time thru
	for (i=0; i<num_seqs; i++) {
	  if (i < split) {
	    // Positive sequence
	    if (POS_FL == options.positive_list) {
	      (rankings[i]->pwm_score >= options.fisher_pwm_threshold) ? tp++ : fn++;
	    } else {
	      (rankings[i]->f_score <= options.fisher_fasta_threshold) ? tp++ : fn++;
	    }
	  } else {
	    // Negative sequence
	    if (POS_FL == options.positive_list) {
	      (rankings[i]->pwm_score >= options.fisher_pwm_threshold) ? fp++ : tn++;
	    } else {
	      (rankings[i]->f_score <= options.fisher_fasta_threshold) ? fp++ : tn++;
	    }
	  }
	} // sequence
      } else {			// use DP to compute next values
	i = split - 1;		// update values for this sequence
	if (POS_FL == options.positive_list) {
	  // It used to be a negative sequence:
	  (rankings[i]->pwm_score >= options.fisher_pwm_threshold) ? fp-- : tn--;
	  // It now is a positive sequence:
	  (rankings[i]->pwm_score >= options.fisher_pwm_threshold) ? tp++ : fn++;
	} else {
	  // It used to be a negative sequence:
	  (rankings[i]->f_score <= options.fisher_fasta_threshold) ? fp-- : tn--;
	  // It now is a positive sequence:
	  (rankings[i]->f_score <= options.fisher_fasta_threshold) ? tp++ : fn++;
	}
      }

      // Add to our motif list if most signficant so far.
      log_pright = getLogFETPvalue(tp, tp+fn, fp, tn+fp, false);
      number_of_tests++;
      if (lowest_log_pval >= log_pright) {
	lowest_log_pval = log_pright;
	init_result(
          lowest_motif_result, 
          db_id,
          motif,
	  split, // pos
	  num_seqs - split, // neg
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
      if (options.verbose >= HIGH_VERBOSE) {
	fprintf(stderr, "M3: %s Threshold: %i tp: %i fn: %i tn: %i fp: %i P ",
	  get_motif_st_id(motif), split, tp, fn, tn, fp);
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
 */
rsc_result_t* rsc_do_multihg_test(
  rsc_rank_t** rankings, 
  int num_seqs,
  int db_id,
  MOTIF_T *motif
) {
  int i,j,k;
  double lowest_log_pval;
  double log_p;
  RSR_T* r;
  rsc_result_t* lowest_motif_result;
  int b0,b1,b2,b3;
  int n,N;
  int i0,i1,i2,i3,B0,B1,B2,B3;

  lowest_log_pval = 0; //a large number.
  lowest_motif_result = mm_malloc(sizeof(rsc_result_t)); //allocate space, as a ptr to this will go in the array later
  //that's why we don't free it in this loop.

  //Used for testing so that we can be sure that we're initialised this variable
  lowest_motif_result->u = 0;

  //Get per-class totals
  B0 = B1 = B2 = B3 = 0;
  for (i=0; i < num_seqs; i++) {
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
  if (options.pvalue_method == MULTIHG_METHOD) {
    B2+=B3;
  }

  /*
   * Do it for a fixed partition only.
   */
  if (options.fix_partition > 0) {
    int i = options.fix_partition - 1;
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

    if (options.pvalue_method == MULTIHG_METHOD) {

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
      N = num_seqs; //total set size;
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
      N = num_seqs; //total set size;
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
    if (options.verbose >= HIGH_VERBOSE) {
      fprintf(stderr, "Motif: %s Threshold: %i P-value: ", get_motif_st_id(motif), i);
      print_log_value(stderr, log_p, 2);
      fprintf(stderr, "\n");
    }
    number_of_tests++;
    lowest_log_pval = log_p;
    init_result(
      lowest_motif_result, 
      db_id,
      motif,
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
    for (i=0; i < num_seqs; i++) {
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

      if (options.pvalue_method == MULTIHG_METHOD) {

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
        N = num_seqs; //total set size;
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
        N = num_seqs; //total set size;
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
      if (options.verbose >= HIGH_VERBOSE) {
        fprintf(stderr, "Motif: %s Threshold: %i P-value: ", get_motif_st_id(motif), i);
        print_log_value(stderr, log_p, 2);
        fprintf(stderr, "\n"); 
      }
      number_of_tests++;
      if (lowest_log_pval >= log_p) {
        lowest_log_pval = log_p;
        init_result(
          lowest_motif_result, 
          db_id,
	  motif,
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

/*****************************************************************************
* Check if all the FASTA scores (from the sequence ID's) are the same.
* Ignore FASTA scores if a control file is given.
*****************************************************************************/
ARRAY_T *check_fasta_scores(
  rsc_option_t *options,
  int num_seqs,			// the number of sequences
  SEQ_T **sequences, 		// the sequences
  bool *fasta_scores		// OUT set to true if FASTA scores were given
) {
  int i;

  bool scores_found = false;
  ARRAY_T *seq_fscores = allocate_array(num_seqs);

  if (!options->control_filename) {
    // Initialize the global seq_fscores and test for not all scores equal.
    for (i=0; i<num_seqs; i++) {
      double fscore = atof(get_seq_description(sequences[i]));
      set_array_item(i, fscore, seq_fscores);
      if (!scores_found && fscore != get_array_item(0, seq_fscores)) scores_found = true;
    }
  }

  if (!scores_found) {
    if (LINREG_METHOD == options->pvalue_method) {
      die("You must specify scores in the FASTA IDs of your sequences with --method linreg.\n");
    }
    DEBUG_MSG(NORMAL_VERBOSE, "Setting FASTA scores to be the input order of sequences.\n");
    rsc_print_results("Setting FASTA scores to be the input order of sequences.\n");
    for (i=0; i<num_seqs; i++) set_array_item(i, i+1, seq_fscores);
  }

  *fasta_scores = scores_found;
  return(seq_fscores);
} // check_fasta_scores

/*****************************************************************************
* Get the enrichment score for a motif.
*****************************************************************************/
rsc_result_t *rsc_get_motif_score(
  rsc_option_t *options,
  MOTIF_T *motif,		// the motif 
  int id,			// index of motif
  int db_id,			// index of DB
  int num_seqs,			// number of sequences
  SEQ_T **sequences,		// the sequences
  double *scores,		// sequence motif scores for this motif
  bool fasta_scores,		// FASTA scores given?
  ARRAY_T *seq_fscores		// FASTA scores for sequences
) {
  int i;
  double highest_score = 0; //We use this to make sure that a PWM has scored on at least 1 seq.
  rsc_result_t *rsr = NULL;

  // Create the list of ranks.
  rsc_rank_t **rankings = mm_malloc(sizeof(rsc_rank_t*)*num_seqs);
  for (i=0; i<num_seqs; i++) {
    if (scores[i] > highest_score) highest_score = scores[i]; // keep track of the PWM high score.
    rankings[i] = mm_malloc(sizeof(rsc_rank_t));
    rankings[i]->seq_idx = i;
    rankings[i]->pwm_score = scores[i];
    // Set FASTA score to input order if no scores were given or they were all the same.
    rankings[i]->f_score = fasta_scores ? get_array_item(i, seq_fscores) : i+1;
    rankings[i]->f_rank = i+1;		// initialize f-ranks to input sequence order
    rankings[i]->rand = drand_mt();	// random number
  }

  // Get the ranking according to the FASTA score. 
  // Don't sort if no FASTA scores were given.
  // Don't sort if a control set was given.
  if (fasta_scores) {
    qsort(rankings, num_seqs, sizeof(rsc_rank_t*), rsc_compare_ranks_fasta_score);
    for (i=0; i<num_seqs; i++) rankings[i]->f_rank = i+1;
  }

  // Get the ranking according to PWM score. 
  // FIXME: TLB I need to understand if this is the right logic.  Why not always put larger f-ranks first?
  if (POS_FL == options->positive_list && (
      (options->pvalue_method == FISHER_METHOD && (options->control_filename || options->fix_partition > 0))
      || (options->pvalue_method == RANKSUM_METHOD)
    )
  ) {
    // Break ties by putting *larger* f-ranks first so negatives come first.
    qsort (rankings, num_seqs, sizeof(rsc_rank_t*), rsc_compare_ranks_pwm_score_fasta);
  } else {
    // Break ties randomly.
    qsort (rankings, num_seqs, sizeof(rsc_rank_t*), rsc_compare_ranks_pwm_score_random);
  }
  for (i=0; i<num_seqs; i++) rankings[i]->pwm_rank = i+1;

  // Re-sort via FASTA score if necessary.
  // Don't resort by FASTA if FISHER and fixed partition since we are
  // Going to optimize over motif score.
  if (POS_FL == options->positive_list && 
    (options->pvalue_method == FISHER_METHOD && (options->control_filename || options->fix_partition > 0))) {
    // Don't re-sort via FASTA score.
    if (id == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by motif score.\n");
  } else {
    // Re-sort via FASTA score.
    if (id == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by FASTA score.\n");
    qsort(rankings, num_seqs, sizeof(rsc_rank_t*), rsc_compare_ranks_fasta_score);
 }

  // Debugging code.
  if (options->verbose >= HIGHER_VERBOSE) {
    fprintf(stderr, "\n");
    for (i=0; i < num_seqs; i++) {
      fprintf(stderr, "M2: %s - Seq: %s Rankings[%i] -\tpwm: %.8f\tprank: %i\tf: %.8f\tfrank: %i\n", 
	get_motif_st_id(motif), get_seq_name(sequences[rankings[i]->seq_idx]), i,
	rankings[i]->pwm_score, rankings[i]->pwm_rank, rankings[i]->f_score, rankings[i]->f_rank);
    }
  }

  // Describe the type of optimization.
  if (MULTIHG_METHOD != options->pvalue_method && LONG_MULTIHG_METHOD != options->pvalue_method) {
    if (FISHER_METHOD == options->pvalue_method) {
      if (options->fix_partition > 0 || options->control_filename) {
	if (id == 0) DEBUG_MSG(NORMAL_VERBOSE, "Optimizing over sequence motif score threshold.\n");
      } else {
	if (id == 0) DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	  POS_FL == options->positive_list ? "FASTA" : "motif");
      }
    } else {
      if (id == 0 && options->fix_partition <= 0) 
	DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	  POS_FL == options->positive_list ? "FASTA" : "motif");
    }
  }

  // Apply the selected method.
  if (highest_score > 0) {
    number_of_tests = 0;
    if (FISHER_METHOD == options->pvalue_method) {
      rsr = rsc_do_fisher_test(rankings, num_seqs, db_id, motif);
    } else if (RANKSUM_METHOD == options->pvalue_method) {
      rsr = rsc_do_ranksum_test(rankings, num_seqs, scores, db_id, motif);
    } else if (LINREG_METHOD == options->pvalue_method || SPEARMAN_METHOD == options->pvalue_method) {
      bool use_ranks = SPEARMAN_METHOD == options->pvalue_method;
      rsr = rsc_do_linreg_test(rankings, num_seqs, db_id, motif, use_ranks);
    } else if (MULTIHG_METHOD == options->pvalue_method || LONG_MULTIHG_METHOD == options->pvalue_method) {
      rsr = rsc_do_multihg_test(rankings, num_seqs, db_id, motif);
    }
  } else {
    // If no sequence has scored at all, then we give a null result.
    rsr = init_result(
      NULL, 
      db_id,
      motif,
      num_seqs, // pos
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
  for (i=0; i<num_seqs; i++) free(rankings[i]);
  free(rankings);

  return(rsr);
} // rsc_get_motif_score

#ifdef FIXME
// Do significance testing using scores in Global results[][]
void rsc_get_scores(int argc, char *argv[]) {
  int i;
  int j;
  double sorted_scores[get_num_strings(seq_ids)];
  int seq_num;
  rsc_result_t** rsr;
  rsc_result_t* result;
  rsc_rank_t** rankings;

//FIXME 
  int n_motifs = 1;

  seq_num = get_num_strings(seq_ids); //number of sequences
  //allocate space for final one result per motif array.
  rsr = mm_malloc(sizeof(rsc_result_t*)*motifs.num_b4_rc);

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
    if (POS_FL == options.positive_list && 
      (options.pvalue_method == FISHER_METHOD && (options.control_filename || options.fix_partition > 0))) {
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
    if (POS_FL == options.positive_list && 
      (options.pvalue_method == FISHER_METHOD && (options.control_filename || options.fix_partition > 0))) {
      // Don't re-sort via FASTA score.
      if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by motif score.\n");
    } else {
      // Re-sort via FASTA score.
      if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Sorting sequences by FASTA score.\n");
      qsort(rankings, seq_num, sizeof(rsc_rank_t*), rsc_compare_ranks_fasta_score);
   }

    ///Debugging code.
    if (options.verbose >= HIGHER_VERBOSE) {
      fprintf(stderr, "\n");
      for (j=0; j < seq_num; j++) {
        fprintf(stderr, "M2: %s - Seq: %s Rankings[%i] -\tpwm: %.8f\tprank: %i\tf: %.8f\tfrank: %i\n", 
	  get_motif_st_id(motif_at(motifs.motifs,motifs.revcomp?i*2:i)), get_nth_string(rankings[j]->seq_idx, seq_ids), j,
	  rankings[j]->pwm_score, rankings[j]->pwm_rank,
	  rankings[j]->f_score, rankings[j]->f_rank);
      }
    }

    // Describe the type of optimization.
    if (MULTIHG_METHOD != options.pvalue_method && LONG_MULTIHG_METHOD != options.pvalue_method) {
      if (FISHER_METHOD == options.pvalue_method) {
	if (options.fix_partition > 0 || options.control_filename) {
	  if (i == 0) DEBUG_MSG(NORMAL_VERBOSE, "Optimizing over sequence motif score threshold.\n");
	} else {
	  if (i == 0) DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	    POS_FL == options.positive_list ? "FASTA" : "motif");
	}
      } else {
	if (i == 0 && options.fix_partition <= 0) 
	  DEBUG_FMT(NORMAL_VERBOSE, "Performing partition-maximization over %s score thresholds.\n", 
	    POS_FL == options.positive_list ? "FASTA" : "motif");
      }
    }

    // Apply the selected method.
    if (highest_score > 0) {
      number_of_tests = 0;
      if (FISHER_METHOD == options.pvalue_method) {
	rsr[i] = rsc_do_fisher_test(rankings, i);
      } else if (RANKSUM_METHOD == options.pvalue_method) {
	rsr[i] = rsc_do_ranksum_test(rankings, i);
      } else if (LINREG_METHOD == options.pvalue_method || SPEARMAN_METHOD == options.pvalue_method) {
	bool use_ranks = SPEARMAN_METHOD == options.pvalue_method;
	rsr[i] = rsc_do_linreg_test(rankings, i, use_ranks);
      } else if (MULTIHG_METHOD == options.pvalue_method || LONG_MULTIHG_METHOD == options.pvalue_method) {
	rsr[i] = rsc_do_multihg_test(rankings, i);
      }
    } else {
      // If no sequence has scored at all, then we give a null result.
      rsr[i] = init_result(
        NULL, 
        motifs.db_idx[i], 
        motif_at(motifs.motifs, i), 
        num_seqs, // pos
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
    for (j=0; j<num_seqs-1; j++) free(rankings[j]);
    free(rankings);
  }

  // Sort the results.
  qsort(rsr, motifs.num_b4_rc, sizeof(rsc_result_t*), rsc_compare_scores);

  if (LINREG_METHOD != options.pvalue_method && SPEARMAN_METHOD != options.pvalue_method) {
    int thresh = 1;
    if (options.fix_partition <= 0) thresh = num_seqs;
    rsc_print_results("Motif p-values are corrected by #Motifs * "
        "#ThresholdsTested - (%i * %i = %i)\n\n",
        motifs.num_b4_rc, thresh, motifs.num_b4_rc * thresh);  
  } 

  jsonwr_property(options.json_output, "motifs");
  jsonwr_start_array_value(options.json_output);
  for (i = 0; i < motifs.num_b4_rc; ++i) {

    result = rsr[i];
    double log_corrected_pval = rsc_bonferroni_correction(result->log_pright, number_of_tests);
    double log_evalue = log_corrected_pval + log(motifs.num_b4_rc);

    if (RANKSUM_METHOD == options.pvalue_method) {
      log_evalue = rsc_bonferroni_correction(result->log_pright, number_of_tests + motifs.num_b4_rc);
      if (log_evalue <= log(options.evalue_report_threshold)) {
        rsc_print_results("%i. Ranksum p-values of motif %s %s (%s) top %i seqs ",
          i+1, 
          get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif), 
          result->pos);
        rsc_print_results("(left,right,twotailed): ");
        print_log_value(options.text_output, result->log_pleft, 2);
        rsc_print_results(" ");
        print_log_value(options.text_output, result->log_pright, 2);
        rsc_print_results(" ");
        print_log_value(options.text_output, result->log_pboth, 2);
        rsc_print_results(" ");
        rsc_print_results(" U-value: %.4g Corrected p-values: (", result->u);
        print_log_value(options.text_output, rsc_bonferroni_correction(result->log_pleft, number_of_tests), 2);
        rsc_print_results(" ");
        print_log_value(options.text_output, rsc_bonferroni_correction(result->log_pright, number_of_tests), 2); 
        rsc_print_results(" ");
        print_log_value(options.text_output, log_corrected_pval, 2);
        rsc_print_results(")\n");
        record_result(result, log_corrected_pval, n_motifs);
      }
    } else if (FISHER_METHOD == options.pvalue_method || MULTIHG_METHOD == options.pvalue_method
      || LONG_MULTIHG_METHOD == options.pvalue_method) {
      if (log_evalue <= log(options.evalue_report_threshold)) {
        rsc_print_results("%i. %s p-value of motif %s %s (%s) top %i seqs: ",
	  i+1, 
          options.pvalue_method==FISHER_METHOD ? "Fisher's exact test" : 
            options.pvalue_method==MULTIHG_METHOD ? "MultiHG" : "4D-MultiHG",
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
        print_log_value(options.text_output, result->log_pright, 2);
        rsc_print_results(" (Corrected p-value:");
        print_log_value(options.text_output, log_corrected_pval, 2);
        rsc_print_results(")\n");
        record_result(result, log_corrected_pval, n_motifs);
      }
    } else if (LINREG_METHOD == options.pvalue_method) {
      if (log_evalue <= log(options.evalue_report_threshold)) {
	rsc_print_results("%i. LinReg p-value of motif %s %s (%s) top %i seqs: ",
	  i+1,
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
	  print_log_value(options.text_output, log_corrected_pval, 2);
	  rsc_print_results(" (rho: %.3g m: %.3g b: %.3g mse: %.3g)\n",
	  result->rho, result->log_pleft, result->log_pboth, result->u);
	record_result(result, log_corrected_pval, n_motifs);
      }
    } else if (SPEARMAN_METHOD == options.pvalue_method) {
      if (log_evalue <= log(options.evalue_report_threshold)) {
	rsc_print_results("%i. Spearman p-value of motif %s %s (%s) top %i seqs: ",
	  i+1,
	  get_motif_id(result->motif), get_motif_id2(result->motif), get_motif_consensus(result->motif),
	  result->pos);
	  print_log_value(options.text_output, log_corrected_pval, 2);
	  rsc_print_results(" (rho: %.3g)\n", result->rho);
	record_result(result, log_corrected_pval, n_motifs);
       }
    }
  }
  jsonwr_end_array_value(options.json_output);
} // rsc_get_scores
#endif

/*************************************************************************
 * Entry point for AME
 *************************************************************************/
int main(int argc, char *argv[]) {
  int i;
  ARRAY_T *background = NULL;		// the motif background
  ARRAYLST_T *dbs = NULL;		// the motif DBs

  char *version_message = "AME (Analysis of Motif Enrichment): Compiled on " __DATE__ " at " __TIME__ "\n"
      "------------------------------\n"
      "Copyright (c) Robert McLeay <r.mcleay@imb.uq.edu.au> & Timothy Bailey <t.bailey@imb.uq.edu.au>, 2009.\n\n";

  rsc_set_defaults(); 		// Set default cmd line options.
  rsc_getopt(argc, argv); 	// Get command line options.

  // Initialize random number generator.
  srand_mt(0);

  /* Record the execution start and end times */
  if (verbosity >= HIGH_VERBOSE) {
    t0 = time(NULL);
    c0 = clock();
  }

  if (options.control_filename) {
    rsc_print_results("Not in partition maximization mode. "
      "Fixing partition at the number of primary sequences (%d).\n\n", options.fix_partition);
  } else if (options.fix_partition > 0) {
    rsc_print_results("Not in partition maximization mode. "
      "Fixing partition at %i.\n\n", options.fix_partition);
  } else {
    rsc_print_results("In partition maximization mode.\n\n");
  }

  rsc_print_results("Adjusted p-value threshold for reporting results: %g\n", options.evalue_report_threshold);

  // skip this stuff if testing: don't really care if paths change or compiled on a different date
  if (!options.silent) {
    rsc_print_results("%s", version_message);
    rsc_print_results("Command line\n%s\n\n", options.commandline);
  }

  // Set the alphabet "pseudo-option".
  options.alphabet = NULL;
  if (options.alph_file != NULL) {
    options.alphabet = alph_load(options.alph_file, true);
    if (options.alphabet == NULL) exit(EXIT_FAILURE);
  }

  // Read all the alphabets and make sure they are the same.
  DEBUG_FMT(NORMAL_VERBOSE, "Checking alphabets in %d motif files.\n", arraylst_size(options.motif_sources));
  read_motif_alphabets(options.motif_sources, options.alph_file != NULL, &(options.alphabet));

  if (!alph_has_complement(options.alphabet)) {
    if (options.scan_separately)
      rsc_usage("The option --sep cannot be used with an unstranded alphabet.");
    options.scan_both_strands = false;
  }

  // Load the motifs and the background model.
  int max_width;
  dbs = rsc_load_motifs_and_background(
    &options,		// ame options
    true,		// keep motif DB namespaces separate
    &background,	// OUT background model
    &max_width		// OUT maximum motif width
  ); 

  // Load the primary sequences.
  SEQ_T **sequences; 
  char *type = options.control_filename ? "primary " : "";
  int num_seqs = 0, num_skipped = 0;
  DEBUG_FMT(NORMAL_VERBOSE, "Loading %ssequences.\n", options.control_filename ? "primary " : "");
  rsc_read_sequences(max_width, options.alphabet, options.seq_source, type, &num_seqs, &num_skipped, &sequences);

  // Append the control sequences.
  int neg_num_seqs = 0;
  int neg_num_skipped = 0;
  if (options.control_filename) {
    DEBUG_MSG(NORMAL_VERBOSE, "Loading control sequences.\n");
    options.fix_partition = num_seqs;
    rsc_read_sequences(max_width, options.alphabet, options.control_filename, "control", &num_seqs, &neg_num_skipped, &sequences);
    neg_num_seqs = num_seqs - options.fix_partition;
  }

  // Check that fix_partition value is legal.
  if (options.fix_partition > num_seqs) {
    die("'--fix-partition' value cannot be larger than the total number of input sequences.\n");
  }

  // Check if FASTA scores were provided in the sequence headers and init global array seq_fscores.
  bool fasta_scores;
  ARRAY_T *seq_fscores = check_fasta_scores(&options, num_seqs, sequences, &fasta_scores);

  // Prepare factorial tables if necessary.
  if (options.pvalue_method == MULTIHG_METHOD || options.pvalue_method == LONG_MULTIHG_METHOD) {
    fisher_exact_init(num_seqs); // Generate the table of log factorials
    factorial_array = fisher_exact_get_log_factorials();
  }

  // Compute enrichment of each motif.
  int db_i, motif_i;
  MOTIF_DB_T *db = NULL;
  MOTIF_T *motif = NULL, *rc_motif = NULL;
  PSSM_T *pssm = NULL, *rc_pssm = NULL;
  bool use_log_odds = (TOTAL_HITS == options.scoring);
  bool use_rc = alph_has_complement(options.alphabet);
  rsc_result_t **rsr = NULL;	// results per motif
  int total_motifs = 0;		// total number of motifs in all DBs
  int id = 0;			// overall index of motif
  for (db_i = 0, i = 1; db_i < arraylst_size(options.motif_sources); db_i++) {
    db = arraylst_get(db_i, dbs);
    rsr = (rsc_result_t **)mm_realloc(rsr, sizeof(rsc_result_t *) * total_motifs);
    int n_motifs = arraylst_size(db->motifs);	// number of motifs in this DB
    int motif_i = 0;				// index of motif within this DB
    total_motifs += n_motifs;			// total motifs so far all DBs
    for (motif_i = 0; motif_i < n_motifs; motif_i++, id++) {
      motif = (MOTIF_T *) arraylst_get(motif_i, db->motifs);
      // Create the PSSM.
      pssm = rsc_make_pssm(use_log_odds, background, motif);
      // If required, do the same for the reverse complement motif.
      if (use_rc) {
        rc_motif = dup_rc_motif(motif);
        rc_pssm = rsc_make_pssm(use_log_odds, background, rc_motif);
      }
      // Scan with the motif to determine sequence scores.
      double *scores = rsc_scan_sequences(
	num_seqs,	// the number of sequences
	sequences,	// the sequences
	background,	// background model
	motif,		// the motif
	pssm,		// the PSSM
	rc_motif,	// the reverse complement motif (or NULL)
	rc_pssm 	// the reverse complement PSSM (or NULL)
      ); 
      // Get the statistical score for this motif.
      rsr[id] = rsc_get_motif_score(
	&options,
	motif,		// the motif
        id,		// overall index of motif
	db_i,		// index of motif DB
	num_seqs,	// number of sequences
        sequences,	// the sequences
	scores,		// sequence motif scores for this motif
	fasta_scores,	// FASTA scores given?
	seq_fscores	// FASTA scores for sequences
      );
      // FIXME
      print_rsr(rsr[id]);
      // Free memory associated with this motif.
      free_pssm(pssm);
      free_pssm(rc_pssm);
      destroy_motif(rc_motif);
      myfree(scores);
    } // motif
  } // motif DB

  //cleanup_options(&options);

  rsc_terminate(0); //Successfully end.

  return 0; //shuts up a warning.
} // main
