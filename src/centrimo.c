/********************************************************************
 * FILE: centrimo.c
 * AUTHOR: Timothy Bailey, Philip Machanick
 * CREATE DATE: 06/06/2011
 * PROJECT: MEME suite
 * COPYRIGHT: 2011, UQ
 ********************************************************************/

#define DEFINE_GLOBALS
#include <assert.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <libgen.h> // for basename
#include "matrix.h"
#include "alphabet.h"
#include "dir.h"
#include "fasta-io.h"
#include "hash_alph.h"
#include "io.h"
#include "motif-in.h"
#include "projrel.h"
#include "pssm.h"
#include "seq-reader-from-fasta.h"
#include "simple-getopt.h"
#include "string-list.h"
#include "utils.h"
#include "background.h"
#include "seq.h"

#include <sys/resource.h>
#include <unistd.h>

const double DEFAULT_PSEUDOCOUNT = 0.1;
const double DEFAULT_SCORE_THRESH = 5.0;
const double ALPHA = 1.0; // Non-motif specific scale factor.

VERBOSE_T verbosity = NORMAL_VERBOSE;
// output a message provided the verbosity is set appropriately
#define DEBUG_MSG(debug_level, debug_msg) { \
  if (verbosity >= debug_level) { \
    fprintf(stderr, debug_msg); \
  } \
}

#define DEBUG_FMT(debug_level, debug_msg_format, ...) { \
  if (verbosity >= debug_level) { \
    fprintf(stderr, debug_msg_format, __VA_ARGS__); \
  } \
}

// Structure for tracking centrimo command line parameters.
typedef struct options {

  BOOLEAN_T allow_clobber;      // Allow overwritting of files in output directory.
  BOOLEAN_T scan_both_strands;  // Scan forward and reverse strands

  char* bg_filename;            // Name of file file containg background freq.
  char* meme_filename;          // Name of file containg motifs.
  char* output_dirname;         // Name of the output directory
  char* seq_filename;           // Name of file containg sequences.

  double score_thresh;          // Minimum value of site score (bits).

  double pseudocount;           // Pseudocount added to Motif PSFM.

  ALPH_T alphabet;              // Alphabet specified by MEME file.
  RBTREE_T *selected_motifs;    // IDs of requested motifs

  char *text_path; // Path to CENTRIMO plain-text output file

  const char* TEXT_FILENAME;    // Name of plain-text output file.

  FILE * text_file;

  const char* usage; // Usage statment

} CENTRIMO_OPTIONS_T;

// Stores the count of best sites at each position in sequence.
typedef struct scores_sites {
  double count;         // count of best sites at current position
} CENTRIMO_SCORES_SITES_T;

typedef struct stats {
  int positions_allocated;   // the number of positions in the sequences we have allocated space for
  CENTRIMO_SCORES_SITES_T *stats_data;
} CENTRIMO_STATS_T;

// useful for initialising
const CENTRIMO_SCORES_SITES_T ZEROS = {0.0};

/***********************************************************************
  Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(CENTRIMO_OPTIONS_T *options) {
  rbtree_destroy(options->selected_motifs);
  free(options->text_path);
  if (fclose (options->text_file) != 0)
    DEBUG_MSG(QUIET_VERBOSE,"failed to close text output file\n");
}

/***********************************************************************
  Process command line options
 ***********************************************************************/
static void process_command_line(
  int argc,
  char* argv[],
  CENTRIMO_OPTIONS_T *options
) {

  // Define command line options.
  const int num_options = 7;
  cmdoption const centrimo_options[] = {
    {"bgfile", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"score", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"norc", NO_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  // Define the usage message.
  options->usage =
    "USAGE: centrimo [options] <motif file> <sequence file>\n"
    "\n"
    "   Options:\n"
    "     --o <output dir>         output directory; default: 'centrimo_out'\n"
    "     --oc <output dir>        allow overwriting; default: 'centrimo_out'\n"
    "     --bgfile <background>    background frequency model for PWMs;\n"
    "                               default: base frequencies in input sequences\n"
    "     --motif <ID>             only scan with this motif; options may be\n"
    "                               repeated to specify more than one motif;\n"
    "                               default: scan with all motifs\n"
    "     --motif-pseudo <pseudo>  pseudo-count to use creating PWMs;\n"
    "                               default: %.3g\n"
    "     --score <S>              score threshold for PWMs, in bits;\n"
    "                               sequences without a site with score >= <S>\n"
    "                               are ignored; default=%.1g\n"
    "     --verbosity [1|2|3|4]    verbosity of output: 1 (quiet) - 4 (dump);\n"
    "                               default: %d\n"
    "\n";

  int option_index = 0;

  /* Make sure various options are set to NULL or defaults. */
  options->allow_clobber = TRUE;
  options->scan_both_strands = TRUE;

  options->bg_filename = NULL;
  options->meme_filename = NULL;
  options->output_dirname = "centrimo_out";
  options->seq_filename = NULL;

  options->score_thresh = DEFAULT_SCORE_THRESH;

  options->pseudocount = DEFAULT_PSEUDOCOUNT;

  // no need to copy, as string is declared in argv array
  options->selected_motifs = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, NULL);

  verbosity = NORMAL_VERBOSE;

  simple_setopt(argc, argv, num_options, centrimo_options);

  // Parse the command line.
  while (TRUE) {
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    }
    else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    if (strcmp(option_name, "bgfile") == 0){
      options->bg_filename = option_value;
    }
    else if (strcmp(option_name, "motif") == 0){
      rbtree_put(options->selected_motifs, option_value, NULL);
    }
    else if (strcmp(option_name, "motif-pseudo") == 0){
      options->pseudocount = atof(option_value);
    }
    else if (strcmp(option_name, "norc") == 0){
      options->scan_both_strands = FALSE;
    }
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      options->output_dirname = option_value;
      options->allow_clobber = FALSE;
    }
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      options->output_dirname = option_value;
      options->allow_clobber = TRUE;
    }
    else if (strcmp(option_name, "score") == 0){
      options->score_thresh = atof(option_value);
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
  }
  // Must have sequence and motif file names
  if (argc != option_index + 2) {
    fprintf(stderr, options->usage, DEFAULT_PSEUDOCOUNT, DEFAULT_SCORE_THRESH,
        NORMAL_VERBOSE);
    exit(EXIT_FAILURE);
  }

  // Record the input file names
  options->meme_filename = argv[option_index];
  option_index++;
  options->seq_filename = argv[option_index];
  option_index++;

  // open the output files only after the output directory's created
  options->text_file = NULL;

  options->TEXT_FILENAME = "site_counts.txt";

  // Set up path values for needed stylesheets and output files.
  options->text_path = make_path_to_file(options->output_dirname, options->TEXT_FILENAME);

}

/*************************************************************************
 * Calculate the log odds score for a single motif-sized window.
 *************************************************************************/
static inline BOOLEAN_T score_motif_site(
  CENTRIMO_OPTIONS_T *options,
  char *seq,
  PSSM_T *pssm,
  double *pvalue, // OUT
  double *score // OUT
) {
  int asize = alph_size(options->alphabet, ALPH_SIZE);
  ARRAY_T* pv_lookup = pssm->pv;
  MATRIX_T* pssm_matrix = pssm->matrix;
  BOOLEAN_T scorable_site = TRUE;
  double scaled_log_odds = 0.0;

  // For each position in the site
  int motif_position;
  for (motif_position = 0; motif_position < pssm->w; motif_position++) {

    char c = seq[motif_position];
    int aindex = alph_index(options->alphabet, c);

    // Check for gaps and ambiguity codes at this site
    if(aindex == -1 || aindex >= asize) {
        scorable_site = FALSE;
        break;
    }

    scaled_log_odds += get_matrix_cell(motif_position, aindex, pssm_matrix);
  }

  if (scorable_site == TRUE) {

    int w = pssm->w;
    *score = get_unscaled_pssm_score(scaled_log_odds, pssm);

    // Handle scores that are out of range
    if ((int) scaled_log_odds >= get_array_length(pv_lookup)) {
      scaled_log_odds = (float)(get_array_length(pv_lookup) - 1);
      *score = scaled_to_raw(scaled_log_odds, w, pssm->scale, pssm->offset);
    }
    *pvalue = get_array_item((int) scaled_log_odds, pv_lookup);

  }

  return scorable_site;

}

/*************************************************************************
 * Calculate and record the log-odds score and p-value for each 
 * possible motif site in the sequence.
 *
 * Returns 1 if found a site >= options->score_thresh, 0 otherwise.
 *************************************************************************/
static int centrimo_score_sequence(
  CENTRIMO_OPTIONS_T *options,
  SEQ_T* sequence,
  MOTIF_T* motif,
  MOTIF_T* rev_motif,
  ARRAY_T* bg_freqs,
  PSSM_T*  pssm,
  PSSM_T*  rev_pssm,
  CENTRIMO_STATS_T* output_stats
)
{
  assert(motif != NULL);
  assert(bg_freqs != NULL);
  assert(pssm != NULL);
  assert(output_stats != NULL);

  int num_positions = 0;

  // Score and record each possible motif site in the sequence
  char *raw_seq = get_raw_sequence(sequence);
  int L = strlen(raw_seq);
  int w = pssm->w;

  // First time, allocate space for scores.
  if (output_stats->positions_allocated == -1) {
    output_stats->positions_allocated = L;
    mm_resize(output_stats->stats_data, output_stats->positions_allocated, 
        CENTRIMO_SCORES_SITES_T);
    int i;
    for (i = 0; i < output_stats->positions_allocated; i++) {
      output_stats->stats_data[i] = ZEROS;
    }
  } else if (output_stats->positions_allocated != L) {
   die("Sequence lengths not all the same (%d != %d)!\n", L, 
       output_stats->positions_allocated);
  }

  // This stuff is for computing the max-scoring site.
  double best_score = -BIG; // best LLR so far
  int n_best_scores = 0;
  double *best_scores = NULL; // best scores
  int *best_starts = NULL; // start of site
  int *best_strands = NULL; // strand of best score
  // Allocate space for score and strand information
  mm_resize(best_scores, L, double);
  mm_resize(best_starts, L, int);
  mm_resize(best_strands, L, int);

  // Read and score each position in the sequence.
  int j;
  for (j = 0; j < L - w + 1; j++) {

    double pvalue = 0.0;
    double score = 0.0;
    double *prior = NULL;
    int site_strand = 0;

    // Track number of positions in sequence
    ++num_positions;

    char *raw_seq_seg = &raw_seq[j];
    BOOLEAN_T valid_score = FALSE;
    double score_max = -BIG;

    // Score and record forward strand
    BOOLEAN_T scoreable_site = score_motif_site(options, raw_seq_seg, pssm, 
        &pvalue, &score);
    if (scoreable_site == TRUE) {
      valid_score = TRUE;
      score_max = score;
      site_strand = 0; // forward strand
    }

    // Score and record reverse strand if appropriate.
    if (rev_pssm != NULL) {
      scoreable_site = score_motif_site(options, raw_seq_seg, rev_pssm, &pvalue,
          &score);
      if (scoreable_site == TRUE) {
        if (! valid_score || score > score_max) {
          valid_score = TRUE;
          score_max = score;
          site_strand = 1; // reverse strand
        }
      }
    }

    if (valid_score) {
      // Save the best score so far (including ties)
      if (score_max >= best_score) {
        best_score = score_max;
        best_scores[n_best_scores] = score_max;
        best_starts[n_best_scores] = j;
        best_strands[n_best_scores++] = site_strand;
      }
    }
  } // for position j in sequence 

  // Record the position of best site, averaging ties
  // and using position in RC of sequence if site on reverse strand.
  if (best_score >= options->score_thresh && best_scores != NULL) {
    int *ties = NULL;
    mm_resize(ties, n_best_scores, int);
    int n_ties = 0;
    // get all the ties
    int i;
    for (i=0; i<n_best_scores; i++) {
      if (best_scores[i] == best_score) ties[n_ties++] = i;
    }
    // add 1/n_ties to each tied position's count, 
    // averaging rather than random choice 
    double count = 1.0/n_ties;
    for (i = 0; i < n_ties; i++) {
      int pick = ties[i];
      int pos = best_starts[pick];
      if (best_strands[pick] == 1) { // reverse strand
        pos = L - pos; // position on RC of sequence
      }
      output_stats->stats_data[pos].count += count;
    }
    myfree(ties);
  }
  myfree(best_scores);
  myfree(best_starts);
  myfree(best_strands);

  // Count reminaing positions in the sequence.
  num_positions += w - 1;
  if (num_positions != L) 
    die("counted positions %d != %d seq length\n", num_positions, L);

  return(best_score >= options->score_thresh ? 1 : 0);
}

/*************************************************************************
 * Read all the sequences into an array of SEQ_T
 *************************************************************************/
static void read_sequences(ALPH_T alph, char *seq_file_name, 
    SEQ_T ***sequences, int *seq_num) {
  const int max_sequence = 32768; // unlikely to be this big
  FILE * seq_fh = fopen(seq_file_name, "r");
  if (!seq_fh) die("failed to open sequence file `%s'", seq_file_name);
  read_many_fastas(alph, seq_fh, max_sequence, seq_num, sequences);
  if (fclose(seq_fh) != 0) die("failed to close sequence file");
}

/*************************************************************************
 * Make a PSSM for centrimo
 *************************************************************************/
static PSSM_T* make_pssm(ARRAY_T* bg_freqs, MOTIF_T *motif) {
  PSSM_T *pssm;

  // Build PSSM for motif and tables for p-value calculation.
  // FIXME: the non-averaged freqs should be used for p-values
  pssm = build_motif_pssm(
      motif, 
      bg_freqs, 
      bg_freqs, 
      NULL, // prior distribution 
      ALPHA, //non-motif specific scale factor
      PSSM_RANGE, 
      0,    // no GC bins
      FALSE // make log-likelihood pssm
      );
  return pssm;
}

static void report_motif_site_counts(FILE *fh, MOTIF_T *motif, 
    CENTRIMO_STATS_T *stats) {
  int i, w, L;
  double count;
  char *alt;
  fprintf(fh, "MOTIF\t%s", get_motif_id(motif));
  alt = get_motif_id2(motif);
  if (alt[0]) fprintf(fh, "\t%s", alt);
  fprintf(fh, "\n");
  L = stats->positions_allocated;
  w = get_motif_length(motif);
  for (i = w; i < L-w; i++) {
    count = stats->stats_data[i].count;
    fprintf(fh, "%d\t%g\n", i+1, count);
  }
}

/*************************************************************************
 * Entry point for centrimo
 *************************************************************************/
int main(int argc, char *argv[]) {
  CENTRIMO_OPTIONS_T options;
  CENTRIMO_STATS_T output_stats = {-1, NULL};
  SEQ_T** sequences = NULL;
  int seqN; // number of sequences
  ARRAY_T* bg_freqs;
  ARRAYLST_T *motifs;
  MREAD_T *mread;
  ALPH_T alph;
  int i;

  // use DNA alphabet
  alph = DNA_ALPH;
  options.alphabet = alph;

  // COMMAND LINE PROCESSING
  process_command_line(argc, argv, &options);

  // load the sequences
  read_sequences(alph, options.seq_filename, &sequences, &seqN);

  // set up motif reader
  mread = mread_create(options.meme_filename, OPEN_MFILE);
  mread_set_pseudocount(mread, options.pseudocount);

  // determine background to use
  if (options.bg_filename) { // use the specified source
    mread_set_bg_source(mread, options.bg_filename);
  } else { // calculate the background from the sequences
    ARRAY_T* calculated_bg = calc_bg_from_file(alph, options.seq_filename, FALSE);
    mread_set_background(mread, calculated_bg);
    free_array(calculated_bg);
  }

  // load the motifs
  motifs = mread_load(mread, NULL);
  // get the background
  bg_freqs = mread_get_background(mread);

  // check the alphabet
  if (mread_get_alphabet(mread) != alph) {
    die("Expected %s alphabet motifs\n", alph_name(alph));
  }

  // clean up motif reader
  mread_destroy(mread);

  if (options.scan_both_strands == TRUE) {
    // Set up hash tables for computing reverse complement
    setup_hash_alph(DNAB);
    setalph(0);
    // Correct background by averaging on freq. for both strands.
    average_freq_with_complement(alph, bg_freqs);
    normalize_subarray(0, alph_size(alph, ALPH_SIZE), 0.0, bg_freqs);
    calc_ambigs(alph, FALSE, bg_freqs);
  }

  // Create output directory
  if (create_output_directory(options.output_dirname, options.allow_clobber, 
        (verbosity >= NORMAL_VERBOSE))) {
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }
  // open output file
  options.text_file = fopen(options.text_path, "w");

  /**************************************************************
   * Tally the positions of the best sites for each of the 
   * selected motifs.
   **************************************************************/
  int motif_index = 0;
  int num_motifs = arraylst_size(motifs);
  MOTIF_T *motif = NULL, *rev_motif = NULL;
  PSSM_T *pos_pssm = NULL, *rev_pssm = NULL;
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    motif = (MOTIF_T *) arraylst_get(motif_index, motifs);

    if (!rbtree_size(options.selected_motifs) || 
        rbtree_find(options.selected_motifs, get_motif_id(motif))) {
      DEBUG_FMT(NORMAL_VERBOSE, "Using motif %s of width %d.\n",  
          get_motif_id(motif), get_motif_length(motif));
      // create the pssm 
      pos_pssm = make_pssm(bg_freqs, motif);
      // If required, do the same for the reverse complement motif.
      if (options.scan_both_strands) {
        rev_motif = dup_rc_motif(motif);
        rev_pssm = make_pssm(bg_freqs, rev_motif);
      }

      int seqs_with_site = 0;
      // scan the sequences
      for (i = 0; i < seqN; i++) {
        seqs_with_site += centrimo_score_sequence(
            &options, sequences[i], motif, rev_motif, bg_freqs, pos_pssm,
            rev_pssm, &output_stats);
      }
      DEBUG_FMT(NORMAL_VERBOSE, "number of sequences with site: %d\n", 
          seqs_with_site);
      // output site counts
      report_motif_site_counts(options.text_file, motif, &output_stats);
      // now zero out the data structures
      for (i=0; i<output_stats.positions_allocated; i++)
        output_stats.stats_data[i] = ZEROS;
      // Free memory associated with this motif.
      free_pssm(pos_pssm);
      free_pssm(rev_pssm);
      destroy_motif(rev_motif);
    }
    else {
      DEBUG_FMT(NORMAL_VERBOSE, "Skipping motif %s.\n", get_motif_id(motif));
    }

  } // All motifs parsed

  // Clean up.
  for (i = 0; i < seqN; ++i) {
    free_seq(sequences[i]); 
  }
  free(sequences);
  free_motifs(motifs);
  free_array(bg_freqs);
  free(output_stats.stats_data);
  cleanup_options(&options);

  return 0;

}
