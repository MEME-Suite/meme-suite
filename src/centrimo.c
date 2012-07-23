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
#include <stddef.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <libgen.h> // for basename
#include "matrix.h"
#include "alphabet.h"
#include "binomial.h"
#include "config.h"
#include "dir.h"
#include "fasta-io.h"
#include "hash_alph.h"
#include "html-monolith.h"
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
#include "fisher_exact.h"

#include <sys/resource.h>
#include <unistd.h>

const double DEFAULT_PSEUDOCOUNT = 0.1;
const double DEFAULT_SCORE_THRESH = 5.0;
const double DEFAULT_EVALUE_THRESH = 10.0;
const int DEFAULT_MAX_WINDOW = -1;
const double ALPHA = 1.0; // Non-motif specific scale factor.
const char* TEMPLATE_FILENAME = "centrimo_template.html";
const char* SITES_FILENAME = "site_counts.txt"; // Name of plain-text sites
const char* TEXT_FILENAME = "centrimo.txt"; // Name of plain-text centrimo output
const char* HTML_FILENAME = "centrimo.html"; // Name of HTML centrimo output
const char* CENTRIMO_USAGE = "USAGE: centrimo [options] <sequence file> <motif file>+\n"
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
    "                               are ignored;\n"
    "                               default: %.1g\n"
    "     --optimize_score         search for optimized score above the threshold\n"
    "                               given by '--score' argument. Slow computation\n"
    "                               due to multiple tests;\n"
    "                               default: false\n"
    "     --ethresh <thresh>       evalue threshold for including in results;\n"
    "                               default: %g\n"
    "     --maxbin <width>         maximum width of the central region (bin) to\n"
    "                               consider; default: use the sequence length\n"
    "     --norc                   do not scan with the reverse complement motif\n"
    "     --flip                   scan both given and RC of input sequences;\n"
    "                               default: scan given strand with motif and its RC\n"
    "     --desc <description>     include the description in the output;\n"
    "                               default: no description\n"
    "     --dfile <desc file>      use the file content as the description;\n"
    "                               default: no description\n"
    "     --local                  compute the enrichment of all bins;\n"
    "                               default: false\n"
    "     --noseq                  do not store sequences in HTML output;\n"
    "                               default: false\n"
    "     --neg <fasta file>       plot a negative set of sequences against the default set\n"
    "     --disc                   use the Fisher exact test instead of the Binomial function\n"
    "                               to compare the control and the treatment (--neg FILE);\n"
    "                               default: false\n"
    "     --verbosity [1|2|3|4]    verbosity of output: 1 (quiet) - 4 (dump);\n"
    "                               default: %d\n"
    "\n";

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
  ALPH_T alphabet; // Alphabet (DNA only for the moment)

  BOOLEAN_T allow_clobber; // Allow overwritting of files in output directory.
  BOOLEAN_T scan_both_strands; // Scan forward and reverse strands.
  BOOLEAN_T flip; // score given and RC strand with given motif
  BOOLEAN_T local; // Compute the enrichment of all bins
  BOOLEAN_T noseq; // Do not store sequences in HTML output
  BOOLEAN_T neg_sequences; // Use a set of negative sequences
  BOOLEAN_T disc; // Use Fisher Exact Test
  BOOLEAN_T optimize_score;
  RBTREE_T *selected_motifs; // IDs of requested motifs.

  char* description; // description of job
  char* desc_file; // file containing description
  char* bg_source; // Name of file file containg background freq.
  char* output_dirname; // Name of the output directory
  char* seq_source; // Name of file containg sequences.
  char* negseq_source; // Name of file containg sequences.

  ARRAYLST_T* motif_sources; // Names of files containing motifs.

  double score_thresh; // Minimum value of site score (bits).
  double pseudocount; // Pseudocount added to motif PSPM.
  double evalue_thresh; // Don't report results with worse evalue

  int max_window; // Maximum considered central window size
} CENTRIMO_OPTIONS_T;

typedef struct motif_db {
  int id;
  char* source;
  ARRAYLST_T* motifs;
} MOTIF_DB_T;

typedef struct site {
  int start;
  char strand;
} SEQ_SITE_T;

typedef struct sites {
  double best;
  int allocated;
  int used;
  SEQ_SITE_T *sites;
} SEQ_SITES_T;

typedef struct counts {
  long total_sites;
  int allocated;
  double *sites; // there are ((2 * seqlen) - 1) sites
} SITE_COUNTS_T;

// Tuple of integers for overlap calculation
typedef struct tuple_overlap {
  int n1;
  int n2;
} TUPLE_OVERLAP_T;

typedef struct stats {
  MOTIF_DB_T* db; // motif database
  MOTIF_T* motif;
  long total_sites;
  double max_prob;
  int all_window; // window that contains all bins
  double central_sites; // bin sites
  int central_window; /// bin width
  double central_prob;
  double log_pvalue;
  double log_adj_pvalue;
  int bin_location;
  int n_windows_tested; // number of tested windows for a single stat
  ARRAYLST_T* IDSequences_motifs_in_bin; // array of sequence IDs matching motif in the best bin
  double negative_central_sites; // negative bin sites
  double negative_binomial;
  double MCC_result;
  double score;
} MOTIF_STATS_T;

typedef struct struc_score {
  double score;
  int sequence_number;
  ARRAYLST_T* positions;
} SCORE_T;

#define SCORE_BLOCK 20

/*************************************************************************
 * Routines to destroy data
 *************************************************************************/
static void destroy_Int(void *Int) {
  int* int_cast = (int*) Int;
  free(int_cast);
}
static void destroy_score(void *score) {
  SCORE_T *score_cast = (SCORE_T*) score;
  arraylst_destroy(destroy_Int, score_cast->positions);
  free(score_cast);
}
static void destroy_stats(void *stats) {
  MOTIF_STATS_T *stats_cast = (MOTIF_STATS_T*) stats;
  free(stats_cast);
}
static void destroy_ID(void *Char) {
  char *char_cats = (char*) Char;
  free(char_cats);
}

/*************************************************************************
 * Compare two motif_stats in an arraylst
 *	1) on log_adj_pvalue (< numerical)
 *	2) then on log_pvalue (< numerical)
 *	3) then on motif name (< alphabetical)
 * Takes pointers to pointers to MOTIF_STATS_T.
 *************************************************************************/
static int motif_stats_compare_pval(const void *s1, const void *s2) {
  MOTIF_STATS_T *m_stats1, *m_stats2;
  double diff1;
  int diff2;
  int diff3;
  m_stats1 = *((MOTIF_STATS_T**) s1);
  m_stats2 = *((MOTIF_STATS_T**) s2);
  diff1 = m_stats1->log_adj_pvalue - m_stats2->log_adj_pvalue;
  if (diff1 != 0)
    return (diff1 < 0 ? -1 : 1);
  diff2 = m_stats1->log_pvalue - m_stats2->log_pvalue;
  if (diff2 != 0)
    return (diff2 < 0 ? -1 : 1);
  return m_stats1->db->id - m_stats2->db->id;
  diff3 = strcmp(get_motif_id(m_stats1->motif), get_motif_id(m_stats2->motif));
  return diff3;
}

/*************************************************************************
 * Routines for item comparison
 *************************************************************************/
static int compare_score(const void * a, const void * b) {
  const SCORE_T *a_score, *b_score;
  a_score = *((SCORE_T**) a);
  b_score = *((SCORE_T**) b);
  if (a_score->score < b_score->score) {
    return 1;
  }
  else if (b_score->score < a_score->score) {
    return -1;
  }
  return 0;
}

static int compare_numbers(const void * a, const void * b) {
  double *int_a;
  double *int_b;
  int_a = *((double**) a);
  int_b = *((double**) b);
  return (*int_a > *int_b) ? -1 : 1;
}

/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(CENTRIMO_OPTIONS_T *options) {
  rbtree_destroy(options->selected_motifs);
  arraylst_destroy(NULL, options->motif_sources);
}

/***********************************************************************
 Process command line options
 ***********************************************************************/
static void process_command_line(int argc, char* argv[], CENTRIMO_OPTIONS_T *options) {

  // Define command line options.
  const int num_options = 18;
  cmdoption const centrimo_options[] = { { "bgfile", REQUIRED_VALUE }, { "o", REQUIRED_VALUE }, { "oc", REQUIRED_VALUE }, { "score", REQUIRED_VALUE }, { "motif", REQUIRED_VALUE }, { "motif-pseudo", REQUIRED_VALUE }, { "ethresh", REQUIRED_VALUE }, { "maxbin", REQUIRED_VALUE }, { "norc", NO_VALUE }, { "flip", NO_VALUE }, { "desc", REQUIRED_VALUE }, { "dfile", REQUIRED_VALUE }, { "local", NO_VALUE }, { "noseq", NO_VALUE }, { "neg", REQUIRED_VALUE }, { "disc", NO_VALUE }, { "verbosity", REQUIRED_VALUE }, { "optimize_score", NO_VALUE } };

  int option_index = 0;

  /* Make sure various options are set to NULL or defaults. */
  options->alphabet = DNA_ALPH;
  options->allow_clobber = TRUE;
  options->scan_both_strands = TRUE;
  options->flip = FALSE;
  options->local = FALSE;
  options->noseq = FALSE;
  options->neg_sequences = FALSE;
  options->disc = FALSE;
  options->optimize_score = FALSE;
  options->description = NULL;
  options->desc_file = NULL;
  options->bg_source = NULL;
  options->output_dirname = "centrimo_out";
  options->seq_source = NULL;
  options->motif_sources = arraylst_create();
  options->score_thresh = DEFAULT_SCORE_THRESH;
  options->pseudocount = DEFAULT_PSEUDOCOUNT;
  options->evalue_thresh = DEFAULT_EVALUE_THRESH;
  options->max_window = DEFAULT_MAX_WINDOW;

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
      fprintf(stderr, "Error processing command line options (%s)\n", message);
      fprintf(stderr, CENTRIMO_USAGE, DEFAULT_PSEUDOCOUNT, DEFAULT_SCORE_THRESH, DEFAULT_EVALUE_THRESH, NORMAL_VERBOSE);
      exit(EXIT_FAILURE);
    }
    if (strcmp(option_name, "bgfile") == 0) {
      options->bg_source = option_value;
    }
    else if (strcmp(option_name, "ethresh") == 0) {
      options->evalue_thresh = atof(option_value);
    }
    else if (strcmp(option_name, "maxbin") == 0) {
      // max_window is one less than the number of places a motif can align
      // within the central window
      options->max_window = atoi(option_value) - 1;
    }
    else if (strcmp(option_name, "motif") == 0) {
      rbtree_put(options->selected_motifs, option_value, NULL);
    }
    else if (strcmp(option_name, "motif-pseudo") == 0) {
      options->pseudocount = atof(option_value);
    }
    else if (strcmp(option_name, "norc") == 0) {
      options->scan_both_strands = FALSE;
    }
    else if (strcmp(option_name, "flip") == 0) {
      options->flip = TRUE;
    }
    else if (strcmp(option_name, "o") == 0) {
      // Set output directory with no clobber
      options->output_dirname = option_value;
      options->allow_clobber = FALSE;
    }
    else if (strcmp(option_name, "oc") == 0) {
      // Set output directory with clobber
      options->output_dirname = option_value;
      options->allow_clobber = TRUE;
    }
    else if (strcmp(option_name, "score") == 0) {
      options->score_thresh = atof(option_value);
    }
    else if (strcmp(option_name, "optimize_score") == 0) {
      options->optimize_score = TRUE;
    }
    else if (strcmp(option_name, "desc") == 0) {
      options->description = option_value;
    }
    else if (strcmp(option_name, "dfile") == 0) {
      options->desc_file = option_value;
    }
    else if (strcmp(option_name, "local") == 0) {
      options->local = TRUE;
    }
    else if (strcmp(option_name, "noseq") == 0) {
      options->noseq = TRUE;
    }
    else if (strcmp(option_name, "neg") == 0) {
      options->negseq_source = option_value;
      options->neg_sequences = TRUE;
    }
    else if (strcmp(option_name, "disc") == 0) {
      options->disc = TRUE;
    }
    else if (strcmp(option_name, "verbosity") == 0) {
      verbosity = atoi(option_value);
    }
  }
  // Must have sequence and motif file names
  if (argc < option_index + 2) {
    fprintf(stderr, "Sequences and motifs are both required\n");
    fprintf(stderr, CENTRIMO_USAGE, DEFAULT_PSEUDOCOUNT, DEFAULT_SCORE_THRESH, DEFAULT_EVALUE_THRESH, NORMAL_VERBOSE);
    exit(EXIT_FAILURE);
  }

  // Record the input file names
  options->seq_source = argv[option_index++];
  for (; option_index < argc; option_index++)
    arraylst_add(argv[option_index], options->motif_sources);

  // Set up path values for needed stylesheets and output files.
}

/*************************************************************************
 * Calculate the log odds score for a single motif-sized window.
 *************************************************************************/
static inline BOOLEAN_T score_motif_site(ALPH_T alph, char *seq, PSSM_T *pssm, double *score // OUT
    ) {
  int asize = alph_size(alph, ALPH_SIZE);
  MATRIX_T* pssm_matrix = pssm->matrix;
  double scaled_log_odds = 0.0;

  // For each position in the site
  int motif_position;
  for (motif_position = 0; motif_position < pssm->w; motif_position++) {
    char c = seq[motif_position];
    if (c >= 'a' && c <= 'z')
      c = toupper(c);
    int aindex = (c < 'A' || c > 'Z') ? -1 : ALPH_INDEX[alph][(int) (c - 'A')];
    // Check for gaps and ambiguity codes at this site
    if (aindex == -1 || aindex >= asize)
      return FALSE;
    scaled_log_odds += get_matrix_cell(motif_position, aindex, pssm_matrix);
  }

  //*score = get_unscaled_pssm_score(scaled_log_odds, pssm);
  *score = scaled_to_raw(scaled_log_odds, get_pssm_w(pssm), get_pssm_scale(pssm),get_pssm_offset(pssm));

  // Handle scores that are out of range
  if ((int) scaled_log_odds >= get_array_length(pssm->pv)) {
    scaled_log_odds = (float) (get_array_length(pssm->pv) - 1);
    *score = scaled_to_raw(scaled_log_odds, pssm->w, pssm->scale, pssm->offset);
  }
  return TRUE;
}

/*************************************************************************
 * Keep track of any sites which have the best score seen
 *************************************************************************/
static void track_site(SEQ_SITES_T* seq_sites, double score, int start, char strand) {
  SEQ_SITE_T *site;
  // don't bother recording worse scores
  if (score < seq_sites->best)
    return;
  // better scores clear the list
  if (score > seq_sites->best) {
    seq_sites->used = 0;
    seq_sites->best = score;
  }
  // allocate memory on demand
  if (seq_sites->allocated <= seq_sites->used) {
    seq_sites->allocated += SCORE_BLOCK;
    mm_resize(seq_sites->sites, seq_sites->allocated, SEQ_SITE_T);
  }
  // store the site
  site = seq_sites->sites + (seq_sites->used++);
  site->start = start;
  site->strand = strand;
}

/*************************************************************************
 * Calculate the log-odds score for each possible motif site in the
 * sequence and record the sites of the best. Apply a count to each
 * best site and increment the total site count.
 *************************************************************************/
static void score_sequence(CENTRIMO_OPTIONS_T *options, SEQ_T* sequence, PSSM_T* pssm, PSSM_T* rev_pssm, SEQ_SITES_T* seq_sites, int seq_number, ARRAYLST_T* scores) {
  char *raw_seq, *seg;
  int i, L, w, pos;
  double score;
  double count;
  SEQ_SITE_T *site;
  // check we got passed stuff
  assert(options != NULL);
  assert(sequence != NULL);
  assert(pssm != NULL);
  assert(seq_sites != NULL);
  // make Mac OS compiler happy.
  score = -BIG;
  // Score and record each possible motif site in the sequence
  raw_seq = get_raw_sequence(sequence);
  L = get_seq_length(sequence);
  w = pssm->w;
  // Reset the sequence stats structure
  seq_sites->best = -BIG;
  seq_sites->used = 0;
  // Read and score each position in the sequence.
  for (i = 0; i < L - w + 1; i++) {
    seg = raw_seq + i;
    // Score and record forward strand
    if (score_motif_site(options->alphabet, seg, pssm, &score))
      track_site(seq_sites, score, i, '+');
    // Score and record reverse strand if appropriate.
    if (rev_pssm && score_motif_site(options->alphabet, seg, rev_pssm, &score))
      track_site(seq_sites, score, i, '-');
  }
  // Record the position of best site, averaging ties
  // and using position in RC of sequence if site on reverse strand
  // unless flip is false.
  if (seq_sites->used && seq_sites->best >= options->score_thresh) {
    SCORE_T* new_score = mm_malloc(sizeof(SCORE_T));
    new_score->sequence_number = seq_number;
    new_score->score = seq_sites->best;
    new_score->positions = arraylst_create();
    // add 1/n_ties to each tied position's count,
    // averaging rather than random choice
    count = (double) 1.0 / (double) seq_sites->used;
    for (i = 0; i < seq_sites->used; i++) {
      site = seq_sites->sites + i;
      if (!options->flip || site->strand == '+') {
        //pos = 2 * (site->start + w/2 - 1/2); // a motif of width 1 can have sites at the first index
        pos = 2 * site->start + w - 1; // a motif of width 1 can have sites at the first index
      }
      else {
        //pos = 2 * (L - (site->start + w/2) - 1; // a motif of width 1 can have sites at the first index
        pos = 2 * (L - site->start) - w - 1;
      }
      //record the count
      int *pos_copy;
      pos_copy = mm_malloc(sizeof(int));
      *pos_copy = pos;
      arraylst_add(pos_copy, new_score->positions);
    }
    arraylst_add(new_score, scores);
  }
}

/*************************************************************************
 * Compute the enrichment of a central window
 *************************************************************************/
static double window_enrichment(int window, double window_sites, long total_sites, int bins, int max_bins) {
  // p-value vars
  double log_p_value;
  // calculate the log p-value
  if (window_sites == 0 || bins == max_bins) {
    log_p_value = 0; // pvalue of 1
  }
  else {
    double n_trials, n_successes, p_success;
    n_trials = (double) total_sites;
    n_successes = window_sites;
    p_success = (double) bins / (double) max_bins;
    log_p_value = log_betai(n_successes, n_trials - n_successes + 1.0, p_success);
    DEBUG_FMT(DUMP_VERBOSE, "window: %4d p_success: %20.15e "
    "successes: %10.4f trials: %5.0f log_p-value: %10.5e\n", window, p_success, n_successes, n_trials, log_p_value);
  }
  return log_p_value;
}

/*************************************************************************
 * MCC
 *
 * Compute the Matthews Coefficient Correlation
 *************************************************************************/
static double MCC(double bin_sites, double total_sites, double neg_bin_sites, double neg_total_sites) {
  double TP = bin_sites;
  double FP = neg_bin_sites;
  double FN = total_sites - bin_sites;
  double TN = neg_total_sites - neg_bin_sites;
  double tmp = (TP + FP) * (TP + FN) * (TN + FP) * (TN + FN);
  return (tmp == 0) ? 0 : (TP * TN - FP * FN) / sqrt(tmp);
}

/*************************************************************************
 * Create and return an empty counts struct
 *************************************************************************/
static inline SITE_COUNTS_T create_empty_count(int seqlen) {
  int i;
  SITE_COUNTS_T counts;
  counts.allocated = ((2 * seqlen) - 1);
  counts.sites = mm_malloc(sizeof(double) * counts.allocated);
  // reset the counts
  for (i = 0; i < counts.allocated; i++)
    counts.sites[i] = 0;
  counts.total_sites = 0;
  return counts;
}

/*************************************************************************
 * Create and return an empty stat struct
 *************************************************************************/
static inline MOTIF_STATS_T* create_empty_stat(MOTIF_DB_T* db, MOTIF_T* motif, SITE_COUNTS_T* counts, double max_sites, int max_bins, int is_centered, int sequence_length, int position, double score) {
  MOTIF_STATS_T* stats;
  stats = mm_malloc(sizeof(MOTIF_STATS_T));
  stats->db = db;
  stats->motif = motif;
  stats->total_sites = counts->total_sites;
  stats->max_prob = 0;
  stats->central_sites = 0;
  stats->central_prob = 0.0;
  stats->central_window = 0;
  stats->log_adj_pvalue = 0;
  stats->n_windows_tested = 0;
  stats->max_prob = (counts->total_sites == 0 ? 0 : max_sites / (double) counts->total_sites);
  stats->all_window = max_bins - is_centered;
  stats->bin_location = (position / 2) - sequence_length / 2;
  stats->log_pvalue = BIG;
  stats->negative_central_sites = 0;
  stats->negative_binomial = 0;
  stats->MCC_result = 0;
  stats->score = score;
  return stats;
}

/*************************************************************************
 * compute_stats
 *
 * Computes the enrichment of a single motif in each window
 * centered at a given position.
 * If fisher==TRUE, does discriminative enrichment between the
 * positive and negative sequences.  Otherwise, does local
 * enrichment (window vs rest of sequence).
 *************************************************************************/
static ARRAYLST_T* compute_stats(int max_window, // maximum window width to try
    int sequence_length, // length of all input sequences
    MOTIF_DB_T* db, // Motif database
    MOTIF_T* motif, // Motif
    SITE_COUNTS_T* counts, // Site values for all sequences using the specific motif
    int position, // position of the center of the window
    BOOLEAN_T fisher, // Do discriminative enrichment if TRUE
    SITE_COUNTS_T* negative_counts, // Site values for all NEGATIVE sequences using the specific motif
    double score) {
  double window_counts, negative_window_counts, max_sites, log_p_value;
  int i, big_window, bins, window;
  int n_windows_tested = 0;
  ARRAYLST_T* array_stats = arraylst_create();
  MOTIF_STATS_T* stats;
  // get the number of bins that the motif could possibly have landed in
  int max_bins = sequence_length - get_motif_length(motif) + 1;
  // determine if this motif can have sites in a completely central bin
  int is_centered = (max_bins % 2);
  // the index of the bin in the center
  int middle = position - 1;
  // find the largest site count
  max_sites = 0;
  for (i = 0; i < counts->allocated; i++) {
    if (max_sites < counts->sites[i])
      max_sites = counts->sites[i];
  }
  // calculate the biggest window which might have a p-value
  big_window = max_bins - is_centered - 2;
  // check that max window is ok
  if (max_window == -1 || max_window > big_window)
    max_window = big_window;
  if (max_window < 0) {
    fprintf(stderr, "Return an empty stats because max window < 0!\n");
    stats = (MOTIF_STATS_T*) create_empty_stat(db, motif, counts, max_sites, max_bins, is_centered, sequence_length, position, score);
    arraylst_add(stats, array_stats);
    return array_stats; // no windows to test!
  }

  //ensure it is replaced by the loop
  window_counts = 0;
  negative_window_counts = 0;
  bins = 0;
  if (is_centered) { // test the central window
    bins++;
    stats = (MOTIF_STATS_T*) create_empty_stat(db, motif, counts, max_sites, max_bins, is_centered, sequence_length, position, score);
    n_windows_tested++;
    window_counts = counts->sites[middle];
    if (fisher) { // compute the Fisher Exact Test
      negative_window_counts = negative_counts->sites[middle];
      stats->MCC_result = MCC(floor(window_counts + 0.5), floor(counts->total_sites + 0.5), floor(negative_window_counts + 0.5), floor(negative_counts->total_sites + 0.5));
      stats->log_pvalue = getLogFETPvalue(floor(window_counts + 0.5), // positive successes
      floor(counts->total_sites + 0.5), // positives
      floor(negative_window_counts + 0.5), // negative successes
      floor(negative_counts->total_sites + 0.5), // negatives
      1 // allows short-circuit computation
          );
      stats->negative_central_sites = negative_window_counts;
      stats->negative_binomial = window_enrichment(0, negative_window_counts, negative_counts->total_sites, bins, max_bins);
    }
    else
      // compute the Binomial test
      stats->log_pvalue = window_enrichment(0, window_counts, counts->total_sites, bins, max_bins);

    stats->central_sites = window_counts;
    stats->central_prob = (double) bins / (double) max_bins;
    arraylst_add(stats, array_stats);
  }
  // find the best window by trying all possible windows
  for (bins += 2, window = bins - 1; window <= max_window; bins += 2, window += 2) {
    stats = (MOTIF_STATS_T*) create_empty_stat(db, motif, counts, max_sites, max_bins, is_centered, sequence_length, position, score);
    n_windows_tested++;
    window_counts += counts->sites[middle - window];
    window_counts += counts->sites[middle + window];
    if (fisher) { // compute the Fisher Exact Test
      negative_window_counts += negative_counts->sites[middle - window];
      negative_window_counts += negative_counts->sites[middle + window];
      stats->MCC_result = MCC(floor(window_counts + 0.5), floor(counts->total_sites + 0.5), floor(negative_window_counts + 0.5), floor(negative_counts->total_sites + 0.5));
      stats->log_pvalue = getLogFETPvalue(floor(window_counts + 0.5), // positive successes
      floor(counts->total_sites + 0.5), // positives
      floor(negative_window_counts + 0.5), // negative successes
      floor(negative_counts->total_sites + 0.5), // negatives
      1 // allows short-circuit computation
          );
      stats->negative_central_sites = negative_window_counts;
      stats->negative_binomial = window_enrichment(window, negative_window_counts, negative_counts->total_sites, bins, max_bins);
    }
    else
      // compute the Binomial test
      stats->log_pvalue = window_enrichment(window, window_counts, counts->total_sites, bins, max_bins);

    stats->central_window = window;
    stats->central_sites = window_counts;
    stats->central_prob = (double) bins / (double) max_bins;
    arraylst_add(stats, array_stats);
  }
  if (arraylst_size(array_stats)==0) {
    stats=create_empty_stat(db, motif, counts, max_sites, max_bins, is_centered, sequence_length, position, score);
    arraylst_add(stats,array_stats);
    return array_stats;
  }
  for (i = 0; i < arraylst_size(array_stats); i++) { // for each stat
    stats = (MOTIF_STATS_T*) arraylst_get(i, array_stats);
    stats->n_windows_tested = n_windows_tested; // associate the correct number of windows tested
  }
  arraylst_qsort(motif_stats_compare_pval, array_stats);
  stats = arraylst_get(0, array_stats);
  DEBUG_FMT(HIGHER_VERBOSE, "best bin: loc %d width %d bin_sites: %g total_sites: %ld "
  "p_success %.5f p-value: %.2e windows_tested: %d max_window %d score %f\n", stats->bin_location, stats->central_window+1, stats->central_sites, stats->total_sites, stats->central_prob, stats->log_pvalue, stats->n_windows_tested, max_window, score);
  return array_stats;
}

/*************************************************************************
 * redundant_score
 *
 * Returns TRUE if a given score already exists in an arraylst, FALSE
 * otherise
 *************************************************************************/
static BOOLEAN_T redundant_score(ARRAYLST_T* scores, double score) {
  int i;
  SCORE_T *score_T = NULL;
  for (i = 0; i < arraylst_size(scores); i++) {
    score_T = (SCORE_T*) arraylst_get(i, scores);
    if (score == score_T->score) {
      return TRUE;
    }
  }
  return FALSE;
}

/*************************************************************************
 * existing_scores
 *
 * Return an arraylst of existing scores between two arraylst of scores
 *************************************************************************/
static ARRAYLST_T* existing_scores(ARRAYLST_T* scores1, ARRAYLST_T* scores2) {
  ARRAYLST_T* different_scores = arraylst_create();
  SCORE_T* score = NULL;
  int i;
  if (scores1 != NULL) {
    for (i = 0; i < arraylst_size(scores1); i++) {
      score = (SCORE_T*) arraylst_get(i, scores1);
      if (!redundant_score(different_scores, score->score)) {
        double *score_copy;
        score_copy = mm_malloc(sizeof(double));
        *score_copy = score->score;
        arraylst_add(score_copy, different_scores);
      }
    }
  }
  if (scores2 != NULL) {
    for (i = 0; i < arraylst_size(scores2); i++) {
      score = (SCORE_T*) arraylst_get(i, scores2);
      if (!redundant_score(different_scores, score->score)) {
        double *score_copy;
        score_copy = mm_malloc(sizeof(double));
        *score_copy = score->score;
        arraylst_add(score_copy, different_scores);
      }
    }
  }
  arraylst_qsort(compare_numbers, different_scores);
  return different_scores;
}

/*************************************************************************
 * calculate_overlap
 *
 * Returns the number of overlapping values between two tuples of numbers
 *************************************************************************/
static int calculate_overlap(TUPLE_OVERLAP_T tuple1, TUPLE_OVERLAP_T tuple2) {
  int i, score = 0, mini, maxi;
  TUPLE_OVERLAP_T other_tuple;
  if (MIN(tuple1.n1,tuple2.n1) == tuple1.n1) { // Catch the minimal value and assign which is the other tuple
    mini = tuple1.n1;
    maxi = tuple1.n2;
    other_tuple = tuple2;
  }
  else {
    mini = tuple2.n1;
    maxi = tuple2.n2;
    other_tuple = tuple1;
  }

  for (i = mini; i <= maxi; i++) { // For every numbers in a tuple
    if (i == other_tuple.n1 && other_tuple.n1 <= other_tuple.n2) { // If this number exists in the other tuple
      score++; // Increase overlap
      other_tuple.n1++; // This number exists in both tuples, check that the next number (+1) also exists in both tuples
    }
  }
  return score;
}

/*************************************************************************
 * remove_redundant
 *
 * Given an arraylst of stats struct, it will remove all duplicated results
 * based on bin locations and bin width
 *************************************************************************/
static void remove_redundant(ARRAYLST_T* array_stats) {
  if (arraylst_size(array_stats) < 2) // No need to continue if there is less than two stats
    return;
  int maximum_allowed_overlap = 0; // Defines the maximum allowed overlap between stats
  int overlap;
  int i = 1, j;
  MOTIF_STATS_T* current_stats, *best_stats;
  while (i < arraylst_size(array_stats)) { // For each stats (tested stats)
    current_stats = (MOTIF_STATS_T*) arraylst_get(i, array_stats);
    // Create the tuple
    TUPLE_OVERLAP_T tuple_current = { current_stats->bin_location - (current_stats->central_window + 1) / 2, current_stats->bin_location + (current_stats->central_window + 1) / 2 };
    for (j = 0; j < i; j++) { // For each stats better than the tested one (better stats)
      best_stats = (MOTIF_STATS_T*) arraylst_get(j, array_stats);
      // Create the reference tuple
      TUPLE_OVERLAP_T tuple_best = { best_stats->bin_location - (best_stats->central_window + 1) / 2, best_stats->bin_location + (best_stats->central_window + 1) / 2 };
      overlap = calculate_overlap(tuple_current, tuple_best); // Compute overlap between tuples
      // If overlap > maximum allowed overlap, delete the tested stats
      if (overlap > maximum_allowed_overlap) {
        free(current_stats);
        arraylst_remove(i, array_stats);
        i--;
        break;
      }
    }
    i++;
  }
}

/*************************************************************************
 * Output motif site counts
 *************************************************************************/
static void output_site_counts(FILE* fh, int sequence_length, MOTIF_DB_T* db, MOTIF_T* motif, SITE_COUNTS_T* counts) {
// vars
  int i, w, end;
  char *alt;
  fprintf(fh, "DB %d MOTIF\t%s", db->id, get_motif_id(motif));
  alt = get_motif_id2(motif);
  if (alt[0])
    fprintf(fh, "\t%s", alt);
  fprintf(fh, "\n");
  w = get_motif_length(motif);
  end = counts->allocated - (w - 1);
  for (i = (w - 1); i < end; i += 2) {
    fprintf(fh, "% 6.1f\t%g\n", ((double) (i - sequence_length + 1)) / 2.0, counts->sites[i]);
  }
}

/*************************************************************************
 * Output JSON data for a motif.
 *************************************************************************/
static void output_motif_json(JSONWR_T* json, ARRAYLST_T *array_stats, SITE_COUNTS_T* counts, SITE_COUNTS_T* negative_counts, BOOLEAN_T store_sequences, BOOLEAN_T store_negcounts, BOOLEAN_T discriminative) {
  MOTIF_STATS_T *stats;
  stats = (MOTIF_STATS_T *) arraylst_get(0, array_stats);
  MOTIF_T *motif;
  MATRIX_T *freqs;
  int i, j, mlen, asize, end, index;
  motif = stats->motif;
  freqs = get_motif_freqs(motif);
  asize = alph_size(get_motif_alph(motif), ALPH_SIZE);
  jsonwr_start_object_value(json);
  jsonwr_lng_prop(json, "db", stats->db->id);
  jsonwr_str_prop(json, "id", get_motif_id(motif));
  if (*(get_motif_id2(motif)))
    jsonwr_str_prop(json, "alt", get_motif_id2(motif));
  mlen = get_motif_length(motif);
  jsonwr_lng_prop(json, "len", mlen);
  jsonwr_dbl_prop(json, "motif_evalue", get_motif_evalue(motif));
  jsonwr_dbl_prop(json, "motif_nsites", get_motif_nsites(motif));
  jsonwr_lng_prop(json, "n_bins_tested", stats->n_windows_tested);
  jsonwr_dbl_prop(json, "max_prob", stats->max_prob);
  jsonwr_dbl_prop(json, "score", stats->score);
  if (get_motif_url(motif) && *get_motif_url(motif))
    jsonwr_str_prop(json, "url", get_motif_url(motif));
  jsonwr_property(json, "pwm");
  jsonwr_start_array_value(json);
  for (i = 0; i < mlen; i++) {
    jsonwr_start_array_value(json);
    for (j = 0; j < asize; j++) {
      jsonwr_dbl_value(json, get_matrix_cell(i, j, freqs));
    }
    jsonwr_end_array_value(json);
  }
  jsonwr_end_array_value(json);
  jsonwr_lng_prop(json, "total_sites", counts->total_sites);
  jsonwr_property(json, "sites");
  jsonwr_start_array_value(json);
  end = counts->allocated - (mlen - 1);
  for (i = (mlen - 1); i < end; i += 2) {
    jsonwr_dbl_value(json, counts->sites[i]);
  }
  jsonwr_end_array_value(json);
  if (store_negcounts) {
    jsonwr_lng_prop(json, "total_negsites", negative_counts->total_sites);
    jsonwr_property(json, "negative_sites");
    jsonwr_start_array_value(json);
    end = negative_counts->allocated - (mlen - 1);
    for (i = (mlen - 1); i < end; i += 2) {
      jsonwr_dbl_value(json, negative_counts->sites[i]);
    }
    jsonwr_end_array_value(json);
  }
  jsonwr_property(json, "sequences_IDs");
  jsonwr_start_array_value(json);
  if (store_sequences) {
    for (index = 0; index < arraylst_size(stats->IDSequences_motifs_in_bin); index++) {
      jsonwr_lng_value(json, (long) *((int*) arraylst_get(index, stats->IDSequences_motifs_in_bin)));
    }
  }
  jsonwr_end_array_value(json);
  jsonwr_property(json, "peaks"); // There are several possible peaks for LocoMo output
  jsonwr_start_array_value(json);
  for (index = 0; index < arraylst_size(array_stats); index++) {
    jsonwr_start_object_value(json);
    stats = (MOTIF_STATS_T *) arraylst_get(index, array_stats);
    jsonwr_lng_prop(json, "bin_location", stats->bin_location);
    jsonwr_lng_prop(json, "bin_width", stats->central_window + 1);
    jsonwr_dbl_prop(json, "bin_sites", (discriminative) ? floor(stats->central_sites + 0.5) : stats->central_sites);
    if (discriminative)
      jsonwr_dbl_prop(json, "negative_bin_sites", floor(stats->negative_central_sites + 0.5));
    jsonwr_dbl_prop(json, "log_pvalue", stats->log_adj_pvalue);
    if (discriminative) {
      jsonwr_dbl_prop(json, "negative_binomial", stats->negative_binomial);
      jsonwr_dbl_prop(json, "MCC", stats->MCC_result);
    }
    jsonwr_end_object_value(json);
  }
  jsonwr_end_array_value(json);
  jsonwr_end_object_value(json);
}

/*************************************************************************
 * Output a log value in scientific notation
 *************************************************************************/
static void print_log_value(FILE *file, double loge_val, int prec) {
  double log10_val, e, m;
  log10_val = loge_val / log(10);
  e = floor(log10_val);
  m = pow(10.0, (log10_val - e));
  if ((m + (0.5 * pow(10, -prec))) >= 10) {
    m = 1;
    e += 1;
  }
  fprintf(file, "%.*fe%04.0f", prec, m, e);
}

/*************************************************************************
 * Output CentriMo text output
 *************************************************************************/
static FILE* output_centrimo_text_INIT(CENTRIMO_OPTIONS_T *options) {
  char *file_path;
  FILE *text_file;
// open centrimo text file
  file_path = make_path_to_file(options->output_dirname, TEXT_FILENAME);
  text_file = fopen(file_path, "w");
  free(file_path);
  fputs("# motif             \tE-value\tadj_p-value\tlog_adj_p-value\t"
      "bin_location\tbin_width\ttotal_width\tsites_in_bin\ttotal_sites\t"
      "p_success\tp-value\tmult_tests", text_file);
  fputs("\n", text_file);
  return text_file;
}

static void output_centrimo_text(FILE* text_file, MOTIF_STATS_T* stats, int motifN) {
  double log_motifN = log(motifN);
  MOTIF_T* motif = stats->motif;
  int pad = 19 - strlen(get_motif_id(motif));
  fprintf(text_file, "%s %-*s\t", get_motif_id(motif), pad, get_motif_id2(motif));
  print_log_value(text_file, stats->log_adj_pvalue + log_motifN, 1);
  fputs("\t", text_file);
  print_log_value(text_file, stats->log_adj_pvalue, 1);
  fprintf(text_file, "\t%.2f\t%d\t%d\t%d\t%.0f\t%ld\t%.5f\t", stats->log_adj_pvalue, stats->bin_location, stats->central_window + 1, stats->all_window, stats->central_sites, stats->total_sites, stats->central_prob);
  print_log_value(text_file, stats->log_pvalue, 1);
  fprintf(text_file, "\t%d\n", stats->n_windows_tested);
}

/*************************************************************************
 * Read all the sequences into an array of SEQ_T
 *************************************************************************/
static void read_sequences(ALPH_T alph, char *seq_file_name, SEQ_T ***sequences, int *seq_num) {
  const int max_sequence = 32768; // unlikely to be this big
  int i, seq_len, move;
  FILE * seq_fh = fopen(seq_file_name, "r");
  if (!seq_fh)
    die("failed to open sequence file `%s'", seq_file_name);
  read_many_fastas(alph, seq_fh, max_sequence, seq_num, sequences);
  if (fclose(seq_fh) != 0)
    die("failed to close sequence file\n");
  seq_len = get_seq_length((*sequences)[0]);
  move = 0;
  for (i = 1; i < *seq_num; i++) {
    if (seq_len == get_seq_length((*sequences)[i])) {
      if (move > 0)
        (*sequences)[i - move] = (*sequences)[i];
    }
    else {
      fprintf(stderr, "Skipping sequence %s as its length (%d) does not "
          "match the first sequence (%d).\n", get_seq_name((*sequences)[i]), get_seq_length((*sequences)[i]), seq_len);
      move++;
    }
  }
  *seq_num -= move;
  for (i--; i >= *seq_num; i--)
    (*sequences)[i] = NULL;
}

/*************************************************************************
 * Read a motif database
 *************************************************************************/
static MOTIF_DB_T* read_motifs(int id, char* motif_source, char* bg_source, ARRAY_T** bg, double pseudocount, RBTREE_T *selected, ALPH_T alph, ARRAYLST_T* uniques_motif_IDs) {
// vars
  int read_motifs;
  MOTIF_DB_T* motifdb;
  MREAD_T *mread;
  MOTIF_T *motif;
  ARRAYLST_T *motifs;
// open the motif file for reading
  mread = mread_create(motif_source, OPEN_MFILE);
  mread_set_pseudocount(mread, pseudocount);
// determine background to use
  if (*bg != NULL)
    mread_set_background(mread, *bg);
  else
    mread_set_bg_source(mread, bg_source);
// load motifs
  read_motifs = 0;
  if (rbtree_size(selected) > 0) {
    motifs = arraylst_create();
    while (mread_has_motif(mread)) {
      motif = mread_next_motif(mread);
      read_motifs++;
      if (rbtree_find(selected, get_motif_id(motif))) {
        arraylst_add(motif, motifs);
      }
      else {
        DEBUG_FMT(NORMAL_VERBOSE, "Discarding motif %s in %s.\n", get_motif_id(motif), motif_source);
        destroy_motif(motif);
      }
    }
  }
  else {
    motifs = mread_load(mread, NULL);
    read_motifs = arraylst_size(motifs);
  }
  int motif_i = 0, uniques_motif_i;
  while (motif_i < arraylst_size(motifs)) {
    BOOLEAN_T duplicated = FALSE;
    for (uniques_motif_i = 0; uniques_motif_i < arraylst_size(uniques_motif_IDs); uniques_motif_i++) {
      if (strcmp(get_motif_id((MOTIF_T*) arraylst_get(motif_i, motifs)), arraylst_get(uniques_motif_i, uniques_motif_IDs)) == 0) { // if motif already exists
        DEBUG_FMT(NORMAL_VERBOSE, "Duplicated %s motif in %s. The second one is discarded from computation.\n", get_motif_id((MOTIF_T*) arraylst_get(motif_i, motifs)), motif_source);
        free_motif((MOTIF_T*) arraylst_get(motif_i, motifs)); // destroy duplicated motif
        arraylst_remove(motif_i, motifs); // remove pointer from the list
        duplicated = TRUE;
      }
    }
    if (!duplicated) {
      char *ID_copy;
      ID_copy = mm_malloc(sizeof(char) * MAX_MOTIF_ID_LENGTH + 2);
      char* ID = get_motif_id((MOTIF_T*) arraylst_get(motif_i, motifs));
      memcpy(ID_copy, ID, strlen(ID) + 1);
      arraylst_add(ID_copy, uniques_motif_IDs); // keep interesting motif
      motif_i++; // change index position
    }
  }
  read_motifs = arraylst_size(motifs);
  arraylst_fit(motifs);
  if (read_motifs > 0) {
    // check the alphabet
    if (mread_get_alphabet(mread) != alph) {
      die("Expected %s alphabet motifs\n", alph_name(alph));
    }
    // get the background
    if (*bg == NULL)
      *bg = mread_get_background(mread);
  }
  else {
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
 * If there is no description then return null.
 * If there is a file containing the description then read up to
 * MAX_JOB_DESC_LEN characters from the file.
 * Convert windows new lines (CRLF) into into line feed. Convert old mac
 * new lines (CR) into line feed. Merge 3 or more contiguous line feeds into
 * two line feeds.
 *************************************************************************/
#define MAX_JOB_DESC_LEN 500
static char* prepare_description(CENTRIMO_OPTIONS_T* options) {
  char *desc;
  int i, shift, found;
  if (options->desc_file) {
    FILE *fp;
    size_t loaded;
    desc = mm_malloc(sizeof(char) * (MAX_JOB_DESC_LEN + 1));
    fp = fopen(options->desc_file, "r");
    if (fp == NULL) {
      fprintf(stderr, "Warning: Could not read job description file (%s).\n", options->desc_file);
      return NULL;
    }
    loaded = fread(desc, sizeof(char), MAX_JOB_DESC_LEN, fp);
    fclose(fp);
    desc[loaded] = '\0'; // null terminate
  }
  else if (options->description) {
    // duplicate the command-line option so we can edit it
    desc = strdup(options->description);
  }
  else {
    return NULL;
  }
// convert different new-line styles into line-feed
  shift = 0;
  for (i = 0; desc[i] != '\0'; i++) {
    if (desc[i] == '\r') {
      desc[i - shift] = '\n';
      if (desc[i + 1] == '\n') {
        i++;
        shift++;
      }
    }
    else if (shift > 0) {
      desc[i - shift] = desc[i];
    }
  }
  desc[i - shift] = '\0';
// remove leading whitespace
  shift = 0;
  for (i = 0; desc[i] != '\0' && isspace(desc[i]); i++) {
    shift++;
  }
// merge 3 or more new lines into two
  found = 0;
  for (; desc[i] != '\0'; i++) {
    if (desc[i] != '\n')
      found = 0;
    else
      found++;
    if (found > 2) {
      shift++;
      continue;
    }
    desc[i - shift] = desc[i];
  }
  desc[i - shift] = '\0';
// remove trailing whitespace
  for (i = i - shift - 1; i >= 0 && isspace(desc[i]); i--)
    desc[i] = '\0';
// resize memory allocation
  desc = mm_realloc(desc, sizeof(char) * (i + 1));
// return description
  return desc;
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

/*************************************************************************
 * Make a PSSM for centrimo
 *************************************************************************/
static PSSM_T* make_pssm(ARRAY_T* bg_freqs, MOTIF_T *motif) {
  PSSM_T *pssm;

// Build PSSM for motif and tables for p-value calculation.
// p-values are not used in centrimo, only scores
  pssm = build_motif_pssm(motif, bg_freqs, bg_freqs, //p-value background
      NULL, // prior distribution
      ALPHA, //non-motif specific scale factor
      PSSM_RANGE, 0, // no GC bins
      FALSE // make log-likelihood pssm
      );
  return pssm;
}

/*************************************************************************
 * test_counts_sites
 *
 * For a given counts struct, make sure that the sum of each site is equals to total sites value
 *************************************************************************/
static void test_counts_sites(SITE_COUNTS_T *counts) {
  int i;
  double sum_check = 0, sum_diff;
  for (i = 0; i < counts->allocated; i++)
    sum_check += counts->sites[i];
  sum_diff = counts->total_sites - sum_check;
  if (sum_diff < 0)
    sum_diff = -sum_diff;
  if (sum_diff > 0.1) {
    fprintf(stderr, "Warning: site counts don't sum to accurate value! %g != %ld\n", sum_check, counts->total_sites);
  }
}

/*************************************************************************
 * compute_counts
 *
 * Given a counts struct, this function will update it using an arraylst of scores.
 * It will compute all possible scores LOWER than 'previous_score' and HIGHER or EQUALS
 * to 'score_thresh'. This way, it's possible to create every counts using a loop on
 * each scores values. This function also return the next lower score (used to initialize
 * stuff for next loop). Some examples:
 *
 * compute_counts(scores, counts, 11, 10) will update counts with all scores > 11 and <= 10
 * compute_counts(scores, counts, 9, 9) will update counts with all scores >= 9 (without upper
 * threshold)
 *************************************************************************/
static double compute_counts(ARRAYLST_T* scores, SITE_COUNTS_T *counts, double previous_score, double score_thresh) {
  int i, j;
  SCORE_T* score = NULL;
  for (i = 0; i < arraylst_size(scores); i++) { // For each score
    score = (SCORE_T*) arraylst_get(i, scores);
    if ((previous_score > score->score && score_thresh <= score->score) || (previous_score == score_thresh && score->score >= score_thresh)) { // If score is inside thresholds
      double count = 1.0 / arraylst_size(score->positions); // Compute count value to add at every position
      for (j = 0; j < arraylst_size(score->positions); j++) { // For each position of the current score
        counts->sites[*((int*) arraylst_get(j, score->positions))] += count; // Set values into counts
      }
      counts->total_sites++; // Increase total sites
    }
    if (score_thresh > score->score) { // If score becomes lower than threshold, returns it
      test_counts_sites(counts);
      return score->score;
    }
  }
  test_counts_sites(counts);
  return score->score; // At the end, returns the last score
}

/*************************************************************************
 * all_sequences_in_bin
 *
 * Given a stats struct and an arraylst of scores, this function will find
 * all sequences containing a motif in his best bin. All sequence IDs are
 * stored in the IDSequences_motifs_in_bin parameter of stats struct
 *************************************************************************/
static void all_sequences_in_bin(MOTIF_STATS_T *stats, int seqlen, ARRAYLST_T *scores) {
  MOTIF_T* motif = stats->motif; // Get the motif for a given stats
  stats->IDSequences_motifs_in_bin = arraylst_create(); // Create the arraylst
  // Get the minimum and maximum locations of the bin
  double location_bin_min = stats->bin_location - (stats->central_window + 1) / 2;
  double location_bin_max = stats->bin_location + (stats->central_window + 1) / 2;
  // Get the adjusted min and max locations based on 'positions' arraylst in scores struct
  location_bin_max = floor(((seqlen * 2 - 1) / 2) + location_bin_max * 2);
  location_bin_min = floor(((seqlen * 2 - 1) / 2) + location_bin_min * 2);
  int i, j, k;
  SCORE_T *score;
  for (i = 0; i < arraylst_size(scores); i++) { // For each score
    score = (SCORE_T*) arraylst_get(i, scores);
    if (score->score < stats->score) { // If the score becomes lower than the stats score, exit function
      return;
    }
    for (j = 0; j < arraylst_size(score->positions); j++) { // For each position in the current score
      int pos = *((int*) arraylst_get(j, score->positions));
      if (location_bin_min <= pos && pos <= location_bin_max) { // If the position in inside bin
      // Now we need to check that sequence ID is not already stored
        BOOLEAN_T already_in = FALSE;
        for (k = 0; k < arraylst_size(stats->IDSequences_motifs_in_bin); k++) {
          if (*((int*) arraylst_get(k, stats->IDSequences_motifs_in_bin)) == score->sequence_number) {
            already_in = TRUE;
            break;
          }
        }
        if (!already_in) { // Store sequence ID
          int *seqN_copy;
          seqN_copy = mm_malloc(sizeof(int));
          *seqN_copy = score->sequence_number;
          arraylst_add(seqN_copy, stats->IDSequences_motifs_in_bin);
        }
      }
    }
  }
  // Check that there are more sequences than bin sites
  if (arraylst_size(stats->IDSequences_motifs_in_bin) < floor(stats->central_sites + 0.5)) {
    fprintf(stderr, "Error: the number of sequences containing motif %s in it's best bin is lower (%d) than calculated value (%f)\n", get_motif_id(motif), arraylst_size(stats->IDSequences_motifs_in_bin), stats->central_sites);
    exit(EXIT_FAILURE);
  }
}

/*************************************************************************
 * Entry point for centrimo
 *************************************************************************/
int main(int argc, char *argv[]) {
  CENTRIMO_OPTIONS_T options;
  SEQ_SITES_T seq_sites, negseq_sites;
  int seqN, motifN, seqlen, db_i, motif_i, i, negseqN, negseqlen;
  double log_pvalue_thresh;
  SEQ_T** sequences = NULL;
  SEQ_T** negative_sequences = NULL;
  ARRAY_T* bg_freqs = NULL;
  ARRAY_T* negbg_freqs = NULL;
  MOTIF_DB_T **dbs, *db, **neg_dbs, *neg_db;
  MOTIF_STATS_T *stats;
  MOTIF_T *motif, *rev_motif, *neg_motif, *neg_rev_motif;
  PSSM_T *pos_pssm, *rev_pssm, *neg_pos_pssm, *neg_rev_pssm;
  char *sites_path, *desc;
  FILE *sites_file;
  HTMLWR_T *html;
  JSONWR_T *json;
// COMMAND LINE PROCESSING
  process_command_line(argc, argv, &options);

  if (options.disc && !options.neg_sequences) {
    fprintf(stderr, "Error: a fasta file must be inputted as a treatment (--neg FILE) to use the Fisher Exact Test.\n");
    exit(EXIT_FAILURE);
  }
// load the positive sequences
  DEBUG_MSG(NORMAL_VERBOSE, "Loading sequences.\n");
  read_sequences(options.alphabet, options.seq_source, &sequences, &seqN);
  seqlen = (seqN ? get_seq_length(sequences[0]) : 0);
  negseqlen = 0;
  if (!options.bg_source) {
    bg_freqs = calc_bg_from_fastas(options.alphabet, seqN, sequences);
  }

// load the motifs
  DEBUG_MSG(NORMAL_VERBOSE, "Loading motifs.\n");
  motifN = 0;
  dbs = mm_malloc(sizeof(MOTIF_DB_T*) * arraylst_size(options.motif_sources));
  ARRAYLST_T * uniques_motifs_IDs = arraylst_create();
  for (i = 0; i < arraylst_size(options.motif_sources); i++) {
    char* db_source;
    db_source = (char*) arraylst_get(i, options.motif_sources);
    dbs[i] = read_motifs(i, db_source, options.bg_source, &bg_freqs, options.pseudocount, options.selected_motifs, options.alphabet, uniques_motifs_IDs);
    motifN += arraylst_size(dbs[i]->motifs);
  }
  arraylst_destroy(destroy_ID, uniques_motifs_IDs);

  log_pvalue_thresh = log(options.evalue_thresh) - log(motifN);

// Setup some things for double strand scanning
  if (options.scan_both_strands == TRUE) {
    // Set up hash tables for computing reverse complement
    setup_hash_alph(DNAB);
    setalph(0);
    // Correct background by averaging on freq. for both strands.
    average_freq_with_complement(options.alphabet, bg_freqs);
    normalize_subarray(0, alph_size(options.alphabet, ALPH_SIZE), 0.0, bg_freqs);
    calc_ambigs(options.alphabet, FALSE, bg_freqs);
  }

// NEGATIVE sequences initialization
  neg_dbs = NULL;
  if (options.neg_sequences) { // load the negative sequences
    // Part 1 - Get them
    DEBUG_MSG(NORMAL_VERBOSE, "Loading negative sequences.\n");
    read_sequences(options.alphabet, options.negseq_source, &negative_sequences, &negseqN); // Read them
    negseqlen = (negseqN ? get_seq_length(negative_sequences[0]) : 0); // Get their length
    if (negseqlen != seqlen) { // SeqLen and negSeqLen must be the equals
      fprintf(stderr, "Error: negative sequences length (%d) must be equal to default sequences length (%d).\n", seqlen, negseqlen);
      exit(EXIT_FAILURE);
    }
    if (!options.bg_source)
      negbg_freqs = calc_bg_from_fastas(options.alphabet, negseqN, negative_sequences);

    // Part 2 - Initialize motifs database with negative BG
    neg_dbs = mm_malloc(sizeof(MOTIF_DB_T*) * arraylst_size(options.motif_sources));
    ARRAYLST_T *uniques_neg_motifs_IDs = arraylst_create();
    for (i = 0; i < arraylst_size(options.motif_sources); i++) {
      char* db_source;
      db_source = (char*) arraylst_get(i, options.motif_sources);
      neg_dbs[i] = read_motifs(i, db_source, options.bg_source, &negbg_freqs, options.pseudocount, options.selected_motifs, options.alphabet, uniques_neg_motifs_IDs);
    }
    arraylst_destroy(destroy_ID, uniques_neg_motifs_IDs);

    // Part 3 - Initialize negative counts
    memset(&negseq_sites, 0, sizeof(SEQ_SITES_T));
    // Part 4 - Initialize things for both strands computation
    if (options.scan_both_strands == TRUE) {
      average_freq_with_complement(options.alphabet, negbg_freqs);
      normalize_subarray(0, alph_size(options.alphabet, ALPH_SIZE), 0.0, negbg_freqs);
      calc_ambigs(options.alphabet, FALSE, negbg_freqs);
    }
  }

// Create output directory
  if (create_output_directory(options.output_dirname, options.allow_clobber, (verbosity >= NORMAL_VERBOSE))) {
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }

// open output files
  sites_path = make_path_to_file(options.output_dirname, SITES_FILENAME);
  sites_file = fopen(sites_path, "w");
  free(sites_path);

// setup html monolith writer
  json = NULL;
  if ((html = htmlwr_create(get_meme_etc_dir(), TEMPLATE_FILENAME))) {
    htmlwr_set_dest_name(html, options.output_dirname, HTML_FILENAME);
    htmlwr_replace(html, "centrimo_data.js", "data");
    json = htmlwr_output(html);
    if (json == NULL)
      die("Template does not contain data section.\n");
  }
  else {
    DEBUG_MSG(QUIET_VERBOSE, "Failed to open html template file.\n");
  }
  if (json) {
    // output some top level variables
    jsonwr_str_prop(json, "version", VERSION);
    jsonwr_str_prop(json, "revision", REVISION);
    (options.local) ? jsonwr_str_prop(json, "program", "LocoMo") : jsonwr_str_prop(json, "program", "CentriMo");
    jsonwr_str_prop(json, "release", ARCHIVE_DATE);
    jsonwr_str_array_prop(json, "cmd", argv, argc);
    jsonwr_property(json, "options");
    jsonwr_start_object_value(json);
    jsonwr_dbl_prop(json, "motif-pseudo", options.pseudocount);
    jsonwr_dbl_prop(json, "score", options.score_thresh);
    jsonwr_bool_prop(json, "optimize_score", options.optimize_score);
    jsonwr_dbl_prop(json, "ethresh", options.evalue_thresh);
    jsonwr_lng_prop(json, "maxbin", options.max_window + 1);
    jsonwr_bool_prop(json, "local", options.local);
    jsonwr_bool_prop(json, "norc", !options.scan_both_strands);
    jsonwr_bool_prop(json, "flip", options.flip);
    jsonwr_bool_prop(json, "noseq", options.noseq);
    jsonwr_bool_prop(json, "neg_sequences", options.neg_sequences);
    jsonwr_bool_prop(json, "disc", options.disc);
    jsonwr_end_object_value(json);
    // output the description
    desc = prepare_description(&options);
    if (desc) {
      jsonwr_str_prop(json, "job_description", desc);
      free(desc);
    }
    // output size metrics
    jsonwr_lng_prop(json, "seqlen", seqlen);
    jsonwr_lng_prop(json, "tested", motifN);
    // output the fasta db
    jsonwr_property(json, "sequence_db");
    jsonwr_start_object_value(json);
    jsonwr_str_prop(json, "source", options.seq_source);
    jsonwr_lng_prop(json, "count", seqN);
    jsonwr_end_object_value(json);
    if (options.neg_sequences) {
      jsonwr_property(json, "negative_sequence_db");
      jsonwr_start_object_value(json);
      jsonwr_str_prop(json, "source", options.negseq_source);
      jsonwr_lng_prop(json, "count", negseqN);
      jsonwr_end_object_value(json);
    }
    // output the motif dbs
    jsonwr_property(json, "motif_dbs");
    jsonwr_start_array_value(json);
    for (db_i = 0; db_i < arraylst_size(options.motif_sources); db_i++) {
      db = dbs[db_i];
      jsonwr_start_object_value(json);
      jsonwr_str_prop(json, "source", db->source);
      jsonwr_lng_prop(json, "count", arraylst_size(db->motifs));
      jsonwr_end_object_value(json);
    }
    jsonwr_end_array_value(json);
    // output the sequences ID
    jsonwr_property(json, "sequences");
    jsonwr_start_array_value(json);
    if (!options.noseq) {
      for (i = 0; i < seqN; i++) {
        jsonwr_str_value(json, get_seq_name(sequences[i]));
      }
    }
    jsonwr_end_array_value(json);
    // start the motif array
    jsonwr_property(json, "motifs");
    jsonwr_start_array_value(json);
  }
  /**************************************************************
   * Tally the positions of the best sites for each of the
   * selected motifs.
   **************************************************************/
// prepare the sequence sites
  memset(&seq_sites, 0, sizeof(SEQ_SITES_T));

// prepare the other vars
  motif = NULL;
  pos_pssm = NULL;
  rev_motif = NULL;
  rev_pssm = NULL;
  neg_motif = NULL;
  neg_pos_pssm = NULL;
  neg_rev_motif = NULL;
  neg_rev_pssm = NULL;

  if (options.disc)
    init_FET(); // initialize global log values

  FILE* text_out = output_centrimo_text_INIT(&options);

  for (db_i = 0; db_i < arraylst_size(options.motif_sources); db_i++) {
    db = dbs[db_i];
    for (motif_i = 0; motif_i < arraylst_size(db->motifs); motif_i++) {
      motif = (MOTIF_T *) arraylst_get(motif_i, db->motifs);
      DEBUG_FMT(NORMAL_VERBOSE, "Using motif %s (%d/%d) of width %d.\n", get_motif_id(motif), motif_i+1, motifN, get_motif_length(motif));
      ARRAYLST_T* array_stats = NULL;
      ARRAYLST_T* best_stats_score = NULL;
      // create the pssm
      pos_pssm = make_pssm(bg_freqs, motif);
      // If required, do the same for the reverse complement motif.
      if (options.scan_both_strands) {
        rev_motif = dup_rc_motif(motif);
        rev_pssm = make_pssm(bg_freqs, rev_motif);
      }
      // scan the sequences
      ARRAYLST_T* scores = arraylst_create();
      ARRAYLST_T* neg_scores = NULL;
      for (i = 0; i < seqN; i++) {
        score_sequence(&options, sequences[i], pos_pssm, rev_pssm, &seq_sites, i, scores); // Save scores for each motif
      }
      arraylst_qsort(compare_score, scores);
      if (arraylst_size(scores) == 0) {
        SCORE_T* score = mm_malloc(sizeof(SCORE_T));
        score->score = 0;
        score->sequence_number = 0;
        score->positions = arraylst_create();
        arraylst_add(0, score->positions);
        arraylst_add(score, scores);
      }
      if (options.neg_sequences) { // If using negative dataset
        neg_db = neg_dbs[db_i];
        neg_motif = (MOTIF_T *) arraylst_get(motif_i, neg_db->motifs); // Get the negative motif
        neg_pos_pssm = make_pssm(negbg_freqs, neg_motif); // Create negative PSSM
        if (options.scan_both_strands) {
          neg_rev_motif = dup_rc_motif(neg_motif); // Create reverse negative motif
          neg_rev_pssm = make_pssm(negbg_freqs, neg_rev_motif); // Create reverse negative PSSM
        }
        neg_scores = arraylst_create();
        for (i = 0; i < negseqN; i++) {
          score_sequence(&options, negative_sequences[i], neg_pos_pssm, neg_rev_pssm, &negseq_sites, i, neg_scores); // Save negative scores
        }
        arraylst_qsort(compare_score, neg_scores);
        if (arraylst_size(neg_scores) == 0) {
          SCORE_T* neg_score = mm_malloc(sizeof(SCORE_T));
          neg_score->score = 0;
          neg_score->sequence_number = 0;
          neg_score->positions = arraylst_create();
          arraylst_add(0, neg_score->positions);
          arraylst_add(neg_score, neg_scores);
        }
      }

      //
      // Compute enrichment of all windows with current motif.
      //
      int position; // Center of window
      int M_length = get_motif_length(motif); // Length of the current motif
      int alignment = (M_length % 2 == 0) ? 2 : 1;
      int alignmentSeq = (seqlen % 2 == 0) ? 0 : 1;
      int max_bins = seqlen - M_length + 1;
      int is_centered = (max_bins % 2);
      // For each position in the sequences (*2 factor is use to match with original "compute_stats" function)
      int start_pos, end_pos, max_window;
      if (options.local) {
        start_pos = M_length + alignment + alignmentSeq; // first position of window
        end_pos = seqlen * 2 - M_length - 1; // last position of window
        max_window = 0;
      }
      else {
        start_pos = end_pos = seqlen;
        max_window = max_bins - is_centered - 2;
      }
      //
      // Loop over possible positions for center of window.
      //
      int n_windows_tested = 0;
      ARRAYLST_T* all_best_stats;
      all_best_stats = arraylst_create();
      for (position = start_pos; position <= end_pos; position += 2) {
        int bin_location = (position / 2) - seqlen / 2;
        if (bin_location <= 0) {
          max_window++;
        }
        else {
          max_window--;
        }
        // Compute at the specific position
        int current_max_window = (options.max_window != -1) ? MIN(options.max_window,max_window) : max_window;
        SITE_COUNTS_T counts = create_empty_count(seqlen); // Create counts
        SITE_COUNTS_T negative_counts;
        if (options.neg_sequences)
          negative_counts = create_empty_count(negseqlen); // Create negative counts

        if (!options.optimize_score) { // If not optimizing score
          for (i = 0; i < 1; i++) { // For break usage, single loop
            SCORE_T *last_score = (SCORE_T*) arraylst_get(arraylst_size(scores) - 1, scores); // Get the last score
            double score_thresh_min = last_score->score; // Get the last score value
            if (score_thresh_min == 0) { // If score value is 0 (no scores for this motif)
              best_stats_score = arraylst_create(); // Create an empty arraylst
              break; // End here
            }
            if (options.neg_sequences) { // If negative sequences inputted
              SCORE_T *last_neg_score = (SCORE_T*) arraylst_get(arraylst_size(neg_scores) - 1, neg_scores); // Get the last neg score
              if (last_neg_score->score != 0) { // If there are negative scores
                score_thresh_min = MIN(score_thresh_min,last_neg_score->score); // Select the minimum score
                compute_counts(neg_scores, &negative_counts, score_thresh_min, score_thresh_min); // Compute negative counts
              }
            }
            compute_counts(scores, &counts, score_thresh_min, score_thresh_min); // Compute counts
            best_stats_score = compute_stats(current_max_window, seqlen, db, motif, &counts, position, options.disc, &negative_counts, score_thresh_min); // Compute stats
          }
        }
        else { // If optimizing score
          double *current;
          double *previously_computed;
          ARRAYLST_T* different_scores = existing_scores(scores, neg_scores); // Get exising non-redundant scores
          for (i = 0; i < arraylst_size(different_scores); i++) { // For each possible score including both positifs and negatives
            current = (double*) arraylst_get(i, different_scores); // Get the current score
            if (i == 0) // If first loop
              previously_computed = current; // Previous=current
            else
              previously_computed = (double*) arraylst_get(i - 1, different_scores); // Otherwise previous=current-1
            if (options.neg_sequences) { // If negative sequences inputted
              compute_counts(neg_scores, &negative_counts, *previously_computed, *current); // Compute negative scores
            }
            compute_counts(scores, &counts, *previously_computed, *current); // Compute counts
            array_stats = compute_stats(current_max_window, seqlen, db, motif, &counts, position, options.disc, &negative_counts, *current); // Compute stats
            if (i == 0) { // If first loop
              best_stats_score = array_stats; // Save results as best results
            }
            else {
              MOTIF_STATS_T* best_current = arraylst_get(0, array_stats); // Catch the best stats using the current score
              MOTIF_STATS_T* best_ever = arraylst_get(0, best_stats_score); // Catch the best stats ever seen
              if (best_current->log_pvalue < best_ever->log_pvalue) {
                arraylst_destroy(destroy_stats, best_stats_score);
                best_stats_score = array_stats; // Save results as new best results
              }
              else { // Otherwise delete all stats computed
                arraylst_destroy(destroy_stats, array_stats);
              }
            }
          }
          arraylst_destroy(free, different_scores); // Free scores in arraylst
        }

        /*SCORE_T *score = (SCORE_T*) arraylst_get(0, scores);
         double thresh_max = score->score;
         double tmp;
         SCORE_T *last_score = (SCORE_T*) arraylst_get(arraylst_size(scores) - 1, scores);
         double min = last_score->score; // Last possible score
         double thresh_min = (options.optimize_score) ? score->score : min;
         BOOLEAN_T first_loop = TRUE;
         BOOLEAN_T continue_loop = TRUE;
         while (continue_loop) { // For each score from the best to the worst
         if (thresh_max == thresh_min && thresh_max == min && min == 0) { // There is nothing to compute
         best_stats_score = arraylst_create();
         break;
         }
         if (!options.optimize_score) {
         thresh_max = thresh_min;
         }
         tmp = thresh_min; // Save the min threshold for the current loop
         if (options.neg_sequences)
         compute_counts(neg_scores, &negative_counts, thresh_max, thresh_min); // Create negative counts associated to thresholds values
         thresh_min = compute_counts(scores, &counts, thresh_max, thresh_min); // Create positive counts associated to thresholds values and save the next minimum
         if (tmp == thresh_min) { // All scores have been computed
         continue_loop = FALSE;
         }
         thresh_max = tmp; // Next maximum will be the current minimum
         array_stats = compute_stats(current_max_window, seqlen, db, motif, &counts, position, options.disc, &negative_counts, thresh_min);
         if (first_loop) { // If this is the first loop
         first_loop = FALSE;
         best_stats_score = array_stats; // Save results as best ones
         }
         else {
         MOTIF_STATS_T* best_current = arraylst_get(0, array_stats); // Catch the best stats using the current score
         MOTIF_STATS_T* best_ever = arraylst_get(0, best_stats_score); // Catch the best stats ever seen
         if (best_current->log_pvalue < best_ever->log_pvalue) {
         arraylst_destroy(destroy_stats, best_stats_score);
         best_stats_score = array_stats; // Save results as new best results
         }
         else { // Otherwise delete all stats computed
         arraylst_destroy(destroy_stats, array_stats);
         }
         }
         }*/
//        print_counts(counts);
        free(counts.sites);
        if (options.neg_sequences)
          free(negative_counts.sites);
        if (arraylst_size(best_stats_score) > 0) {
          MOTIF_STATS_T* stats = (MOTIF_STATS_T*) arraylst_get(0, best_stats_score);
          n_windows_tested += stats->n_windows_tested;
          // Compute lower bound on E-value; will need to adjust this when we know
          // the real total number of windows tested for this motif.

          if (!options.local) { // CentriMo algorithm: keep only the best result and delete the others
            stats = arraylst_remove(0, best_stats_score);
            arraylst_add(stats, all_best_stats);
            arraylst_destroy(free, best_stats_score);
          }
          else { // LocoMo algorithm: kepp all results
            for (i = 0; i < arraylst_size(best_stats_score); i++) {
              arraylst_add(arraylst_get(i, best_stats_score), all_best_stats);
            }
            arraylst_destroy(NULL, best_stats_score);
          }
        }
      }
      best_stats_score = all_best_stats;
      all_best_stats = NULL;
      //
      // Compute the correct E-values for all windows now that number of windows
      // tested is known.  Put the ones meeting the E-value threshold in a new
      // temporary array and sort it.
      //
      int indice_tmp = 0;
      while (indice_tmp < arraylst_size(best_stats_score)) { // For each result in temporary array
        stats = (MOTIF_STATS_T *) arraylst_get(indice_tmp, best_stats_score); // Get the stats structure
        stats->n_windows_tested = n_windows_tested;
        stats->log_adj_pvalue = LOGEV(log(n_windows_tested), stats->log_pvalue);
        if (stats->log_adj_pvalue > log_pvalue_thresh) {
          free(stats);
          arraylst_remove(indice_tmp, best_stats_score);
          indice_tmp--;
        }
        indice_tmp++;
      }
      arraylst_qsort(motif_stats_compare_pval, best_stats_score); // Sort results for this motif
      //
      // Move the significant, non-redundant windows into the final array.
      //
      remove_redundant(best_stats_score);
      if (arraylst_size(best_stats_score) > 0 && json) { // If there is a result to ouput
        stats = arraylst_get(0, best_stats_score);
        if (!options.noseq) {
          // Search for all sequences containing the current motif in the best bin (only get the peak with the lowest p-value)
          all_sequences_in_bin(stats, seqlen, scores);
        }
        // Output JSON results
        SITE_COUNTS_T new_counts = create_empty_count(seqlen);
        SITE_COUNTS_T new_negative_counts;
        if (options.neg_sequences) {
          new_negative_counts = create_empty_count(negseqlen);
          compute_counts(neg_scores, &new_negative_counts, stats->score, stats->score);
        }
        compute_counts(scores, &new_counts, stats->score, stats->score);
        output_motif_json(json, best_stats_score, &new_counts, &new_negative_counts, !options.noseq, options.neg_sequences, options.disc); // Write values into HTML file
        output_site_counts(sites_file, seqlen, db, motif, &new_counts);
        //print_counts(new_counts);
        free(new_counts.sites);
        if (options.neg_sequences)
          free(new_negative_counts.sites);
        output_centrimo_text(text_out, stats, motifN);
        if (!options.noseq) {
          arraylst_destroy(free, stats->IDSequences_motifs_in_bin);
        }
      }
      // Free memory associated with this motif.
      if (options.noseq)
        arraylst_destroy(destroy_stats, best_stats_score);
      else
        arraylst_destroy(destroy_stats, best_stats_score);
      arraylst_destroy(destroy_score, scores);
      free_pssm(pos_pssm);
      free_pssm(rev_pssm);
      destroy_motif(rev_motif);

      if (options.neg_sequences) {
        free_pssm(neg_pos_pssm);
        free_pssm(neg_rev_pssm);
        destroy_motif(neg_rev_motif);
        arraylst_destroy(destroy_score, neg_scores);
      }
    }
  }
  if (json)
    jsonwr_end_array_value(json);
// finish writing sites
  fclose(sites_file);
// finish writing html file
  if (html) {
    if (htmlwr_output(html) != NULL) {
      die("Found another JSON replacement!\n");
    }
    htmlwr_destroy(html);
  }

// write text file
  fclose(text_out);
// Clean up.
  for (i = 0; i < seqN; ++i) {
    free_seq(sequences[i]);
  }
  free(sequences);
  for (i = 0; i < arraylst_size(options.motif_sources); i++) {
    free_db(dbs[i]);
  }
  free(dbs);
  free_array(bg_freqs);
  free(seq_sites.sites);

  if (options.neg_sequences) {
    for (i = 0; i < negseqN; ++i) {
      free_seq(negative_sequences[i]);
    }
    free(negative_sequences);
    for (i = 0; i < arraylst_size(options.motif_sources); i++) {
      free_db(neg_dbs[i]);
    }
    free(neg_dbs);
    free_array(negbg_freqs);
    free(negseq_sites.sites);
  }
  cleanup_options(&options);
  DEBUG_MSG(NORMAL_VERBOSE, "Program ends correctly\n");
  return EXIT_SUCCESS;
}
