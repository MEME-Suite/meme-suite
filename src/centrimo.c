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

#include <sys/resource.h>
#include <unistd.h>

const double DEFAULT_PSEUDOCOUNT = 0.1;
const double DEFAULT_SCORE_THRESH = 5.0;
const double DEFAULT_EVALUE_THRESH = 10.0;
const int DEFAULT_MAX_WINDOW = -1;
const double ALPHA = 1.0; // Non-motif specific scale factor.
const char* TEMPLATE_FILENAME = "centrimo_template.html";
const char* SITES_FILENAME = "site_counts.txt";// Name of plain-text sites
const char* HTML_FILENAME = "centrimo.html";// Name of plain-text sites
const char* CENTRIMO_USAGE =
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
  "                               are ignored; default: %.1g\n"
  "     --ethresh <thresh>       evalue threshold for including in results;\n"
  "                               default: %g\n"
  "     --maxwin <window>        maximum width of the central window to\n"
  "                               consider; default: use the sequence length\n"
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
  ALPH_T alphabet;              // Alphabet (DNA only for the moment)

  BOOLEAN_T allow_clobber;      // Allow overwritting of files in output directory.
  BOOLEAN_T scan_both_strands;  // Scan forward and reverse strands

  RBTREE_T *selected_motifs;    // IDs of requested motifs

  char* bg_filename;            // Name of file file containg background freq.
  char* meme_filename;          // Name of file containg motifs.
  char* output_dirname;         // Name of the output directory
  char* seq_filename;           // Name of file containg sequences.

  double score_thresh;          // Minimum value of site score (bits).

  double pseudocount;           // Pseudocount added to motif PSPM.

  double evalue_thresh;         // Don't report results with worse evalue
  double log_evalue_thresh;     // Log of evalue threshold

  int max_window;               // Maximum considered central window size
} CENTRIMO_OPTIONS_T;

typedef struct fraction {
  long numerator;
  long denominator;
} FRACTION_T;


typedef struct stats {
  int sequence_length;
  long total_sites;
  double central_sites;
  int central_window;
  double log_adj_pvalue;
  int allocated;
  FRACTION_T *sites; // there are ((2 * seqlen) - 1) sites
} MOTIF_STATS_T;

typedef struct site {
  int start;
  char strand;
} SEQ_SITE_T;

typedef struct sites {
  double best;
  int allocated;
  int used;
  SEQ_SITE_T *sites;
} SEQ_STATS_T;

#define SCORE_BLOCK 20


/***********************************************************************
 * Find the greatest common divisor of 2 positive numbers where the
 * larger of the two is always the first.
 ***********************************************************************/
static long gcd(long larger, long smaller) {
  long remainder;
  if (smaller == 0) return larger;
  remainder = larger % smaller;
  return gcd(smaller, remainder);
}

/***********************************************************************
 * Simplifies a fraction by moving the sign to the numerator and dividing
 * by the greatest common divisor.
 ***********************************************************************/
static void fraction_simplify(FRACTION_T* dest) {
  int sign;
  long divisor;
  // remove sign
  if (dest->numerator < 0) {
    dest->numerator = -dest->numerator;
    sign = -1;
  } else {
    sign = 1;
  }
  if (dest->denominator < 0) {
    sign = -sign;
    dest->denominator = -dest->denominator;
  }
  // find greatest common divisor
  divisor = (dest->denominator > dest->numerator ? 
      gcd(dest->denominator, dest->numerator) : 
      gcd(dest->numerator, dest->denominator));
  dest->numerator /= divisor;
  dest->denominator /= divisor;
  // reapply sign
  if (sign < 0) dest->numerator = -dest->numerator;
}

/***********************************************************************
 * Sets a destination fraction to the passed numerator and denominator.
 * The denominator must be non-zero.
 ***********************************************************************/
static void fraction_set(FRACTION_T* dest, long numerator, long denominator) {
  assert(denominator != 0);
  if (numerator == 0) denominator = 1;
  dest->numerator = numerator;
  dest->denominator = denominator;
  fraction_simplify(dest);
}

/***********************************************************************
 * Sets a destination fraction to be the same as a source fraction.
 ***********************************************************************/
static void fraction_copy(FRACTION_T* dest, FRACTION_T* source) {
  dest->numerator = source->numerator;
  dest->denominator = source->denominator;
}

/***********************************************************************
 * Adds a source fraction to a destination fraction
 ***********************************************************************/
static void fraction_add(FRACTION_T* dest, FRACTION_T* source) {
  long numerator, denominator;
  numerator = dest->numerator * source->denominator + 
    source->numerator * dest->denominator;
  denominator = source->denominator * dest->denominator;
  fraction_set(dest, numerator, denominator);
}

/***********************************************************************
 * Multiply a destination fraction by a source fraction
 ***********************************************************************/
static void fraction_multiply(FRACTION_T* dest, FRACTION_T* source) {
  long numerator, denominator;
  numerator = dest->numerator * source->numerator;
  denominator = dest->denominator * source->denominator;
  fraction_set(dest, numerator, denominator);
}

/***********************************************************************
 * Divide a destination fraction by a source fraction
 ***********************************************************************/
static void fraction_divide(FRACTION_T* dest, FRACTION_T* source) {
  long numerator, denominator;
  numerator = dest->numerator * source->denominator;
  denominator = dest->denominator * source->numerator;
  fraction_set(dest, numerator, denominator);
}

/***********************************************************************
 * Calculates the approximate value of the fraction
 ***********************************************************************/
static double fraction_value(FRACTION_T* fraction) {
  return (double)fraction->numerator / (double)fraction->denominator;
}

/***********************************************************************
 * Return true if the fraction is zero
 ***********************************************************************/
static BOOLEAN_T fraction_is_zero(FRACTION_T* fraction) {
  return fraction->numerator == 0;
}

/***********************************************************************
 * Compare the two fractions
 ***********************************************************************/
static int fraction_cmp(FRACTION_T* f1, FRACTION_T* f2) {
  if (f1->denominator == f2->denominator) {
    if (f1->numerator < f2->numerator) {
      return -1;
    } else if (f1->numerator == f2->numerator) {
      return 0;
    } else {
      return 1;
    }
  } else {
    if (f1->numerator * f2->denominator < f2->numerator * f1->denominator) {
      return -1;
    } else { //note should not be equal assuming fraction in lowest terms
      return 1;
    }
  }
}

// useful for initialising

/***********************************************************************
  Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(CENTRIMO_OPTIONS_T *options) {
  rbtree_destroy(options->selected_motifs);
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
  const int num_options = 9;
  cmdoption const centrimo_options[] = {
    {"bgfile", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"score", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"ethresh", REQUIRED_VALUE},
    {"maxwin", REQUIRED_VALUE},
    {"norc", NO_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };


  int option_index = 0;

  /* Make sure various options are set to NULL or defaults. */
  options->alphabet = DNA_ALPH;
  options->allow_clobber = TRUE;
  options->scan_both_strands = TRUE;

  options->bg_filename = NULL;
  options->meme_filename = NULL;
  options->output_dirname = "centrimo_out";
  options->seq_filename = NULL;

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
      fprintf(stderr, CENTRIMO_USAGE, DEFAULT_PSEUDOCOUNT, DEFAULT_SCORE_THRESH,
          DEFAULT_EVALUE_THRESH, NORMAL_VERBOSE);
      exit(EXIT_FAILURE);
    }
    if (strcmp(option_name, "bgfile") == 0){
      options->bg_filename = option_value;
    }
    else if (strcmp(option_name, "ethresh") == 0){
      options->evalue_thresh = atof(option_value);
    }
    else if (strcmp(option_name, "maxwin") == 0){
      options->max_window = atoi(option_value);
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
      fprintf(stderr, "Motifs and sequences are both required\n");
    fprintf(stderr, CENTRIMO_USAGE, DEFAULT_PSEUDOCOUNT, DEFAULT_SCORE_THRESH,
        DEFAULT_EVALUE_THRESH, NORMAL_VERBOSE);
    exit(EXIT_FAILURE);
  }

  // Record the input file names
  options->meme_filename = argv[option_index];
  option_index++;
  options->seq_filename = argv[option_index];
  option_index++;

  options->log_evalue_thresh = log(options->evalue_thresh);

  // Set up path values for needed stylesheets and output files.
}

/*************************************************************************
 * Calculate the log odds score for a single motif-sized window.
 *************************************************************************/
static inline BOOLEAN_T score_motif_site(
  ALPH_T alph,
  char *seq,
  PSSM_T *pssm,
  double *score // OUT
) {
  int asize = alph_size(alph, ALPH_SIZE);
  MATRIX_T* pssm_matrix = pssm->matrix;
  double scaled_log_odds = 0.0;

  // For each position in the site
  int motif_position;
  for (motif_position = 0; motif_position < pssm->w; motif_position++) {

    char c = seq[motif_position];
    int aindex = alph_index(alph, c);
    // Check for gaps and ambiguity codes at this site
    if(aindex == -1 || aindex >= asize) return FALSE;

    scaled_log_odds += get_matrix_cell(motif_position, aindex, pssm_matrix);
  }

  *score = get_unscaled_pssm_score(scaled_log_odds, pssm);

  // Handle scores that are out of range
  if ((int) scaled_log_odds >= get_array_length(pssm->pv)) {
    scaled_log_odds = (float)(get_array_length(pssm->pv) - 1);
    *score = scaled_to_raw(scaled_log_odds, pssm->w, pssm->scale, pssm->offset);
  }
  return TRUE;
}

/*************************************************************************
 * Keep track of any sites which have the best score seen
 *************************************************************************/
static void track_site(SEQ_STATS_T* seq_stats, double score, 
    int start, char strand) {
  SEQ_SITE_T *site;
  // don't bother recording worse scores
  if (score < seq_stats->best) return;
  // better scores clear the list
  if (score > seq_stats->best) {
    seq_stats->used = 0;
    seq_stats->best = score;
  }
  // allocate memory on demand
  if (seq_stats->allocated <= seq_stats->used) {
    seq_stats->allocated += SCORE_BLOCK;
    mm_resize(seq_stats->sites, seq_stats->allocated, SEQ_SITE_T);
  }
  // store the site
  site = seq_stats->sites+(seq_stats->used++);
  site->start = start;
  site->strand = strand;
}

/*************************************************************************
 * Calculate and record the log-odds score for each possible motif site in 
 * the sequence.
 *
 * Returns 1 if found a site >= options->score_thresh, 0 otherwise.
 *************************************************************************/
static int score_sequence(
  CENTRIMO_OPTIONS_T *options,
  SEQ_T* sequence,
  PSSM_T*  pssm,
  PSSM_T*  rev_pssm,
  MOTIF_STATS_T* motif_stats,
  SEQ_STATS_T* seq_stats
)
{
  char *raw_seq, *seg;
  int i, L, w, pos;
  double score;
  FRACTION_T count;
  SEQ_SITE_T *site;
  // check we got passed stuff
  assert(options != NULL);
  assert(sequence != NULL);
  assert(pssm != NULL);
  assert(motif_stats != NULL);
  assert(seq_stats != NULL);
  // Score and record each possible motif site in the sequence
  raw_seq = get_raw_sequence(sequence);
  L = get_seq_length(sequence);
  w = pssm->w;
  // check that we can record a count for every position in the sequence
  if (motif_stats->sequence_length != L) {
    die("Sequence lengths not all the same (%d != %d)!\n", L, 
        motif_stats->sequence_length);
  }
  // Reset the sequence stats structure
  seq_stats->best = -BIG;
  seq_stats->used = 0;
  // Read and score each position in the sequence.
  for (i = 0; i < L - w + 1; i++) {
    seg = raw_seq+i;
    // Score and record forward strand
    if (score_motif_site(options->alphabet, seg, pssm, &score)) 
      track_site(seq_stats, score, i, '+');
    // Score and record reverse strand if appropriate.
    if (rev_pssm && score_motif_site(options->alphabet, seg, rev_pssm, &score)) 
      track_site(seq_stats, score, i, '-');
  }
  // Record the position of best site, averaging ties
  // and using position in RC of sequence if site on reverse strand.
  if (seq_stats->used && seq_stats->best >= options->score_thresh) {
    // add 1/n_ties to each tied position's count, 
    // averaging rather than random choice 
    fraction_set(&count, 1, seq_stats->used);
    for (i = 0; i < seq_stats->used; i++) {
      site = seq_stats->sites+i;
      if (site->strand == '+') {
        pos = site->start * 2 + w - 1; // a motif of width 1 can have sites at the first index
      } else {
        pos = (L - (site->start + w)) * 2 + w - 1;
      }
      //record the count
      fraction_add(&(motif_stats->sites[pos]), &count);
    }
    return 1;
  }
  return 0;
}


/*************************************************************************
 *      logev
 * 
 * Compute the log p-value of the extreme value of n independent observations
 * given the (log of) single-trial probability p of the observed extreme and
 * the (log of) n;
 *       if (n*p < 1e-6) pv = n*p
 *       else if (n*p > A) pv = 1.0
 *       else pv = 1 - (1-A)**(n*p/A)
 * where A=1e-6.
 *************************************************************************/
static double logev(double logn, double logp) {
  const double A = 1e-6;
  double lognp;
  lognp = logn + logp;
  if (lognp < LOGMINPROD) {
    return lognp;
  } else if (lognp > LOGMAXPROD) {
    return 0;
  } else {
    return log(1.0 - pow(1.0 - A, exp(lognp - LOGMINPROD)));
  }
}

/*************************************************************************
 * Used by betai
 *************************************************************************/
static double betacf(double a, double b, double x) {
  double qab, qap, qam, c, aa, d, h, m, m2, del;
  double abs_d, abs_c, del_minus_1, abs_del_minus_1;

  const double FPMIN = 1.0e-300;
  const int MAXIT = 100;
  const double EPS = 3.0e-7;

  qab = a+ b;
  qap = a + 1.0;
  qam = a - 1.0;
  c = 1.0;
  d = 1.0 - (qam * x / qap);
  
  abs_d = (d < 0 ? -d : d);
  if (abs_d < FPMIN) d = FPMIN;
  d = 1.0 / d;
  h = d;

  for (m = 1; m <= MAXIT; m++) {
    m2 = 2 * m;
    aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + (aa * d);
    abs_d = (d < 0 ? -d : d);
    if (abs_d < FPMIN) d = FPMIN;
    c = 1.0 + aa / c;
    abs_c = (c < 0 ? -c : c);
    if (abs_c < FPMIN) c = FPMIN;
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));

    d = 1.0 + (aa * d);
    abs_d = (d < 0 ? -d : d);
    if (abs_d < FPMIN) d = FPMIN;
    c = 1.0 + (aa / c);
    abs_c = (c < 0 ? -c : c);
    if (abs_c < FPMIN) c = FPMIN;
    d = 1.0 / d;

    del = d * c;
    h *= del;

    del_minus_1 = del - 1.0;
    abs_del_minus_1 = (del_minus_1 < 0 ? -del_minus_1 : del_minus_1);
    if (abs_del_minus_1 < EPS) break;
  }
  if (m > MAXIT) DEBUG_MSG(QUIET_VERBOSE, 
      "a or b too big or MAXIT too small in betacf\n");

  return h;
}

/*************************************************************************
 * log incomplete beta function
 *************************************************************************/
static double log_betai(double a, double b, double x) {
  double log_bt, thresh;

  if (x < 0 || x > 1) die("Bad x in routine betai\n");
  if (x == 0 || x == 1) {
    log_bt = -1.0e300; // log(0) placeholder
  } else {
    log_bt = lgamma(a + b) - lgamma(a) - lgamma(b) + (a * log(x)) + 
      (b * log(1.0 - x));
  }
  thresh = (a + 1.0) / (a + b + 2);
  if (x < thresh) {
    return log_bt + log(betacf(a, b, x) / a);
  } else {
    return log(1.0 - (exp(log_bt) * betacf(b, a, 1.0 - x) / b));
  }
}

/*************************************************************************
 * Compute the enrichment of a central window
 *************************************************************************/
static double window_enrichment( 
    double log_n_windows_tested, int window, 
    FRACTION_T* window_sites, long total_sites, 
    int bins, int max_bins) {
  // p-value vars
  double log_p_value, log_adj_p_value;
  // calculate the log p-value
  if (fraction_is_zero(window_sites)) {
    log_p_value = 0; // pvalue of 1
  } else {
    double n_trials, n_successes, p_success;
    n_trials = (double)total_sites;
    n_successes = fraction_value(window_sites);
    p_success = (double)bins / (double)max_bins;
    log_p_value = log_betai(n_successes, n_trials - n_successes + 1.0, p_success);
  }
  log_adj_p_value = logev(log_n_windows_tested, log_p_value);
  return log_adj_p_value;
}

/*************************************************************************
 * Compute the enrichment of the central region
 *************************************************************************/
static void compute_enrichment(int max_window, 
    MOTIF_T *motif, MOTIF_STATS_T *stats) {
  FRACTION_T window_counts;
  int middle, window, bins, max_bins, tested, n_win_tested;
  double total_sites, log_n_win_tested, log_adj_p_value;
  // init motif stats
  stats->log_adj_pvalue = BIG;
  stats->central_window = 0;
  stats->central_sites = 0;
  // get the total number of sites
  total_sites = (double)stats->total_sites;
  // get the index of the bin in the center
  middle = stats->sequence_length - 1;
  // get the number of bins that the motif could possibly have landed in
  max_bins = stats->sequence_length - (get_motif_length(motif) - 1);
  // calculate the maximum possible window for this motif
  if (max_window == -1 || max_window > max_bins) max_window = max_bins; //TODO check me
  // calculate the number of tested windows
  n_win_tested = max_window / 2;
  log_n_win_tested = log(n_win_tested);
  // set the counts for the initial window
  if ((get_motif_length(motif) % 2) == (stats->sequence_length % 2)) {
    // note we don't test a window only containing the central bin
    fraction_copy(&window_counts, stats->sites+middle);
    window = 2;
    bins = 3;
  } else {
    fraction_set(&window_counts, 0, 1);
    window = 1;
    bins = 2;
  }
  // find the best window by trying all possible windows
  for (tested = 0; window <= max_window; tested++, bins += 2, window += 2) {
    fraction_add(&window_counts, stats->sites+(middle - window));
    fraction_add(&window_counts, stats->sites+(middle + window));
    // calculate the window p-value
    log_adj_p_value = window_enrichment(log_n_win_tested, window, 
        &window_counts, stats->total_sites, bins, max_bins);
    // check if the p-value is better
    if (log_adj_p_value < stats->log_adj_pvalue) {
      stats->log_adj_pvalue = log_adj_p_value;
      stats->central_window = window;
      stats->central_sites = fraction_value(&window_counts);
    }
  }
  if (tested != n_win_tested) fprintf(stderr, "Tested %d not %d as calculated!\n", tested, n_win_tested);
}


/*************************************************************************
 * Output motif site counts
 *************************************************************************/
static void output_site_counts(FILE *fh, MOTIF_T *motif, 
    MOTIF_STATS_T *stats) {
  int i, w, end;
  char *alt;
  fprintf(fh, "MOTIF\t%s", get_motif_id(motif));
  alt = get_motif_id2(motif);
  if (alt[0]) fprintf(fh, "\t%s", alt);
  fprintf(fh, "\n");
  w = get_motif_length(motif);
  end = stats->allocated - (w - 1);
  for (i = (w - 1); i < end; i += 2) {
    fprintf(fh, "% 6.1f\t%g\n", 
        ((double)(i - stats->sequence_length + 1)) / 2.0, 
        fraction_value(&(stats->sites[i])));
  }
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

/*************************************************************************
 * Entry point for centrimo
 *************************************************************************/
int main(int argc, char *argv[]) {
  CENTRIMO_OPTIONS_T options;
  MOTIF_STATS_T motif_stats;
  SEQ_STATS_T seq_stats;
  SEQ_T** sequences = NULL;
  int seqN, seqlen; // number of sequences
  ARRAY_T* bg_freqs;
  ARRAYLST_T *motifs;
  MREAD_T *mread;
  int i;
  double log_adj_evalue, log_nmotifs;

  memset(&seq_stats, 0, sizeof(SEQ_STATS_T));

  // COMMAND LINE PROCESSING
  process_command_line(argc, argv, &options);

  // load the sequences
  read_sequences(options.alphabet, options.seq_filename, &sequences, &seqN);
  seqlen = (seqN ? get_seq_length(sequences[0]) : 0);

  motif_stats.sequence_length = seqlen;
  motif_stats.allocated = ((2 * seqlen) - 1);
  motif_stats.sites = mm_malloc(sizeof(FRACTION_T) * motif_stats.allocated);

  // set up motif reader
  mread = mread_create(options.meme_filename, OPEN_MFILE);
  mread_set_pseudocount(mread, options.pseudocount);

  // determine background to use
  if (options.bg_filename) { // use the specified source
    mread_set_bg_source(mread, options.bg_filename);
  } else { // calculate the background from the sequences
    ARRAY_T* calculated_bg;
    calculated_bg = calc_bg_from_file(options.alphabet, 
        options.seq_filename, FALSE);
    mread_set_background(mread, calculated_bg);
    free_array(calculated_bg);
  }

  // load the motifs
  motifs = mread_load(mread, NULL);
  // get the background
  bg_freqs = mread_get_background(mread);

  // check the alphabet
  if (mread_get_alphabet(mread) != options.alphabet) {
    die("Expected %s alphabet motifs\n", alph_name(options.alphabet));
  }

  // clean up motif reader
  mread_destroy(mread);

  if (options.scan_both_strands == TRUE) {
    // Set up hash tables for computing reverse complement
    setup_hash_alph(DNAB);
    setalph(0);
    // Correct background by averaging on freq. for both strands.
    average_freq_with_complement(options.alphabet, bg_freqs);
    normalize_subarray(0, alph_size(options.alphabet, ALPH_SIZE), 0.0, bg_freqs);
    calc_ambigs(options.alphabet, FALSE, bg_freqs);
  }

  // Create output directory
  if (create_output_directory(options.output_dirname, options.allow_clobber, 
        (verbosity >= NORMAL_VERBOSE))) {
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }
  // open output files
  char *sites_path;
  FILE *sites_file;
  sites_path = make_path_to_file(options.output_dirname, SITES_FILENAME);
  sites_file = fopen(sites_path, "w");
  // setup html monolith writer
  HTMLWR_T *html;
  JSONWR_T *json;
  json = NULL;
  if ((html = htmlwr_create(get_meme_etc_dir(), TEMPLATE_FILENAME))) {
    htmlwr_set_dest_name(html, options.output_dirname, HTML_FILENAME);
    htmlwr_replace(html, "centrimo_data.js", "data");
    json = htmlwr_output(html);
    if (json == NULL) die("Template does not contain data section.\n");
  } else {
    DEBUG_MSG(QUIET_VERBOSE, "Failed to open html template file.\n");
  }



  /**************************************************************
   * Tally the positions of the best sites for each of the 
   * selected motifs.
   **************************************************************/
  int motif_index = 0;
  int num_motifs = arraylst_size(motifs);
  log_nmotifs = log(num_motifs);
  MOTIF_T *motif = NULL, *rev_motif = NULL;
  PSSM_T *pos_pssm = NULL, *rev_pssm = NULL;
  FRACTION_T max_sites, max_prob;
  if (json) {
    jsonwr_lng_prop(json, "seqlen", seqlen);
    jsonwr_lng_prop(json, "tested", num_motifs);
    jsonwr_property(json, "motifs");
    jsonwr_start_array_value(json);
  }
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    motif = (MOTIF_T *) arraylst_get(motif_index, motifs);

    if (!rbtree_size(options.selected_motifs) || 
        rbtree_find(options.selected_motifs, get_motif_id(motif))) {
      DEBUG_FMT(NORMAL_VERBOSE, "Using motif %s of width %d.\n",  
          get_motif_id(motif), get_motif_length(motif));
      // reset the motif stats
      for (i = 0; i < motif_stats.allocated; i++) 
        fraction_set(motif_stats.sites+i, 0, 1);
      motif_stats.total_sites = 0;
      // create the pssm 
      pos_pssm = make_pssm(bg_freqs, motif);
      // If required, do the same for the reverse complement motif.
      if (options.scan_both_strands) {
        rev_motif = dup_rc_motif(motif);
        rev_pssm = make_pssm(bg_freqs, rev_motif);
      }
      // scan the sequences
      for (i = 0; i < seqN; i++) {
        motif_stats.total_sites += score_sequence(
            &options, sequences[i], pos_pssm, rev_pssm, 
            &motif_stats, &seq_stats);
      }
      // output the plain text site counts
      output_site_counts(sites_file, motif, &motif_stats);
      // calculate the max probability
      fraction_set(&max_sites, 0, 1);
      for (i = 0; i < motif_stats.allocated; i++) {
        if (fraction_cmp(&max_sites, motif_stats.sites+i) < 0) 
          fraction_copy(&max_sites, motif_stats.sites+i);
      }
      fraction_set(&max_prob, 1, motif_stats.total_sites);
      fraction_multiply(&max_prob, &max_sites);
      // compute the best central window
      compute_enrichment(options.max_window, motif, &motif_stats);
      // compute the evalue and check if it passes the threshold
      log_adj_evalue = log_nmotifs + motif_stats.log_adj_pvalue;
      if (json && log_adj_evalue <= options.log_evalue_thresh) {
        int mlen, w, end;
        jsonwr_start_object_value(json);
        jsonwr_str_prop(json, "id", get_motif_id(motif));
        if (*(get_motif_id2(motif))) {
          jsonwr_str_prop(json, "alt", get_motif_id2(motif));
        }
        mlen = get_motif_length(motif);
        jsonwr_lng_prop(json, "len", mlen);
        jsonwr_lng_prop(json, "bin_width", motif_stats.central_window);
        jsonwr_dbl_prop(json, "bin_sites", motif_stats.central_sites);
        jsonwr_lng_prop(json, "total_sites", motif_stats.total_sites);
        jsonwr_dbl_prop(json, "log_pvalue", motif_stats.log_adj_pvalue);
        jsonwr_dbl_prop(json, "max_prob", fraction_value(&max_prob));
        jsonwr_property(json, "sites");
        jsonwr_start_array_value(json);
        w = get_motif_length(motif);
        end = motif_stats.allocated - (w - 1);
        for (i = (w - 1); i < end; i += 2) {
          jsonwr_dbl_value(json, fraction_value(motif_stats.sites+i));
        }
        jsonwr_end_array_value(json);
        jsonwr_end_object_value(json);
      }
      // Free memory associated with this motif.
      free_pssm(pos_pssm);
      free_pssm(rev_pssm);
      destroy_motif(rev_motif);
    } else {
      DEBUG_FMT(NORMAL_VERBOSE, "Skipping motif %s.\n", get_motif_id(motif));
    }

  } // All motifs parsed
  if (json) jsonwr_end_array_value(json);

  // finish writing html file
  if (html) {
    if (htmlwr_output(html) != NULL) {
      die("Found another JSON replacement!\n");
    }
    htmlwr_destroy(html);
  }

  // Clean up.
  fclose(sites_file);


  for (i = 0; i < seqN; ++i) {
    free_seq(sequences[i]); 
  }
  free(sequences);
  free_motifs(motifs);
  free_array(bg_freqs);
  free(motif_stats.sites);
  free(seq_stats.sites);
  cleanup_options(&options);
  free(sites_path);
  return 0;

}
