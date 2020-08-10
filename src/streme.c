//
// STREME -- Sensitive, Thorough, Robust, Efficient Motif Elicitation
//
// TREE BUILD and COUNTING TIME COMPLEXITY:
// N*log(N) in the number of sequences. 
//   (100bp x 1e3, d=10: ?G, 0.07sec)
//   (100bp x 1e4, d=10: 1.6G, 1sec)
//   (100bp x 2e4, d=10: 51M, 2.7sec)	Note: swaps if we don't free BITTABs in branch2
//   (100bp x 1e5, d=10: 343M, 19sec)
//   (100bp x 2e5, d=10: 440M, 45sec)
//   (100bp x 1e6, d=10: 2G, 360sec)
// Linear in the length of sequences (as long as we use INITBITTAB_TLB).
// Constant in maxdepth beyond a certain maxdepth 
//   (depending on the number and length of sequences).
//

#define DEFINE_GLOBALS
#include <stdio.h>
#include <stdarg.h> // for va_start, va_end
#include <getopt.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <libgen.h> // for basename
#include "config.h" // for VERSION
#include "alphabet.h"
#include "banner.h"
#include "utils.h"
#include "inputmultiseq.h"
#include "bates.h"
#include "binomial.h"
#include "fisher_exact.h"
#include "ushuffle.h"
#include "string-list.h"
#include "io.h"
#include "heap.h"
#include "st_symboldef.h"
#include "st_types.h"
#include "st_streetyp.h"
#include "st_spacedef.h"
#include "st_streeacc.h"
#include "st_streemac.h"
#include "st_megabytes.h"
#include "st_streehuge.h"
#include "st_multidef.h"
#include "macros.h"
#include "matrix.h"
#include "motif.h"	// for motif2consensus
#include "xml-out.h"
#include "projrel.h"	// for ARCHIVE_DATE

// Nasty global variable for compare_node_score().
int CURRENT_WIDTH;

// Imported from st_construct.c
Sint constructstree(Suffixtree *stree, SYMBOL *text, Uint textlen);
void freestree(Suffixtree *stree);
// Imported from st_mapfile.c
void mmcheckspaceleak(void);
// Imported from st_space.c
void checkspaceleak(void);
// Imported from st_clock.c
void initclock(void);
double getruntime(void);
double getlasttime(void);
#define PRINTTIME(text) \
{ \
  DEBUG_FMT(NORMAL_VERBOSE, "# %s\t%.2f seconds \t(cumulative %.2f seconds)\n", (text), getlasttime(), getruntime()); \
}

// Maximum allowed width of motifs.
#define MAX_WIDTH 30

// Minimum width of seeds.
#define MIN_SEED_WIDTH 3

// Maximum rounds of nested subset refinement.
#define MAX_ROUNDS 10

// Minimum size of hold-out set.
#define MIN_HO_SIZE 5

// Prior on counts when initializing model.
#define PBM_SEED_PRIOR 0.01 /* "big" prior; used for 0/1 init */
#define PBM_COUNT_PRIOR 0.1
#define SBM_SEED_PRIOR 0.01
#define REF_COUNT_PRIOR 0.1
#define NESTED_COUNT_PRIOR 0.1
#define MEME_BG_PRIOR 1

// Maximum allowed value for mmr. 
// Note: Limit to <= 0.22 for DNA, <= 0.35 for protein.
#define MAX_MMR 0.5

// Size for switching from list to bit table.
#define LISTSIZE 200 

// Size of memory resize chunk for saving all sites.
#define RCHUNK 10000

#define PRINTTREE 0

#define FLOAT_EPS 1e-10

// Objective function types.
typedef enum {DE, CD} OBJFUN_T;

// Motif search type.
typedef enum {SBM, PBM, PBMNS} SRCH_T;

// Saving matches type.
typedef enum {NONE, ZOOPS, PASSING} SAVE_MATCHES_T;

static char *DEFAULT_OUTPUT_DIRNAME = "streme_out";
const OBJFUN_T DEFAULT_OBJFUN = DE;
const SRCH_T DEFAULT_SRCH = SBM;
const int DEFAULT_ALPHABET_TYPE = Dna;
const int DEFAULT_DNA_KMER = 3;
const int DEFAULT_RNA_KMER = 1;
const int DEFAULT_PROT_KMER = 1;
const int DEFAULT_MINWIDTH = 8;
const int DEFAULT_MAXWIDTH = 15;
const int DEFAULT_NEVAL = 25;
const int DEFAULT_NREF = 4;
const int DEFAULT_NITER = 20;
const int DEFAULT_NMOTIFS = 0;		// use pvt
const int DEFAULT_TIME = 0;		// must be >= 0; 0->no limit
const double DEFAULT_PVT = 0.05;
const int DEFAULT_PATIENCE = 3;		// quit after this many consecutive non-significant motifs 
char *DEFAULT_DNA_MMR = "0.143,0.17,0.2,0.22";
char *DEFAULT_RNA_MMR = "0.143,0.17,0.2,0.22";
char *DEFAULT_PROT_MMR = "0.25,0.3,0.35";
const int DEFAULT_MAXNEG = 0;
const double DEFAULT_HOFRACT = 0.10;
const double DEFAULT_MINSCORE = 0;
const int DEFAULT_NSUBSETS = 1;
const int DEFAULT_IGNORE_DEPTH = 5;	// Don't enforce score cutoff below this depth
const int DEFAULT_SEED = 0;
const int DEFAULT_VERBOSITY = NORMAL_VERBOSE;
const double DEFAULT_LOG_PVALUE = 0;

// The alphabets.
char *DNA = "ACGT";
char *RNA = "ACGU";
char *PROTEIN = "ACDEFGHIKLMNPQRSTVWY";

// Functions for converting MEME-style alphabet to st-style.
// Convert alphabet letter or its complement to an index in [0,alen) 
// and convert a letter to its complement.
#define MAX_ALENGTH 256
Uchar ALPH[MAX_ALENGTH+1];
Uchar COMPALPH[MAX_ALENGTH+1];
int ALPHINDEX[MAX_ALENGTH+1];
int COMPINDEX[MAX_ALENGTH+1];
#define I2A(i) ALPH[(i)]
#define A2I(a) ALPHINDEX[(Uint) (a)]
#define C2I(a) COMPINDEX[(Uint) (a)]
#define COMP(a) COMPALPH[(Uint) (a)]

// Compute the maximum allowed errors at a given width
// from the width, maximum mismatch rate and the minimum penalties.
#define MAX_ERRORS(srch_state, w) (w)*(srch_state)->mmr + (srch_state)->model->min_penalty[(w)]

//
// Determine whether the given sequence is a positive or negative,
// and whether it is the input sequence or the reverse complement of the input sequence.
// Returns the number of the input sequence corresponding to seqno (input_seqno) and
// the sequence number of the reverse complement of the given sequence (rc_seqno),
// which may be either the input strand or the (added) rc strand.
#define GET_SEQUENCE_NUMBER_AND_TYPE(multiseq, seqno, on_revcomp, is_negative, input_seqno, rc_seqno) \
{ \
  Uint npos = (multiseq)->npos; \
  Uint nneg = (multiseq)->nneg; \
  Uint ntot = npos + nneg; \
  on_revcomp = ((multiseq)->do_rc && (seqno) >= ntot); \
  /* Get the input sequence number and the reverse-complement sequence number */ \
  if (on_revcomp) { \
    rc_seqno = input_seqno = seqno - ntot; \
  } else { \
    rc_seqno = seqno + ntot; \
  } \
  is_negative = ((input_seqno) >= npos); \
} 

// Determine if a sequence number is the reverse complement
// of an input sequence.
#define IS_SEQUENCE_ON_REVCOMP(multiseq, seqno) \
  ((multiseq)->do_rc && (seqno) >= ((multiseq)->npos + (multiseq)->nneg)) 

// Compute the expected probability under the model of words of each width.
#define COMPUTE_EXP_PR_MODEL(model, multiseq, maxdepth) \
  { \
    int i, j; \
    (model)->exp_pr_model[0] = 1; \
    for (j=0; j<(maxdepth); j++) { \
      double exp_pr_model_x = 0; \
      for (i=0; i<(model)->alen; i++) { \
        double f = (model)->probs[i][j]; \
        double b = (multiseq)->background[i]; \
        exp_pr_model_x += b * f; \
      } \
      (model)->exp_pr_model[j+1] = (model)->exp_pr_model[j] * exp_pr_model_x; \
    } \
  }

// Compute the expected probability under the background of words of each width.
#define COMPUTE_EXP_PR_BKG(multiseq, maxwidth) \
  { \
    int i; \
    double exp_pr_bkg_x = 0; \
    int alen = alph_size_core(alph); \
    (multiseq)->exp_pr_bkg = (double *) malloc((maxwidth + 1) * sizeof(double)); \
    for (i=0; i<alen; i++) exp_pr_bkg_x += (multiseq)->background[i] * (multiseq)->background[i]; \
    (multiseq)->exp_pr_bkg[0] = 1; \
    for (i=1; i<=(maxwidth); i++) { \
      (multiseq)->exp_pr_bkg[i] = (multiseq)->exp_pr_bkg[i-1] * exp_pr_bkg_x; \
    } \
  }

// Create a PENALTY matrix from the PROB matrix.
// First we create a Scaled Odds matrix where
// the entries in each column are 
//     s_a = f_a/b_a,
// scaled to sum to 1.  Then we set penalties to 
//     p_a = 1 - s_a.
#define INIT_PENALTIES(model, background) \
  { \
    int i, j; \
    (model)->min_penalty[0] = 0; \
    for (j=0; j<(model)->width; j++) { \
      double total = 0; \
      for (i=0; i<(model)->alen; i++) { \
        double f_a = (model)->probs[i][j]; \
        double b_a = (background)[i]; \
	total += (model)->penalties[i][j] = f_a/b_a; \
      } \
      double min_penalty = 1; \
      for (i=0; i<(model)->alen; i++) { \
        double s_a = (model)->penalties[i][j] / total; \
        (model)->penalties[i][j] = 1 - s_a; \
        if ((1-s_a) < min_penalty) min_penalty = (1-s_a); \
      } \
      (model)->min_penalty[j+1] = (model)->min_penalty[j] + min_penalty; \
    } \
  }

// Initialize a model PROB and PSSM matrices to a consensus sequence.
#define INIT_PSSM_TO_CONSENSUS(model, consensus, prior, background, order) \
  { \
    int i, j; \
    for (j=0; j<(model)->width; j++) { \
      for (i=0; i<(model)->alen; i++) { \
	  (model)->probs[i][j] = ((consensus[j]) == I2A(i)) ? ((1+(prior)*(background)[i]))/(1+(prior)) : (prior)*(background[i])/(1+(prior)); \
      } \
    } \
    INIT_PSSM_FROM_PROBS((model), (background), (order)); \
    (model)->seed = (consensus); \
  }

// Create a PSSM matrix from the PROB and BACKGROUND matrices.
// If the background order > 0, the odds denominators are all set to 1.0.
#define INIT_PSSM_FROM_PROBS(model, background, order) \
  { \
    int i, j; \
    (model)->min_possible_score = 0; \
    for (j=0; j<w; j++) { \
      double min_possible_score_j = 0; \
      for (i=0; i<(model)->alen; i++) { \
	(model)->pssm[i][j] = ( (order) == 0 ? log((model)->probs[i][j] / (background)[i]) : log((model)->probs[i][j]) ) / log(2); \
	if ((model)->pssm[i][j] < min_possible_score_j) min_possible_score_j = (model)->pssm[i][j]; \
      } \
      (model)->min_possible_score += min_possible_score_j; \
    } \
  }

// Print the PENALTY matrix.
#define PRINT_PENALTIES(srch_state, width, text) \
  { \
    int i, j; \
    fprintf(stderr, "%sPenalties:\n", (text)); \
    for (i=0; i<(srch_state)->model->alen; i++) { \
      for (j=0; j<(width); j++) { \
	fprintf(stderr, " %.3g", (srch_state)->model->penalties[i][j]); \
      } \
      fprintf(stderr, "\n"); \
    } \
  }

// Initialize a MODEL to the given consensus with pseudocounts.
#define INIT_MODEL_TO_CONSENSUS(model, consensus, prior, gamma, background) \
  { \
    int i, j; \
    for (j=0; j<(model)->width; j++) { \
      for (i=0; i<(model)->alen; i++) { \
	(model)->probs[i][j] = ((consensus[j]) == I2A(i)) ? ((1+(prior)*(background)[i]))/(1+(prior)) : (prior)*(background[i])/(1+(prior)); \
      } \
    } \
    (model)->gamma = (gamma); \
    (model)->seed = (consensus); \
    INIT_PENALTIES(model, background); \
  }

// Print the MODEL matrices.
#define PRINT_MODEL(model, text, type) \
  { \
    int i, j; \
    fprintf(stderr, "%s MODEL:\n", (text)); \
    for (i=0; i<(model)->alen; i++) { \
      for (j=0; j<(model)->width; j++) { \
        if ((type) == 0) { \
	  fprintf(stderr, " %.3f", (model)->counts[i][j]); \
        } else if ((type) == 1) { \
	  fprintf(stderr, " %.3f", (model)->probs[i][j]); \
        } else if ((type) == 2) { \
	  fprintf(stderr, " %.3f", (model)->pssm[i][j]); \
        } \
      } \
      fprintf(stderr, "\n"); \
    } \
  }

// Print the MOTIF in MEME format. Prints the
// hold-out p-value in the "P=" field (the "E=" field in MEME output).
// Uses the single-letter consensus for the motif name, prepending "text" and 
// inserting "model->mmr" if "text" is non-null.
#define PRINT_MOTIF(model, motifno, text, stream) \
  { \
    int _i, _j; \
    double m1, e1, prec=1; \
    exp10_logx((model)->test_log_pvalue/log(10), m1, e1, prec); \
    if (text) { \
      fprintf((stream), "MOTIF %s%d-%g-%s\n", (text), (motifno), (model)->mmr, (model)->consensus); \
    } else { \
      fprintf((stream), "MOTIF %d-%s STREME-%d\n", (motifno), (model)->consensus, (motifno)); \
    } \
    fprintf((stream), "letter-probability matrix: alength= %d w= %d nsites= %d P= %3.1fe%+04.0f\n", \
      (model)->alen, (model)->width, (model)->pos_count, m1, e1); \
    for (_j=0; _j<(model)->width; _j++) { \
      for (_i=0; _i<(model)->alen; _i++) { \
        fprintf((stream), " %.6f", (model)->probs[_i][_j]); \
      } \
      fprintf((stream), "\n"); \
    } \
    fprintf((stream), "\n"); \
    fflush(stream); \
  }

//
// Print runtime statistics and information.
//
#define MAX_HOSTNAME 255
#define PRINT_STATS(stream, commandline) \
  { \
    char hostname[MAX_HOSTNAME]; \
    int result = gethostname(hostname, MAX_HOSTNAME); \
    PSTARS(stream); \
    fprintf((stream), "COMMAND:\t%s\n", (commandline)); \
    PSTARS(stream); \
    fprintf((stream), "CPU:\t\t%s\n", (result<0) ? "unknown" : hostname); \
    PSTARS(stream); \
    fprintf((stream), "FINALTIME:\t%.2f seconds\n", getruntime()); \
    PSTARS(stream); \
  }

/*
 get the exponent and mantissa of large numbers expressed as log10(x)
 for printing with prec digits after the decimal point in mantissa
*/
#define exp10_logx(logx, m, e, prec) { \
(e) = floor(logx); \
(m) = pow(10.0, (logx) - (e)); \
  if (m+(.5*pow(10,-prec)) >= 10) { (m) = 1; (e) += 1;} \
}

// 
// Get the corresponding head in the reverse-complement of the sequence.
//
#define get_rc_head(rc_head, multiseq, seqno, pos, node_maxdepth) \
{ \
  int seqstart = (multiseq)->seqstarts[seqno]; \
  int seqlen = (multiseq)->seqlengths[seqno]; \
  int totallength = ((multiseq)->totallength/2); \
  BOOL on_revcomp = IS_SEQUENCE_ON_REVCOMP((multiseq), (seqno)); \
  int rc_seqstart = (on_revcomp) ? seqstart - totallength - 1 : seqstart + totallength + 1; \
  (rc_head) = (multiseq)->sequence + rc_seqstart + (seqlen - (pos) - (node_maxdepth)); \
}

//
// Compute the p-value of a set of sites.
//
#define get_pvalue(log_pvalue, objfun, use_binomial, pos_count, neg_count, npos, nneg, bernoulli, dtc_sum, w, len, text) \
  { \
    if ((objfun) == DE) { \
      (log_pvalue) = (use_binomial) ? \
	/* DE: Binomial Test */ \
	log_betai((pos_count), (neg_count) + 1, (bernoulli)) : \
	/* DE: Fisher Exact Test */ \
	getLogFETPvalue((pos_count), (npos), (neg_count), (nneg), False); \
    } else if ((objfun) == CD) { \
      (log_pvalue) = \
        /* CD: Cumulative Bates distribution */ \
	(pos_count > 0) ? get_dtc_log_pv((dtc_sum)/(pos_count), (pos_count), (w), (len)) : 0; \
    } else { \
      fprintf(stderr, "ERROR: unknown objfun in %s\n", text); \
      exit(EXIT_FAILURE); \
    } \
  }

//
// Set the score of a node for the given weight from the srch_state data.
//
#define SETNODESCORE(srch_state, nodestdptr, w, score) \
  { \
    if ((nodestdptr)->scores == NULL) { \
      int minw = (nodestdptr)->min_width; \
      int maxw = MIN((nodestdptr)->max_width, (srch_state)->maxwidth); \
      (nodestdptr)->scores = (double *) malloc((maxw - minw + 1) * sizeof(double)); \
    } \
    (nodestdptr)->scores[w-minw] = (score); \
  }

//
// Compute the log conditional background probability (lcbp) 
// of the current letter given the Markov background model 
// and subtract it from llr.
//

#define SUBLCBP(word, w, alen, lcbp, bg_order, llr) \
  { \
    int _i, index = 0, a2n = 1, offset = 0; \
    int w0 = (w)>(bg_order) ? (bg_order+1) : (w); \
    for (_i=0; _i<w0; _i++) { \
      if (_i > 0) { \
        a2n *= (alen); \
        offset += a2n; \
        index *= (alen); \
      } \
      index += A2I((word)[(w)-w0+_i]); \
    } \
    index += offset; \
    (llr) -= (lcbp)[index]; \
  }

// Motif Site
typedef struct {
  Uint seqno;		// input sequence number of site
  Uint pos;		// position of site in input sequence
  Uchar strand;		// '-': site is on negative (not input) strand
  BOOL is_positive;	// true if sequence is positive
  double score;		// score of site
  int dtc;		// distance between site center and sequence center
  Uint pos_count;	// number of positive sequences with this site
  Uint neg_count;	// number of negative sequences with this site
  Uint pos_zoops;	// number of positive sequences where this is the best site
  Uint neg_zoops;	// number of negative sequences where this is the best site
  double log_pvalue;	// log p-value of site based on all occurrences (not just ZOOPS)
} Site;

// Motif MODEL.
// MAX_CUST_ALEN = 10 digits + 52 letters + 4 other characters (Resize(name, i+RCHUNK, char) = 66
#define MAX_CUST_ALEN 66
typedef struct {
  ALPH_T *alph;					// the model's alphabet
  Uint alen;					// rows
  Uint width;					// columns
  Uint initial_width;				// initial width of seed node
  Uchar *seed;					// seed string
  Uint width_ref_rank;				// rank of seed among seeds of its width before refinement
  double mmr;					// maximum mismatch rate used
  int iter;					// number of refinement iterations done
  double probs[MAX_CUST_ALEN][MAX_WIDTH+1];	// PSPM
  double pssm[MAX_CUST_ALEN][MAX_WIDTH+1];	// log-odds PSSM
  double counts[MAX_CUST_ALEN][MAX_WIDTH+1];	// counts
  double penalties[MAX_CUST_ALEN][MAX_WIDTH+1];	// error penalties
  double min_penalty[MAX_WIDTH+1];		// penalty of best match of each width
  double exp_pr_model[MAX_WIDTH+1];		// E_bkg[Pr_model(word)]
  double *exp_pr_bkg;				// E_bkg[Pr_bkg(word)]
  double gamma;					// probability that positive sequence has a site
  Uint pos_count;				// best number of positives
  Uint neg_count;				// best number of negatives
  double dtc;					// mean distance from site center to sequence center
  double score_threshold;			// best threshold for separating pos and neg sites
  double min_possible_score;			// the minimum possible score of the PSSM
  double train_log_pvalue;			// best p-value on training set
  double train_ratio;				// ratio of positive to negative counts on training set
  Uint test_pos_count;				// best number of hold-out positives
  Uint test_neg_count;				// best number of hold-out negatives 
  double test_dtc;				// best hold-out mean distance from site center to sequence center
  double test_log_pvalue;			// best p-value on hold out set
  double test_ratio;				// ratio of positive to negative counts on hold-out set
  double wgt_pos_matches;			// PBM approximate positive matches
  double wgt_neg_matches;			// PBM approximate negative matches
  double wgt_dtc;				// PBM approximate mean distance to center
  double wgt_log_pvalue;			// PBM best approximate p-value on training set
  char *consensus;				// single-letter consensus of model
  double elapsed_time;				// elapsed time (seconds) up until now
  Site *matches;				// positive and negative matches to erase
  Uint nmatches;				// length of matches list
} Model;

// To hold current depth and number of errors during MODEL approximate matching.
typedef struct {
  Uint depth;
//FIXME rename "value"?
  double errors;
  double score;
} Modelstate;
DECLAREARRAYSTRUCT(Modelstate);

// Data needed for adding the sequence counts to the suffix tree.
typedef struct {
  Suffixtree *stree;	// the suffix tree
  Multiseq *multiseq;	// the input target sequences
  ArrayBref mother;	// the stack of mother nodes
  ArrayBref ancestor;	// the stack of not-too-deep ancestor nodes
  Uint mindepth;	// minimum node depth to store sequence counts for
  Uint maxdepth;	// maximum node depth to store sequence counts for
  ArrayUint valid_node_indices;// indices of valid nodes in stree->subtreedata
  OBJFUN_T objfun;	// objective function
} Countstate;

// Data needed for searching suffix tree for approximate matches.
typedef struct {
  Suffixtree *stree;	// the suffix tree
  Reference *rootref;	// the root
  Multiseq *multiseq;	// the input training sequences
  Multiseq *test_multiseq;// the input hold-out sequences
  ArrayBref mother;	// the stack of mother nodes
  Uint mindepth;	// minimum node depth to get approximate matches for
  Uint maxdepth;	// maximum node depth to get approximate matches for
  Uint maxwidth;	// maximum width of motifs being searched for
  double mmr;		// allowed mismatches per motif position [0,..1)
  double minscore;	// allowed minimum score for score-based matching
  int ignore_depth;	// ignore minimum score up to this depth for score-based matching
  Uchar *search_word;	// start of word being matched
  Model *model;		// model being matched
  ArrayModelstate modelstate; // stack for depth and errors/score on path prior to current node
  ArraySubtreedataptr matching_nodes[MAX_WIDTH+1];	// node pointers for matching words of different widths
} Searchstate;

// Result data from penalty-based matching, indexed by motif width.
typedef struct {
  double *wgt_log_pvalues;
  double *wgt_pos_matches;
  double *wgt_neg_matches;
  double *wgt_dtc_sum;
} Pbmdata;

// Result data from score-based matching, indexed by motif width.
typedef struct {
  double *log_pvalues;
  double *score_thresholds;
  int *pos_counts;
  int *neg_counts;
} Sbmdata;

// Structure for holding an evaluated seed.
typedef struct {
  Subtreedata *seed;
  int width; 
  double mmr;
  double log_pvalue;
} Evaluatedseed;
DECLAREARRAYSTRUCT(Evaluatedseed);

// Program options.
DECLAREARRAYSTRUCT(double);
typedef struct options {
  char *output_dirname;			// directory for STREME output
  BOOL allow_clobber;			// allow overwrite of directory
  BOOL text_only;			// output text only; don't create directory
  char *posfile;			// positive sequences filename
  char *negfile;			// negative sequences filename
  OBJFUN_T objfun;			// objective function
  SRCH_T srch;				// motif search algorithm
  int kmer;				// preserve k-mers when shuffle sequences
  ALPHABET_T alphabet_type;		// alphabet type (Dna, Rna, Protein, Custom)
  ALPH_T *alph;				// alphabet for dataset 
  char *alph_file;			// custom alphabet file
  int minwidth;				// minimum motif width
  int maxwidth;				// maximum motif width
  int neval;				// number of initial seeds of each width to evaluate
  int nref;				// number of evaluated seeds to refine
  int niter;				// maximum number of refinement iterations/seed
  double pvt;				// p-value threshold for motifs
  int patience;				// quit after this many consecutive non-significant motifs
  int nmotifs;				// number of motifs to find
  double time;				// try to quit before <time> CPU seconds consumed
  char *mmr_string;	                // allowed mismatches per motif position [0,..1)
  int maxneg;				// limit number of negative sequences used
  double hofract;                       // fraction of sequences in hold-out set
  BOOL usepv;				// choose best model based on p-value
  BOOL cand;                            // print candidate motifs of each width
  double minscore;			// minimum score for score-based matching
  int ignore_depth;			// ignore minimum score up to this depth
  int nsubsets;				// number of nested subsets
  int seed;				// random seed for choosing hold-out set
//
  Arraydouble mmr;			// derived options
  FILE *text_output;
  char *commandline;
} STREME_OPTIONS_T;

// For memesuite programs (global).
VERBOSE_T verbosity = NORMAL_VERBOSE;

/*****************************************************************************
 * Print a usage message with an optional reason for failure.
 *****************************************************************************/
static void usage(char *format, ...) {
  va_list argp;
  char *usage =
    "\n"
    "Usage: streme [options]\n"
    "\n"
    "   Options:\n"
    "     --p <filename>           positive sequence file name (required)\n"
    "     --objfun cd|de           objective function (<objfun>)\n"
    "                                de : Differential Enrichment\n"
    "                                cd : Central Distance\n"
    "                              default: de\n"
    "     --n <filename>           negative sequence file name;\n"
    "                              defaults: if --n is not given, then STREME\n"
    "                              creates negative sequences as follows:\n"
    "                                <objfun> = de, shuffle positive sequences\n"
    "                                         = cd, no negative sequences allowed\n"
    "     --kmer <kmer>            shuffle positive sequences preserving k-mers\n"
    "                              and the positions of the non-core characters\n"
    "                              default: %d (DNA), %d (RNA), %d (Protein)\n"
    "     --o <output_dir>         output directory; default: '%s'\n"
    "     --oc <output_dir>        allow overwriting; default: '%s'\n"
    "     --text                   output text only; overrides --o and --oc;\n"
    "                              default: create text, HTML and XML files in <output_dir>\n"
    "     --srch [sbm|pbm|pbmns]   search method for finding motifs (<srch>)\n"
    "                                sbm : score-based matching\n"
    "                                pbm : penalty-based matching\n"
    "                                pbmns : penalty-based matching followed by \n"
    "                                        nested-subset refinement\n"
    "                              default: sbm\n"
    "     --dna                    sequences use standard DNA alphabet (default)\n"
    "     --rna                    sequences use standard RNA alphabet\n"
    "     --protein                sequences use standard protein alphabet\n"
    "     --alph <alph_file>       sequences use alphabet defined in <alph_file>;\n"
    "                              converts to uppercase unless both cases in core\n"
    "     --minw <minwidth>        minimum width for motifs;\n"
    "                              default: %d\n"
    "     --maxw <maxwidth>        maximum width for motifs (must be <= %d);\n"
    "                              default: %d\n"
    "     --neval <neval>          evaluate <neval> seeds of each width;\n"
    "                              default: %d\n"
    "     --nref <nref>            refine <nref> evaluated seeds of each width;\n"
    "                              nref==0 means just evaluate single best seed;\n"
    "                              default: %d\n"
    "     --pvt <pvt>              stop if hold-out set p-value greater than <pvt>\n"
    "                              (see --patience and --hofract, below);\n"
    "                              overrides --nmotifs;\n"
    "                              default: %g\n"
    "     --nmotifs <nmotifs>      stop if <nmotifs> motifs have been output;\n"
    "                              overrides --pvt if > 0;\n"
    "                              default: quit when new motif p-values exceed <pvt>\n"
    "     --patience <patience>    quit after <patience> consecutive motifs exceed <pvt>;\n"
    "                              default: %d\n"
    "     --time <t>               quit before <t> CPU seconds consumed;\n"
    "                              default: no time limit\n"
    "     --hofract <hofract>      fraction of sequences in hold-out set;\n"
    "                              default: %g\n"
    "     --seed <seed>            random seed for shuffling sequences;\n"
    "                              default: %d\n"
    "     --maxneg <maxneg>        max. number of negative sequences to use (0=all);\n"
    "                              default: %d\n"
    "     --usepv                  choose best model using training set p-value;\n"
    "     --useer                  choose best model using training set enrichment ratio;\n"
    "                              default: choose best model using training set p-value\n"
    "     --minscore               (sbm) minimum score to consider;\n"
    "                              default: %g\n"
    "     --ignore_depth           (sbm) ignore minimum score below this depth\n"
    "                              default: %d\n"
    "     --nsubsets               (sbm) number of nested subsets to use in refinement;\n"
    "                              default: %d\n"
    "     --mmr <mmr>              (pbm) comma-separated numbers of allowed mismatches per\n"
    "                              motif position during seed evaluation [0, %g];\n"
    "                              default: %s (DNA, RNA)\n"
    "                                       %s (Protein)\n"
    "     --niter <niter>          (pbm) maximum refinement iterations per seed;\n"
    "                              default: %d\n"
    "     --nowgt                  (pbm) use unweighted site counts for p-values\n"
    "     --cand                   print all candidate motifs of each width\n"
    "                              to TEXT output only;\n"
    "                              default: print only final motifs\n"
    "     --verbosity 1|2|3|4|5    level of diagnostic output (default: %d)\n"
    "     --version                print the program version and exit\n"
    "\n"
    ;
  if (format) {
    fprintf(stderr, "\n");
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
  }
  fprintf(stderr, usage, DEFAULT_DNA_KMER, DEFAULT_RNA_KMER, DEFAULT_PROT_KMER,
    DEFAULT_OUTPUT_DIRNAME, DEFAULT_OUTPUT_DIRNAME, 
    DEFAULT_MINWIDTH, MAX_WIDTH, DEFAULT_MAXWIDTH, DEFAULT_NEVAL, 
    DEFAULT_NREF, DEFAULT_PVT, DEFAULT_PATIENCE,
    DEFAULT_HOFRACT, DEFAULT_SEED, 
    DEFAULT_MAXNEG, 
    DEFAULT_MINSCORE, DEFAULT_IGNORE_DEPTH, DEFAULT_NSUBSETS,
    MAX_MMR, DEFAULT_DNA_MMR, DEFAULT_PROT_MMR, DEFAULT_NITER, 
    DEFAULT_VERBOSITY
  );
  fflush(stderr);
  exit(EXIT_FAILURE);
} // usage

// An easy way of assigning a number to each option.
// Be careful that there are not more than 62 options as otherwise the value
// of '?' will be used.
enum Opts {
  OPT_P, OPT_N, OPT_KMER, OPT_O, OPT_OC, OPT_TEXT, OPT_OBJFUN, OPT_SRCH,
  OPT_DNA, OPT_RNA, OPT_PROTEIN, OPT_ALPH,
  OPT_MINWIDTH, OPT_MAXWIDTH, OPT_NEVAL, OPT_NREF, OPT_NITER, OPT_NMOTIFS, 
  OPT_TIME, OPT_PVT, OPT_PATIENCE, OPT_MMR, OPT_MAXNEG, OPT_HOFRACT, 
  OPT_USEER, OPT_USEPV, OPT_CAND, OPT_SEED, OPT_MINSCORE, OPT_IGNORE_DEPTH,
  OPT_NSUBSETS, OPT_VERBOSITY, OPT_VERSION
};

/***********************************************************************
 Process command line options and return the command line string.
 ***********************************************************************/
static char *process_command_line(int argc, char* argv[], STREME_OPTIONS_T *options) {
  int i;
  struct option streme_options[] = {
    {"p", required_argument, NULL, OPT_P},
    {"n", required_argument, NULL, OPT_N},
    {"kmer", required_argument, NULL, OPT_KMER},
    {"o", required_argument, NULL, OPT_O},
    {"oc", required_argument, NULL, OPT_OC},
    {"text", no_argument, NULL, OPT_TEXT},
    {"objfun", required_argument, NULL, OPT_OBJFUN},
    {"srch", required_argument, NULL, OPT_SRCH},
    {"dna", no_argument, NULL, OPT_DNA},
    {"rna", no_argument, NULL, OPT_RNA},
    {"protein", no_argument, NULL, OPT_PROTEIN},
    {"alph", required_argument, NULL, OPT_ALPH},
    {"minw", required_argument, NULL, OPT_MINWIDTH},
    {"maxw", required_argument, NULL, OPT_MAXWIDTH},
    {"neval", required_argument, NULL, OPT_NEVAL},
    {"nref", required_argument, NULL, OPT_NREF},
    {"niter", required_argument, NULL, OPT_NITER},
    {"nmotifs", required_argument, NULL, OPT_NMOTIFS},
    {"time", required_argument, NULL, OPT_TIME},
    {"pvt", required_argument, NULL, OPT_PVT},
    {"patience", required_argument, NULL, OPT_PATIENCE},
    {"mmr", required_argument, NULL, OPT_MMR},
    {"maxneg", required_argument, NULL, OPT_MAXNEG},
    {"hofract", required_argument, NULL, OPT_HOFRACT},
    {"useer", no_argument, NULL, OPT_USEER},
    {"usepv", no_argument, NULL, OPT_USEPV},
    {"cand", no_argument, NULL, OPT_CAND},
    {"seed", required_argument, NULL, OPT_SEED},
    {"minscore", required_argument, NULL, OPT_MINSCORE},
    {"ignore_depth", required_argument, NULL, OPT_IGNORE_DEPTH},
    {"nsubsets", required_argument, NULL, OPT_NSUBSETS},
    {"verbosity", required_argument, NULL, OPT_VERBOSITY},
    {"version", no_argument, NULL, OPT_VERSION},
    {NULL, 0, NULL, 0} //boundary indicator
  };

  // Set options to defaults.
  memset(options, 0, sizeof(STREME_OPTIONS_T));
  options->output_dirname = DEFAULT_OUTPUT_DIRNAME;
  options->allow_clobber = True;
  options->text_only = false;
  options->posfile = NULL;
  options->negfile = NULL;
  options->objfun = DEFAULT_OBJFUN;
  options->srch = DEFAULT_SRCH;
  options->kmer = -1;			// flags no option given
  options->alphabet_type = DEFAULT_ALPHABET_TYPE;
  options->alph = NULL;
  options->alph_file = NULL;
  options->minwidth = DEFAULT_MINWIDTH;
  options->maxwidth = DEFAULT_MAXWIDTH;
  options->neval = DEFAULT_NEVAL;
  options->nref = DEFAULT_NREF;
  options->niter = DEFAULT_NITER;
  options->nmotifs = DEFAULT_NMOTIFS;
  options->pvt = DEFAULT_PVT;
  options->patience = DEFAULT_PATIENCE;
  options->mmr_string = NULL;		// flags no option given
  INITARRAY(&(options->mmr), double);	// derived option
  options->maxneg = DEFAULT_MAXNEG;
  options->time = DEFAULT_TIME;
  options->hofract = DEFAULT_HOFRACT;
  options->usepv = true;
  options->cand = false;
  options->minscore = DEFAULT_MINSCORE;
  options->ignore_depth = DEFAULT_IGNORE_DEPTH;
  options->nsubsets = DEFAULT_NSUBSETS;
  options->seed = DEFAULT_SEED;
  options->text_output = NULL;
  options->commandline = NULL;

  // Process arguments.
  while (1) {
    int opt = getopt_long_only(argc, argv, "", streme_options, NULL);
    if (opt == -1) break;
    switch (opt) {
      case OPT_O: // Set output directory with no clobber
        options->output_dirname = optarg;
        options->allow_clobber = false;
        break;
      case OPT_OC: // Set output directory with clobber
        options->output_dirname = optarg;
        options->allow_clobber = True;
        break;
      case OPT_TEXT: // Output text only
        options->text_only = True;
        break;
      case OPT_P:
        options->posfile = optarg;
        break;
      case OPT_N:
        options->negfile = optarg;
        break;
      case OPT_OBJFUN:
        if (! strcmp(optarg, "de")) {
          options->objfun = DE;
        } else if (! strcmp(optarg, "cd")) {
          options->objfun = CD;
        } else {
          usage("Unknown value for --objfun (%s)\n", optarg);
        }
        break;
      case OPT_SRCH:
        if (! strcmp(optarg, "sbm")) {
          options->srch = SBM;
        } else if (! strcmp(optarg, "pbm")) {
          options->srch = PBM;
        } else if (! strcmp(optarg, "pbmns")) {
          options->srch = PBMNS;
        } else {
          usage("Unknown value for --srch (%s)\n", optarg);
        }
        break;
      case OPT_KMER:
        options->kmer = atoi(optarg);
        break;
      case OPT_DNA:
        options->alphabet_type = Dna;
        break;
      case OPT_RNA:
        options->alphabet_type = Rna;
        break;
      case OPT_PROTEIN:
        options->alphabet_type = Protein;
        break;
      case OPT_ALPH:
        options->alphabet_type = Custom;
        options->alph_file = optarg;
        break;
      case OPT_MINWIDTH:
        options->minwidth = atoi(optarg);
        break;
      case OPT_MAXWIDTH:
        options->maxwidth = atoi(optarg);
        break;
      case OPT_NEVAL:
        options->neval = atoi(optarg);
        break;
      case OPT_NREF:
        options->nref = atoi(optarg);
        break;
      case OPT_NITER:
        options->niter  = atoi(optarg);
        break;
      case OPT_NMOTIFS:
        options->nmotifs = atoi(optarg);
        if (options->nmotifs > 0) options->pvt = DEFAULT_PVT;
        break;
      case OPT_PVT:
        options->pvt = atof(optarg);
        options->nmotifs = 0;
        break;
      case OPT_PATIENCE:
        options->patience = atoi(optarg);
        break;
      case OPT_TIME:
        options->time = atof(optarg);
        break;
      case OPT_MMR:
	options->mmr_string = optarg;
        break;
      case OPT_MAXNEG:
        options->maxneg = atoi(optarg);	// hidden option
        break;
      case OPT_HOFRACT:
        options->hofract = atof(optarg);
        break;
      case OPT_USEER:
        options->usepv = False;
        break;
      case OPT_USEPV:
        options->usepv = True;	// hidden option
        break;
      case OPT_CAND:
        options->cand = True;
        break;
      case OPT_SEED:
        options->seed = atoi(optarg);
        break;
      case OPT_MINSCORE:
        options->minscore = atof(optarg);
        break;
      case OPT_IGNORE_DEPTH:
        options->ignore_depth = atoi(optarg);
        break;
      case OPT_NSUBSETS:
        options->nsubsets = atoi(optarg);
        break;
      case OPT_VERBOSITY:
        verbosity = atoi(optarg);
        break;
      case OPT_VERSION:
        fprintf(stdout, VERSION "\n");
        exit(EXIT_SUCCESS);
        break;
      case '?':
        usage(NULL);
        break;
      default: // just in case we forget to handle a option
        die("Unhandled option %d", opt);
    }
  }

  // Check that the input is valid.
  if (options->posfile == NULL) {
    usage("You must supply a FASTA file with the positive sequences.");
  }
  if (options->minwidth < 3) {
    usage("The minimum allowed motif width is 3.  minwidth = %d", options->minwidth);
  }
  if (options->maxwidth > MAX_WIDTH) {
    usage("The maximum allowed motif width is %d.  maxwidth = %d", MAX_WIDTH, 
      options->maxwidth);
  }
  if (options->maxwidth < options->minwidth) {
    usage("You must set minwidth < maxwidth.  minwidth = %d, maxwidth = %d\n",
      options->minwidth, options->maxwidth);
  }
  if (options->neval < 1) {
    usage("The value of --neval must be positive.  neval = %d",
      options->neval);
  }
  if (options->pvt <= 0 || options->pvt >= 1) {
    usage("The value of --pvt must be in the range (0, 1).  pvt = %f", options->pvt);
  }
  if (options->nmotifs < 0) {
    usage("The value of --nmotifs may not be negative.  nmotifs = %f", options->nmotifs);
  }
  if (options->time < 0) {
    usage("The value of --time may not be negative.  time = %f", options->time);
  }
  if (options->objfun == CD && options->negfile != NULL) {
    usage("You may not specify a negative sequence file (%s) when using --objfun cd.", options->negfile);
  }
  // Set the MEME-style alphabet and set defaults if they were not given for --kmer and --mmr.
  if (options->alphabet_type == Dna) {
    options->alph = alph_dna();
    if (options->kmer == -1) options->kmer = DEFAULT_DNA_KMER;
    if (options->mmr_string == NULL) options->mmr_string = DEFAULT_DNA_MMR;
  } else if (options->alphabet_type == Rna) {
    options->alph = alph_rna();
    if (options->kmer == -1) options->kmer = DEFAULT_RNA_KMER;
    if (options->mmr_string == NULL) options->mmr_string = DEFAULT_RNA_MMR;
  } else if (options->alphabet_type == Protein) {
    options->alph = alph_protein();
    if (options->kmer == -1) options->kmer = DEFAULT_PROT_KMER;
    if (options->mmr_string == NULL) options->mmr_string = DEFAULT_PROT_MMR;
  } else if (options->alphabet_type == Custom) {
    options->alph = alph_load(options->alph_file, True); // load custom alphabet
    // Die if a MEME-style alphabet did not load successfully.
    if (options->alph == NULL) exit(EXIT_FAILURE);
    // Use DNA defaults for custom alphabets.
    if (options->kmer == -1) options->kmer = DEFAULT_DNA_KMER;
    if (options->mmr_string == NULL) options->mmr_string = DEFAULT_DNA_MMR;
  }
  STRING_LIST_T *mmrs = new_string_list_char_split(',', options->mmr_string);
  int num_mmrs = get_num_strings(mmrs);
  for (i=0; i<num_mmrs; i++) {
    double mmr = atof(get_nth_string(i, mmrs));
    if (mmr < 0 || mmr > MAX_MMR) {
      usage("The allowed range for mmr is [0, %.1f].  mmr = %f", MAX_MMR, mmr);
    }
    PUSHARRAY(&(options->mmr), double, 128, mmr);
  }
  free_string_list(mmrs);
  if (verbosity < 1 || verbosity > 5) {
    usage("The verbosity level must be in the range [1, ..., 5]. verbosity = %d", verbosity);
  }

  // make enough space for all the command line options, with one space between each
  int line_length = 0;
  char *pgm_name = basename(argv[0]);
  for (i = 0; i < argc; i++) line_length += strlen(i == 0 ? pgm_name : argv[i]);
  // add on argc to allow one char per word for separating space + terminal '\0'
  char *commandline = (char*) malloc(sizeof(char)*(line_length+argc));
  int nextpos = 0;
  for (i = 0; i < argc; i++) {
    // been here before? put in a space before adding the next word
    if (nextpos) {
      commandline[nextpos] = ' ';
      nextpos++;
    }
    char *nextword = (i == 0) ? pgm_name : argv[i];
    strcpy(&commandline[nextpos], nextword);
    nextpos += strlen (nextword);
  }
  return(commandline);
} // process_command_line

//
// Print the STREME output header.
//
void print_streme_header(
  ALPH_T *alph,
  BOOL do_rc,
  double *background,
  FILE *stream
) {
  int i; 
  int alen = alph_size_core(alph);

  char *program = "STREME - Sensitive, Thorough, Robust, Efficient Motif Elicitation"; 
  char *info = "For further information on how to interpret please access " SITE_URL ".\n" 
    "To get a copy of the MEME Suite software please access " SOURCE_URL ".\n"; 
  char *cite = 
  "If you use this program in your research, please cite:\n" 
  "\n" 
  "FIXME (article here) 2020.\n"; 
  banner(program, info, cite, stream); 

  if (alph_is_builtin_dna(alph)) { 
    fprintf(stream, "ALPHABET= %s\n", DNA); 
  } else if (alph_is_builtin_rna(alph)) { 
    fprintf(stream, "ALPHABET= %s\n", RNA); 
  } else if (alph_is_builtin_protein(alph)) {
    fprintf(stream, "ALPHABET= %s\n", PROTEIN);
  } else {
    PSTARS(stream);
    alph_print_header(alph, stream);
    PSTARS(stream);
    alph_print(alph, false, stream);
    PSTARS(stream);
  }
  fprintf((stream), "\n");
  fprintf((stream), "strands: %s\n\n", (do_rc) ? "+ -" : "+");
  fprintf((stream), "Background letter frequencies\n");
  for (i=0; i<alen; i++) {
    fprintf((stream), "%c %0.3g ", I2A(i), background[i]);
  }
  fprintf((stream), "\n\n");
  fflush(stream);
} // print_streme_header

//
//  Get a single-letter consensus from a STREME model.
//
char *get_single_letter_consensus(
  Model *model
) {
  int r, c;
  int w = model->width;
  int alength = model->alen;
  ALPH_T *alphabet = model->alph;

  // Create a MEME Suite motif from the STREME model.
  MATRIX_T *probs = allocate_matrix(w, alength);
  if (probs != NULL) {
    for(r=0; r<alength; r++)
      for(c=0; c<w; c++)
        set_matrix_cell(c, r, model->probs[r][c], probs);
  } else {
    fprintf(stderr, "ERROR: Unable to allocate matrix get_single_letter_consensus");
    exit(EXIT_FAILURE);
  }
  MOTIF_T *motif = allocate_motif("", "", alphabet, probs, NULL);

  // Get a string representing the motif consensus.
  STR_T *id_buf = str_create(10);
  str_clear(id_buf);
  motif2consensus(motif, id_buf, True);
  char *motif_id = str_internal(id_buf);
  str_destroy(id_buf, True);

  // Free space.
  free_matrix(probs);
  destroy_motif(motif);

  return(motif_id);
} // get_single_letter_consensus

//
// Append the reverse complement sequences to the end
// of the sequences in a multisequence object.
//
void append_rc_to_multiseq (Multiseq *multiseq)
{
  Uint i, j;
  Uint numofsequences = 2 * multiseq->numofsequences;
  Uint totallength = 2 * multiseq->totallength + 1;
  // Make space for the description pointers
  multiseq->startdesc = ALLOCSPACE(multiseq->startdesc,Uint,numofsequences);
  // Double the size of the sequence (original may be memory mapped).
  multiseq->sequence = realloc(multiseq->sequence, totallength * sizeof(Uchar));
  addspace(multiseq->totallength*sizeof(Uchar));
  Uchar *sequence = multiseq->sequence;
  // Append the reverse complement of the sequences.
  Uchar *original = sequence;
  Uchar *revcomp = sequence + multiseq->totallength;
  for (i=0; i<multiseq->numofsequences; i++) {
    if (i != 0) original++;			// skip separator
    Uint *markposptr = PEEKARRAY(&multiseq->markpos, i, Uint);
    Uint seqstart = original - sequence;
    Uint seqend = (markposptr == NULL) ? multiseq->totallength : *markposptr;
    Uint seqlen = seqend-seqstart;
    // Put in the separator and mark the position.
    PUSHARRAY (&multiseq->markpos, Uint, 128, (Uint) (revcomp - multiseq->sequence));
    *revcomp++ = SEPARATOR;
    for (j=0; j<seqlen; j++) {
      revcomp[seqlen-j-1] = COMP(original[j]);
    }
    original += seqlen;
    revcomp += seqlen;
    // Copy the pointer to the description of the sequence.
    multiseq->startdesc[multiseq->numofsequences + i] = multiseq->startdesc[i];
  }
  multiseq->totallength = totallength;
  multiseq->numofsequences *= 2;
} //append_rc_to_multiseq

//
// Append the negative sequences to the end
// of the positive sequences in a multisequence object.
// If the average length of the negative sequences is longer,
// they are centrally trimmed to have the same average length.
//
void append_to_multiseq(
  Multiseq *multiseq, 		// old sequences
  Multiseq *multiseq2,		// sequences to append
  BOOL is_holdout
) {
  int i;
  Uint numofsequences = multiseq->numofsequences + multiseq2->numofsequences;
  Uint totallength = multiseq->totallength + multiseq2->totallength + 1;
  Uint neglength;

  // Trim the second set of sequences if they are longer (on average).
  double avglen = (multiseq->totallength - multiseq->numofsequences + 1.0) / multiseq->numofsequences;
  double avglen2 = (multiseq2->totallength - multiseq2->numofsequences + 1.0) / multiseq2->numofsequences;
  double trim_fraction = (avglen2 > avglen) ? avglen/avglen2 : 1;
  if (trim_fraction != 1) 
    DEBUG_FMT(NORMAL_VERBOSE, "# Trimming negative %ssequences by %.2f%% to average positive length (%.1f).\n", 
      is_holdout ? "holdout " : "", 100*(1-trim_fraction), avglen);

  // Append the new sequence descriptions.
  Uint index_offset = TOPINDEXARRAY(&(multiseq->descspace), Uchar) + 1;
  Uint new_desc_len = TOPINDEXARRAY(&(multiseq2->descspace), Uchar) + 1;
  for (i=0; i<new_desc_len; i++) {
    Uchar *new_char_ptr = PEEKARRAY(&multiseq2->descspace, i, Uchar);
    PUSHARRAY(&multiseq->descspace, Uchar, 128, *new_char_ptr);
  }
  multiseq->startdesc = ALLOCSPACE(multiseq->startdesc,Uint,numofsequences);
  Uint *startdesc = multiseq->startdesc;
  startdesc += multiseq->numofsequences;
  for (i=0; i<multiseq2->numofsequences; i++) {
    *startdesc++ = multiseq2->startdesc[i] + index_offset;
  }

  // Append the new sequences.
  // Increase the size of the sequence (original may be memory mapped).
  Uchar *sequence = (Uchar *) malloc((totallength) * sizeof(Uchar));
  addspace(totallength*sizeof(Uchar));
  // Copy the old sequence into the new space.
  memcpy(sequence, multiseq->sequence, multiseq->totallength*sizeof(Uchar));
  if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
  multiseq->sequence = sequence;
  sequence += multiseq->totallength;

  // Append a separator after the old sequences and mark it.
  *sequence++ = SEPARATOR;
  PUSHARRAY(&multiseq->markpos, Uint, 128, multiseq->totallength);
  
  // Append the new sequence to the new space, trimming if requested.
  if (trim_fraction == 1) {
    // Not trimming the new sequences.
    memcpy(sequence, multiseq2->sequence, multiseq2->totallength*sizeof(Uchar));
    // Append the markpos for each of the new sequences.
    for (i=0; i<multiseq2->numofsequences-1; i++) {
      PUSHARRAY(&multiseq->markpos, Uint, 128, multiseq->totallength + *(PEEKARRAY(&multiseq2->markpos, i, Uint)) + 1);
    }
    multiseq->neg_length = multiseq2->totallength;
  } else {
    // Trimming the new sequences.
    totallength = multiseq->totallength + 1;
    Uint seqno;
    for (seqno = 0; seqno < multiseq2->numofsequences; seqno++) {
      // Get the a pointer to the sequence and its length.
      Uint seqstart = (seqno == 0) ? 0 : *(PEEKARRAY(&multiseq2->markpos, seqno-1, Uint)) + 1;
      Uint *markposptr = PEEKARRAY(&multiseq2->markpos, seqno, Uint);
      Uint seqend = (markposptr == NULL) ? multiseq2->totallength : *markposptr;
      Uint seqlen = seqend - seqstart;
      Uint trimlen = MAX(1, trim_fraction * seqlen + 0.5);
      // Trim keeping the center of the new sequence and append it.
      Uint offset = (seqlen - trimlen)/2.0;
      memcpy(sequence, multiseq2->sequence + seqstart + offset, trimlen*sizeof(Uchar));
      sequence += trimlen;
      totallength += trimlen;
      // Add a separator and mark it unless this is the last sequence.
      if (seqno < multiseq2->numofsequences-1) {
	*sequence++ = SEPARATOR;
	PUSHARRAY(&multiseq->markpos, Uint, 128, totallength++);
      }
    }
    multiseq->neg_length = totallength - multiseq->totallength - 1;
  }

  multiseq->totallength = totallength;
  multiseq->numofsequences = numofsequences;
} // append_to_multiseq

//
// Create a 0-order background model (frequencies) and
// higher-order background model (log conditional probabilities)
// from all the positive sequences and store them in the multiseq object.
//
void set_multiseq_background(
  STREME_OPTIONS_T *options,
  Multiseq *multiseq,
  ALPH_T *alph,
  BOOL do_rc
) {
  int i;
  Uchar *seq = multiseq->sequence;
  Uint alen = alph_size_core(alph);

  // 
  // Create a MEME-style higher-order background from the positive sequences.
  // Rereads the positive sequence file.
  //
  // Get the tuple frequencies.
  int order = options->kmer-1;
  ARRAY_T *back = get_markov_from_sequences(
    options->posfile,			// all the positive sequences
    &order,
    MEME_BG_PRIOR,
    alph,
    options->alph_file,
    options->alphabet_type,
    do_rc
  );
  //
  // Convert tuple probabilities to conditionals: if word ending at i is "wa"
  //   back[i] = Pr(a | w)
  int bsize = get_array_length(back);
  for (i = 0; i < bsize; i += alen) {
    normalize_subarray(i, alen, 1e-7, back);
  }
  //
  // Save 0-order background model.
  //
  multiseq->background = (double *) malloc(alen * sizeof(double));
  for (i = 0; i < alen ; i++) {
    multiseq->background[i] = get_array_item(i, back);
  }
  //
  // Convert from ARRAY to array of double log_2 values for speed.
  //
  multiseq->lcbp = (double *) malloc(bsize * sizeof(double));
  multiseq->bg_order = order;
  for (i = 0; i < bsize; i++) {
    multiseq->lcbp[i] = log(get_array_item(i, back)) / log(2);
  }

  // Print the 0-order (portion of the) background to standard out.
  DEBUG_MSG(NORMAL_VERBOSE, "# Background:");
  for (i=0; i<alen; i++) DEBUG_FMT(NORMAL_VERBOSE, " %c %.3g", I2A(i), multiseq->background[i]);
  DEBUG_MSG(NORMAL_VERBOSE, "\n");

  // Free the temporary array.
  free_array(back);
} // set_multiseq_background

//
// Add counts to suffix tree: process a leaf.
//
Sint cnt_processleaf(Uint leafnumber, Bref lcpnode, void *info) {
  Countstate *cnt_state = (Countstate *) info;
  double avg_poslen = cnt_state->multiseq->avg_poslen;
  Branchinfo branchinfo;
  Uint nodeheadposition = leafnumber;

  // Get the mother of this leaf.
  Bref *motherptrptr = TOPARRAY(&(cnt_state->mother), Bref);
  Uint motherindex = BRADDR2NUM(cnt_state->stree, *motherptrptr);
  getbranchinfostree(cnt_state->stree, ACCESSDEPTH | ACCESSHEADPOS, &branchinfo, *motherptrptr);
  Uint motherdepth = branchinfo.depth;

  // Get the not-too-deep ancestor of this leaf.
  Bref *ancestorptrptr = TOPARRAY(&(cnt_state->ancestor), Bref);
  getbranchinfostree(cnt_state->stree, ACCESSHEADPOS, &branchinfo, *ancestorptrptr);
  Uint ancestordepth = branchinfo.depth;
  Uint ancestorheadposition = branchinfo.headposition;

  // Get the sequence corresponding to this leaf and set the bit in _seqno_bittab.
  // Keep track of the number of bits currently set.
  Uint seqno = -1;
  Uint pos = -1;
  Uint original_seqno = -1;
  BOOL on_revcomp = False;
  BOOL is_negative = False;
  // Ancestor is not the root and we have a valid leaf.
  if (ancestorptrptr != NULL && leafnumber < cnt_state->stree->textlen) {
    PairUint pp;
    // Convert leafnumber (position in multiseq) to position pair.
    if (pos2pospair(cnt_state->multiseq, &pp, leafnumber) >= 0) {	// bogus result if leafnumber == totallen
      seqno = pp.uint0; 
      pos = pp.uint1;
      Uint subtreeindex = cnt_state->stree->subtreedataindex[ancestorheadposition]; 
      Subtreedata *ancestorstdptr = PEEKARRAY(&(cnt_state->stree->subtreedata), subtreeindex, Subtreedata);

      // Store the positive or negative sequence number in the ancestor node subtree data.
      Uint dummy_seqno;
      original_seqno = seqno;
      GET_SEQUENCE_NUMBER_AND_TYPE(cnt_state->multiseq, seqno, on_revcomp, is_negative, seqno, dummy_seqno);
      Uint npos = cnt_state->multiseq->npos;
      Uint nneg = cnt_state->multiseq->nneg;
      if (! is_negative) {
        // positive sequence
        if (! ISIBITSET(ancestorstdptr->pos_seqno_bittab, seqno)) {
	  SETIBIT(ancestorstdptr->pos_seqno_bittab, seqno);
          if (cnt_state->objfun == CD) {
	    // Add the distance from site to sequence center to the ancestor's sum.
	    // Note that we are assumming all sequences have the same length.
	    // CD: note that only the one site's distance gets counted per sequence.
	    ancestorstdptr->dtc_sum += fabs(pos - avg_poslen/2);
	  }
        }
      } else {
        // negative sequence
        if (! ISIBITSET(ancestorstdptr->neg_seqno_bittab, seqno-npos)) {
	  SETIBIT(ancestorstdptr->neg_seqno_bittab, seqno-npos);
        }
      }

      // Store an entry in the subtreedata if this leaf should
      // be treated like a valid node.
      if (motherdepth < cnt_state->maxdepth) {
	Uchar *head = cnt_state->multiseq->sequence + nodeheadposition;
	// Get the minimum and maximum length of valid words ending in the leaf.
	Uint mindepth = motherdepth+1;
	Uint maxdepth, i;
        Uint totallength = cnt_state->multiseq->totallength;
	// See how deep the first separator is; that is the maxdepth.
	for (i=nodeheadposition, maxdepth=0; i<totallength && maxdepth<cnt_state->maxdepth; maxdepth++, i++) {
	  if (head[maxdepth] == SEPARATOR) break;
	}
	// Create a subtreedata node containing the data for this leaf if it is valid.
	if (maxdepth >= mindepth) {
	  Subtreedata std;
	  std.head = head;
	  std.min_width = mindepth;
	  std.max_width = maxdepth;
	  std.pos_count = is_negative ? 0 : 1;
	  std.neg_count = is_negative ? 1 : 0;
	  std.pos_seqno_bittab = NULL;
	  std.neg_seqno_bittab = NULL;
          std.pos_seqno_list = (Uint *) malloc(sizeof(Uint));
          std.neg_seqno_list = (Uint *) malloc(sizeof(Uint));
          std.pos_seqno_list[0] = is_negative ? -1 : seqno;
          std.neg_seqno_list[0] = is_negative ? seqno-npos : -1;
          std.dtc_sum = 0;
	  get_pvalue(
	    std.log_pvalue,
	    cnt_state->objfun, 
	    cnt_state->multiseq->use_binomial, 
            std.pos_count, 
	    std.neg_count, 
	    npos, 
	    nneg, 
	    cnt_state->multiseq->bernoulli,
	    std.dtc_sum, 
	    maxdepth, 
	    avg_poslen, 
	    "cnt_processleaf"
	  );
	  std.seqno = original_seqno;
	  std.seqpos = pos;
	  if (cnt_state->multiseq->do_rc) {
	    get_rc_head(std.rc_head, cnt_state->multiseq, original_seqno, pos, maxdepth);
	  } else {
	    std.rc_head = NULL;
	  }
          std.scores = NULL;
	  // Push the data for the leaf onto the subtree data stack.
	  PUSHARRAY(&(cnt_state->stree->subtreedata), Subtreedata, 128, std);
	  Uint subtreeindex = TOPINDEXARRAY(&(cnt_state->stree->subtreedata), Subtreedata);
	  // Save the index in the stack in the leaf data index at the leaf number.
	  cnt_state->stree->leafdataindex[leafnumber] = subtreeindex;
	} // valid leaf
 
      } // mother is not too deep

    } // pospair

  } // ancestor is not root

  if (PRINTTREE) {
    // Print the branch with the path (label).
    Uint nodedepth = cnt_state->multiseq->totallength - leafnumber;
    Uint labelstart = nodeheadposition + motherdepth;
    Uint labellength = nodedepth - motherdepth;
    Uchar *label = cnt_state->multiseq->sequence + labelstart;
    fprintf(stderr, "B_%u --'%*.*s'--> L_%u", motherindex, labellength, labellength, label, leafnumber);
    fprintf(stderr, " seqno %d pos %d\n", (int) seqno, (int) pos);
  }

  return(0);
} // cnt_processleaf

//
// Add counts to suffix tree: process a branch1.
//
BOOL cnt_processbranch1(Bref nodeptr, void *info)
{
  Countstate *cnt_state = (Countstate *) info;
  Uint npos = cnt_state->multiseq->npos;
  Uint nneg = cnt_state->multiseq->nneg;
  Branchinfo branchinfo;
  int i;

  // Get the depth and head position for the branch.
  getbranchinfostree(cnt_state->stree, ACCESSDEPTH | ACCESSHEADPOS, &branchinfo, nodeptr);
  Uint nodedepth = branchinfo.depth;
  Uint nodeheadposition = branchinfo.headposition;
  Uchar *head = cnt_state->multiseq->sequence + nodeheadposition;

  // Get the mother of this branch and save it on the mother stack.
  Bref *motherptrptr = TOPARRAY(&(cnt_state->mother), Bref);
  Uint motherindex = BRADDR2NUM(cnt_state->stree, *motherptrptr);
  PUSHARRAY(&(cnt_state->mother), Bref, 128, nodeptr);

  // Store this node on the ancestor stack if it is not too deep.
  // The node is too deep to be an ancestor if:
  //   1) the depth of the mother is >= maxdepth
  //   2) or the path to the mother contains a separator
  // The top node in this stack is where we store counts and the bit table.
  getbranchinfostree(cnt_state->stree, ACCESSDEPTH, &branchinfo, *motherptrptr);
  Uint motherdepth = branchinfo.depth;
  BOOL node_too_deep = False;
  if (motherdepth >= cnt_state->maxdepth) {
    node_too_deep = True;
  } else { 
    // Look for separator leading to mother.
    Uchar *sequence = cnt_state->multiseq->sequence + nodeheadposition;
    for (i=motherdepth-1; i>=0; i--) {
      if (sequence[i] == SEPARATOR) {
        node_too_deep = True;
        break;
      }
    }
  }
  if (! node_too_deep) {
    PUSHARRAY(&(cnt_state->ancestor), Bref, 128, nodeptr);
    // Initialize the numbers of sequences in subtree and the bit table for this node.
    Subtreedata std;
    std.head = NULL;
    std.min_width = 0;
    std.max_width = 0;
    std.pos_count = 0;
    std.neg_count = 0;
    std.dtc_sum = 0;
    INITBITTAB_TLB(std.pos_seqno_bittab, npos);
    std.neg_seqno_bittab = NULL;
    if (nneg) INITBITTAB_TLB(std.neg_seqno_bittab, nneg);
    std.pos_seqno_list = NULL;
    std.neg_seqno_list = NULL;
    std.scores = NULL;
    // Push the subtree data for the node onto the tree's subtree data stack.
    PUSHARRAY(&(cnt_state->stree->subtreedata), Subtreedata, 128, std);
    // Save the index in the stack in the subtree data index at the node's head position.
    cnt_state->stree->subtreedataindex[nodeheadposition] = TOPINDEXARRAY(&(cnt_state->stree->subtreedata), Subtreedata);
  }

  // Print the branch.
  if (PRINTTREE) {
    // Get the ancestor at the top of the stack.
    Bref *ancestorptrptr = TOPARRAY(&(cnt_state->ancestor), Bref);
    Uint ancestorindex = BRADDR2NUM(cnt_state->stree, *ancestorptrptr);
    Uint labelstart = nodeheadposition + motherdepth;
    Uint labellength = nodedepth - motherdepth;
    Uchar *label = cnt_state->multiseq->sequence + labelstart;
    // Get the index of this node.
    Uint nodeindex = BRADDR2NUM(cnt_state->stree, nodeptr); 
    fprintf(stderr, "B_%u --> B_%u '%*.*s'", motherindex, nodeindex, nodedepth, nodedepth, head);
    fprintf(stderr, " ancestor %u\n", ancestorindex);
  }

  return(True);
} // cnt_processbranch1

// 
// Add counts to suffix tree: process a branch2.
//
Sint cnt_processbranch2(Bref nodeptr, void *info)
{
  Countstate *cnt_state = (Countstate *) info;
  Multiseq *multiseq = cnt_state->multiseq;
  double avg_poslen = multiseq->avg_poslen;
  BOOL do_rc = multiseq->do_rc;
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;
  BOOL use_binomial = multiseq->use_binomial;
  double bernoulli  = multiseq->bernoulli;
  Branchinfo branchinfo;
  Uint node_mindepth=0, node_maxdepth=0;
  int i, j, w;
  Uchar *rc_head = NULL;

  // Pop this node off the mother stack.
  (void) POPARRAY(&(cnt_state->mother), Bref);

  // Process this node if it is on the ancestor stack.
  if (*TOPARRAY(&(cnt_state->ancestor), Bref) == nodeptr) {
    // Get the node's head position and depth.
    Uint nodeindex = BRADDR2NUM(cnt_state->stree, nodeptr);
    getbranchinfostree(cnt_state->stree, ACCESSDEPTH | ACCESSHEADPOS, &branchinfo, nodeptr);
    Uint nodedepth = branchinfo.depth;
    Uint nodeheadposition = branchinfo.headposition;
    Uchar *head = multiseq->sequence + nodeheadposition;

    // Compute the numbers of positive and negative sequences in the subtree rooted at the node
    // by counting the numbers of bits that are set.
    Uint subtreeindex = cnt_state->stree->subtreedataindex[nodeheadposition]; 
    Subtreedata *nodestdptr = PEEKARRAY(&(cnt_state->stree->subtreedata), subtreeindex, Subtreedata);
    COUNTBITTAB(nodestdptr->pos_count, nodestdptr->pos_seqno_bittab, npos);
    if (nneg) COUNTBITTAB(nodestdptr->neg_count, nodestdptr->neg_seqno_bittab, nneg);

    // Get the mother of this node and set the node's minimum depth.
    Bref *motherptrptr = TOPARRAY(&(cnt_state->mother), Bref);
    Uint motherdepth = -1;
    if (motherptrptr) {				// Not the root
      getbranchinfostree(cnt_state->stree, ACCESSDEPTH, &branchinfo, *motherptrptr);
      motherdepth = branchinfo.depth;
    }
    node_mindepth = motherdepth + 1;

    //
    // Save the (valid) words corresponding to this node.
    // A node is valid if;
    //   1) it is not the root;
    //   2) it is not deeper than maxdepth
    //   3) no separators up to start of branch
    //   4) it is at least as deep as mindepth
    //
    BOOL node_is_valid = False;

    // Check that node is not root and node is not too deep.
    if (node_mindepth != 0 && node_mindepth <= cnt_state->maxdepth) {
      node_is_valid = True;

      // Check that there is no separator up to start of branch.
      for (i=0; i<=motherdepth && head[i] != SEPARATOR; i++) { /* empty */ }
      if (i <= motherdepth) node_is_valid = False;

      // Get the minimum and maximum depth for valid paths corresponding to this node.
      // Find the position of any separator on the branch label (up to maxdepth).
      for (j=motherdepth; j<nodedepth && j<cnt_state->maxdepth && head[j] != SEPARATOR; j++) { /* empty */ }

      // Set the node's maximum depth to just before the first separator
      // along the path from the head.
      node_maxdepth = j;
      if (node_mindepth > node_maxdepth) node_is_valid = False;

      nodestdptr->min_width = node_mindepth;
      nodestdptr->max_width = node_maxdepth;
      nodestdptr->head = head;

      // Get the corresponding head in the reverse-complement of the sequence.
      if (node_is_valid && do_rc) {
	PairUint pp;
	Uint seqno = 0, pos = 0;
	if (pos2pospair(multiseq, &pp, nodeheadposition) >= 0) {
	  seqno = pp.uint0; 
	  pos = pp.uint1; 
	  get_rc_head(rc_head, multiseq, seqno, pos, node_maxdepth);
	} else {
	  if (head[0] == SEPARATOR) {
	    rc_head = head;
	  } else {
	    fprintf(stderr, "ERROR: Problem with pos2pospair in cnt_processbranch2; nodeheadposition %d.\n", nodeheadposition);
            exit(EXIT_FAILURE);
	  }
	}

	// Store the information in the subtree data struct.
	nodestdptr->seqno = seqno;
	nodestdptr->seqpos = pos;
	nodestdptr->rc_head = rc_head;
      } // do_rc

      // Compute the p-value of valid node and save it in the index if is not to shallow.
      if (node_is_valid && node_maxdepth >= cnt_state->mindepth) {
        get_pvalue(
          nodestdptr->log_pvalue, 
          cnt_state->objfun, 
          use_binomial, 
          nodestdptr->pos_count, 
          nodestdptr->neg_count, 
          npos, 
          nneg, 
          bernoulli, 
          nodestdptr->dtc_sum, 
          node_maxdepth, 
          avg_poslen, 
          "cnt_processbranch2"
        );
	PUSHARRAY(&(cnt_state->valid_node_indices), Uint, 128, subtreeindex);
      }

      if (node_is_valid && PRINTTREE) {
	// Print all the valid words corresponding to the node.
	// These are the valid words ending on the branch leading to it.
	Uint printdepth;
	for (printdepth=node_mindepth; printdepth<=node_maxdepth; printdepth++) {
	  BOOL print_it = False;
	  if (! do_rc) { 
	    print_it = True;
	    fprintf(stderr, "B_%u head '%*.*s' w %u", nodeindex, printdepth, printdepth, head, printdepth);
	  } else {
	    // Get the reverse complement of the head.
	    // Only print the node with the smaller head as they will have the same counts.
            Uchar *rc_word = rc_head + node_maxdepth - printdepth;
	    if (strncmp((char *)head, (char *)rc_word, printdepth) <= 0) {
	      print_it = True;
	      fprintf(stderr, "B_%u head '%*.*s' '%*.*s'", nodeindex, 
                printdepth, printdepth, head, printdepth, printdepth, rc_word);
	      fprintf(stderr, " w %u", printdepth);
	    }
	  }
	  if (print_it) {
	    fprintf(stderr, " headpos %u", nodeheadposition);
	    fprintf(stderr, " pos_count %d npos %u neg_count %d nneg %u log_pvalue %.2f",
	      nodestdptr->pos_count, npos, nodestdptr->neg_count, nneg, nodestdptr->log_pvalue);
	    fprintf(stderr, "\n");
	  }
	} // printdepth
      }

    } // Node is not root and not too deep.

    // Pop the node off the ancestor stack.
    (void) POPARRAY(&(cnt_state->ancestor), Bref);
    // Get this node's not-too-deep ancestor and update its sequence bit table.
    if (! EMPTYARRAY(&(cnt_state->ancestor), Bref)) {
      Bref ancestorptr = *TOPARRAY(&(cnt_state->ancestor), Bref);
      Uint ancestorindex = BRADDR2NUM(cnt_state->stree, ancestorptr);
      // Get the ancestor's head position.
      getbranchinfostree(cnt_state->stree, ACCESSHEADPOS, &branchinfo, ancestorptr);
      Uint ancestorheadposition = branchinfo.headposition;
      // Update the bit table of sequences used for this node's not-too-deep ancestor.
      Uint subtreeindex = cnt_state->stree->subtreedataindex[ancestorheadposition]; 
      Subtreedata *ancestorstdptr = PEEKARRAY(&(cnt_state->stree->subtreedata), subtreeindex, Subtreedata);
      double old_pos_matches, new_pos_matches;
      if (cnt_state->objfun == CD) COUNTBITTAB(old_pos_matches, ancestorstdptr->pos_seqno_bittab, npos);
      ORBITTABS(ancestorstdptr->pos_seqno_bittab, nodestdptr->pos_seqno_bittab, npos);
      if (cnt_state->objfun == CD) COUNTBITTAB(new_pos_matches, ancestorstdptr->pos_seqno_bittab, npos);
      if (nneg) ORBITTABS(ancestorstdptr->neg_seqno_bittab, nodestdptr->neg_seqno_bittab, nneg);

      // Add the sum of the distances from sites to the sequence centers, 
      // weighted by the number of sequences from the node that were new.
      if (cnt_state->objfun == CD) ancestorstdptr->dtc_sum += ((new_pos_matches-old_pos_matches)/nodestdptr->pos_count) * nodestdptr->dtc_sum;

      if (!node_is_valid) {
	FREEBITTAB(nodestdptr->pos_seqno_bittab);
	if (nneg) FREEBITTAB(nodestdptr->neg_seqno_bittab);
	nodestdptr->pos_seqno_bittab = nodestdptr->neg_seqno_bittab = NULL;
      } else {
        // Replace the bit table with a list if it is small.
        if (nodestdptr->pos_count <= LISTSIZE) {
          nodestdptr->pos_seqno_list = (Uint *) malloc(nodestdptr->pos_count * sizeof(Uint));
          LISTBITTAB(nodestdptr->pos_seqno_list, nodestdptr->pos_seqno_bittab, npos);
	  FREEBITTAB(nodestdptr->pos_seqno_bittab);
        }
        if (nneg && nodestdptr->neg_count <= LISTSIZE) {
          nodestdptr->neg_seqno_list = (Uint *) malloc(nodestdptr->neg_count * sizeof(Uint));
          LISTBITTAB(nodestdptr->neg_seqno_list, nodestdptr->neg_seqno_bittab, nneg);
	  FREEBITTAB(nodestdptr->neg_seqno_bittab);
        }
      }
    } // update bit table
  } // process node on ancestor stack

  return(0);
} // cnt_processbranch2

//
// Process a leaf for finding penalty-based approximate matches by DFS.
//
Sint pbm_processleaf(Uint leafnumber, Bref lcpnode, void *info) 
{
  Searchstate *srch_state = (Searchstate *) info;
  int w;

  // Get the current depth and number of mismatches.
  Modelstate *modelstateptr = TOPARRAY(&(srch_state->modelstate), Modelstate);
  Uint curr_depth = modelstateptr->depth;
  double curr_errors = modelstateptr->errors;

  // Ignore leaf if it is too deep.
  if (curr_depth >= srch_state->maxdepth) return(0);

  // Ignore leaf if maximum errors reached already.
  double max_errors = MAX_ERRORS(srch_state, srch_state->maxdepth);
  if (curr_errors > max_errors) return(0);

  // Ignore leaf if it has no subtree data.
  Uint subtreeindex = srch_state->stree->leafdataindex[leafnumber];
  if (subtreeindex == 0) return(0);

  // Get the subtree data for the branch.
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Get the minimum and maximum widths for this node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Push matching nodes for each legal width meeting error limit.
  for (w=minw; w<=maxw; w++) {
    // Add the error penalty to errors. There cannot be a non-alphabetic character here.
    Uint aindex = A2I(nodestdptr->head[w-1]); 
    curr_errors += srch_state->model->penalties[aindex][w-1];
    double max_errors = MAX_ERRORS(srch_state, w);
    if (w >= srch_state->mindepth && w <= srch_state->maxdepth && curr_errors <= max_errors) {
      PUSHARRAY(&(srch_state->matching_nodes[w]), Subtreedataptr, 128, nodestdptr);
    }
  }

  return(0);
} // pbm_processleaf

// Process a branch1 for finding penalty-based approximate matches by DFS.
BOOL pbm_processbranch1(Bref nodeptr, void *info)
{
  Searchstate *srch_state = (Searchstate *) info;
  Branchinfo branchinfo;
  int w;

  // Get the current depth and number of mismatches.
  Modelstate *modelstateptr = TOPARRAY(&(srch_state->modelstate), Modelstate);
  Uint curr_depth = modelstateptr->depth;
  double curr_errors = modelstateptr->errors;

  // Ignore subtree if node is too deep.
  if (curr_depth >= srch_state->maxdepth) return(False);

  // Ignore subtree if maximum errors reached already.
  double max_errors = MAX_ERRORS(srch_state, srch_state->maxdepth);
  if (curr_errors > max_errors) return(False);

  // Get the head position for the branch.
  getbranchinfostree(srch_state->stree, ACCESSHEADPOS, &branchinfo, nodeptr);
  Uint nodeheadposition = branchinfo.headposition;
  Uchar *head = srch_state->multiseq->sequence + nodeheadposition;

  // Ignore subtree if head starts with a separator.
  if (head[0] == SEPARATOR) return(False);

  // Ignore subtree if it has no subtree data.
  Uint subtreeindex = srch_state->stree->subtreedataindex[nodeheadposition];
  if (subtreeindex == 0) return(False);

  // Get the subtree data for the branch.
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Set the minimum and maximum widths for the node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Push the number of mismatches at each word width on to the stack.
  Modelstate modelstate;
  modelstate.depth = curr_depth;
  modelstate.errors = curr_errors;
  // Push one entry on the stack for each position in the branch.
  for (w=minw; w<=maxw; w++) {
    // Add the error penalty to errors. There cannot be a non-alphabetic character here.
    Uint aindex = A2I(nodestdptr->head[w-1]);
    if (aindex == srch_state->model->alen) {
      fprintf(stderr, "Error in pbm_processbranch1: non-alphabetic character '%c' in word.\n", nodestdptr->head[w-1]);
      exit(EXIT_FAILURE);
    }
    modelstate.errors = (curr_errors += srch_state->model->penalties[aindex][w-1]);
    modelstate.depth++;
    PUSHARRAY(&(srch_state->modelstate), Modelstate, 128, modelstate);
  }

  return(True);
} // pbm_processbranch1

// Process a branch2 for finding penalty-based approximate matches by DFS.
Sint pbm_processbranch2(Bref nodeptr, void *info)
{
  Searchstate *srch_state = (Searchstate *) info;
  Branchinfo branchinfo;
  int w;

  // Get the head position for the branch.
  getbranchinfostree(srch_state->stree, ACCESSHEADPOS, &branchinfo, nodeptr);
  Uint nodeheadposition = branchinfo.headposition;
  
  // Get the subtree data for the branch.
  Uint subtreeindex = srch_state->stree->subtreedataindex[nodeheadposition];
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Set the minimum and maximum widths for the node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Pop the depth/errors stack; 1 entry for each position in the node's branch.
  for (w=maxw; w>=minw; w--) {
    Modelstate *modelstate = POPARRAY(&(srch_state->modelstate), Modelstate);
    double max_errors = MAX_ERRORS(srch_state, w);
    // Save the node in the matching_nodes[w] array if it matches the search word prefix of width w.
    if (w >= srch_state->mindepth && w <= srch_state->maxdepth && modelstate->errors <= max_errors) {
      PUSHARRAY(&(srch_state->matching_nodes[w]), Subtreedataptr, 128, nodestdptr);
    }
  }

  return(0);
} // pbm_processbranch2

//
// Process a leaf for finding score-based approximate matches by DFS.
//
Sint sbm_processleaf(Uint leafnumber, Bref lcpnode, void *info) 
{
  Searchstate *srch_state = (Searchstate *) info;
  int w;

  // Get the current depth and score.
  Modelstate *modelstateptr = TOPARRAY(&(srch_state->modelstate), Modelstate);
  Uint curr_depth = modelstateptr->depth;
  double curr_score = modelstateptr->score;

  // Ignore leaf if it is too deep.
  if (curr_depth >= srch_state->maxdepth) return(0);

  // Ignore leaf if minscore not reached.
  if (curr_depth > srch_state->ignore_depth && curr_score < srch_state->minscore) return(0);

  // Ignore leaf if it has no subtree data.
  Uint subtreeindex = srch_state->stree->leafdataindex[leafnumber];
  if (subtreeindex == 0) return(0);

  // Get the subtree data for the branch.
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Get the minimum and maximum widths for this node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Push matching nodes for each legal width meeting score limit.
  int bg_order = srch_state->multiseq->bg_order;
  for (w=minw; w<=maxw; w++) {
    // Add the column score the current score. There cannot be a non-alphabetic character here.
    Uint aindex = A2I(nodestdptr->head[w-1]); 
    curr_score += srch_state->model->pssm[aindex][w-1];
    if (bg_order > 0) SUBLCBP(nodestdptr->head, w, srch_state->model->alen, srch_state->multiseq->lcbp, bg_order, curr_score);
    if (w >= srch_state->mindepth && w <= srch_state->maxdepth && curr_score >= srch_state->minscore) {
      SETNODESCORE(srch_state, nodestdptr, w, curr_score); 
      PUSHARRAY(&(srch_state->matching_nodes[w]), Subtreedataptr, 128, nodestdptr);
    }
  }

  return(0);
} // sbm_processleaf

// Process a branch1 for finding score-based approximate matches by DFS.
BOOL sbm_processbranch1(Bref nodeptr, void *info)
{
  Searchstate *srch_state = (Searchstate *) info;
  Branchinfo branchinfo;
  int w;

  // Get the current depth and score.
  Modelstate *modelstateptr = TOPARRAY(&(srch_state->modelstate), Modelstate);
  Uint curr_depth = modelstateptr->depth;
  double curr_score = modelstateptr->score;

  // Ignore subtree if node is too deep.
  if (curr_depth >= srch_state->maxdepth) return(False);

  // Ignore subtree if minscore not reached.
  if (curr_depth > srch_state->ignore_depth && curr_score < srch_state->minscore) return(0);

  // Get the head position for the branch.
  getbranchinfostree(srch_state->stree, ACCESSHEADPOS, &branchinfo, nodeptr);
  Uint nodeheadposition = branchinfo.headposition;
  Uchar *head = srch_state->multiseq->sequence + nodeheadposition;

  // Ignore subtree if head starts with a separator.
  if (head[0] == SEPARATOR) return(False);

  // Ignore subtree if it has no subtree data.
  Uint subtreeindex = srch_state->stree->subtreedataindex[nodeheadposition];
  if (subtreeindex == 0) return(False);

  // Get the subtree data for the branch.
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Set the minimum and maximum widths for the node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Push the score of each word width on to the stack.
  Modelstate modelstate;
  modelstate.depth = curr_depth;
  modelstate.score = curr_score;
  int bg_order = srch_state->multiseq->bg_order;
  // Push one entry on the stack for each position in the branch.
  for (w=minw; w<=maxw; w++) {
    // Update the score for this width. There cannot be a non-alphabetic character here.
    Uint aindex = A2I(nodestdptr->head[w-1]);
    if (aindex == srch_state->model->alen) {
      fprintf(stderr, "Error in sbm_processbranch1: non-alphabetic character '%c' in word.\n", nodestdptr->head[w-1]);
      exit(EXIT_FAILURE);
    }
    modelstate.score = (curr_score += srch_state->model->pssm[aindex][w-1]);
    if (bg_order > 0) {
      SUBLCBP(nodestdptr->head, w, srch_state->model->alen, srch_state->multiseq->lcbp, bg_order, curr_score);
      modelstate.score = curr_score;
    }
    modelstate.depth++;
    PUSHARRAY(&(srch_state->modelstate), Modelstate, 128, modelstate);
  }

  return(True);
} // sbm_processbranch1

// Process a branch2 for finding score-based approximate matches by DFS.
Sint sbm_processbranch2(Bref nodeptr, void *info)
{
  Searchstate *srch_state = (Searchstate *) info;
  Branchinfo branchinfo;
  int w;

  // Get the head position for the branch.
  getbranchinfostree(srch_state->stree, ACCESSHEADPOS, &branchinfo, nodeptr);
  Uint nodeheadposition = branchinfo.headposition;
  
  // Get the subtree data for the branch.
  Uint subtreeindex = srch_state->stree->subtreedataindex[nodeheadposition];
  Subtreedata *nodestdptr = PEEKARRAY(&(srch_state->stree->subtreedata), subtreeindex, Subtreedata);

  // Set the minimum and maximum widths for the node.
  int minw = nodestdptr->min_width;
  int maxw = MIN(nodestdptr->max_width, srch_state->maxdepth);

  // Pop the depth/score stack; 1 entry for each position in the node's branch.
  for (w=maxw; w>=minw; w--) {
    Modelstate *modelstate = POPARRAY(&(srch_state->modelstate), Modelstate);
    // Save the node in the matching_nodes[w] array if it matches the search word prefix of width w.
    if (w >= srch_state->mindepth && w <= srch_state->maxdepth && modelstate->score >= srch_state->minscore) {
      SETNODESCORE(srch_state, nodestdptr, w, modelstate->score); 
      PUSHARRAY(&(srch_state->matching_nodes[w]), Subtreedataptr, 128, nodestdptr);
    }
  }

  return(0);
} // sbm_processbranch2

// 
// Compare function for sorting Model pointers
// with qsort in increasing order of test_log_pvalue.
// Return <0 >0
// if the second log_pvalue is <, > than the first.
// Break ties using the train_log_pvalue, then the
// gamma.
//
static int compare_model_test_pvalue(
  const void *v1,
  const void *v2
)
{
  const Model *m1 = *(const Model **) v1;
  const Model *m2 = *(const Model **) v2;

  if (m1->test_log_pvalue > m2->test_log_pvalue) {
    return(+1);
  } else if (m1->test_log_pvalue < m2->test_log_pvalue) {
    return(-1);
  } else if (m1->train_log_pvalue > m2->train_log_pvalue) {
    return(+1);
  } else if (m1->train_log_pvalue < m2->train_log_pvalue) {
    return(-1);
  } else if (m1->gamma > m2->gamma) {
    return(-1);
  } else if (m1->gamma < m2->gamma) {
    return(+1);
  } else {
    return(m1-m2);
  }

} // compare_model_test_pvalue

// 
// Compare function for sorting Subtree data pointers
// with qsort in increasing order of log_pvalue.
// Return <0 >0
// if the second log_pvalue is <, > than the first.
// Break ties by preferring wider, more positives.
//
static int compare_node_pvalue(
  const void *v1,
  const void *v2
)
{
  const Subtreedataptr *s1 = (const Subtreedataptr *) v1;
  const Subtreedataptr *s2 = (const Subtreedataptr *) v2;

  if ((*s1)->log_pvalue > (*s2)->log_pvalue) {
    return(+1);
  } else if ((*s1)->log_pvalue < (*s2)->log_pvalue) {
    return(-1);
  } else if ((*s1)->max_width < (*s2)->max_width) {
    return(+1);
  } else if ((*s1)->max_width > (*s2)->max_width) {
    return(-1);
  } else if ((*s1)->pos_count < (*s2)->pos_count) {
    return(+1);
  } else if ((*s1)->pos_count > (*s2)->pos_count) {
    return(-1);
  } else {
    //return(*s1-*s2);
    return(strncmp((char *) (*s1)->head, (char *) (*s2)->head, (*s1)->max_width));
  }
} // compare_node_pvalue

//
// For sorting sites by decreasing score.
// Break ties by placing negative sites first.
//
static int compare_site_score(
  const void *v1,
  const void *v2
)
{
  const Site *s1 = (const Site *) v1;
  const Site *s2 = (const Site *) v2;

  if (fabs(s1->score - s2->score) > FLOAT_EPS) {
    if (s1->score < s2->score) {
      return(+1);
    } else {
      return(-1);
    }
  } else if (s1->is_positive && !s2->is_positive) {
   return(+1);
  } else if (!s1->is_positive && s2->is_positive) {
   return(-1);
  } else {
    return(s1-s2);
  }
} // compare_site_score

// 
// Compare function for sorting Subtree data pointers
// with qsort in decreasing order of score.
// Return <0 >0
// if the second score is >, < than the first.
// Break ties by preferring lower p-values.
//
static int compare_node_score(
  const void *v1,
  const void *v2
)
{
  const Subtreedataptr *s1 = (const Subtreedataptr *) v1;
  const Subtreedataptr *s2 = (const Subtreedataptr *) v2;

  if ((*s1)->scores[CURRENT_WIDTH-(*s1)->min_width] < (*s2)->scores[CURRENT_WIDTH-(*s2)->min_width]) {
    return(+1);
  } else if ((*s1)->scores[CURRENT_WIDTH-(*s1)->min_width] > (*s2)->scores[CURRENT_WIDTH-(*s2)->min_width]) {
    return(-1);
  } else {
    return(compare_node_pvalue(s1, s2));
  }
} // compare_node_score

// Free the Pbmdata struct.
void free_pbmdata(
  Pbmdata *pbmdata
) {
  if (pbmdata) {
    free(pbmdata->wgt_log_pvalues);
    free(pbmdata->wgt_pos_matches);
    if (pbmdata->wgt_neg_matches) free(pbmdata->wgt_neg_matches);
    if (pbmdata->wgt_dtc_sum) free(pbmdata->wgt_dtc_sum);
    free(pbmdata);
  }
} // free_pbmdata

// Free the Sbmdata struct.
void free_sbmdata(
  Sbmdata *sbmdata
) {
  if (sbmdata) {
    free(sbmdata->log_pvalues);
    free(sbmdata->score_thresholds);
    free(sbmdata->pos_counts);
    free(sbmdata->neg_counts);
    free(sbmdata);
  }
} // free_sbmdata

//
// Used penalty-based matching to evaluate (and possibly update) a model.
//
Pbmdata *penalty_based_matching(
  STREME_OPTIONS_T *options,		// the program options
  BOOL update,				// update the MODEL if True
  double curr_wgt_log_pvalue,		// current weighted log_pvalue of MODEL
  Searchstate *srch_state,		// the struct
  Suffixtree *stree,			// the suffix tree
  Pbmdata *pbmdata 			// IN; will initialize if NULL
) {
  int i, j, k, w;
  OBJFUN_T objfun = options->objfun;
  Model *model = srch_state->model;
  Uint minwidth = srch_state->mindepth;
  Uint maxwidth = srch_state->maxdepth;
  ArraySubtreedataptr *matching_nodes = srch_state->matching_nodes;
  Multiseq *multiseq = srch_state->multiseq;
  Reference *rootref = srch_state->rootref;	// the root
  int alen = model->alen;
  double *background = multiseq->background;
  int pos_average_length = ROUND(multiseq->pos_length/multiseq->npos);
  double gamma = model->gamma;
  BOOL do_rc = multiseq->do_rc;
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;
  double avg_poslen = multiseq->avg_poslen;
  double avg_neglen = multiseq->avg_neglen;
  BOOL use_binomial = multiseq->use_binomial;

  // Check that call is legal.
  if (update && minwidth != maxwidth) {
    fprintf(stderr, "ERROR: penalty_based_matching called with update==True but minw (%d) != maxw (%d)\n", 
      minwidth, maxwidth);
    exit(EXIT_FAILURE);
  }

  // Initialize the arrays of matching nodes for each width for the current seed.
  for (w=minwidth; w<=maxwidth; w++) {
    INITARRAY(&(matching_nodes[w]), Subtreedataptr);
  }

  // Search for approximate matches to current word (and its extensions) and save
  // them in srch_state.matching_nodes[w].
  depthfirststree(
    stree,
    rootref,
    &pbm_processleaf,
    &pbm_processbranch1,	// processbranch1
    &pbm_processbranch2,	// processbranch2
    NULL,			// stoptraversal
    NULL,			// stopinfo
    (void *)srch_state 		// holds state of search
  );

  // Create struct to hold return values, indexed by word width.
  if (pbmdata == NULL) {
    Uint overall_maxwidth = options->maxwidth;	// maximum depth ever searched
    pbmdata = (Pbmdata *) malloc(sizeof(Pbmdata));
    pbmdata->wgt_log_pvalues = (double *) malloc((overall_maxwidth+1) * sizeof(double));
    pbmdata->wgt_pos_matches = (double *) malloc((overall_maxwidth+1) * sizeof(double));
    pbmdata->wgt_neg_matches = (objfun == DE) ? (double *) malloc((overall_maxwidth+1) * sizeof(double)) : NULL;
    pbmdata->wgt_dtc_sum = (objfun == CD) ? (double *) malloc((overall_maxwidth+1) * sizeof(double)) : NULL;
  }

  // For convenience.
  double *wgt_log_pvalues = pbmdata->wgt_log_pvalues;	// OUT: log_pvalues based on wgt_pos_ & wgt_neg_ matches for each width
  double *wgt_pos_matches = pbmdata->wgt_pos_matches;	// OUT: number of weighted positive matches for each width
  double *wgt_neg_matches = pbmdata->wgt_neg_matches;	// OUT: number of weighted negative matches for each width
  double *wgt_dtc_sum = pbmdata->wgt_dtc_sum;		// OUT: weighted sum of distance from sites to sequence centers

  // Get E_bkg[Pr_model(word)] for each width (based on probs and background matrices).
  COMPUTE_EXP_PR_MODEL(model, multiseq, maxwidth);

  // Initialize the MODEL counts array to background frequencies if updating model.
  if (update) {
    for (i=0; i<alen; i++) {
      for (j=0; j<maxwidth; j++) {
        model->counts[i][j] = PBM_COUNT_PRIOR * background[i];
      }
    }
  }

  // Create bit tables to record which sequences are already used.
  Uint *pos_seqno_bittab, *neg_seqno_bittab;
  INITBITTAB_TLB(pos_seqno_bittab, npos);
  if (nneg) INITBITTAB_TLB(neg_seqno_bittab, nneg);

  //
  // For each legal width, count the number of positive and negative
  // sequences with an approximate match and compute the p-value.
  // Update the model if requested.
  //
  for (w=minwidth; w<=maxwidth; w++) {
    Uint num_matching_nodes = TOPINDEXARRAY(&(matching_nodes[w]), Subtreedataptr) + 1;

    double pos_sites = npos * (avg_poslen - w + 1);
    double neg_sites = nneg * (avg_neglen - w + 1);
    double bernoulli = use_binomial ? pos_sites / (pos_sites + neg_sites) : -1;

    // Check that there are words of width w.
    if (num_matching_nodes == 0) continue;

    wgt_pos_matches[w] = PBM_COUNT_PRIOR;
    if (wgt_neg_matches) wgt_neg_matches[w] = PBM_COUNT_PRIOR;
    if (objfun == CD) wgt_dtc_sum[w] = 0;
    model->width = w;

    // Clear the bit tables.
    CLEARBITTAB(pos_seqno_bittab, npos);
    if (nneg) CLEARBITTAB(neg_seqno_bittab, nneg);

    // Sort the matching word nodes by their p-values.
    SORTARRAY(&(matching_nodes[w]), Subtreedataptr, compare_node_pvalue);

    // Limit processing to one node per positive or negative sequence.
    // This prevents excessive run time when the motif is very non-specific
    // and has many times more matching nodes than there are sequences.
    if (num_matching_nodes > npos+nneg) num_matching_nodes = npos+nneg;

    // Loop over the matching words in increasing enrichment p-value order,
    // only using one word (at most) from each sequence.
    double pos_matches=0, neg_matches=0;  
    double new_pos_matches, new_neg_matches;
    double added_pos_matches, added_neg_matches, added_dtc_sum;
    wgt_log_pvalues[w] = 0;
    for (i=0; i<num_matching_nodes; i++) {
      Subtreedataptr mnptr = *(PEEKARRAY(&(matching_nodes[w]), i, Subtreedataptr));
      Uchar *word = mnptr->head;

      // Get the counts of (new) sequences that are in this node
      // and update the used sequences.
      if (mnptr->pos_count) {
	if (mnptr->pos_seqno_bittab) {
	  ORBITTABS(pos_seqno_bittab, mnptr->pos_seqno_bittab, npos);
	} else {
	  for (j=0; j<mnptr->pos_count; j++) {
	    SETIBIT(pos_seqno_bittab, mnptr->pos_seqno_list[j]);
	  }
	}
      } // pos_count
      if (mnptr->neg_count) {
	if (mnptr->neg_seqno_bittab) {
	  ORBITTABS(neg_seqno_bittab, mnptr->neg_seqno_bittab, nneg);
	} else {
	  for (j=0; j<mnptr->neg_count; j++) {
	    SETIBIT(neg_seqno_bittab, mnptr->neg_seqno_list[j]);
	  }
	}
      } // neg_count

      COUNTBITTAB(new_pos_matches, pos_seqno_bittab, npos);
      added_pos_matches = new_pos_matches - pos_matches;
      if (nneg) {
        COUNTBITTAB(new_neg_matches, neg_seqno_bittab, nneg);
	added_neg_matches = new_neg_matches - neg_matches;
      }

      // Compute the probability of the word under the model and the background.
      double pr_word = 1;
      for (j=0; j<w; j++) {
        Uint aindex = A2I(word[j]);
        double b = background[aindex];
	double p = model->probs[aindex][j];
	pr_word *= (p == 0) ? b : p;
      }

      // This is the ZOOPS Z_ij; see ismb95 E-step
      // Note: L is the length of the sequence, w the motif width, m = L-w+1.
      // Note: gamma is the probability that a sequence has a site.
      // Note: lambda is the probability that a given position is a site.
      // Note: lambda = gamma / m.
      // Note: Q_i=0 means the sequence has no site.
      // f_j = Pr(X_i|Z_ij=1,theta)*lambda
      //     ~= lambda * Pr(X_ij|theta_1) * Pr(L-w|theta_0)
      // f_0 = Pr(X_i|Q_i=0,theta)*(1-gamma)
      //     ~= (1-gamma) * Pr(L|theta_0)
      // sum_k=1,m f_k = lambda * ( Pr(X_ij|theta_1)*Pr(L-w|theta_0) + (m-1)*Pr(w|theta_1)*Pr(L-w|theta_0) )
      // Z_ij = f_j / ( f_0 + sum_k={1,m} f_k )
      // Divide top and bottom by lambda * Pr(L-w|theta_0) to get:
      // Z_ij ~= Pr(X_ij|theta_1) / ( (1/lambda - m)*Pr(w|theta_0) + Pr(X_ij|theta_1) + (m-1)*Pr(w|theta_1) ) 
      int m = pos_average_length - w + 1;		// (average) number of site positions in sequence
      double lambda = gamma/m;				// Pr any given position contains site
      double pr_w_0 = model->exp_pr_bkg[w];		// Pr(w|theta_0) [expected]
      double pr_w_1 = model->exp_pr_model[w];		// Pr(w|theta_1) [expected]
      double Z_ij = pr_word / ( (1/lambda - m)*pr_w_0 + pr_word + (m-1)*pr_w_1 );
      pos_matches += added_pos_matches;
      neg_matches += added_neg_matches;
      double wgt_pos_count = Z_ij * added_pos_matches;
      double wgt_neg_count = Z_ij * added_neg_matches;
      wgt_pos_matches[w] += wgt_pos_count;
      if (objfun == DE) {
	wgt_neg_matches[w] += wgt_neg_count;
      } else if (objfun == CD) {
	// Add a the dtc_sum of the node to the overall sum for the motif,
	// reducing the node's dtc_sum by the fraction of its
	// its matches that are being used.
	wgt_dtc_sum[w] += mnptr->dtc_sum * wgt_pos_count/mnptr->pos_count;
      }

      // Update the model counts.
      if (update) {
	for (j=0; j<w; j++) {
          Uint aindex = A2I(word[j]);
	  model->counts[aindex][j] += wgt_pos_count;
	} // col
      } // update counts
    } // matching node

    // Compute the (approximate based on wgt) training set p-value.
    get_pvalue(
      wgt_log_pvalues[w], 
      objfun, 
      use_binomial, 
      wgt_pos_matches[w],
      wgt_neg_matches[w], 
      npos+PBM_COUNT_PRIOR, 
      nneg+PBM_COUNT_PRIOR, 
      bernoulli, 
      wgt_dtc_sum[w], 
      w, 
      avg_poslen, 
      "penalty_based_matching"
    );

    // Check that the number of weighted matches is > 0 to avoid
    // gamma == 0 causing log(0) below.
    if (wgt_pos_matches[w] == 0) {
      fprintf(stderr, "ERROR: wgt_pos_matches[%d] == 0 in penalty_based_matching.\n", w); 
      continue;
    }

    // Convert the counts to frequencies if we are updating and the 
    // weighted p-value improved.
    if (update && wgt_log_pvalues[w] < curr_wgt_log_pvalue && wgt_pos_matches[w] >= 1) {
      // update number of iterations of improvement
      model->iter++;				
      // record the approximate p-value on the training set.
      model->wgt_log_pvalue = wgt_log_pvalues[w];
      model->wgt_pos_matches = wgt_pos_matches[w];
      model->wgt_neg_matches = (objfun==DE) ? wgt_neg_matches[w] : 0;
      model->wgt_dtc = (objfun==CD) ? wgt_dtc_sum[w]/wgt_pos_matches[w] : -1;
      // Convert counts to frequencies.
      double nsites = wgt_pos_matches[w];
      if (nsites > 0) {
	for (i=0; i<alen; i++) {
	  for (j=0; j<w; j++) {
	    model->probs[i][j] = model->counts[i][j] / nsites; 
	  } // col
	} // row
	// Restimate gamma.
        double gamma_pseudo = 1;		// A pseudo count to prevent gamma=0.
	gamma = model->gamma = (nsites + gamma_pseudo) / (npos + gamma_pseudo);
        if (gamma >= 1) {gamma = model->gamma = npos/(npos+1.0);}
        // Update the penalty matrix from the model probabilities.
	INIT_PENALTIES(model, srch_state->multiseq->background);
      } else {
        DEBUG_FMT(NORMAL_VERBOSE, "No sites found (nsites: %f).\n", nsites);
      }
    } // update

  } // w

  // Free space.
  FREEBITTAB(pos_seqno_bittab);
  if (nneg) FREEBITTAB(neg_seqno_bittab);
  for (w=minwidth; w<=maxwidth; w++) FREEARRAY(&(matching_nodes[w]), Subtreedataptr);

  return(pbmdata);
} // penalty_based_matching

//
// Used score-based matching to find all the ZOOP sites 
// matching a model with a score of 0 or better.
// Determine the optimal score threshold for the sites.
// Compute the p-value of the model at each width.
//
Sbmdata *score_based_matching(
  STREME_OPTIONS_T *options,		// the program options
  Searchstate *srch_state,		// the struct
  BOOL save_sites			// save the sites in the model
) {
  int i, j, k, w;
  OBJFUN_T objfun = options->objfun;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Model *model = srch_state->model;
  Uint minwidth = srch_state->mindepth;
  Uint maxwidth = srch_state->maxdepth;
  ArraySubtreedataptr *matching_nodes = srch_state->matching_nodes;
  Multiseq *multiseq = srch_state->multiseq;
  Reference *rootref = srch_state->rootref;	// the root
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;
  Uint ntot = npos + nneg;
  double avg_poslen = multiseq->avg_poslen;
  double avg_neglen = multiseq->avg_neglen;
  BOOL use_binomial = multiseq->use_binomial;

  // Check for valid call.
  if (save_sites && minwidth != maxwidth) {
    fprintf(stderr, "ERROR: score_based_matching called illegally.\n");
    exit(1);
  }

  // Initialize the arrays of matching nodes for each width for the current model.
  for (w=minwidth; w<=maxwidth; w++) {
    INITARRAY(&(matching_nodes[w]), Subtreedataptr);
  }

  // Search for approximate matches to current model and save
  // them in srch_state.matching_nodes[w].
  depthfirststree(
    stree,
    rootref,
    &sbm_processleaf,
    &sbm_processbranch1,	// processbranch1
    &sbm_processbranch2,	// processbranch2
    NULL,			// stoptraversal
    NULL,			// stopinfo
    (void *)srch_state 		// holds state of search
  );

  // Create the array of sites array and struct to hold return values, indexed by word width.
  Uint overall_maxwidth = options->maxwidth;	// maximum depth ever searched
  Site **sites = (Site **) malloc((overall_maxwidth+1) * sizeof(Site *));
  int *nsites = (int *) malloc((overall_maxwidth+1) * sizeof(int));
  Sbmdata *sbmdata = (Sbmdata *) malloc(sizeof(Sbmdata));
  sbmdata->log_pvalues = (double *) malloc((overall_maxwidth+1) * sizeof(double));
  sbmdata->score_thresholds = (double *) malloc((overall_maxwidth+1) * sizeof(double));
  sbmdata->pos_counts = (int *) malloc((overall_maxwidth+1) * sizeof(int));
  sbmdata->neg_counts = (int *) malloc((overall_maxwidth+1) * sizeof(int));
  for(i=0; i<=overall_maxwidth; i++) {
    nsites[i] = 0;
    sbmdata->log_pvalues[i] = 1;
    sbmdata->score_thresholds[i] = -1;
    sbmdata->pos_counts[i] = sbmdata->neg_counts[i] = -1;
  }

  // Create bit tables to record which sequences are already used.
  Uint *pos_seqno_bittab, *neg_seqno_bittab;
  INITBITTAB_TLB(pos_seqno_bittab, npos);
  if (nneg) INITBITTAB_TLB(neg_seqno_bittab, nneg);

  //
  // For each legal width, identify the ZOOPS sites and compute the p-value.
  //
  for (w=minwidth; w<=maxwidth; w++) {
    Uint num_matching_nodes = TOPINDEXARRAY(&(matching_nodes[w]), Subtreedataptr) + 1;
    double pos_sites = npos * (avg_poslen - w + 1);
    double neg_sites = nneg * (avg_neglen - w + 1);
    double bernoulli = use_binomial ? pos_sites / (pos_sites + neg_sites) : -1;

    // Create array for the ZOOPS sites of width w.
    sites[w] = (Site *) malloc((ntot+1) * sizeof(Site));
    nsites[w] = 0;

    // Check that there are words of width w.
    if (num_matching_nodes == 0) {
       model->matches = NULL;
       model->nmatches = 0;
      continue;
    }

    // Clear the bit tables.
    CLEARBITTAB(pos_seqno_bittab, npos);
    if (nneg) CLEARBITTAB(neg_seqno_bittab, nneg);

    // Sort the matching word nodes by their scores.
    CURRENT_WIDTH = w;		// Nasty global.  Not thread safe.
    SORTARRAY(&(matching_nodes[w]), Subtreedataptr, compare_node_score);

    // Limit processing to one node per positive or negative sequence.
    // This prevents excessive run time when the motif is very non-specific
    // and has many times more matching nodes than there are sequences.
    if (num_matching_nodes > ntot) num_matching_nodes = ntot;

    //
    // Identify ZOOPS sites for the motif of this width.
    //
    int pos_matches=0, neg_matches=0, new_pos_matches, new_neg_matches;
    int added_pos_matches, added_neg_matches;
    // Loop over the matching nodes by decreasing score.
    for (i=0; i<num_matching_nodes; i++) {
      Subtreedataptr mnptr = *(PEEKARRAY(&(matching_nodes[w]), i, Subtreedataptr));
      Uchar *word = mnptr->head;

      // Get the counts of (new) sequences that are in this node
      // and update the used sequences.
      if (mnptr->pos_count) {
	if (mnptr->pos_seqno_bittab) {
	  ORBITTABS(pos_seqno_bittab, mnptr->pos_seqno_bittab, npos);
	} else {
	  for (j=0; j<mnptr->pos_count; j++) {
	    SETIBIT(pos_seqno_bittab, mnptr->pos_seqno_list[j]);
	  }
	}
      } // pos_count
      if (mnptr->neg_count) {
	if (mnptr->neg_seqno_bittab) {
	  ORBITTABS(neg_seqno_bittab, mnptr->neg_seqno_bittab, nneg);
	} else {
	  for (j=0; j<mnptr->neg_count; j++) {
	    SETIBIT(neg_seqno_bittab, mnptr->neg_seqno_list[j]);
	  }
	}
      } // neg_count
      COUNTBITTAB(new_pos_matches, pos_seqno_bittab, npos);
      added_pos_matches = new_pos_matches - pos_matches;
      if (nneg) {
        COUNTBITTAB(new_neg_matches, neg_seqno_bittab, nneg);
	added_neg_matches = new_neg_matches - neg_matches;
      }
      pos_matches += added_pos_matches;
      neg_matches += added_neg_matches;

      // Skip this node if it is not a ZOOPS site.
      if (added_pos_matches == 0 && added_neg_matches == 0) continue;

      // Add this site to the list for this width.
      Site *site = &(sites[w][nsites[w]++]);
      site->seqno = mnptr->seqno;
      site->pos = mnptr->seqpos;
      site->strand = '+';		  		// strand is always positive
      site->is_positive = (added_pos_matches > 0);	// at least one positive ZOOPS site
      site->score = mnptr->scores[w-mnptr->min_width];
      site->dtc = mnptr->dtc_sum;
      site->pos_count = mnptr->pos_count;
      site->neg_count = mnptr->neg_count;
      site->pos_zoops = added_pos_matches;
      site->neg_zoops = added_neg_matches;
      site->log_pvalue = mnptr->log_pvalue;
//FIXME: might need to save pos_count and neg_count here for CD mode.

    } // matching node

    // Sort the sites by score, placing tied sites that have neg_zoops > 0 first.
    qsort(sites[w], nsites[w], sizeof(Site), compare_site_score);

    //
    // Get the optimum score threshold and compute the p-value for this width.
    //
    double log_pvalue, best_log_pvalue=0, best_score_threshold=0;
    int best_pos_matches=0, best_neg_matches=0;
    pos_matches = neg_matches = 0;
    for (i=0; i<nsites[w]; i++) {
      Site *site = &(sites[w][i]);
      // Update the counts of sequences for which this is a ZOOPS site.
      pos_matches += site->pos_zoops;
      neg_matches += site->neg_zoops;
      // Compute the p-value and save the state if it is the best so far.
      log_pvalue = 0;
      if (objfun == CD) {
        fprintf(stderr, "ERROR: need to implement score_based_matching for CD.\n");
        exit(1);
      } else if (objfun == DE) {
	// DE:
        // Only compute the p-value when at the end of a run of
        // sites with the same score.
        // Since sites with positive sequences come last in runs,
        // p-value can't improve if last site in run is not positive.
	if ( site->is_positive &&
          (
	    i==nsites[w]-1 || // last site
	    fabs(site->score - (site+1)->score) > FLOAT_EPS
          )
	) {
	  get_pvalue(log_pvalue, objfun, use_binomial, pos_matches, neg_matches, npos, nneg, bernoulli, 0, 0, 0, "score_based_matching");
	}
      } // DE

      // Update if the pvalue improved.
      if (log_pvalue < best_log_pvalue) {
        best_score_threshold = site->score;
        best_log_pvalue = log_pvalue;
        best_pos_matches = pos_matches;
        best_neg_matches = neg_matches;
      }

    } // nsites

    // Set the return values in the model.
    model->score_threshold = best_score_threshold;
    model->train_log_pvalue = best_log_pvalue;
    model->pos_count = best_pos_matches;
    model->neg_count = best_neg_matches;
    model->train_ratio = (model->pos_count+1.0)/(model->neg_count+1);
    if (save_sites) {
      // Return the sites.
      model->matches = sites[w];
      model->nmatches = nsites[w];
    } else {
      // Free the sites of width w if we are not returning them.
      free(sites[w]);
    }

    // Update the return data.
    sbmdata->log_pvalues[w] = best_log_pvalue;
    sbmdata->score_thresholds[w] = best_score_threshold;
    sbmdata->pos_counts[w] = best_pos_matches;
    sbmdata->neg_counts[w] = best_neg_matches;
  } // w

  // Free space.
  FREEBITTAB(pos_seqno_bittab);
  if (nneg) FREEBITTAB(neg_seqno_bittab);
  for (w=minwidth; w<=maxwidth; w++) FREEARRAY(&(matching_nodes[w]), Subtreedataptr);
  free(sites);
  free(nsites);

  return(sbmdata);
} // score_based_matching

//
// Shuffle the letters of each of the sequences
// preserving k-mer frequencies and the positions of
// the fixed character.
//
void shuffle_multiseq(
  Multiseq *multiseq,			// multiseq to shuffle
  int kmer,				// preserve frequencies of k-mers
  Uchar fixed				// the character to fix locations of
) {
  int seqno, i, j;

  // Get arrays of sequence starts and lengths and record the maximum length.
  Uint *seqstarts = (Uint *) malloc(multiseq->numofsequences * sizeof(Uint));
  Uint *seqlengths = (Uint *) malloc(multiseq->numofsequences * sizeof(Uint));
  Uint maxlength = 0;
  for (seqno=0; seqno < multiseq->numofsequences; seqno++) {
    // Get the a pointer to the sequence and its length.
    seqstarts[seqno] = (seqno == 0) ? 0 : *(PEEKARRAY(&multiseq->markpos, seqno-1, Uint)) + 1;
    Uint *markposptr = PEEKARRAY(&multiseq->markpos, seqno, Uint);
    Uint seqend = (markposptr == NULL) ? multiseq->totallength : *markposptr;
    seqlengths[seqno] = seqend - seqstarts[seqno];
    if (seqlengths[seqno] > maxlength) maxlength = seqlengths[seqno];
  }

  // Shuffle each sequence.
  Uchar *shuffled = (Uchar *) malloc(maxlength * sizeof(Uchar));
  for (seqno=0; seqno < multiseq->numofsequences; seqno++) {
    Uint seqstart = seqstarts[seqno];
    Uint seqlen = seqlengths[seqno];
    Uchar *original = multiseq->sequence + seqstart;
    ushuffle((char *) original, (char *) shuffled, seqlen, kmer);
    for (i=0, j=0; i<seqlen; i++) {
      // Advance to non-fixed character in shuffled seq.
      while (j<seqlen && shuffled[j]==fixed) j++;
      if (original[i] == fixed) {
        /* NOOP */ 			// fix the position of the fixed character
      } else {
        original[i] = shuffled[j++];	// copy shuffled character
      }
    }
  }

  // Free space.
  free(shuffled);
  free(seqstarts);
  free(seqlengths);
} // shuffle_multiseq

//
// Split a multiseq into two parts.
// Does not handle the descriptors.
//
void split_multiseq(
  Multiseq *multiseq,			// multiseq to divide
  Multiseq *multiseq1,			// main set
  Multiseq *multiseq2,			// hold-out set
  double fraction 			// put first fraction in multiseq1
) {
  Uint seqno;

  // multiseq1 is the first fraction of the sequences.
  INITARRAY(&(multiseq1->markpos), Uint);
  multiseq1->startdesc = multiseq->startdesc;
  INITARRAY(&(multiseq1->descspace), Uchar);
  multiseq1->numofsequences = multiseq->numofsequences * fraction;
  Uint *markposptr = PEEKARRAY(&multiseq->markpos, multiseq1->numofsequences, Uint);
  multiseq1->totallength = *markposptr;
  multiseq1->sequence = multiseq->sequence;
  multiseq1->rcsequence = NULL;
  multiseq1->originalsequence = NULL;
  // multiseq2 is the remainder of the sequences.
  INITARRAY(&(multiseq2->markpos), Uint);
  multiseq2->startdesc = multiseq->startdesc + multiseq1->numofsequences;
  INITARRAY(&(multiseq2->descspace), Uchar);
  multiseq2->numofsequences = multiseq->numofsequences - multiseq1->numofsequences;
  multiseq2->totallength = multiseq->totallength - multiseq1->totallength;
  multiseq2->sequence = multiseq->sequence + multiseq1->totallength;
  multiseq2->rcsequence = NULL;
  multiseq2->originalsequence = NULL;

  // There is no mark after final sequence.
  for (seqno=0; seqno<multiseq->numofsequences-1; seqno++) {
    Multiseq *dest = (seqno < multiseq1->numofsequences) ? multiseq1 : multiseq2;
    Uint *pos = PEEKARRAY(&multiseq->markpos, seqno, Uint);
    PUSHARRAY(&dest->markpos, Uint, 128, *pos);
  }
} // split_multiseq

//
// Read in positive and negative sequences.
// Non-core letters are converted to SEPARATOR.
// Create negative sequences by shuffling in none given.
//
// Returns a Multiseq object containing:
//	Pos
//	Neg
//	[ RC(Pos)
//	  RC(Neg)
//      ]
//
Multiseq *read_pos_neg_seqs(
  STREME_OPTIONS_T *options,
  BOOL do_rc,				// append reverse complement of pos+neg sequences
					// negative sequences by shuffling positive sequences
  Multiseq **test_multiseq_ptr		// hold-out set
) {
  char *posfile = options->posfile;	// name of FASTA file with positive sequences
  char *negfile = options->negfile; 	// name of FASTA file with negative sequences or NULL
  ALPH_T *alph = options->alph;		// the sequence alphabet
  Uint alen = alph_size_core(alph);	// length of alphabet
  int kmer = options->kmer;		// shuffle preserving k-mer frequences if creating
  int maxneg = options->maxneg;		// limit # of sequences in negative set; 0=all
  double hofract = options->hofract;	// size of test set

  Multiseq *multiseq = (Multiseq *) calloc(1, sizeof(Multiseq));
  Multiseq *test_multiseq = hofract > 0 ? (Multiseq *) calloc(1, sizeof(Multiseq)) : NULL;
  Multiseq *negmultiseq = (Multiseq *) calloc(1, sizeof(Multiseq));
  Multiseq *test_negmultiseq = hofract > 0 ? (Multiseq *) calloc(1, sizeof(Multiseq)) : NULL;

  // Read in the training positive sequences.
  if (read_fasta_to_multiseq(multiseq, 1-hofract, 0, posfile, alph) != 0) { 
    fprintf(stderr, "ERROR: Unable to read positive sequence file '%s'.\n", posfile); 
    exit(EXIT_FAILURE);
  }

  // Create background model from ALL the positive sequences.
  set_multiseq_background(options, multiseq, alph, do_rc);

  // Read in the hold-out positive sequences.
  int test_size = ROUND(hofract * multiseq->numofsequences / (1-hofract));
  if (test_multiseq) {
    if (test_size < MIN_HO_SIZE) {
      // Skip hold-out set. Reread the ALL the positive sequences.
      free(test_multiseq);
      free(test_negmultiseq);
      test_multiseq = test_negmultiseq = NULL;
      freemultiseq(multiseq);
      (void) read_fasta_to_multiseq(multiseq, 1, 0, posfile, alph);
      DEBUG_FMT(NORMAL_VERBOSE, "# Positive sequences \"%s\" - training: %d hold-out: %d\n", posfile, multiseq->numofsequences, 0);
    } else {
      // Read in hold-out sequences.
      if (read_fasta_to_multiseq(test_multiseq, hofract, 0, posfile, alph) != 0) { 
	fprintf(stderr, "ERROR: Unable to read hold-out sequences from file '%s'.\n", posfile); 
	exit(EXIT_FAILURE);
      }
      DEBUG_FMT(NORMAL_VERBOSE, "# Positive sequences \"%s\" - training: %d hold-out: %d\n", 
        posfile, multiseq->numofsequences, test_multiseq->numofsequences);
      test_multiseq->npos = test_multiseq->numofsequences;
      test_multiseq->pos_length = test_multiseq->totallength;
      // Set the background model from ALL the positive sequences.
      test_multiseq->bg_order = multiseq->bg_order;
      test_multiseq->background = multiseq->background;
      test_multiseq->lcbp = multiseq->lcbp;
    }
  }
  multiseq->npos = multiseq->numofsequences;
  multiseq->pos_length = multiseq->totallength;

  // Get the training negative sequences.
  if (options->objfun == DE) {
    // Read in the training negative sequences.
    if (negfile == NULL) negfile = posfile;
    if (read_fasta_to_multiseq(negmultiseq, (test_multiseq==NULL ? 1 : 1-hofract), maxneg, negfile, alph) != 0) { 
      fprintf(stderr, "ERROR: Unable to read negative sequence file '%s'.\n", negfile); 
      exit(EXIT_FAILURE);
    }
    multiseq->nneg = negmultiseq->numofsequences;
    // Shuffle the negative sequences if they are the positive sequences.
    if (negfile == posfile) shuffle_multiseq(negmultiseq, kmer, SEPARATOR);

    // Read in the hold-out negative sequences.
    if (test_multiseq) {
      // Read in negative hold-out sequences.
      if (read_fasta_to_multiseq(test_negmultiseq, hofract, 0, negfile, alph) != 0) { 
	fprintf(stderr, "ERROR: Unable to read hold-out sequences from file '%s'.\n", negfile); 
	exit(EXIT_FAILURE);
      }
      test_multiseq->nneg = test_negmultiseq->numofsequences;
      // Shuffle the negative hold-out sequences if they are the positive hold-out sequences.
      if (negfile == posfile) shuffle_multiseq(test_negmultiseq, kmer, SEPARATOR);
    } 
    if (negfile != posfile) {
      DEBUG_FMT(NORMAL_VERBOSE, "# Negative sequences \"%s\" - training: %d hold-out: %d\n", 
	negfile, negmultiseq->numofsequences, test_negmultiseq ? test_negmultiseq->numofsequences : 0);
    } else {
      DEBUG_FMT(NORMAL_VERBOSE, "# Negative sequences are shuffled positives (kmer=%d) - training: %d hold-out: %d\n",
	kmer, multiseq->numofsequences, test_multiseq ? test_multiseq->numofsequences : 0);
    }

    // Append the training negative sequences to the training positive sequences
    // trimming the negatives if they have longer average length.
    append_to_multiseq(multiseq, negmultiseq, False);
    freemultiseq(negmultiseq);
    // Append the hold-out negative sequences to the hold-out training positive sequences.
    if (test_multiseq) {
      append_to_multiseq(test_multiseq, test_negmultiseq, True);
      freemultiseq(test_negmultiseq);
    }
  } else {
    // Copy the original sequences (which may be memory mapped).
    Uchar *sequence = (Uchar *) malloc(multiseq->totallength * sizeof(Uchar));
    memcpy(sequence, multiseq->sequence, multiseq->totallength * sizeof(Uchar));
    if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
    multiseq->sequence = sequence;
    multiseq->nneg = 0;
    multiseq->neg_length = 0;
    if (test_multiseq) {
      // Copy the original hold-out sequences (which may be memory mapped).
      Uchar *sequence = (Uchar *) malloc(test_multiseq->totallength * sizeof(Uchar));
      memcpy(sequence, test_multiseq->sequence, test_multiseq->totallength * sizeof(Uchar));
      if (DELETEMEMORYMAP(test_multiseq->sequence) != 0) FREESPACE(test_multiseq->sequence);
      test_multiseq->sequence = sequence;
      test_multiseq->nneg = 0;
      test_multiseq->neg_length = 0;
    }
  } // get negative sequences

  // Check if hold-out set was not created even though requested.
  if (hofract > 0 && test_multiseq == NULL) {
    DEBUG_FMT(NORMAL_VERBOSE, "# Warning: No hold-out set was created because the positive hold-out set \n"
      "#   would have had only %d sequences (minimum=%d).\n",  test_size, MIN_HO_SIZE);
  }

  // Ignore <pvt> if there is no hold-out set for computing unbiased p-values.
  if (test_multiseq == NULL && options->nmotifs == 0) {
    options->nmotifs = 1;
    DEBUG_FMT(NORMAL_VERBOSE, "# Warning: No hold-out set or it is too small (< %d sequences).\n"
      "#   Ignoring <pvt> (%g) setting <nmotifs> to 1.\n",
      MIN_HO_SIZE, options->pvt);
    options->pvt = DEFAULT_PVT;
  }
  
  // Append the reverse complement sequences to the positive (and negative sequences).
  if (do_rc) {
    append_rc_to_multiseq(multiseq);
    multiseq->do_rc = True;
    if (test_multiseq) {
      append_rc_to_multiseq(test_multiseq);
      test_multiseq->do_rc = True;
    }
  }

  // Initialize the lookup table of starts, lengths and 
  // minimum and maximum lengths.
  Uint seqno;
  int i;
  BOOL use_binomial = False;
  for (i=0; i<2; i++) {
    Multiseq *mseq = (i==0) ? multiseq : test_multiseq;
    if (! mseq) continue;
    mseq->min_poslen = mseq->totallength;
    mseq->max_poslen = 0;
    mseq->min_neglen = mseq->totallength;
    mseq->max_neglen = 0;
    mseq->seqstarts = (Uint *) malloc(mseq->numofsequences * sizeof(Uint));
    mseq->seqlengths = (Uint *) malloc(mseq->numofsequences * sizeof(Uint));
    for (seqno = 0; seqno < mseq->numofsequences; seqno++) {
      // Get the a pointer to the sequence and its length.
      mseq->seqstarts[seqno] = (seqno == 0) ? 0 : *(PEEKARRAY(&mseq->markpos, seqno-1, Uint)) + 1;
      Uint *markposptr = PEEKARRAY(&mseq->markpos, seqno, Uint);
      Uint seqend = (markposptr == NULL) ? mseq->totallength : *markposptr;
      Uint seqlen = seqend - mseq->seqstarts[seqno];
      mseq->seqlengths[seqno] = seqlen;
      if (seqno < mseq->npos) {
        if (seqlen < mseq->min_poslen) mseq->min_poslen = seqlen;
        if (seqlen > mseq->max_poslen) mseq->max_poslen = seqlen;
      } else {
        if (seqlen < mseq->min_neglen) mseq->min_neglen = seqlen;
        if (seqlen > mseq->max_neglen) mseq->max_neglen = seqlen;
      }
    }
    // Get the average lengths of positive and negative sequences.
    // Account for separators between sequences in computing average sequence length.
    mseq->avg_poslen = (mseq->pos_length - mseq->npos + 1.0) / mseq->npos;
    mseq->avg_neglen = mseq->nneg ? (mseq->neg_length - mseq->nneg + 1.0) / mseq->nneg : 0;

    // Use Binomial Test or Fisher Exact Test with DE objective function?
    // We use the Fisher Exact Test unless the average lengths of
    // the positive and negative sequences differ by >= 0.01% of the length
    // of the positives.
    if (options->objfun == DE) {
      double diff = fabs(mseq->avg_poslen - mseq->avg_neglen)/mseq->avg_poslen;
      if (use_binomial || diff >= 0.0001) {
        use_binomial = True;
	// Note: this is a compromise over all motif widths.
        double avg_w = (options->minwidth + options->maxwidth) / 2.0;
	double pos_sites = mseq->npos * (mseq->avg_poslen - avg_w + 1);
	double neg_sites = mseq->nneg * (mseq->avg_neglen - avg_w + 1);
	mseq->bernoulli = use_binomial ? pos_sites / (pos_sites + neg_sites) : -1;
      } else {
	mseq->bernoulli = -1;
      }
    }
  }
 
  // Check that sequence lengths are OK for objective function.
  if (options->objfun == CD && 
    (
      multiseq->min_poslen != multiseq->max_poslen ||
      (test_multiseq && test_multiseq->min_poslen != test_multiseq->max_poslen)
    )
  ) {
    fprintf(stderr, "ERROR: All sequences must be the same length with --objfun cd.\n");
    exit(EXIT_FAILURE);
  }

  // Announce how p-values are computed.
  if (options->objfun == DE) {
    multiseq->use_binomial = use_binomial;
    if (test_multiseq) test_multiseq->use_binomial = use_binomial;
    if (use_binomial) {
      DEBUG_FMT(NORMAL_VERBOSE, "# Using Binomial test for p-values because positive and negative sequences\n"
                      "# have different average lengths: %g vs. %g\n",
        multiseq->avg_poslen, multiseq->avg_neglen);
      DEBUG_MSG(NORMAL_VERBOSE, "# WARNING: p-values will be inaccurate if positive and negative\n"
                      "#          sequences have different length distributions.\n");
    } else {
      DEBUG_MSG(NORMAL_VERBOSE, "# Using Fisher Exact test for p-values.\n");
      if (test_multiseq && (test_multiseq->avg_poslen > test_multiseq->avg_neglen)) {
        DEBUG_FMT(NORMAL_VERBOSE, "# WARNING: p-values may be too small because positive hold-out sequences\n"
                        "#          are longer on average than negative hold-out sequences: %g > %g.\n",
          test_multiseq->avg_poslen, test_multiseq->avg_neglen);
      }
    }
  } else if (options->objfun == CD) {
    DEBUG_MSG(NORMAL_VERBOSE, "# Using Cumulative Bates distribution for p-values.\n");
  }

  // Get the expected probability of words of different widths under the background model.
  COMPUTE_EXP_PR_BKG(multiseq, options->maxwidth);

  *test_multiseq_ptr = test_multiseq;
  return(multiseq);
} // read_pos_neg_seqs

// For each node up to maxdepth, add counts of positive and negative sequences below it,
// and the objective function p-value.  Return the valid nodes, sorted by log_pvalue.
// A node is valid if:
//   1) it is not the root;
//   2) it is not deeper than maxdepth
//   3) no separators up to start of branch
//   4) it is at least as deep as mindepth
//   Note: Some words in the width range may not have a valid node (they are at leaves).
//   Note: The count for such words will be 1.
//
ArraySubtreedataptr *add_counts_to_stree(
  Suffixtree *stree,			// the suffix tree
  Reference *rootref,			// the root
  Multiseq *multiseq,			// the positive and negative sequences
  Uint mindepth,			// the minimum length of words to add counts for
  Uint maxdepth, 			// the maximum length of words to add counts for
  OBJFUN_T objfun 			// objective function
) {
  int i, cnt;
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;

  DEBUG_MSG(NORMAL_VERBOSE, "# Adding sequence counts and p-values to nodes using depth first search...\n");

  // Do a depth-first search of the tree.
  Countstate cnt_state;
  cnt_state.stree = stree;
  cnt_state.multiseq = multiseq;
  cnt_state.mindepth = mindepth;
  cnt_state.maxdepth = maxdepth;
  INITARRAY(&(cnt_state.valid_node_indices), Uint);
  cnt_state.objfun = objfun;

  // Initialize the stack that contains the mother of the current node.
  INITARRAY(&(cnt_state.mother), Bref);
  PUSHARRAY(&(cnt_state.mother), Bref, 128, rootref->address);

  // Initialize the stack that contains the closest ancestor that is not too deep.
  INITARRAY(&(cnt_state.ancestor), Bref);
  PUSHARRAY(&(cnt_state.ancestor), Bref, 128, rootref->address);

  // Initialize the numbers of sequences in subtree, 
  // and the bit table for the root.
  Subtreedata std;
  std.head = NULL;
  std.min_width = 0;
  std.max_width = 0;
  std.pos_count = 0;
  std.neg_count = 0;
  INITBITTAB_TLB(std.pos_seqno_bittab, npos);
  std.neg_seqno_bittab = NULL;
  if (nneg) INITBITTAB_TLB(std.neg_seqno_bittab, nneg);
  std.pos_seqno_list = NULL;
  std.neg_seqno_list = NULL;
  std.scores = NULL;
  // Push the subtree data for the root onto the tree's subtree data stack.
  INITARRAY(&(stree->subtreedata), Subtreedata);
  PUSHARRAY(&(stree->subtreedata), Subtreedata, 128, std);

  // Set up the index to subtree data; initialized to point to the root.
  stree->subtreedataindex = ALLOCSPACE(NULL,Uint,stree->nextfreeleafnum+1);
  stree->leafdataindex = ALLOCSPACE(NULL,Uint,stree->nextfreeleafnum+1);
  for (i=0; i<stree->nextfreeleafnum+1; i++) {
    stree->subtreedataindex[i] = stree->leafdataindex[i] = 0; // root
  }

  // Add the counts and p-values down to depth maxdepth.
  depthfirststree(
    stree,
    rootref,
    &cnt_processleaf,
    &cnt_processbranch1,// processbranch1
    &cnt_processbranch2,// processbranch2
    NULL,		// stoptraversal
    NULL,		// stopinfo
    (void *)&cnt_state 	// holds state of search
   );

  // Get the pointers to the valid nodes.
  Uint num_valid_nodes = TOPINDEXARRAY(&(cnt_state.valid_node_indices), Uint) + 1;
  ArraySubtreedataptr *valid_nodes = (ArraySubtreedataptr *) malloc(sizeof(ArraySubtreedataptr));
  INITARRAY(valid_nodes, Subtreedataptr);
  for (cnt = 0; cnt < num_valid_nodes; cnt++) {
    Uint subtreeindex = *(PEEKARRAY(&(cnt_state.valid_node_indices), cnt, Uint));
    Subtreedata *vnptr = PEEKARRAY(&(stree->subtreedata), subtreeindex, Subtreedata);
    PUSHARRAY(valid_nodes, Subtreedataptr, 128, vnptr);
  }
  PRINTTIME("ADDCOUNTS");

  // Sort the valid nodes by p-value.
  DEBUG_FMT(NORMAL_VERBOSE, "# Sorting %d initial seed nodes by p-value...\n", num_valid_nodes);
  SORTARRAY(valid_nodes, Subtreedataptr, compare_node_pvalue);
  PRINTTIME("SORTSEEDS");

  // free the count state
  FREEARRAY(&(cnt_state.mother), Bref);
  FREEARRAY(&(cnt_state.ancestor), Bref);
  FREEARRAY(&(cnt_state.valid_node_indices), Uint);

  return(valid_nodes);
} // add_counts_to_stree

//
// Score the given sequences using the model's PSPM.
// Find the optimum score threshold if requested.
// Set the enrichment p-value in the model if requested.
// Save the matches in the model if requested.
//
void score_model_pssm(
  STREME_OPTIONS_T *options,		// STREME options
  Multiseq *multiseq,			// the positive and negative sequences
  Model *model,				// the model
  BOOL find_score_threshold, 		// find the best score threshold and set in model
  BOOL set_pvalue,			// compute the enrichment p-value of the model
  SAVE_MATCHES_T save_matches, 		// ZOOPS: save best match (sorted) in every sequence (positive or negative) for nesting
					// PASSING: save all matches with score >= model->score_threshold for erasing
  BOOL is_ho 				// data is the hold-out set
) {
  Uint i, j, seqno, pos;
  OBJFUN_T objfun = options->objfun;
  double log_pvalue;
  double score_threshold = model->score_threshold;
  BOOL do_rc = multiseq->do_rc;
  double avg_poslen = multiseq->avg_poslen;
  double avg_neglen = multiseq->avg_neglen;
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;
  Uint ntot = npos + nneg;
  BOOL use_binomial = multiseq->use_binomial;
  int bg_order = multiseq->bg_order;
  double *background = multiseq->background;
  double *lcbp = multiseq->lcbp;
  Uint w = model->width;
  Uint alen = model->alen;
  // Sites for computing threshold and/or p-value.
  BOOL save_sites = (find_score_threshold || set_pvalue);
  Site *sites = save_sites ? (Site *) malloc((ntot+1) * sizeof(Site)) : NULL;
  Uint nsites = 0; 
  // Matches to be returned in model.
  Uint nmatches = 0;
  Site *matches = NULL;
  double pos_sites = npos * (avg_poslen - w + 1);
  double neg_sites = nneg * (avg_neglen - w + 1);
  double bernoulli = use_binomial ? pos_sites / (pos_sites + neg_sites) : -1;

  // Convert PSPM to PSSM.  
  INIT_PSSM_FROM_PROBS(model, background, bg_order);

  // Find the best site in each input sequence on either strand.
  // Seqno is always an input sequence, not a reverse complement.
  Uint rc_seqstart = 0;
  Uchar *rc_word = NULL;
  Uchar strand;
  for (seqno=0; seqno<ntot; seqno++) {
    Uint seqstart = multiseq->seqstarts[seqno];
    Uint seqlen = multiseq->seqlengths[seqno];
    if (do_rc) rc_seqstart = seqstart + multiseq->totallength/2 + 1;
    double best_score = model->min_possible_score - 1;	// make sure there is one site at least
    Uint best_pos = -1;
    Uchar best_strand;
    for (pos=0; pos<seqlen-w+1; pos++) {
      Uchar *word = multiseq->sequence + seqstart + pos;
      if (do_rc) rc_word = multiseq->sequence + rc_seqstart + (seqlen - pos) - w;
      double score=0, rc_score=0;
      for (i=0; i<w; i++) {
        Uint aindex = A2I(word[i]);
        if (aindex == alen) break;		// Check for SEPARATOR.
        score += model->pssm[aindex][i];
        if (bg_order > 0) SUBLCBP(word, i, alen, lcbp, bg_order, score);
        if (do_rc) {
	  Uint rc_aindex = A2I(rc_word[i]);
	  rc_score += model->pssm[rc_aindex][i];
          if (bg_order > 0) SUBLCBP(rc_word, i, alen, lcbp, bg_order, rc_score);
        }
      } // w
      // See if there was a separator character in the word.
      if (i < w) {
        // Move position to the separator character and skip this site.
        pos += i;
        continue;
      } else {
        // Save position if best for sequence so far.
        if (do_rc && rc_score > score) {
          score = rc_score;
          strand = '-';
        } else {
          strand = '+';
        }
        if (score > best_score) {
          best_pos = pos;
          best_score = score;
          best_strand = strand;
        }
        // Save the site if it is a MATCH and we are returning all PASSING matches for erasing.
	if (save_matches==PASSING && score >= score_threshold) {
          if (nmatches % RCHUNK == 0) Resize(matches, nmatches+RCHUNK, Site);
	  matches[nmatches].seqno = seqno;
	  matches[nmatches].pos = pos;
          matches[nmatches].is_positive = (seqno < npos);
          matches[nmatches].score = score;
          matches[nmatches].strand = strand;
	  nmatches++;
	}
      }
    } // pos
    // Record the BEST SITE in the current sequence UNLESS
    // there were no valid sites in it.
    if (save_sites && best_pos != -1) {
      sites[nsites].seqno = seqno;
      sites[nsites].pos = best_pos;
      sites[nsites].score = best_score;
      sites[nsites].strand = best_strand;
      sites[nsites].is_positive = (seqno < npos);
      sites[nsites].dtc = fabs(best_pos - (avg_poslen + w)/2.0) + 0.5;
      nsites++;
    }
    // Save the best site as a MATCH if we are returing just ZOOPS matches.
    if (save_matches==ZOOPS) {
      if (nmatches % RCHUNK == 0) Resize(matches, nmatches+RCHUNK, Site);
      matches[nmatches].seqno = seqno;
      matches[nmatches].pos = best_pos;
      matches[nmatches].score = best_score;
      matches[nmatches].strand = best_strand;
      matches[nmatches].is_positive = (seqno < npos);
      nmatches++;
    }
  } // seqno

  // Save the matches in the model if requested.
  if (save_matches==ZOOPS || save_matches==PASSING) {
    model->matches = matches;
    model->nmatches = nmatches;
    if (save_matches==ZOOPS) {
      qsort(matches, nmatches, sizeof(Site), compare_site_score);
    }
  }

  // Done if not computing the threshold or p-value.
  if (!find_score_threshold && !set_pvalue) return;

  // Sort the sites by decreasing score
  // breaking ties by placing negative sites first
  // so that p-values will be conservative.
  qsort(sites, nsites, sizeof(Site), compare_site_score);
  
  // Find the best split point in terms of the objective function
  // or use the given score threshold.
  Uint pos_count=0, neg_count=0, best_pos_count=0, best_neg_count=0;
  Uint unbiased_pos_count=0, unbiased_neg_count=0;
  double dtc_sum=0, unbiased_dtc_sum=0, best_dtc_sum=0;
  double best_log_pvalue=0, best_score_threshold=0;
  for (i=0; i<nsites; i++) {
    // The score check below favors more specific motifs by requiring
    // that the log-odds score be greater than 0.
    if (sites[i].score <= 0) break;
    // Update if the unbiased count if using a given score threshold.
    if (find_score_threshold == False) {
      unbiased_pos_count = pos_count;
      unbiased_neg_count = neg_count;
      unbiased_dtc_sum = dtc_sum;
      // See if we have passed the score threshold.
      if (sites[i].score < score_threshold) break;
    }
    // Update the counts.
    if (sites[i].is_positive) {
      pos_count++;
      if (objfun==CD) dtc_sum += sites[i].dtc;
    } else {
      neg_count++;
    }
    // Compute the p-value and save the state if it is the best so far.
    log_pvalue = 0;
    if (objfun == CD) {
      // CD:
      // The p-value can't be minimum unless the next site has higher dtc than the current mean.
      if ( 
        i==nsites-1 || // last site
        sites[i+1].dtc > dtc_sum/pos_count	// next site's dtc > mean dtc
      ) {
        get_pvalue(log_pvalue, objfun, use_binomial, pos_count, 0, 0, 0, 0, dtc_sum, w, avg_poslen, "score_model_pssm");
      }
    } else if (objfun == DE) {
      // DE:
      // The p-value can't improve unless the site was a positive, and
      // no need to compute the p-value until the last in a run of positives.
      // Assume that sites are sorted so that runs of the same score are
      // sorted with negative sites first. That way p-value is only
      // computed at the end of a run of positives.
      if (sites[i].is_positive && 
	(
	  i==nsites-1 || // last site
	  sites[i+1].is_positive == False || // end of positive run
	  sites[i+1].score <= 0 // next site's log-odds is not greater than 0
	)
      ) {
        get_pvalue(log_pvalue, objfun, use_binomial, pos_count, neg_count, npos, nneg, bernoulli, 0, 0, 0, "score_model_pssm");
      }
    } // p-value

    if (find_score_threshold) {
      if (log_pvalue < best_log_pvalue) {
	best_score_threshold = sites[i].score;
	best_log_pvalue = log_pvalue; 
	best_pos_count = pos_count;
	best_neg_count = neg_count;
        best_dtc_sum = dtc_sum;
      }
    } // find_score_threshold
  } // site

  //
  // Record the counts and the p-value in the model.
  //
  if (is_ho) {
    model->test_pos_count = unbiased_pos_count;
    model->test_neg_count = unbiased_neg_count;
    model->test_dtc = (options->objfun == CD && unbiased_pos_count > 0) ? unbiased_dtc_sum/unbiased_pos_count : -1;
    get_pvalue(model->test_log_pvalue, objfun, use_binomial, 
      unbiased_pos_count, unbiased_neg_count, npos, nneg, bernoulli, 
      unbiased_dtc_sum, w, avg_poslen, "score_model_pssm (ho)");
    model->test_ratio = (unbiased_pos_count+1.0)/(unbiased_neg_count+1);
  } else {
    model->pos_count = best_pos_count;
    model->neg_count = best_neg_count;
    model->dtc = (options->objfun == CD && best_pos_count > 0) ? best_dtc_sum/best_pos_count : -1;
    model->score_threshold = best_score_threshold;
    get_pvalue(model->train_log_pvalue, objfun, use_binomial, 
      best_pos_count, best_neg_count, npos, nneg, bernoulli, 
      best_dtc_sum, w, avg_poslen, "score_model_pssm (train)");
    model->train_ratio = (best_pos_count+1.0)/(best_neg_count+1);
  }

  // Free space.
  free(sites);
  
} // score_model_pssm

//
// Compare two evaluated seed objects in increasing wgt_log_pvalue order.
// This function returns
//   1 if s1->wgt_log_pvalue < s2->wgt_log_pvalue,
//   -1 if s1->wgt_log_pvalue > s2->wgt_log_pvalue,
// Break ties by preferring wider motifs, wider initial widths and larger mmr.
//
int compare_evaluated_seeds(
  void *v1,
  void *v2
) {
  const Evaluatedseed *s1 = (const Evaluatedseed *) v1;
  const Evaluatedseed *s2 = (const Evaluatedseed *) v2;
  if (s1->log_pvalue > s2->log_pvalue) {
    return(+1);
  } else if (s1->log_pvalue < s2->log_pvalue) {
    return(-1);
  } else if (s1->width < s2->width) {
    return(+1);
  } else if (s1->width > s2->width) {
    return(-1);
  } else if (s1->seed->max_width < s2->seed->max_width) {
    return(+1);
  } else if (s1->seed->max_width > s2->seed->max_width) {
    return(-1);
  //} else if (s1->mmr < s2->mmr) {
  //  return(+1);
  //} else if (s1->mmr > s2->mmr) {
  //  return(-1);
  } else {
    return(strncmp((char *) s2->seed->head, (char *) s1->seed->head, s1->width));
    //return(s1-s2);
  }
} // compare_evaluated_seeds

//
// Evaluate the initial seeds using penalty-based matching to find the best seed of each width.
// Updates an array containing the evaluated seeds.
//
void pbm_evaluate_initial_seeds(
  STREME_OPTIONS_T *options,		// the program options
  ArraySubtreedataptr *initial_seeds,	// the seeds to evaluate using penalty-based matching
  Searchstate *srch_state, 		// state variable for penalty-based matching
  int motifno,				// current motif number
  int mmr_index,			// initialize the evaluated seeds array if 0
  ArrayEvaluatedseed *evaluated_seeds	// IN/OUT array of evaluated seeds; initialized if mmr_index = 0
) {
  int w, cnt;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Reference *rootref = srch_state->rootref; 		// the root
  Multiseq *multiseq = srch_state->multiseq;		// the training positive and negative sequences
  double mmr = srch_state->mmr;				// maximum rate of mismatches/position
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  Model *model = srch_state->model;			// the model
  Uint npos = multiseq->npos;
  Pbmdata *pbmdata = NULL;		// initialized in penalty_base_matching()

  // Initialize the array of evaluated seeds if the pointer is NULL.
  if (mmr_index == 0) {
    INITARRAY(evaluated_seeds, Evaluatedseed);
  }

  // Set the number of initial seeds remaining to evaluate for each width.
  // Note that seeds of widths as small as 1 are evaluated since we extend
  // them during the search.
  int n_initial_seeds[maxwidth+1];
  for (w = 1; w <= maxwidth; w++) {
    n_initial_seeds[w] = options->neval;
  }

  //
  // Loop over the initial seeds.
  // Use penalty-based approximate matching to compute the p-value of the 
  // each of the top N initial seeds of each width.  This allows a motif
  // with a strong signal in its left half to be detected here even though
  // the full-width seed gets a poor initial seed score.
  //
  DEBUG_FMT(NORMAL_VERBOSE, "#   Searching for %g-approximate matches to top %d seeds of each width in range [%d, %d] ...\n", 
    mmr, options->neval, 1, maxwidth);

  //
  // Evaluate the initial seeds using penalty-based matching.
  // Only neval seeds of each seed->max_width are evaluated.
  //
  Uint num_initial_seeds = TOPINDEXARRAY(initial_seeds, Subtreedataptr) + 1;
  for (cnt = 0; cnt < num_initial_seeds; cnt++) {
    Subtreedata *seed = *(PEEKARRAY(initial_seeds, cnt, Subtreedataptr));
    Uchar *seed_word = seed->head;

    // Process only lexicographically smaller seed if doing reverse complements
    // since it doesn't matter which of the two we evaluate--the process is symmetrical.
    if (multiseq->do_rc && strncmp((char *)seed->head, (char *)seed->rc_head, seed->max_width) > 0) continue; 
    
    // Only evaluate the neval initial seeds of each initial maximum width.
    if (--n_initial_seeds[seed->max_width] < 0) continue;

    // Try to extend the head to maxwidth or until the first separator.
    for (w=seed->max_width; 
      w<=maxwidth && 
      seed_word + w - multiseq->sequence <= multiseq->totallength && 
      seed_word[w-1] != SEPARATOR; 
      w++) /*empty*/;
    w--;

    // Skip seed if it can't be extended to at least minwidth.
    if (w < minwidth) {
      n_initial_seeds[seed->max_width]++;
      continue;
    }

    // Finish initializing the search state.
    srch_state->search_word = seed_word;	// initial word being matched
    srch_state->mindepth = seed->min_width;	// minimum width to match; seeds can be smaller than options->minwidth
    srch_state->maxdepth = w;			// maximum width to match

    // Initialize the MODEL to 0/1 consensus of head.
    model->width = w;
    double gamma = seed->pos_count / (double) npos;
    if (gamma >= 1) gamma = npos/(npos+1.0);
    model->width = srch_state->maxdepth;	// Width to initialize model to.
    INIT_MODEL_TO_CONSENSUS(model, seed_word, PBM_SEED_PRIOR, gamma, multiseq->background);
    
    // Get the approximate matches and p-value for this initial seed.
    pbmdata = penalty_based_matching(options, false, 0, srch_state, stree, pbmdata);

    // Add the evaluated seeds to the array.
    for (w = minwidth; w <= srch_state->maxdepth; w++) {
      // Don't add seed with no positive matches.
      if (pbmdata->wgt_pos_matches) {
        Evaluatedseed evaluated_seed;
        evaluated_seed.seed = seed;
        evaluated_seed.width = w;
        evaluated_seed.mmr = mmr;
        evaluated_seed.log_pvalue = pbmdata->wgt_log_pvalues[w];
        PUSHARRAY(evaluated_seeds, Evaluatedseed, 128, evaluated_seed);
      }
    } // w

  } // initial seeds

  // free space
  free_pbmdata(pbmdata);

} // pbm_evaluate_initial_seeds

//
// Evaluate the initial seeds using score-based matching to find the best seed of each width.
// Updates an array containing the evaluated seeds.
//
void sbm_evaluate_initial_seeds(
  STREME_OPTIONS_T *options,		// the program options
  ArraySubtreedataptr *initial_seeds,	// the seeds to evaluate using score-based matching
  Searchstate *srch_state, 		// state variable for score-based matching
  int motifno,				// current motif number
  ArrayEvaluatedseed *evaluated_seeds	// IN/OUT; initialized here
) {
  int w, w0, cnt;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Reference *rootref = srch_state->rootref; 		// the root
  Multiseq *multiseq = srch_state->multiseq;		// the training positive and negative sequences
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  Model *model = srch_state->model;			// the model
  Uint npos = multiseq->npos;
  Sbmdata *sbmdata = NULL;				// initialized in score_based_matching()

  // Initialize the evaluated seeds array.
  INITARRAY(evaluated_seeds, Evaluatedseed);

  // Set the number of initial seeds remaining to evaluate for each width.
  // Note that seeds of widths as small as 1 are evaluated since we extend
  // them during the search.
  int n_done = 0;
  int n_initial_seeds[maxwidth+1];
  for (w = 1; w <= maxwidth; w++) n_initial_seeds[w] = options->neval;

  //
  // Loop over the initial seeds.
  // Use score-based approximate matching to compute the p-value of the 
  // each of the top N initial seeds of each width.  This allows a motif
  // with a strong signal in its left half to be detected here even though
  // the full-width seed gets a poor initial seed score.
  //
  Uint num_initial_seeds = TOPINDEXARRAY(initial_seeds, Subtreedataptr) + 1;
  DEBUG_FMT(NORMAL_VERBOSE, "#   Evaluating the top %d seeds (out of %d) of each width in range [%d, %d] ...\n", 
    options->neval, num_initial_seeds, MIN_SEED_WIDTH, maxwidth);

  //
  // Evaluate the initial seeds using score-based matching.
  // Only neval seeds of each seed->max_width are evaluated.
  //
  for (cnt = 0; cnt < num_initial_seeds && n_done <= maxwidth-MIN_SEED_WIDTH; cnt++) {
    Subtreedata *seed = *(PEEKARRAY(initial_seeds, cnt, Subtreedataptr));
    Uchar *seed_word = seed->head;
    if (verbosity >= HIGH_VERBOSE) {
      w = seed->max_width;
      fprintf(stderr, "# Initial seed %d: %*.*s log_pvalue %.2f w0 %d n_done %d", 
	cnt, w,w,seed_word, seed->log_pvalue, w, n_done);
      int i;
      for (i=1; i<=maxwidth; i++) fprintf(stderr, " %2d", n_initial_seeds[i]);
      fprintf(stderr, "\n");
    }

    // Skip seed if we have evaluated this max_width enough.
    if (n_initial_seeds[seed->max_width] == 0) continue;

    // Process only lexicographically smaller seed if doing reverse complements
    // since it doesn't matter which of the two we evaluate--the process is symmetrical.
    if (multiseq->do_rc && strncmp((char *)seed->head, (char *)seed->rc_head, seed->max_width) > 0) continue; 
    
    // Try to extend the head to maxwidth or until the first separator.
    for (w0=seed->max_width; 
      w0<=maxwidth && 
      seed_word + w0 - multiseq->sequence <= multiseq->totallength && 
      seed_word[w0-1] != SEPARATOR; 
      w0++) /*empty*/;
    w0--;

    // Skip seed if it can't be extended to at least minwidth.
    if (w0 < minwidth) {
      n_initial_seeds[seed->max_width]++;
      continue;
    }

    // Only evaluate the neval initial seeds of each initial maximum width.
    if (--n_initial_seeds[seed->max_width] == 0) n_done++;

    // Finish initializing the search state.
    srch_state->search_word = seed_word;	// initial word being matched
    srch_state->mindepth = seed->min_width;	// minimum width to match; seeds can be smaller than options->minwidth
    srch_state->maxdepth = w0;			// maximum width to match

    // Initialize the MODEL to 0/1 consensus of head.
    model->width = w0;
    INIT_PSSM_TO_CONSENSUS(model, seed_word, SBM_SEED_PRIOR, multiseq->background, multiseq->bg_order);
    
    // Get the approximate matches and p-value for this initial seed.
    sbmdata = score_based_matching(options, srch_state, False);

    // Add the evaluated seeds to the array.
    for (w = minwidth; w <= srch_state->maxdepth; w++) {
      Evaluatedseed evaluated_seed;
      evaluated_seed.seed = seed;
      evaluated_seed.width = w;
      evaluated_seed.mmr = 0;
      evaluated_seed.log_pvalue = sbmdata->log_pvalues[w];
      PUSHARRAY(evaluated_seeds, Evaluatedseed, 128, evaluated_seed);
    } // w

    // free space
    free_sbmdata(sbmdata);
  } // initial seeds

} // sbm_evaluate_initial_seeds

// 
// Iteratively refine the final nref seeds of each width using 
// penalty-based approximate matching.  
// Return the best overall model.
//
Model *pbm_iterative_refinement(
  STREME_OPTIONS_T *options,		// the program options
  int motifno,				// number of current motif
  Searchstate *srch_state,		// state variable for penalty-based matching
  ArrayEvaluatedseed *evaluated_seeds	// array containing the evaluated initial seeds
) {
  int iter, w, iseed;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Multiseq *multiseq = srch_state->multiseq;		// the training positive and negative sequences
  Multiseq *test_multiseq = srch_state->test_multiseq;	// the hold-out positive and negative sequences
  BOOL use_binomial = multiseq->use_binomial;		// use the binomial distribution
  Model *model = srch_state->model;			// the model
  int niter = options->niter;				// maximum number of refinement iterations
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  int num_widths = maxwidth - minwidth + 1;		// number of widths being tried
  Pbmdata *pbmdata = NULL;				// initialized in penalty_base_matching()
  Uint npos = multiseq->npos;				// number of positive training sequences
  double best_log_pvalue = 1;				// enrichment p-value
  double best_ratio = 0;				// enrichment ratio
  double log_pvt = log(options->pvt);			// log of p-value threshold
  Model *final_model;					// model to return
  final_model = (Model *) calloc(1, sizeof(Model));	// 0-filled model
  final_model->test_log_pvalue = 0;			// not a reportable model yet

  // Get the number of candidate seeds for refinement.
  int num_evaluated_seeds = TOPINDEXARRAY(evaluated_seeds, Evaluatedseed) + 1;
  DEBUG_FMT(NORMAL_VERBOSE, "# Refining the %d best evaluated seeds of each width in range [%d, %d]\n"
    "#   using iterative penalty-based matching (%d evaluated seeds)...\n", 
    options->nref, minwidth, maxwidth, num_evaluated_seeds);

  // Sort the evaluated initial seeds.
  SORTARRAY(evaluated_seeds, Evaluatedseed, compare_evaluated_seeds);

  // Create a hash table to keep track of which words we have already evaluated.
  HASH_TABLE ht_words = hash_create(num_widths * options->nref, free);

  // Set the number of evaluated seeds remaining to refine.
  int n_evaluated_seeds[maxwidth+1];
  for (w = 1; w <= maxwidth; w++) {
    n_evaluated_seeds[w] = (w < minwidth) ? 0 : options->nref;
  }

  //
  // Refine nref of the best evaluated initial seeds of each width.
  //
  int num_refined_seeds;
  int max_refined_seeds = num_widths * options->nref;
  for (iseed=num_refined_seeds=0; iseed<num_evaluated_seeds && num_refined_seeds <= max_refined_seeds; iseed++) {

    // Get the next evaluated seed.
    Evaluatedseed *evaluated_seed = PEEKARRAY(evaluated_seeds, iseed, Evaluatedseed);
    Subtreedata *seed = evaluated_seed->seed;
    double mmr = evaluated_seed->mmr;
    w = evaluated_seed->width;

    // See if the word for this seed has already been refined.
    Uchar *search_word = seed->head;
    char *key;
    asprintf(&key, "%*.*s", w, w, search_word);
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht_words);
    if (hte) {			// search word already in hash table
      continue;
    } else {			// search word not in hash table
      // Only evaluate nref evaluated seeds of each width.
      if (--n_evaluated_seeds[w] < 0) continue;
      num_refined_seeds++;
      hash_insert_str(key, ht_words);
    }
    free(key);

    // Fix the model width and mmr.
    model->width = w;
    model->initial_width = seed->max_width;
    model->mmr = mmr;
    model->width_ref_rank = options->nref - n_evaluated_seeds[w];
    model->iter = 0;

    // Set the search_state seed, width range (single w) and mmr.
    srch_state->search_word = search_word;
    srch_state->mindepth = srch_state->maxdepth = w;
    srch_state->mmr = mmr;

    // Initialize the MODEL to (0/1 + prior) consensus of SEED.
    double gamma = seed->pos_count / (double) npos;
    if (gamma >= 1) gamma = npos/(npos+1.0);
    INIT_MODEL_TO_CONSENSUS(model, search_word, REF_COUNT_PRIOR, gamma, multiseq->background);
    DEBUG_FMT(NORMAL_VERBOSE, "#   Refining evaluated seed %d: %*.*s log_pvalue %.2f initial gamma %g mmr %g\n", 
      num_refined_seeds, w,w, search_word, evaluated_seed->log_pvalue, gamma, mmr);

    // Iteratively refine the best seed MODEL.
    double wgt_log_pvalue = 0;
    for (iter=0; iter<niter; iter++) {
      Model saved_model = *model;
      // Model is passed via srch_state.
      pbmdata = penalty_based_matching(options, True, wgt_log_pvalue, srch_state, stree, pbmdata);
      // Check convergence.
      if (model->wgt_log_pvalue < wgt_log_pvalue) {
        // Model improved.
        wgt_log_pvalue = model->wgt_log_pvalue;
      } else {
        // Model did not improve.
        *model = saved_model;
        break;
      }
    } // iteration

    // Set the model consensus sequence.
    model->consensus = get_single_letter_consensus(model);

    // Score the training sequences using the PSSM to find the best site in each
    // and the best threshold to separate positives and negatives.
    // Compute objective function p-value of motif.  
    score_model_pssm(options, multiseq, model, True, True, NONE, False);

    // Score the model on the hold-out sequences.
    if (test_multiseq) {
      // Score the hold out sequences using the score_threshold in the model
      // to get an unbiased p-value.
      score_model_pssm(options, test_multiseq, model, False, True, NONE, True);
    } else {
      // Set the p-value if there is no hold-out set.
      model->test_log_pvalue = DEFAULT_LOG_PVALUE;
    }

    // Print progress information.
    if (verbosity >= NORMAL_VERBOSE) {
      double m1, e1, m2, e2, m3, e3, m4, e4, prec=1;
      exp10_logx(wgt_log_pvalue/log(10), m1, e1, prec);
      exp10_logx(model->train_log_pvalue/log(10), m2, e2, prec);
      exp10_logx(model->test_log_pvalue/log(10), m4, e4, prec);
      if (options->objfun == CD) {
	fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s' mmr %g iter %d sd_pos %d sd_dtc %.1f sd_pv %.2f wgt_npos %.1f wgt_dtc %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_dtc %.1f tr_pv %3.1fe%+04.0f test_pos %d test_dtc %.1f test_pv %3.1fe%+04.0f\n",
	  motifno, w, seed->max_width, w, w, search_word, model->consensus, mmr, model->iter,
	  seed->pos_count, seed->dtc_sum/seed->pos_count, seed->log_pvalue,
	  model->wgt_pos_matches, model->wgt_dtc, model->gamma,
	  m1, e1, model->pos_count, model->dtc, m2, e2, 
	  model->test_pos_count, model->test_dtc, m4, e4
	);
      } else {
	if (use_binomial) {
	  fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s'  mmr %g iter %d sd_pos %d sd_neg %d sd_pv %.2f wgt_npos %.1f wgt_nneg %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_neg %d tr_bern %g tr_pv %3.1fe%+04.0f tr_rat %.1f test_pos %d test_neg %d test_bern %g test_pv %3.1fe%+04.0f test_rat %.1f\n",
	    motifno, w, seed->max_width, w, w, search_word, model->consensus, mmr, model->iter,
	    seed->pos_count, seed->neg_count, seed->log_pvalue,
	    model->wgt_pos_matches, model->wgt_neg_matches, model->gamma,
	    m1, e1, model->pos_count, model->neg_count, multiseq->bernoulli, m2, e2, model->train_ratio,
	    model->test_pos_count, model->test_neg_count, test_multiseq->bernoulli, m4, e4, model->test_ratio
	  );
	} else {
	  fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s' mmr %g iter %d sd_pos %d sd_neg %d sd_pv %.2f wgt_npos %.1f wgt_nneg %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_neg %d tr_pv %3.1fe%+04.0f tr_rat %.1f test_pos %d test_neg %d test_pv %3.1fe%+04.0f test_rat %.1f\n",
	    motifno, w, seed->max_width, w, w, search_word, model->consensus, mmr, model->iter,
	    seed->pos_count, seed->neg_count, seed->log_pvalue,
	    model->wgt_pos_matches, model->wgt_neg_matches, model->gamma,
	    m1, e1, model->pos_count, model->neg_count, m2, e2, model->train_ratio,
	    model->test_pos_count, model->test_neg_count, m4, e4, model->test_ratio
	  );
	} // Fisher Exact
      } // DE
    } // print progress

    // Print candidate motifs to TEXT ONLY if requested.
    if (options->cand) PRINT_MOTIF(model, motifno, "C", options->text_output);

    // Save this model if it is the best overall based on the training set.
    // Best model can be chosen either by training p-value or by training enrichment ratio.
    // If --nmotifs not given, peek at test_log_pvalue to try to find a model that can be reported.
    BOOL current_reportable = (options->nmotifs > 0 || model->test_log_pvalue <= log_pvt);
    BOOL best_reportable = (options->nmotifs > 0 || final_model->test_log_pvalue <= log_pvt);
    if ( 
      (iseed == 0) ||					// save first motif
      (current_reportable && ! best_reportable) ||	// save first reportable motif
      (
	(current_reportable || ! best_reportable)  && 	// save best motif
	( (options->usepv && model->train_log_pvalue < best_log_pvalue) ||
	  (! options->usepv && model->train_ratio > best_ratio)
	)						// save better reportable motif
      )
    ) {
      best_ratio = model->train_ratio;
      best_log_pvalue = model->train_log_pvalue;
      *final_model = *model;
    } else {
      // Free malloced things in model.
      free(model->consensus);
    }
      
  } // evaluated seed

  // free space
  free_pbmdata(pbmdata);
  hash_destroy(ht_words);

  return(final_model);
} // pbm_iterative_refinement

//
// Optimize the enrichment score of a model by testing models created from 
// nested subsets of its best sites.
//   1) Find the best site in each sequence using the input model.
//   2) Until enrichment p-value does not improve:
//   3)   For new model created from the sites with score < Best-inc, Best-2*inc, Best-3*inc, ...:
//   4)     Find the best site in each sequence using the new model.
//   5)     Find the best threshold for the new model and its enrichment p-value.
//   6)     Save the new model if the p-value is better than any model's so far.
//   7)   Replace the input model with the best nested model, if any is better. 
//   8) Return model.
//
void nested_subset_enrichment(
  STREME_OPTIONS_T *options,		// STREME options
  Multiseq *multiseq,			// the positive and negative sequences
  Model *model 				// the model to optimize
) {
  int i, j, i_round, i_subset, i_match;
  int max_rounds = MAX_ROUNDS;
  int n_subsets = options->nsubsets;
  int alen = model->alen;
  int w = model->width;
  double *background = multiseq->background;
  double m1, e1, prec=1;

  //
  // Loop until no better model is found.
  //
  for (i_round=0; i_round < max_rounds; i_round++) {
    // Score the initial model and get its ZOOPS matches.
    score_model_pssm(options, multiseq, model, True, True, ZOOPS, False);
    Site *matches = model->matches;			// the model's matches, sorted by score
    double best_score = matches[0].score;		// score of best match (could be negative sequence)
    double best_threshold = model->score_threshold;	// the model's optimal threshold
    double inc = best_score / (n_subsets+1.0);
    int nmatches = model->nmatches;			// number of ZOOPS matches in model being refined
    exp10_logx(model->train_log_pvalue/log(10), m1, e1, prec); 
    if (n_subsets == 1) {
      DEBUG_FMT(NORMAL_VERBOSE, "# ROUND %d initial pvalue %3.1fe%+04.0f pos %d neg %d ZOOPS %d best_threshold %.3f\n", 
        i_round+1, m1,e1, model->pos_count, model->neg_count, nmatches, best_threshold);
    } else {
      DEBUG_FMT(NORMAL_VERBOSE, "# ROUND %d initial pvalue %3.1fe%+04.0f pos %d neg %d ZOOPS %d best_score %f best_threshold %f inc %.3f\n", 
        i_round+1, m1,e1, model->pos_count, model->neg_count, nmatches, best_score, best_threshold, inc);
    }
    //
    // Test models created from nested subsets of the model's sites.
    //
    // Initialize the nested model from the current model.
    Model nested_model = *model;
    for (i=0; i<alen; i++) for (j=0; j<w; j++) nested_model.counts[i][j] = NESTED_COUNT_PRIOR * background[i];
    int pos_count = 0;
    int neg_count = 0;
    Model best_nested_model;				// the best nested model found so far
    best_nested_model.train_log_pvalue = 1;		// signals invalid model
    i_match = 0;
    for (i_subset=1; i_subset<=n_subsets; i_subset++) {
      double threshold = best_score - (i_subset * inc);
      DEBUG_FMT(NORMAL_VERBOSE, "# THRESHOLD %f\n", threshold);
      //
      // Add the next (positive) sites to the nested model.
      //
      BOOL found_positive_match = False;
      for ( ; i_match<nmatches; i_match++) {
        if (matches[i_match].score < threshold) break;
        Site *match = &(matches[i_match]);
        if (match->is_positive) {
          found_positive_match = True;
          pos_count++;
          Uint pos = match->pos;
	  Uint seqstart = multiseq->seqstarts[match->seqno];
	  Uchar *word = multiseq->sequence+seqstart+pos;
	  for (j=0; j<w; j++) {
	    Uint aindex = match->strand != '-' ? A2I(word[j]) : C2I(word[w-j-1]);
	    nested_model.counts[aindex][j] += 1;
	  } // col
        } else {
          neg_count++;
        }
      } // i_match

      // Continue if not a single new positive site added to nested_model.
      if (!found_positive_match) continue;

      //
      // Score the sequences with the nested model and get its enrichment p-value.
      //
      // Convert counts to frequencies.
      for (i=0; i<alen; i++) for (j=0; j<w; j++) 
	nested_model.probs[i][j] = nested_model.counts[i][j]/(pos_count + NESTED_COUNT_PRIOR);
      score_model_pssm(options, multiseq, &nested_model, True, True, ZOOPS, False);
      // Free the matches.
      free(nested_model.matches);
      nested_model.nmatches = 0;
      // Save the nested model if it is better than the model and the best nested model.
      if (nested_model.train_log_pvalue < model->train_log_pvalue && 
	nested_model.train_log_pvalue < best_nested_model.train_log_pvalue) {
	best_nested_model = nested_model;
      } // found improved model
      // Break if all ZOOPS sites already included.
      if (pos_count == multiseq->npos) break;
    } // i_subset
    // Replace model with best nested model if it is better.
    if (best_nested_model.train_log_pvalue < model->train_log_pvalue) {
      // Found a better model.
      *model = best_nested_model;
    } else {
      // Did not find a better model.
      break;
    }
  } // i_round

} // nested_subset_enrichment

//
// Optimize the enrichment score of a model by testing models created from 
// nested subsets of its best sites.
//   1) Find the ZOOPS sites and enrichment p-value for the input model.
//   2) Until enrichment p-value does not improve:
//   3)   For new model created from the sites with score < Best-inc, Best-2*inc, Best-3*inc, ...:
//   4)     Find the ZOOPS sites and enrichment p-value using the new model.
//   5)     Save the new model if the p-value is better than any model's so far.
//   6)   Replace the input model with the best nested model, if any is better. 
//   7) Return model.
//
void sbm_nested_subset_enrichment(
  STREME_OPTIONS_T *options,		// STREME options
  Searchstate *srch_state,		// state variable for score-based matching
  int n_subsets				// number of nested subsets to use; 1 means use model->score_threshold
) {
  int i, j, i_round, i_subset, i_match;
  int max_rounds = MAX_ROUNDS;
  Suffixtree *stree = srch_state->stree;	// the suffix tree
  Model *model = srch_state->model;		// the motif model
  Multiseq *multiseq = srch_state->multiseq;	// the positive and negative sequences
  int alen = model->alen;
  int w = model->width;
  double *background = multiseq->background;
  double m1, e1, prec=1;
  int best_i_subset = 0;

  //
  // Loop until no better model is found.
  //
  for (i_round=0; i_round < max_rounds; i_round++) {
    // Get the ZOOPS sites and p-value for the initial model.
    Sbmdata* sbmdata = score_based_matching(options, srch_state, True);
    if (model->nmatches == 0) {
      DEBUG_FMT(NORMAL_VERBOSE, "# Warning: no sites with scores > %f found for model.\n", options->minscore);
      break;
    }
    free_sbmdata(sbmdata);
    Site *matches = model->matches;			// the model's matches, sorted by score
    double best_score = matches[0].score;		// score of best match (could be negative sequence)
    double inc = best_score / (n_subsets+1.0);
    int nmatches = model->nmatches;			// number of ZOOPS matches in model being refined
    double best_threshold = model->score_threshold;

    //
    // Test models created from nested subsets of the model's sites.
    //
    // Initialize the nested model from the current model.
    Model nested_model = *model;
    for (i=0; i<alen; i++) for (j=0; j<w; j++) nested_model.counts[i][j] = NESTED_COUNT_PRIOR * background[i];
    double total_wgt_pos_count = 0;
    int total_pos_count=0;
    Model best_nested_model;				// the best nested model found so far
    best_nested_model.train_log_pvalue = 1;		// signals invalid model
    i_match = 0;
    for (i_subset=1; i_subset<=n_subsets; i_subset++) {
      double threshold = n_subsets > 1 ? best_score - (i_subset * inc) : model->score_threshold;
      DEBUG_FMT(HIGH_VERBOSE, "# NESTED THRESHOLD %d: %f\n", i_subset, threshold);
      //
      // Add the next (positive) sites to the nested model.
      //
      BOOL found_positive_match = False;
      for ( ; i_match<nmatches; i_match++) {
        Site *match = &(matches[i_match]);
        if (match->score < threshold) break;
        total_pos_count += match->pos_zoops; 	// The total positive ZOOPS count for seeing if we've got all sites.
        // Count to add:  minus the node's log_pvalue scaled by the fraction of its sites that are ZOOPS sites.
        double pos_scale = match->pos_count > 0 ? match->pos_zoops / match->pos_count : 0;
        double wgt_pos_count = -(match->log_pvalue) * pos_scale;
        total_wgt_pos_count += wgt_pos_count;	// Total weighted count for normalizing the counts matrix.
        if (match->is_positive) {
          found_positive_match = True;
          Uint pos = match->pos;
	  Uint seqstart = multiseq->seqstarts[match->seqno];
	  Uchar *word = multiseq->sequence+seqstart+pos;
	  for (j=0; j<w; j++) {
	    Uint aindex = match->strand != '-' ? A2I(word[j]) : C2I(word[w-j-1]);
	    nested_model.counts[aindex][j] += wgt_pos_count;
	  } // col
        }
      } // i_match

      // Continue if not a single new positive site added to nested_model.
      if (!found_positive_match) continue;

      // Convert counts to probabilities.
      for (i=0; i<alen; i++) for (j=0; j<w; j++) 
	nested_model.probs[i][j] = nested_model.counts[i][j]/(total_wgt_pos_count + NESTED_COUNT_PRIOR);
      // Convert probabilities to PSSM.
      INIT_PSSM_FROM_PROBS(&nested_model, background, multiseq->bg_order);
      if (verbosity >= HIGHER_VERBOSE) PRINT_MODEL(&nested_model, "Nested", 1);

      //
      // Score the sequences with the nested model and get its enrichment p-value.
      //
      srch_state->model = &nested_model;		// Nested model pointer passed via srch_state.
      Sbmdata* sbmdata = score_based_matching(options, srch_state, True);
      free_sbmdata(sbmdata);
      srch_state->model = model;			// Restore model pointer in srch_state.
      if (verbosity >= HIGH_VERBOSE) {
        exp10_logx(nested_model.train_log_pvalue/log(10), m1, e1, prec); 
        fprintf(stderr, "Nested model %d pvalue %3.1fe%+04.0f npos %d nneg %d score_thresh %f\n", 
          i_subset, m1,e1, nested_model.pos_count, nested_model.neg_count, nested_model.score_threshold);
      }
 
      // Free the nested model matches.
      free(nested_model.matches);
      nested_model.nmatches = 0;
      // Save the nested model if it is better than the model and the best nested model.
      if (nested_model.train_log_pvalue < model->train_log_pvalue && 
	nested_model.train_log_pvalue < best_nested_model.train_log_pvalue) {
	best_nested_model = nested_model;
        best_i_subset = i_subset;
        best_threshold = threshold;
      } // found improved model
      // Break if all ZOOPS sites already included.
      if (total_pos_count >= multiseq->npos) break;
    } // i_subset

    // Free the original model's sites.
    free(model->matches);
    model->nmatches = 0;

    // Replace contents of model with contents of best nested model if it is better.
    if (best_nested_model.train_log_pvalue < model->train_log_pvalue) {
      // Found a better model.
      *model = best_nested_model;
      exp10_logx(model->train_log_pvalue/log(10), m1, e1, prec); 
      if (n_subsets == 1) {
	DEBUG_FMT(NORMAL_VERBOSE, "# ROUND %d pvalue %3.1fe%+04.0f pos %d neg %d ZOOPS %d best_threshold %.3f\n", 
	  i_round+1, m1,e1, model->pos_count, model->neg_count, nmatches, best_threshold);
      } else {
	DEBUG_FMT(NORMAL_VERBOSE, "# ROUND %d pvalue %3.1fe%+04.0f pos %d neg %d ZOOPS %d best_score %f best_threshold %.3f inc %f best_i_subset %d / %d\n", 
	  i_round+1, m1,e1, model->pos_count, model->neg_count, nmatches, best_score, best_threshold, inc, best_i_subset, n_subsets);
      }
    } else {
      // Did not find a better model.
      break;
    }
  } // i_round

  // Set the model consensus sequence.
  model->consensus = get_single_letter_consensus(model);

  // Score the model on the hold-out sequences.
  if (srch_state->test_multiseq) {
    // Score the hold out sequences using the score_threshold in the model
    // to get an unbiased p-value.
    score_model_pssm(options, srch_state->test_multiseq, model, False, True, NONE, True);
  } else {
    // Set the p-value if there is no hold-out set.
    model->test_log_pvalue = DEFAULT_LOG_PVALUE;
  }

} // sbm_nested_subset_enrichment

// 
// Refine the final nref seeds of each width using score-based approximate matching.  
// Return the best overall model.
//
Model *sbm_refinement(
  STREME_OPTIONS_T *options,		// the program options
  int motifno,				// number of current motif
  Searchstate *srch_state,		// state variable for penalty-based matching
  ArrayEvaluatedseed *evaluated_seeds	// array containing the evaluated initial seeds
) {
  int iter, w, iseed;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Multiseq *multiseq = srch_state->multiseq;		// the training positive and negative sequences
  Multiseq *test_multiseq = srch_state->test_multiseq;	// the hold-out positive and negative sequences
  BOOL use_binomial = multiseq->use_binomial;		// use the binomial distribution
  Model *model = srch_state->model;			// the model
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  int num_widths = maxwidth - minwidth + 1;		// number of widths being tried
  Uint npos = multiseq->npos;				// number of positive training sequences
  double best_log_pvalue = 1;				// enrichment p-value
  double best_ratio = 0;				// enrichment ratio
  double log_pvt = log(options->pvt);			// log of p-value threshold
  Model *final_model;					// model to return
  final_model = (Model*) calloc(1, sizeof(Model));	// 0-filled
  final_model->test_log_pvalue = 0;			// not a reportable model yet
  int nref = MAX(1, options->nref);			// in case options->nref == 0

  // Get the number of candidate seeds for refinement.
  int num_evaluated_seeds = TOPINDEXARRAY(evaluated_seeds, Evaluatedseed) + 1;
  if (options->nref > 0) {
    DEBUG_FMT(NORMAL_VERBOSE, "# Refining the %d best evaluated seeds of each width in range [%d, %d]\n"
      "#   using score-based refinement (%d evaluated seeds)...\n", 
      options->nref, minwidth, maxwidth, num_evaluated_seeds);
   } else {
    DEBUG_FMT(NORMAL_VERBOSE, "# Refining the single best evaluated seed with width in range [%d, %d]\n"
      "#   using score-based refinement (%d evaluated seeds)...\n", 
      minwidth, maxwidth, num_evaluated_seeds);
   }

  // Sort the evaluated initial seeds.
  SORTARRAY(evaluated_seeds, Evaluatedseed, compare_evaluated_seeds);
  if (verbosity >= HIGH_VERBOSE) {
    for (iseed=0; iseed<num_evaluated_seeds && iseed<10; iseed++) {
      Evaluatedseed *evaluated_seed = PEEKARRAY(evaluated_seeds, iseed, Evaluatedseed);
      Subtreedata *seed = evaluated_seed->seed;
      w = evaluated_seed->width;
      DEBUG_FMT(NORMAL_VERBOSE, "#Evaluated seed %d: %*.*s log_pvalue %.2f width %d w0 %d\n", 
	iseed, w,w,seed->head, evaluated_seed->log_pvalue, evaluated_seed->width, evaluated_seed->seed->max_width);
    }
  }

  // Create a hash table to keep track of which words we have already evaluated.
  HASH_TABLE ht_words = hash_create(num_widths * nref, free);

  // Set the number of evaluated seeds remaining to refine.
  int n_evaluated_seeds[maxwidth+1];
  for (w = 1; w <= maxwidth; w++) {
    n_evaluated_seeds[w] = (w < minwidth) ? 0 : nref;
  }

  //
  // Refine nref of the best evaluated initial seeds of each width.
  //
  int num_refined_seeds;
  int max_refined_seeds = num_widths * nref;
  for (iseed=num_refined_seeds=0; iseed<num_evaluated_seeds && num_refined_seeds <= max_refined_seeds; iseed++) {

    // Get the next evaluated seed.
    Evaluatedseed *evaluated_seed = PEEKARRAY(evaluated_seeds, iseed, Evaluatedseed);
    Subtreedata *seed = evaluated_seed->seed;
    w = evaluated_seed->width;

    // See if the word for this seed has already been refined.
    Uchar *search_word = seed->head;
    char *key;
    asprintf(&key, "%*.*s", w, w, search_word);
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht_words);
    if (hte) {			// search word already in hash table
      continue;
    } else {			// search word not in hash table
      // Only evaluate nref evaluated seeds of each width.
      if (--n_evaluated_seeds[w] < 0) continue;
      num_refined_seeds++;
      hash_insert_str(key, ht_words);
    }
    free(key);

    // Fix the model width.
    model->width = w;
    model->initial_width = seed->max_width;
    model->width_ref_rank = nref - n_evaluated_seeds[w];
    model->iter = 0;

    // Set the search_state seed, width range (single w).
    srch_state->search_word = search_word;
    srch_state->mindepth = srch_state->maxdepth = w;

    // Initialize the PSSM to (0/1 + prior) consensus of SEED.
    INIT_PSSM_TO_CONSENSUS(model, search_word, REF_COUNT_PRIOR, multiseq->background, multiseq->bg_order);
    DEBUG_FMT(NORMAL_VERBOSE, "#   Refining evaluated seed %d: %*.*s log_pvalue %.2f width %d w0 %d\n", 
      num_refined_seeds, w,w,search_word, evaluated_seed->log_pvalue, evaluated_seed->width, evaluated_seed->seed->max_width);

    // 
    // Refine the model using nested subset enrichment.
    // Model is passed via srch_state and the best model found is returned there.
    sbm_nested_subset_enrichment(options, srch_state, options->nsubsets);

    // Print progress information.
    if (verbosity >= NORMAL_VERBOSE) {
      double m2, e2, m3, e3, m4, e4, prec=1;
      exp10_logx(model->train_log_pvalue/log(10), m2, e2, prec);
      exp10_logx(model->test_log_pvalue/log(10), m4, e4, prec);
      if (options->objfun == CD) {
	fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s' sd_pos %d sd_dtc %.1f sd_pv %.2f tr_pos %d tr_dtc %.1f tr_pv %3.1fe%+04.0f test_pos %d test_dtc %.1f test_pv %3.1fe%+04.0f\n",
	  motifno, w, seed->max_width, w, w, search_word, model->consensus,
	  seed->pos_count, seed->dtc_sum/seed->pos_count, seed->log_pvalue,
	  model->pos_count, model->dtc, m2, e2, 
	  model->test_pos_count, model->test_dtc, m4, e4
	);
      } else {
	if (use_binomial) {
	  fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s' sd_pos %d sd_neg %d sd_pv %.2f tr_pos %d tr_neg %d tr_bern %g tr_pv %3.1fe%+04.0f tr_rat %.1f test_pos %d test_neg %d test_bern %g test_pv %3.1fe%+04.0f test_rat %.1f\n",
	    motifno, w, seed->max_width, w, w, search_word, model->consensus, 
	    seed->pos_count, seed->neg_count, seed->log_pvalue,
	    model->pos_count, model->neg_count, multiseq->bernoulli, m2, e2, model->train_ratio,
	    model->test_pos_count, model->test_neg_count, test_multiseq->bernoulli, m4, e4, model->test_ratio
	  );
	} else {
	  fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' '%s' sd_pos %d sd_neg %d sd_pv %.2f tr_pos %d tr_neg %d tr_pv %3.1fe%+04.0f tr_rat %.1f test_pos %d test_neg %d test_pv %3.1fe%+04.0f test_rat %.1f\n",
	    motifno, w, seed->max_width, w, w, search_word, model->consensus,
	    seed->pos_count, seed->neg_count, seed->log_pvalue,
            model->pos_count, model->neg_count, m2, e2, model->train_ratio,
	    model->test_pos_count, model->test_neg_count, m4, e4, model->test_ratio
	  );
	} // Fisher Exact
      } // DE
    } // print progress

    // Print candidate motifs to TEXT ONLY if requested.
    if (options->cand) PRINT_MOTIF(model, motifno, "C", options->text_output);

    // Save this model if it is the best overall based on the training set.
    // Best model can be chosen either by training p-value or by training enrichment ratio.
    // If --nmotifs not given, peek at test_log_pvalue to try to find a model that can be reported.
    BOOL current_reportable = (options->nmotifs > 0 || model->test_log_pvalue <= log_pvt);
    BOOL best_reportable = (options->nmotifs > 0 || final_model->test_log_pvalue <= log_pvt);
    if ( 
      (iseed == 0) ||					// save first motif
      (current_reportable && ! best_reportable) ||	// save first reportable motif
      (
	(current_reportable || ! best_reportable)  && 	// save best motif
	( (options->usepv && model->train_log_pvalue < best_log_pvalue) ||
	  (! options->usepv && model->train_ratio > best_ratio)
	)						// save better reportable motif
      )
    ) {
      best_ratio = model->train_ratio;
      best_log_pvalue = model->train_log_pvalue;
      *final_model = *model;
    } else {
      // Free malloced things in model.
      free(model->consensus);
    }
  
    // Just refining a single seed, period?
    if (options->nref == 0) break;
    
  } // evaluated seed

  //
  // Do one final refinement with ignore_depth set very high.
  // so that all sites are included in search (slow).
  //
  w = final_model->width;
  DEBUG_FMT(NORMAL_VERBOSE, "#  Refining final model: '%*.*s' '%s'\n", w, w, final_model->seed, final_model->consensus);
  free(final_model->consensus);			// will be replaced
  srch_state->ignore_depth = MAX_WIDTH+1;
  srch_state->mindepth = srch_state->maxdepth = w;
  srch_state->model = final_model;
  sbm_nested_subset_enrichment(options, srch_state, options->nsubsets);
  srch_state->ignore_depth = options->ignore_depth;

  // free space
  hash_destroy(ht_words);

  return(final_model);
} // sbm_refinement

//
// 1) Evaluate the initial seeds using penalty-based matching to find the best seed of each width.
// 2) Refine the best seed of each width using iterative penalty-based matching.
// Returns (a pointer to) the model with the best p-value on the training set.
//
Model *find_best_model(
  STREME_OPTIONS_T *options,		// the program options
  int motifno,				// number of current motif
  Suffixtree *stree,			// the suffix tree
  Reference *rootref,			// the root
  Multiseq *multiseq,			// the training positive and negative sequences
  Multiseq *test_multiseq,		// the held-out positive and negative sequences
  ArraySubtreedataptr *initial_seeds	// the seeds to evaluate using approximate matching
) {
  int i, w, cnt;
  int maxwidth = options->maxwidth;
  Model *model = (Model*) calloc(1, sizeof(Model));	// 0-filled
  Model *final_model = NULL;

  // Initialize a model.
  model->alph = options->alph;
  model->alen = alph_size_core(options->alph);	// for convenience
  model->exp_pr_bkg = multiseq->exp_pr_bkg;
  model->pos_count = 0;
  model->neg_count = 0;
  model->test_pos_count = 0;
  model->test_neg_count = 0;

  // Initialize the search state.
  Searchstate srch_state;
  srch_state.stree = stree;
  srch_state.rootref = rootref;
  srch_state.multiseq = multiseq;
  srch_state.test_multiseq = test_multiseq;
  srch_state.mindepth = 0;
  srch_state.maxdepth = 0;
  srch_state.search_word = NULL;
  srch_state.model = model;			// initial MODEL of word being matched
  for (w=0; w<=MAX_WIDTH; w++) INITARRAY(&(srch_state.matching_nodes[w]), Subtreedataptr);
  INITARRAY(&(srch_state.mother), Bref);
  // Initialize the stack for keeping the depth and the number of mismatches.
  INITARRAY(&(srch_state.modelstate), Modelstate);
  Modelstate modelstate;
  modelstate.depth = 0;
  modelstate.errors = 0;
  modelstate.score = 0;
  PUSHARRAY(&(srch_state.modelstate), Modelstate, 128, modelstate);
  // For score-based matching only.
  srch_state.minscore = options->minscore;
  srch_state.ignore_depth = options->ignore_depth;
  srch_state.maxwidth = options->maxwidth;	// maximum depth ever searched
  // For penalty-based matching only.
  srch_state.mmr = 0;

  // Initialize the array of evaluated seeds.
  ArrayEvaluatedseed evaluated_seeds;
  INITARRAY(&evaluated_seeds, Evaluatedseed);

  if (options->srch == SBM) {
    // Evaluate initial seeds using score-based matching.
    sbm_evaluate_initial_seeds(options, initial_seeds, &srch_state, motifno, &evaluated_seeds);
    PRINTTIME("EVALUATESEEDS");
    // Find the best model by refining the best seeds using nested subset refinement.
    final_model = sbm_refinement(options, motifno, &srch_state, &evaluated_seeds);
  } else if (options->srch == PBM || options->srch == PBMNS) {
    // Evaluate initial seeds using penalty-based matching.
    int mmr_index;
    int num_mmrs = TOPINDEXARRAY(&options->mmr, double) + 1;
    Uint num_initial_seeds = TOPINDEXARRAY(initial_seeds, Subtreedataptr) + 1;
    DEBUG_FMT(NORMAL_VERBOSE, "#   Evaluating the top %d seeds (out of %d) of each width in range [%d, %d] ...\n", 
    options->neval, num_initial_seeds, MIN_SEED_WIDTH, maxwidth);
    for (mmr_index = 0; mmr_index < num_mmrs; mmr_index++) {
      srch_state.mmr = *(PEEKARRAY(&options->mmr, mmr_index, double));	// maximum rate of mismatches/position
      pbm_evaluate_initial_seeds(options, initial_seeds, &srch_state, motifno, mmr_index, &evaluated_seeds);
    } // mmr_index
    PRINTTIME("EVALUATESEEDS");
    // Find the best model by refining the best seeds using iterative, penalty-based matching.
    final_model = pbm_iterative_refinement(options, motifno, &srch_state, &evaluated_seeds);
  }
  PRINTTIME("REFINESEEDS");

  // Print progress: final model
  if (verbosity >= NORMAL_VERBOSE) {
    double m2, e2, m3, e3, m4, e4, prec=1;
    exp10_logx(final_model->train_log_pvalue/log(10), m2, e2, prec);
    exp10_logx(final_model->test_log_pvalue/log(10), m4, e4, prec);
    w = final_model->width;
    Uchar *seed = final_model->seed;
    if (options->srch == PBM || options->srch == PBMNS) {
      if (options->objfun == CD) {
	// CD
	fprintf(stderr, "# BEST-%d '%*.*s' '%s' w %d start_w %d mmr %g iter %d gamma %g pos_count %d dtc %.1f train_pvalue %3.1fe%+04.0f test_pvalue %3.1fe%+04.0f\n\n", 
	  motifno, w, w, final_model->seed, final_model->consensus, w, final_model->initial_width, final_model->mmr, final_model->iter,
	  final_model->gamma, final_model->pos_count, final_model->dtc, 
	  m2, e2,
	  m4, e4
	);
      } else {
	// DE
	fprintf(stderr, "# BEST-%d '%*.*s' '%s' w %d start_w %d mmr %g iter %d gamma %g pos_count %d neg_count %d train_pvalue %3.1fe%+04.0f train_ratio %.1f test_pvalue %3.1fe%+04.0f test_ratio %.1f\n\n", 
	  motifno, w, w, final_model->seed, final_model->consensus, w, final_model->initial_width, final_model->mmr, final_model->iter,
	  final_model->gamma, final_model->pos_count, final_model->neg_count, 
	  m2, e2, final_model->train_ratio, 
	  m4, e4, final_model->test_ratio
	);
      }
    } else if (options->srch == SBM) {
      if (options->objfun == CD) {
	// CD
	fprintf(stderr, "# BEST-%d '%*.*s' '%s' w %d start_w %d pos_count %d dtc %.1f train_pvalue %3.1fe%+04.0f test_pvalue %3.1fe%+04.0f\n\n", 
	  motifno, w, w, final_model->seed, final_model->consensus, w, final_model->initial_width,
	  final_model->pos_count, final_model->dtc, 
	  m2, e2,
	  m4, e4
	);
      } else {
	// DE
	fprintf(stderr, "# BEST-%d '%*.*s' '%s' w %d start_w %d pos_count %d neg_count %d train_pvalue %3.1fe%+04.0f train_ratio %.1f test_pvalue %3.1fe%+04.0f test_ratio %.1f\n\n", 
	  motifno, w, w, final_model->seed, final_model->consensus, w, final_model->initial_width,
	  final_model->pos_count, final_model->neg_count, 
	  m2, e2, final_model->train_ratio, 
	  m4, e4, final_model->test_ratio
	);
      }
    }
  } // print progress

  // Free storage.
  FREEARRAY(&(srch_state.modelstate), Modelstate);
  FREEARRAY(&evaluated_seeds, Evaluatedseed);

//FIXME: this was "xstreme"
  if (options->srch == PBMNS) {
    // Refine the model using nested subsets.
    nested_subset_enrichment(options, multiseq, final_model);
  }

  // Copy the seed into the model.
  final_model->seed = (Uchar *)strndup((char *)final_model->seed, final_model->width);
  final_model->elapsed_time = getruntime();

  // Free the scratch model.
  free(model);

  return(final_model);
} // find_best_model

//
// Erase the matches to the motif by setting them to SEPARATOR characters.
// Only the sites scoring better than the optimal score are erased.
//
void erase_matches(
  STREME_OPTIONS_T *options,	// the options
  Model *model,			// the model
  Multiseq *multiseq,		// the dataset to erase sites from
  BOOL is_ho			// erasing the hold-out set
) {
  Sint n_pos_erased = 0;
  Sint n_neg_erased = 0;
  Uint w = model->width;
  int i, j;

  // Identify the sites to erase and store them in the model.
  score_model_pssm(options, multiseq, model, False, False, PASSING, is_ho);

  // Erase the matches by setting them to the SEPARATOR character.
  for (i=0; i<model->nmatches; i++) {
    Uint seqno = model->matches[i].seqno;
    Uint pos = model->matches[i].pos;
    Uint seqstart = multiseq->seqstarts[seqno];
    Uchar *word = multiseq->sequence+seqstart+pos;
    Uint seqlen, rc_seqstart;
    Uchar *rc_word = NULL;
    if (multiseq->do_rc) {
      seqlen = multiseq->seqlengths[seqno];
      rc_seqstart = seqstart + multiseq->totallength/2 + 1;
      rc_word = multiseq->sequence + rc_seqstart + (seqlen - pos) - w;
    }

    // Erase match (from both strands).
    for (j=0; j<w; j++) {
      word[j] = SEPARATOR;
      if (multiseq->do_rc) rc_word[j] = SEPARATOR;
    }

    if (model->matches[i].is_positive) {
      n_pos_erased++;
    } else {
      n_neg_erased++;
    }
  }
  if (!is_ho) DEBUG_FMT(NORMAL_VERBOSE, "# Erasing %d positive and %d negative matches to the motif from seed: %*.*s\n", n_pos_erased, n_neg_erased, w, w, model->seed);

  // Free the list of matching sites
  free(model->matches);
} // erase_matches

void free_suffix_tree(
  Suffixtree *stree
) {
  // free the stree
  Subtreedata *stdptr;
  while ((stdptr = POPARRAY(&(stree->subtreedata), Subtreedata)) != NULL) {
    FREEBITTAB(stdptr->pos_seqno_bittab);
    if (stdptr->neg_seqno_bittab) FREEBITTAB(stdptr->neg_seqno_bittab);
    if (stdptr->pos_seqno_list) free(stdptr->pos_seqno_list);
    if (stdptr->neg_seqno_list) free(stdptr->neg_seqno_list);
   if (stdptr->scores) free(stdptr->scores);
  }
  FREEARRAY(&(stree->subtreedata), Subtreedata);
  freestree(stree);
} // free_suffix_tree

//
// Free the storage and check for leaks.
//
void cleanup(
  STREME_OPTIONS_T *options,		// the program options
  Multiseq *multiseq,
  Multiseq *test_multiseq
) {
  // Free the storage used.
  DEBUG_MSG(NORMAL_VERBOSE, "# Freeing storage...\n");

  // free the sequences
  FREESPACE_TLB(multiseq->sequence);
  freemultiseq(multiseq);
  if (test_multiseq) { 
    FREESPACE_TLB(test_multiseq->sequence);
    // Background was shared with multiseq and was free'd above.
    test_multiseq->background = test_multiseq->lcbp = NULL;
    freemultiseq(test_multiseq);
  }
  FREEARRAY(&(options->mmr), double);

  // Check for leaks.
  checkspaceleak ();
  mmcheckspaceleak ();
} // cleanup

//
// Initialize the alphabet lookup table.
// Letters in alphabet have index in [0,alen).
// Non-core letters will have index = alen and value SEPARATOR.
// Returns the alphabet length.
//
Uint initialize_st_alphabet(
  ALPH_T *alph			// the MEME-style alphabet
) {
  int i;
  int alen = alph_size_core(alph);
  for (i=0; i<MAX_ALENGTH; i++) {
   ALPHINDEX[i] = alen;
   COMPINDEX[i] = alen;
   ALPH[i] = COMPALPH[i] = SEPARATOR;
  }
  // Initialize the core symbols in the letter-to-index lookup table.
  for (i=0; i<alen; i++) {
   char c = ALPH[i] = alph_char(alph, i);
   ALPHINDEX[(Uint) c] = alph_index(alph, c);
  }
  // Initialize the core symbols in the complement letter-to-index lookup table.
  if (alph_has_complement(alph)) {
    for (i=0; i<alen; i++) {
      Uint c = ALPH[i];
      Uint ic = COMPINDEX[c] = alph_complement(alph, i);
      COMPALPH[c] = ALPH[ic];
    }
  }
  return(alen);
} // initialize_st_alphabet

/**********************************************************************
  print_streme_model_xml
***********************************************************************/
static void print_streme_model_xml(
  STREME_OPTIONS_T *options,	// STREME options
  Multiseq *multiseq,		// the training positive and negative sequences
  Multiseq *test_multiseq, 	// the held-out positive and negative sequences
  FILE *outfile          	// output file
) {
  int i;
  STR_T *b = str_create(10);

  // Get the name of the CPU.
  char *hostname = HOSTNAME;
  if (hostname[0] == '\0') hostname = "unknown";

  // Start the model section.
  fprintf(
    outfile,
    "  <model>\n"
    "    <command_line>%s</command_line>\n",
    xmlify(options->commandline, b, false)
  );

  // Print the sequence input information.
  fprintf(
    outfile,
    "    <train_positives count=\"%d\" positions=\"%d\" file=\"%s\"/>\n",
    multiseq->npos, multiseq->pos_length, xmlify(options->posfile, b, True)
  );
  fprintf(
    outfile,
    "    <train_negatives count=\"%d\" positions=\"%d\" from=\"%s\"",
    (options->objfun==CD) ? 0 : multiseq->nneg, 
    (options->objfun==CD) ? 0 : multiseq->neg_length,
    (options->objfun==CD) ? "none" : options->negfile ? "file" : "shuffled"
  );
  if (options->negfile) {
    fprintf(outfile, " file=\"%s\"/>\n", xmlify(options->negfile, b, True));
  } else {
    fprintf(outfile, "/>\n");
  }
  fprintf(
    outfile,
    "    <test_positives count=\"%d\" positions=\"%d\"/>\n",
    test_multiseq ? test_multiseq->npos : 0, test_multiseq ? test_multiseq->pos_length : 0
  );
  fprintf(
    outfile,
    "    <test_negatives count=\"%d\" positions=\"%d\"/>\n",
    test_multiseq ? test_multiseq->nneg : 0, test_multiseq ? test_multiseq->neg_length : 0
  );

  // Dummy field to keep MEME XML and HTML parsers happy.
  fprintf(
    outfile,
    "    <sequence_db/>\n"
  );

  // Print the alphabet.
  alph_print_xml(multiseq->alph, "alphabet", "    ", "  ", outfile);
  fprintf(outfile, "    <strands>%s</strands>\n",
    (alph_has_complement(multiseq->alph) ? (multiseq->do_rc ? "both" : "forward") : "none"));

  // Print the background model.
  fprintf(outfile, "    <background");
  for(i = 0; i < alph_size_core(multiseq->alph); i++) {
    fprintf(outfile, " %s=\"%.3g\"", alph_xml_id(multiseq->alph, i, b), multiseq->background[i]);
  }
  fprintf(outfile, " from=\"dataset\"/>\n");

  // Print the stopping criteria.
  fprintf(outfile, "    <stop");
  if (options->nmotifs > 0) {
    fprintf(outfile, " nmotifs=\"%d\"", options->nmotifs);
  } else {
    fprintf(outfile, " pvt=\"%g\"", options->pvt);
  }
  if (options->time > 0) {
    fprintf(outfile, " time=\"%g\"", options->time);
  }
  fprintf(outfile, "/>\n");

  // Print other input parameters
  fprintf(
    outfile,
    "    <objfun>%s</objfun>\n"
    "    <test>%s</test>\n"
    "    <minw>%d</minw>\n"
    "    <maxw>%d</maxw>\n"
    "    <kmer>%d</kmer>\n"
    "    <hofract>%g</hofract>\n"
    "    <neval>%d</neval>\n"
    "    <nref>%d</nref>\n"
    "    <niter>%d</niter>\n"
    "    <mmr>%s</mmr>\n"
    "    <patience>%d</patience>\n"
    "    <seed>%d</seed>\n"
    "    <useer>%s</useer>\n"
    "    <cand>%s</cand>\n"
    "    <host>%s</host>\n",
    (options->objfun == DE) ? "Differential Enrichment"
      : (options->objfun == CD) ? "Central Distance"
        : "Unknown objective function",
    (options->objfun == DE && ! multiseq->use_binomial) ? "Fisher Exact Test"
     : (options->objfun == DE && multiseq->use_binomial) ? "Binomial Test"
       : (options->objfun == CD) ? "Cumulative Bates Distribution"
         : "Unknown test",
    options->minwidth, 
    options->maxwidth,
    options->kmer,
    options->hofract,
    options->neval,
    options->nref,
    options->niter,
    options->mmr_string,
    options->patience,
    options->seed,
    options->usepv ? "no" : "yes",
    options->cand ? "yes" : "no",
    xmlify(hostname, b, false)
  );

  // Finish the model section
  fprintf(outfile, "  </model>\n");
  str_destroy(b, false);
} // print_streme_model_xml

/**********************************************************************
  print_streme_psfm_xml
**********************************************************************/
static void print_streme_psfm_xml(
  Model *model,		// the model
  FILE* outfile // pointer to output file
) {
  int i = 0;
  int j = 0;
  STR_T *b;
  int width = model->width;
  ALPH_T *alph = model->alph;

  b = str_create(3);
  for (i=0; i < width; i++) { // site position
    fprintf(outfile, "      <pos");
    for (j=0; j < alph_size_core(alph); j++) { // letter
      fprintf(
        outfile, " %s=\"%g\"", alph_xml_id(alph, j, b), model->probs[j][i]
      );
    }
    fprintf(outfile, "/>\n");
  }
  str_destroy(b, false);
} // print_streme_psfm_xml

/**********************************************************************
  print_streme_motifs_xml
***********************************************************************/
static void print_streme_motifs_xml(
  Model **models,		// the motifs
  int n_out_motifs,		// number of motifs to output
  Multiseq *multiseq,		// the training positive and negative sequences
  Multiseq *test_multiseq,	// the test positive and negative sequences
  FILE *outfile			// output file
) {
  fprintf(outfile, "  <motifs>\n");
  int i;
  double m1, e1, m2, e2, prec=1; \
  for (i = 0; i < n_out_motifs; i++) {
    exp10_logx(models[i]->train_log_pvalue/log(10), m1, e1, prec); \
    exp10_logx(models[i]->test_log_pvalue/log(10), m2, e2, prec); \
    fprintf(
      outfile,
      "    <motif"
      " id=\"%d-%s\""
      " alt=\"STREME-%d\""
      " width=\"%d\""
      " initial_width=\"%d\""
      " seed=\"%s\""
      " mmr=\"%g\""
      " score_threshold=\"%g\""
      " train_pos_count=\"%d\""
      " train_neg_count=\"%d\""
      " train_log_pvalue=\"%g\""
      " train_pvalue=\"%3.1fe%+04.0f\""
      " train_dtc=\"%.1f\""
      " train_bernoulli=\"%g\""
      " test_pos_count=\"%d\""
      " test_neg_count=\"%d\""
      " test_log_pvalue=\"%g\""
      " test_pvalue=\"%3.1fe%+04.0f\""
      " test_dtc=\"%.1f\""
      " test_bernoulli=\"%g\""
      " elapsed_time=\"%.1f\">\n",
      i + 1,				// <count>-<consensus>
      models[i]->consensus,		
      i + 1,				// STREME-<count>
      models[i]->width,
      models[i]->initial_width,
      models[i]->seed,
      models[i]->mmr,
      models[i]->score_threshold,
      models[i]->pos_count,
      models[i]->neg_count,
      models[i]->train_log_pvalue,
      m1, e1,
      models[i]->dtc,
      multiseq->bernoulli,
      models[i]->test_pos_count,
      models[i]->test_neg_count,
      models[i]->test_log_pvalue,
      m2, e2,
      models[i]->test_dtc,
      test_multiseq ? test_multiseq->bernoulli : -1,
      models[i]->elapsed_time
    );

    print_streme_psfm_xml(
      models[i],
      outfile
    );

    fprintf(outfile, "    </motif>\n");
  }
  fprintf(outfile, "  </motifs>\n");
} // print_streme_motifs_xml

//
// Print STREME results in TEXT format. 
//
static void print_streme_file_txt(
  STREME_OPTIONS_T *options,	// STREME options
  BOOL do_rc,			// doing reverse complement
  char *stopping_reason,	// reason search stopped
  double *background,		// background model
  Model **models,		// the discovered motifs
  int n_out_motifs		// the number of motifs to output
) {
  int i;

  // Print the header of the text output.
  print_streme_header(options->alph, do_rc, background, options->text_output);

  // Print the models.
  for (i=0; i<n_out_motifs; i++) PRINT_MOTIF(models[i], i+1, NULL, options->text_output);

  // Print the stopping reason.
  PSTARS(options->text_output);
  fprintf(options->text_output, "%s\n", stopping_reason);
} // print_streme_file_txt

//
// Print STREME results in XML format. 
//
static void print_streme_file_xml(
  STREME_OPTIONS_T *options,	// STREME options
  char *xml_path,		// path of XML file to create
  char *stopping_reason,	// reason search stopped
  Multiseq *multiseq,		// the training positive and negative sequences
  Multiseq *test_multiseq, 	// the held-out positive and negative sequences
  Model **models,		// the discovered motifs
  int n_out_motifs		// the number of motifs to output
) {
  FILE *outfile;
  if ((outfile = fopen(xml_path, "w")) == NULL) {
    fprintf(stderr, "WARNING: Unable to open XML file \"%s\" for writing.\n", xml_path);
    return;
  }
  fputs("<STREME version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">\n", outfile);
  print_streme_model_xml(options, multiseq, test_multiseq, outfile);
  print_streme_motifs_xml(models, n_out_motifs, multiseq, test_multiseq, outfile);
  // Replace any newlines in stopping_reason with spaces.
  char *t = stopping_reason;
  while ((t = strchr(t, '\n')) != NULL) { *t = ' '; };
  fprintf(outfile, "  <reason_for_stopping>%s</reason_for_stopping>\n", stopping_reason);
  fprintf(outfile, "  <run_time cpu=\"%.2f\"/>\n", getruntime());
  fprintf(outfile, "</STREME>\n");
  fclose(outfile);
} // print_streme_file_xml

//
// Print STREME results in HTML format.
//
static void print_streme_file_html(
  STREME_OPTIONS_T *options,	// STREME options
  char *xml_path, 		// path of XML file to process
  char *html_path 		// path of HTML file to create
) {
  // get the xml to html conversion script path
  char *prog = get_meme_libexec_file("streme_xml_to_html");
  if (prog != NULL) {
    // Create the conversion command.
    STR_T *cmd = str_create(0);
    str_append2(cmd, prog);
    str_append(cmd, " ", 1);
    str_append_path(cmd, 1, xml_path);
    str_append(cmd, " ", 1);
    str_append_path(cmd, 1, html_path);

    // Execute the command
    int ret = system(str_internal(cmd));
    if (!(WIFEXITED(ret) && WEXITSTATUS(ret) == 0)) {
      fprintf(stderr, "Warning: streme_xml_to_html exited abnormally and may "
        "have failed to create HTML output.\n");
    }

    // Cleanup.
    str_destroy(cmd, false);
    free(prog);
  } else {
    fprintf(stderr, "Warning: could not find streme_xml_to_html. "
      "The HTML output could not be created.\n");
  }
} // print_streme_file_html

/*
  This is the main function.
*/
int main(int argc, char *argv[])
{
  int i;
  STREME_OPTIONS_T options;
  Model **models = NULL;
  char *text_filename = "streme.txt";
  char *xml_filename = "streme.xml";
  char *html_filename = "streme.html";
  char *xml_path, *html_path;
  #define MAX_REASON_LENGTH 255
  char stopping_reason[MAX_REASON_LENGTH]; 

  // command line processing
  options.commandline = process_command_line(argc, argv, &options);

  // Initilize the clock for reporting times.
  initclock();

  srand_mt(options.seed);		// random seed for shuffling sequences
  set_randfunc((randfunc_t) random_mt); // for ushuffle
  INITPOWER2TABLE();			// needed by get_seqno_list()

  // Initialize the alphabet.
  Uint alen = initialize_st_alphabet(options.alph);
  BOOL do_rc = alph_has_complement(options.alph);

  // Input the sequences, converting non-core characters to SEPARATOR.
  Multiseq *test_multiseq = NULL;
  Multiseq *multiseq = read_pos_neg_seqs(&options, do_rc, &test_multiseq);

  // Set up for output.
  if (options.text_only) {
    options.text_output = stdout;
  } else {
    // Create the output directory.
    if (create_output_directory(options.output_dirname, options.allow_clobber, False)) {
      exit(EXIT_FAILURE);
    }
    // Create the path of the TEXT output file and open it.
    // Create the paths for XML and HTML files.
    char *path = make_path_to_file(options.output_dirname, text_filename);
    if ((options.text_output = fopen(path, "w")) == NULL) {
      fprintf(stderr, "ERROR: Unable to open text output file '%s' for writing.\n", path);
      exit(EXIT_FAILURE);
    }
    myfree(path);
    xml_path = make_path_to_file(options.output_dirname, xml_filename);
    html_path = make_path_to_file(options.output_dirname, html_filename);

    // Print the model header if we are outputting candidate motifs.
    if (options.cand) print_streme_header(options.alph, do_rc, multiseq->background, options.text_output);
  }

  // Find motif, erase motif, output motif, repeat.
  Suffixtree stree;	// The suffix tree.
  int imotif, n_found_motifs = 0, n_nonsig_motifs = 0;
  for (imotif=0; options.nmotifs==0 || imotif<options.nmotifs; imotif++) {
    Reference rootref;
    // Construct the suffix tree with positive and negative sequences, and maybe reverse complements.
    DEBUG_MSG(NORMAL_VERBOSE, "# Building suffix tree of positive and negative sequences...\n");
    if (constructstree (&stree, multiseq->sequence, multiseq->totallength) != 0) { SIMPLESTANDARDMESSAGE; }
    rootref.toleaf = False;
    rootref.address = ROOT(&stree);
    PRINTTIME("SUFFIXTREE");

    // Add exact counts to stree to get the initial seeds.
    // Seeds of tiny (starting) width can be useful.
    ArraySubtreedataptr *initial_seeds = 
      add_counts_to_stree(&stree, &rootref, multiseq, MIN_SEED_WIDTH, options.maxwidth, options.objfun);

    // Evaluate initial seeds using penalty-based matching.
    // Refine the best seed(s) of each width to find the best MODEL.
    Model *model = find_best_model(&options, imotif+1, &stree, &rootref, multiseq, test_multiseq, initial_seeds);
    PRINTTIME("FINDBESTMODEL");
    FREEARRAY(initial_seeds, Subtreedataptr);

    // Update the number of consecutive, non-significant motifs.
    n_nonsig_motifs = (exp(model->test_log_pvalue) <= options.pvt) ? 0 : n_nonsig_motifs + 1;
    
    // Save model for output as TEXT, XML and HMTL.
    if (n_found_motifs % 10 == 0) Resize(models, n_found_motifs+10, Model *);
    models[n_found_motifs++] = model;

    // Stop if stopping criterion reached.
    if (options.nmotifs == 0 && exp(model->test_log_pvalue) > options.pvt) {
      if (n_nonsig_motifs >= options.patience) {
	snprintf(stopping_reason, MAX_REASON_LENGTH, "Stopped because %d consecutive motifs exceeded p-value threshold (%g).", 
          options.patience, options.pvt);
	break;
      }
    } else if (options.nmotifs > 0 && imotif+1 == options.nmotifs) {
      snprintf(stopping_reason, MAX_REASON_LENGTH, "Stopped because maximum number of motifs (%d) reached.", options.nmotifs);
      break;
    }

    // Check how much time we have left and stop if not enough for another motif.
    double first_motif_time = 0;
    if (options.time > 0) {
      if (imotif == 0) first_motif_time = getruntime();
      if (options.time - getruntime() < 0.9 * first_motif_time) {
        snprintf(stopping_reason, MAX_REASON_LENGTH, 
          "Stopped because STREME would probably exceed the allowed time (%.2f secs) before\nfinding the next motif.", options.time);
        break;
      }
    }

    // Erase the sites in the training set and the hold-out set.
    erase_matches(&options, model, multiseq, False);
    if (test_multiseq) erase_matches(&options, model, test_multiseq, True);

    // Free the tree.
    free_suffix_tree(&stree);

  } // imotif

  // Free the tree.
  free_suffix_tree(&stree);

  //
  // Output TEXT, XML and HTML.
  //
  // Sort the models by test_log_pvalue.
  qsort(models, n_found_motifs, sizeof(Model *), compare_model_test_pvalue);
  // Remove the non-significant models, saving at least patience of them, if not using nmotifs.
  int n_out_motifs = options.nmotifs;
  if (options.nmotifs == 0) {
    n_nonsig_motifs = 0;
    for (imotif=0; imotif<n_found_motifs; imotif++) {
      if (exp(models[imotif]->test_log_pvalue) > options.pvt) n_nonsig_motifs++;
      if (n_nonsig_motifs > options.patience) break;
    }
    n_out_motifs = imotif;
  }
  //
  // Output TEXT first since it sets the consensus, then XML and HTML.
  print_streme_file_txt(&options, do_rc, stopping_reason, multiseq->background, models, n_out_motifs);
  if (! options.text_only) {
    print_streme_file_xml(&options, xml_path, stopping_reason, multiseq, test_multiseq, models, n_out_motifs);
    print_streme_file_html(&options, xml_path, html_path);
    free(xml_path);
    free(html_path);
  }

  // Clean up.
  for (i=0; i<n_found_motifs; i++) free(models[i]);
  free(models);
  cleanup(&options, multiseq, test_multiseq);

  // Print runtime statistics.
  PRINT_STATS(options.text_output, options.commandline);

  return(EXIT_SUCCESS);
} // main
