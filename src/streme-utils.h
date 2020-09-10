#ifndef STREME_UTILS_H
#define STREME_UTILS_H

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
#include "bates.h"
#include "binomial.h"
#include "fisher_exact.h"
#include "string-list.h"
#include "io.h"
#include "heap.h"
#include "ushuffle.h"
#include "st_types.h"
#include "st_symboldef.h"
#include "st_streetyp.h"
#include "st_spacedef.h"
#include "st_streeacc.h"
#include "st_streemac.h"
#include "st_megabytes.h"
#include "st_streehuge.h"
#include "st_arraydef.h"
#include "st_multidef.h"
#include "inputmultiseq.h"
#include "macros.h"
#include "matrix.h"
#include "motif.h"	// for motif2consensus
#include "xml-out.h"
#include "projrel.h"	// for ARCHIVE_DATE

// Imported from st_construct.c
Sint constructstree(Suffixtree *stree, SYMBOL *text, Uint textlen);
void freestree(Suffixtree *stree);
// Imported from st_mapfile.c
void mmcheckspaceleak(void);
// Imported from st_space.c
//void checkspaceleak(void);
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

// Prior on counts when initializing model.
#define PBM_SEED_PRIOR 0.01 /* "big" prior; used for 0/1 init */
#define PBM_COUNT_PRIOR 0.1
#define SBM_SEED_PRIOR 0.01
#define REF_COUNT_PRIOR 0.1
#define NESTED_COUNT_PRIOR 0.1 

// Minimum size of hold-out set.
#define MIN_HO_SIZE 5

#define MEME_BG_PRIOR 1

// Maximum allowed kmer size.
#define MAX_KMER 6

// Maximum allowed value for mmr. 
// Note: Limit to <= 0.22 for DNA, <= 0.35 for protein.
#define MAX_MMR 0.5

// Size for switching from list to bit table.
#define LISTSIZE 200

// Size of memory resize chunk for saving all sites.
#define RCHUNK 10000

// Size of p-value cache in doubles.
#define MAX_CACHE_SIZE 10000000

#define PRINTTREE 0

#define FLOAT_EPS 1e-10

// Objective function types.
typedef enum {DE, CD} OBJFUN_T;

// Motif search type.
typedef enum {SBM, PBM, PBMNS} SRCH_T;

// Saving matches type.
typedef enum {NONE, ZOOPS, PASSING} SAVE_MATCHES_T;

DEXTERN(OBJFUN_T, DEFAULT_OBJFUN, DE);
DEXTERN(SRCH_T, DEFAULT_SRCH, SBM);
DEXTERN(int, DEFAULT_ALPHABET_TYPE, Dna);
DEXTERN(int, DEFAULT_DNA_KMER, 3);
DEXTERN(int, DEFAULT_RNA_KMER, 1);
DEXTERN(int, DEFAULT_PROT_KMER, 1);
DEXTERN(int, DEFAULT_MINWIDTH, 8);
DEXTERN(int, DEFAULT_MAXWIDTH, 15);
DEXTERN(int, DEFAULT_NEVAL, 25);
DEXTERN(int, DEFAULT_NREF, 4);
DEXTERN(int, DEFAULT_NITER, 20);
DEXTERN(int, DEFAULT_NMOTIFS, 0);		// use pvt
DEXTERN(int, DEFAULT_TIME, 0);			// must be >= 0; 0->no limit
DEXTERN(double, DEFAULT_PVT, 0.05);
DEXTERN(int, DEFAULT_PATIENCE, 3);		// quit after this many consecutive non-significant motifs 
DEXTERN(char*, DEFAULT_DNA_MMR, "0.143,0.17,0.2,0.22");
DEXTERN(char*, DEFAULT_RNA_MMR, "0.143,0.17,0.2,0.22");
DEXTERN(char*, DEFAULT_PROT_MMR, "0.25,0.3,0.35");
DEXTERN(double, DEFAULT_MIN_PAL_RATIO, 0.85);
DEXTERN(double, DEFAULT_MAX_PAL_ED, 5);
DEXTERN(int, DEFAULT_MAXNEG, 0);
DEXTERN(double, DEFAULT_HOFRACT, 0.10);
DEXTERN(double, DEFAULT_MINSCORE, 0);
DEXTERN(int, DEFAULT_NSUBSETS, 1);
DEXTERN(int, DEFAULT_IGNORE_DEPTH, 5);	// Don't enforce score cutoff below this depth
DEXTERN(int, DEFAULT_SEED, 0);
DEXTERN(double, DEFAULT_PSEUDOCOUNT, 0);
DEXTERN(double, DEFAULT_LOG_PVALUE, 0);
DEXTERN(int, DEFAULT_VERBOSITY, NORMAL_VERBOSE);
DEXTERN(VERBOSE_T, verbosity, NORMAL_VERBOSE);	// for MEME routines

// The alphabets.
DEXTERN(char*, DNA, "ACGT");
DEXTERN(char*, RNA, "ACGU");
DEXTERN(char*, PROTEIN, "ACDEFGHIKLMNPQRSTVWY");

// Functions for converting MEME-style alphabet to st-style.
// Convert alphabet letter or its complement to an index in [0,alen) 
// and convert a letter to its complement, or an index to its complement.
#define MAX_ALENGTH 256
Uchar ALPH[MAX_ALENGTH+1];
Uchar COMPALPH[MAX_ALENGTH+1];
int ALPHINDEX[MAX_ALENGTH+1];
int COMPINDEX[MAX_ALENGTH+1];
#define I2A(i) ALPH[(i)]
#define A2I(a) ALPHINDEX[(Uint) (a)]
#define C2I(a) COMPINDEX[(Uint) (a)]
#define COMP(a) COMPALPH[(Uint) (a)]
#define I2CI(i) C2I(I2A(i))

//
// Convert a model to a palindrome.
//
#define PALINDROMIZE(model) \
{ \
  int i, j; \
  int w = (model)->width; \
  int alen = (model)->alen; \
  for (j=0; j<=w/2; j++) { \
    for (i=0; i<=alen; i++) { \
      (model)->probs[i][j] = \
        (model)->probs[I2CI(i)][w-j-1] = \
           ((model)->probs[i][j] + (model)->probs[I2CI(i)][w-j-1])/2.0; \
    } \
  } \
}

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
#define PRINT_MOTIF(model, motifno, index, text, stream) \
  { \
    int _i, _j; \
    double m1, e1, prec=1; \
    exp10_logx((model)->test_log_pvalue/log(10), m1, e1, prec); \
    if (text) { \
      fprintf((stream), "MOTIF %s%d-%g-%s\n", (text), (motifno), (double) (index), (model)->consensus); \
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
#define GET_PVALUE(log_pvalue, objfun, use_binomial, pos_count, neg_count, npos, nneg, bernoulli, dtc_sum, w, len, text, cache, cache_length) \
  { \
    if ((objfun) == DE) { \
      Uint tot_count = (pos_count) + (neg_count); \
      /* Initialize the sub_cache for this total count. */ \
      if (tot_count < (cache_length) && (cache)[tot_count] == NULL) { \
        (cache)[tot_count] = (double*) malloc((tot_count+1)*sizeof(double)); \
        Uint i; \
        for (i=0; i<=tot_count; i++) (cache)[tot_count][i] = 2; \
      } \
      /* Get the hashed p-value if possible */ \
      if (tot_count < (cache_length) && (cache)[tot_count][(pos_count)] <= 1) { \
        (log_pvalue) = (cache)[tot_count][(pos_count)]; \
      } else { \
	(log_pvalue) = \
          (use_binomial) ? \
	    /* DE: Binomial Test */ \
	    log_betai((pos_count), (neg_count) + 1, (bernoulli)) : \
	    /* DE: Fisher Exact Test */ \
	    getLogFETPvalue((pos_count), (npos), (neg_count), (nneg), False); \
      } \
      if (tot_count < (cache_length) && (cache)[tot_count][(pos_count)] > 1) { \
        (cache)[tot_count][(pos_count)] = (log_pvalue); \
      } \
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
  BOOL is_palindromic;				// model is palindromic
  double ed;					// palindrome edit distance
  Uint width_ref_rank;				// rank of seed among seeds of its width before refinement
  double mmr;					// maximum mismatch rate used
  int iter;					// number of refinement iterations done
  double probs[MAX_CUST_ALEN][MAX_WIDTH+2];	// PSPM
  double pssm[MAX_CUST_ALEN][MAX_WIDTH+2];	// log-odds PSSM
  double counts[MAX_CUST_ALEN][MAX_WIDTH+2];	// counts
  double penalties[MAX_CUST_ALEN][MAX_WIDTH+2];	// error penalties
  double min_penalty[MAX_WIDTH+2];		// penalty of best match of each width
  double exp_pr_model[MAX_WIDTH+2];		// E_bkg[Pr_model(word)]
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
  double elapsed_time;				// elapsed time (seconds) up until now
  char *consensus;				// single-letter consensus of model (malloced per model)
  Site *matches;				// positive and negative matches to erase (malloced per model)
  Uint nmatches;				// length of matches list
} Model;

// To hold current depth and number of errors during MODEL approximate matching.
typedef struct {
  Uint depth;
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
  double **pv_cache;	// cache for p-values, indexed by pos_count + neg_count
  Uint cache_length;	// length of pv_cache array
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
  //Uchar *search_word;	// start of word being matched
  Model *model;		// model being matched
  ArrayModelstate modelstate; // stack for depth and errors/score on path prior to current node
  ArraySubtreedataptr matching_nodes[MAX_WIDTH+2];	// node pointers for matching words of different widths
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


// Functions for converting MEME-style alphabet to st-style.
// Convert alphabet letter or its complement to an index in [0,alen)
// and convert a letter to its complement, or an index to its complement.
#define MAX_ALENGTH 256
Uchar ALPH[MAX_ALENGTH+1];
Uchar COMPALPH[MAX_ALENGTH+1];
int ALPHINDEX[MAX_ALENGTH+1];
int COMPINDEX[MAX_ALENGTH+1];
#define I2A(i) ALPH[(i)]
#define A2I(a) ALPHINDEX[(Uint) (a)]
#define C2I(a) COMPINDEX[(Uint) (a)]
#define COMP(a) COMPALPH[(Uint) (a)]
#define I2CI(i) C2I(I2A(i))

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
  double min_pal_ratio;			// minimum log_pvalue ratio for choosing palindromic model
  double max_pal_ed;			// maximum Euclidean distance for choosing palindromic model
//
  Arraydouble mmr;			// derived options
  FILE *text_output;
  char *commandline;
  double **pv_cache;			// cache for p-values, indexed by pos_count + neg_count
  int cache_length;			// length of pv_cache array
//
// Options for ENR only:
  ARRAYLST_T *motif_sources;            // filenames of the motif library
  ARRAYLST_T *include_patterns;         // Wildcard patterns of motif names to include
  ARRAYLST_T *exclude_patterns;         // Wildcard patterns of motif names to exclude
  double pseudocount;                   // add to the motif frequency counts
  char* bg_source;                      // file to get base freqs from
} STREME_OPTIONS_T;

void shuffle_multiseq(
  Multiseq *multiseq,                   // multiseq to shuffle
  int kmer,                             // preserve frequencies of k-mers
  Uchar fixed                           // the character to fix locations of
);

Multiseq *read_pos_neg_seqs(
  STREME_OPTIONS_T *options,
  BOOL do_rc,                           // append reverse complement of pos+neg sequences
                                        // negative sequences by shuffling positive sequences
  Multiseq **test_multiseq_ptr          // hold-out set
);

void set_multiseq_background(
  STREME_OPTIONS_T *options,
  Multiseq *multiseq,
  ALPH_T *alph,
  BOOL do_rc
);

void append_to_multiseq(
  Multiseq *multiseq,           // old sequences
  Multiseq *multiseq2,          // sequences to append
  BOOL is_ho
);

void append_rc_to_multiseq (Multiseq *multiseq);

void score_model_pssm(
  STREME_OPTIONS_T *options,            // STREME options
  Multiseq *multiseq,                   // the positive and negative sequences
  Model *model,                         // the model
  BOOL find_score_threshold,            // find the best score threshold and set in model
  BOOL set_pvalue,                      // compute the enrichment p-value of the model
  SAVE_MATCHES_T save_matches,          // ZOOPS: save best match (sorted) in every sequence (positive or negative) for nesting
                                        // PASSING: save all matches with score >= model->score_threshold for erasing
  BOOL is_ho                            // data is the hold-out set
);

int compare_site_score(
  const void *v1,
  const void *v2
);

Uint initialize_st_alphabet(
  ALPH_T *alph                  // the MEME-style alphabet
);

char *get_single_letter_consensus(
  Model *model
);

// Imported from st_mapfile.c
void mmcheckspaceleak(void);

#endif
