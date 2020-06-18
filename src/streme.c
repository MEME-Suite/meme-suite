//
// STREME -- Suffix Tree Robust Efficient Motif Elicitation
//
// TREE BUILD and COUNTING TIME COMPLEXITY:
// N*log(N) in the number of sequences. 
//   (100bp x 1e3, d=10: ?G, 0.07sec)
//   (100bp x 1e4, d=10: 1.6G, 1sec)
//   (100bp x 2e4, d=10: 51M, 2.7sec)	Note: swaps if we don't free BITTABs in branch2
//   (100bp x 1e5, d=10: 343M, 19sec)
//   (100bp x 2e5, d=10: 440M, 45sec)
//   (100bp x 1e6, d=10: 2G, 360sec)
// Linear in the length of sequences (as long as we use INITBITTAB_TLB!).
// Constant in maxdepth beyond a certain maxdepth 
//   (depending on the number and length of sequences).
//
/*
Here are some results using different values of mmr on the runtime to find 3 motifs
in a DNA dataset with 45K sequences of size 100bp.

streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.125:# FINALTIME	847.01 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.143:# FINALTIME	848.74 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.17:# FINALTIME	870.80 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.2:# FINALTIME	873.26 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.25:# FINALTIME	986.29 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.3:# FINALTIME	1371.93 seconds
streme_wgEncodeAwgTfbsBroadGm12878CtcfUniPk.narrowPeak.100bp.d98.shuf3.mmr0.34:# FINALTIME	2522.56 seconds
*/

#define DEFINE_GLOBALS
#include <stdio.h>
#include <stdarg.h> // for va_start, va_end
#include <getopt.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <libgen.h> // for basename
#include <config.h> // for VERSION
#include "alphabet.h"
#include "banner.h"
#include "utils.h"
#include "inputmultiseq.h"
#include "bates.h"
#include "binomial.h"
#include "fisher_exact.h"
#include "ushuffle.h"
#include "string-list.h"
#include "heap.h"
#include "io.h"
#include "pssm-distr.h"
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
  fprintf(stderr,"# %s\t%.2f seconds \t(cumulative %.2f seconds)\n", (text), getlasttime(), getruntime()); \
}

// Maximum allowed width of motifs.
#define MAX_WIDTH 100

// Minimum width of seeds.
#define MIN_SEED_WIDTH 3

// Minimum size of hold-out set.
#define MIN_HO_SIZE 5

// Prior on counts when initializing model.
#define EVAL_COUNT_PRIOR 0.01 /* "big" prior; used for 0/1 init */
#define PBM_COUNT_PRIOR 0.1
#define REF_COUNT_PRIOR 0.1

// Maximum allowed value for mmr. 
// Note: Limit to <= 0.22 for DNA, <= 0.35 for protein.
#define MAX_MMR 0.35

#define scaled_to_bit(x,w,scale,offset) (((x)/(scale)) + ((w)*(offset)))
#define bit_to_scaled(x,w,scale,offset) (NINT(((x) - ((w)*(offset))) * (scale)))

// Size for switching from list to bit table.
#define LISTSIZE 200 

#define PRINTTREE 0

// Alphabet types.
typedef enum {Dna, Rna, Protein, Custom} ALPHABET_T;

// Objective function types.
typedef enum {DE, CD} OBJFUN_T;

static char *DEFAULT_OUTPUT_DIRNAME = "streme_out";
const int DEFAULT_OBJFUN = DE;
const int DEFAULT_ALPHABET_TYPE = Dna;
const int DEFAULT_DNA_KMER = 1;
const int DEFAULT_RNA_KMER = 1;
const int DEFAULT_PROT_KMER = 1;
const int DEFAULT_MINWIDTH = 8;
const int DEFAULT_MAXWIDTH = 18;
const int DEFAULT_NEVAL = 25;
const int DEFAULT_NREF = 4;
const int DEFAULT_NITER = 20;
const int DEFAULT_NMOTIFS = 1;		// must be > 0
const double DEFAULT_PVT = 0.05;	// must be < DEFAULT_PVALUE
char *DEFAULT_DNA_MMR = "0.143,0.17,0.2,0.22";
char *DEFAULT_RNA_MMR = "0.143,0.17,0.2,0.22";
char *DEFAULT_PROT_MMR = "0.25,0.3,0.35";
const int DEFAULT_MAXNEG = 0;
const double DEFAULT_HOFRACT = 0.10;
const int DEFAULT_SEED = 0;
//FIXME
//const double DEFAULT_PVALUE = 0.5;
//const double DEFAULT_LOG_PVALUE = -0.693147180559945; 	// log(0.5)
const double DEFAULT_PVALUE = 1;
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
#define COMP(a) COMPALPH[(Uint) a]

// Compute the maximum allowed errors at a given width
// from the width, maximum mismatch rate and the minimum penalties.
#define MAX_ERRORS(srch_state, w) (w)*(srch_state)->mmr + (srch_state)->model->min_penalty[(w)]

// Compute the precision, recall and the F1 Score.
#define PRECISION(a,b) ((a)/((a)+(b)))
#define RECALL(a,p) ((a)/(p))
#define F1(a,b,p) ( 2 * PRECISION((a),(b)) * RECALL((a),(p)) / (PRECISION((a),(b)) + RECALL((a),(p))) )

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
#define COMPUTE_EXP_PR_BKG(model, multiseq, maxdepth) \
  { \
    int i; \
    double exp_pr_bkg_x = 0; \
    for (i=0; i<(model).alen; i++) exp_pr_bkg_x += (multiseq)->background[i] * (multiseq)->background[i]; \
    (model).exp_pr_bkg[0] = 1; \
    for (i=1; i<=(maxdepth); i++) { \
      (model).exp_pr_bkg[i] = (model).exp_pr_bkg[i-1] * exp_pr_bkg_x; \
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
      double psum = 0; \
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
	  fprintf(stderr, " %.3f", (model)->probs[i][j]); \
        } else if ((type) == 1) { \
	  fprintf(stderr, " %.3f", (model)->counts[i][j]); \
        } else if ((type) == 2) { \
	  fprintf(stderr, " %.3f", (model)->pssm[i][j]); \
        } \
      } \
      fprintf(stderr, "\n"); \
    } \
  }

// Print the MOTIF in MEME format. Prints the
// hold-out p-value in the "P=" field (the "E=" field in MEME output).
#define PRINT_MOTIF(model, motifno, text, mmr, stream) \
  { \
    int i, j; \
    double m4, e4, prec=1; \
    exp10_logx((model)->ho_log_pvalue/log(10), m4, e4, prec); \
    fprintf((stream), "MOTIF %s%d-%g-%*.*s\n", (text), (motifno), (mmr), (model)->width, (model)->width, (model)->seed); \
    fprintf((stream), "letter-probability matrix: alength= %d w= %d nsites= %d P= %3.1fe%+04.0f\n", \
      (model)->alen, (model)->width, (model)->pos_count, m4, e4); \
    for (j=0; j<(model)->width; j++) { \
      for (i=0; i<(model)->alen; i++) { \
        fprintf((stream), " %.6f", (model)->probs[i][j]); \
      } \
      fprintf((stream), "\n"); \
    } \
    fprintf((stream), "\n"); \
    fflush(stream); \
  }

#ifdef OBSOLETE
// Print the MOTIF in MEME format. Prints the unbiased
// hold-out p-value in the "P=" field (the "E=" field in MEME output).
#define PRINT_MOTIF(model, motifno, text, mmr, stream) \
  { \
    int i, j; \
    double m4, e4, prec=1; \
    exp10_logx((model)->ho_log_pvalue/log(10), m4, e4, prec); \
    fprintf((stream), "MOTIF %s%d-%g-%*.*s\n", (text), (motifno), (mmr), (model)->width, (model)->width, (model)->seed); \
    if ((model)->objfun == DE) { \
      if ((model)->use_binomial) { \
	fprintf((stream), "letter-probability matrix: alength= %d w= %d nsites= %d P= %3.1fe%+04.0f ho_pos %d ho_neg %d ho_bern %g tr_pos %d (%.2f%%) tr_neg %d (%.2f%%)\n", \
	  (model)->alen, (model)->width, (model)->pos_count, m4, e4, \
          (model)->ho_pos_count, (model)->ho_neg_count, (model)->ho_bernoulli, \
          (model)->pos_count, (double)(model)->pos_count/(model)->npos, \
          (model)->neg_count, (double)(model)->neg_count/(model)->nneg \
        ); \
      } else { \
	fprintf((stream), "letter-probability matrix: alength= %d w= %d nsites= %d P= %3.1fe%+04.0f ho_pos %d ho_neg %d tr_pos %d (%.2f%%) tr_neg %d (%.2f%%)\n", \
	  (model)->alen, (model)->width, (model)->pos_count, m4, e4, \
          (model)->ho_pos_count, (model)->ho_neg_count, \
          (model)->pos_count, (double)(model)->pos_count/(model)->npos, \
          (model)->neg_count, (double)(model)->neg_count/(model)->nneg \
        ); \
      } \
    } else { \
      fprintf((stream), "letter-probability matrix: alength= %d w= %d nsites= %d P= %3.1fe%+04.0f ho_pos %d ho_dtc %g tr_pos %d (%.2f%%) tr_dtc %g\n", \
	(model)->alen, (model)->width, (model)->pos_count, m4, e4, \
	(model)->ho_pos_count, (model)->ho_dtc, \
	(model)->pos_count, (double)(model)->pos_count/(model)->npos, \
	(model)->dtc \
      ); \
    } \
    for (j=0; j<(model)->width; j++) { \
      for (i=0; i<(model)->alen; i++) { \
	fprintf((stream), " %.6f", (model)->probs[i][j]); \
      } \
      fprintf((stream), "\n"); \
    } \
    fprintf((stream), "\n"); \
    fflush(stream); \
  }
#endif

void print_streme_header(
  ALPH_T *alph,
  BOOL do_rc,
  double *background,
  FILE *stream
) {
  int i; 
  int alen = alph_size_core(alph);

  char *program = "STREME - Motif discovery tool"; 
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
  fprintf((stream), "strands: %s\n", (do_rc) ? "+ -" : "+");
  fprintf((stream), "Background letter frequencies\n");
  for (i=0; i<alen; i++) {
    fprintf((stream), "%c %0.3g ", I2A(i), background[i]);
  }
  fprintf((stream), "\n\n");
  fflush(stream);
} // print_streme_header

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

// Motif Site
typedef struct {
  Uint seqno;		// input sequence number of site
  Uint pos;		// position of site in input sequence
  Uchar strand;		// '-': site is on negative (not input) strand
  double score;		// score of site
  BOOL is_positive;	// true if sequence is positive
  int dtc;		// distance between site center and sequence center
} Site;

// Motif MODEL.
typedef struct {
  ALPH_T *alph;					// the model's alphabet
  Uint alen;					// rows
  Uint width;					// columns
  Uint initial_width;				// initial width of seed node
  Uchar *seed;					// seed string
  Uint width_ref_rank;				// rank of seed among seeds of its width before refinement
  double mmr;					// maximum mismatch rate used
  int iter;					// number of refinement iterations done
  double probs[MAX_ALENGTH][MAX_WIDTH+1];	// PSPM
  double pssm[MAX_ALENGTH][MAX_WIDTH+1];	// log-odds PSSM
  double counts[MAX_ALENGTH][MAX_WIDTH+1];	// counts
  double penalties[MAX_ALENGTH][MAX_WIDTH+1];	// error penalties
  double min_penalty[MAX_WIDTH+1];		// penalty of best match of each width
  double exp_pr_model[MAX_WIDTH+1];		// E_bkg[Pr_model(word)]
  double exp_pr_bkg[MAX_WIDTH+1];		// E_bkg[Pr_bkg(word)]
  double gamma;					// probability that positive sequence has a site
  Uint npos;					// number of positive primary sequences
  Uint nneg;					// number of negative primary sequences
  Uint pos_count;				// best number of positives
  Uint neg_count;				// best number of negatives
  double bernoulli;				// Bernoulli probability for binomial test
  double dtc;					// mean distance from site center to sequence center
  Site *sites;					// sorted list of positive and negative sites
  Uint nsites;					// length of sites list
  double score_threshold;			// best threshold for separating pos and neg sites
  double min_possible_score;			// the minimum possible score of the PSSM
  double train_log_pvalue;			// best p-value on training set
  Uint ho_pos_count;				// best number of hold-out positives
  Uint ho_neg_count;				// best number of hold-out negatives 
  double ho_bernoulli;				// Bernoulli probability for binomial test on hold-out sequences
  double ho_dtc;				// best hold-out mean distance from site center to sequence center
  double ho_log_pvalue;				// best p-value on hold out set
  double wgt_pos_matches;			// PBM approximate positive matches
  double wgt_neg_matches;			// PBM approximate negative matches
  double wgt_dtc;				// PBM approximate mean distance to center
  double wgt_log_pvalue;			// PBM best approximate p-value on training set
  OBJFUN_T objfun;				// objective function
  BOOL use_binomial;				// use Binomial test with objfun==DE
} Model;

// To hold current depth and number of errors during MODEL approximate matching.
typedef struct {
  Uint depth;
  double errors;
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
  Multiseq *multiseq;	// the input primary sequences
  Multiseq *ho_multiseq;// the input hold-out sequences
  ArrayBref mother;	// the stack of mother nodes
  Uint mindepth;	// minimum node depth to get approximate matches for
  Uint maxdepth;	// maximum node depth to get approximate matches for
  double mmr;		// allowed mismatches per motif position [0,..1)
  Uchar *search_word;	// start of word being matched
  Model *model;		// model being matched
  ArrayModelstate modelstate; // stack for depth and number of errors on path prior to current node
  ArraySubtreedataptr matching_nodes[MAX_WIDTH+1];	// node pointers for matching words of different widths
} Searchstate;

// Result data from penalty-based matching, indexed by motif width.
typedef struct {
  double *wgt_log_pvalues;
  double *wgt_pos_matches;
  double *wgt_neg_matches;
  double *wgt_dtc_sum;
} Pbmdata;

// Structure for holding an evaluated seed.
typedef struct {
  Subtreedata *seed;
  int width; 
  double mmr;
  double wgt_log_pvalue;
} Evaluatedseed;
DECLAREARRAYSTRUCT(Evaluatedseed);

// Program options.
DECLAREARRAYSTRUCT(double);
typedef struct options {
  char *output_dirname;			// directory for STREME output
  BOOL allow_clobber;			// allow overwrite of directory
  BOOL output_text;			// output text only; don't create directory
  char *posfile;			// positive sequences filename
  char *negfile;			// negative sequences filename
  OBJFUN_T objfun;			// objective function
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
  int nmotifs;				// number of motifs to find
  char *mmr_string;	                // allowed mismatches per motif position [0,..1)
  int maxneg;				// limit number of negative sequences used
  double hofract;                       // fraction of sequences in hold-out set
  BOOL cand;                            // print candidate motifs of each width
  int seed;				// random seed for choosing hold-out set
//
  Arraydouble mmr;			// derived option
} STREME_OPTIONS_T;

// For memesuite programs.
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
    "     --objfun <objfun>        objective function\n"
    "                                de : discriminative enrichment\n"
    "                                cd : central distance\n"
    "                              default: de\n"
    "     --n <filename>           negative sequence file name;\n"
    "                              defaults: if --n is not given, then STREME\n"
    "                              creates negative sequences as follows:\n"
    "                                <objfun> = de, shuffle positive sequences\n"
    "                                         = cd, no negative sequences allowed\n"
    "     --kmer <kmer>            shuffle positive sequences preserving k-mers\n"
    "                              and the positions of the non-core characters\n"
    "                              default: %d (DNA, RNA) %d (Protein)\n"
    "     --o <output dir>         output directory; default: '%s'\n"
    "     --oc <output dir>        allow overwriting; default: '%s'\n"
    "     --text                   output text only; overrides --o and --oc;\n"
    "                              default: output to <output dir>\n"
    "     --dna                    sequences use standard DNA alphabet (default)\n"
    "     --rna                    sequences use standard RNA alphabet\n"
    "     --protein                sequences use standard protein alphabet\n"
    "     --alph <alph file>       sequences use custom alphabet;\n"
    "                              converts to uppercase unless both cases in core\n"
    "     --minw <minwidth>        minimum width for motifs;\n"
    "                              default: %d\n"
    "     --maxw <maxwidth>        maximum width for motifs;\n"
    "                              default: %d\n"
    "     --neval <neval>          evaluate <neval> seeds of each width;\n"
    "                              default: %d\n"
    "     --nref <nref>            refine <nref> evaluated seeds of each width;\n"
    "                              default: %d\n"
    "     --niter <niter>          maximum refinement iterations per seed;\n"
    "                              default: %d\n"
    "     --nmotifs <nmotifs>      stop if <nmotifs> motifs have been output;\n"
    "                              overrides --pvt if > 0, ignored if 0;\n"
    "                              default: %d\n"
    "     --pvt <pvt>              stop if hold-out p-value greater than <pvt>;\n"
    "                              overrides --nmotifs;\n"
    "                              default: only stop when <nmotifs> have been output\n"
    "     --mmr <mmr>              comma-separated numbers of allowed mismatches per\n"
    "                              motif position during seed evaluation [0, %g];\n"
    "                              default: %s (DNA, RNA)\n"
    "                                       %s (Protein)\n"
    "     --maxneg <maxneg>        max. number of negative sequences to use (0=all);\n"
    "                              default: %d\n"
    "     --hofract <hofract>      fraction of sequences in hold-out set;\n"
    "                              default: %g\n"
    "     --cand                   print candidate motifs of each width;\n"
    "                              default: print only final motifs\n"
    "     --seed <seed>            random seed for shuffling sequences;\n"
    "                              default: %d\n"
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
  fprintf(stderr, usage, DEFAULT_DNA_KMER, DEFAULT_PROT_KMER,
    DEFAULT_OUTPUT_DIRNAME, DEFAULT_OUTPUT_DIRNAME, 
    DEFAULT_MINWIDTH, DEFAULT_MAXWIDTH, DEFAULT_NEVAL, 
    DEFAULT_NREF, DEFAULT_NITER, DEFAULT_NMOTIFS, MAX_MMR, 
    DEFAULT_DNA_MMR, DEFAULT_PROT_MMR,
    DEFAULT_MAXNEG, DEFAULT_HOFRACT, DEFAULT_SEED);
  fflush(stderr);
  exit(EXIT_FAILURE);
} // usage

// An easy way of assigning a number to each option.
// Be careful that there are not more than 62 options as otherwise the value
// of '?' will be used.
enum Opts {
  OPT_P, OPT_N, OPT_KMER, OPT_O, OPT_OC, OPT_TEXT, OPT_OBJFUN,
  OPT_DNA, OPT_RNA, OPT_PROTEIN, OPT_ALPH,
  OPT_MINWIDTH, OPT_MAXWIDTH, OPT_NEVAL, OPT_NREF, OPT_NITER, OPT_NMOTIFS, 
  OPT_PVT, OPT_MMR, OPT_MAXNEG, OPT_HOFRACT, OPT_CAND, OPT_SEED, OPT_VERSION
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
    {"pvt", required_argument, NULL, OPT_PVT},
    {"mmr", required_argument, NULL, OPT_MMR},
    {"maxneg", required_argument, NULL, OPT_MAXNEG},
    {"hofract", required_argument, NULL, OPT_HOFRACT},
    {"cand", no_argument, NULL, OPT_CAND},
    {"seed", required_argument, NULL, OPT_SEED},
    {"version", no_argument, NULL, OPT_VERSION},
    {NULL, 0, NULL, 0} //boundary indicator
  };

  // Set options to defaults.
  memset(options, 0, sizeof(STREME_OPTIONS_T));
  options->output_dirname = DEFAULT_OUTPUT_DIRNAME;
  options->allow_clobber = true;
  options->output_text = false;
  options->posfile = NULL;
  options->negfile = NULL;
  options->objfun = DEFAULT_OBJFUN;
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
  options->mmr_string = NULL;		// flags no option given
  INITARRAY(&(options->mmr), double);	// derived option
  options->maxneg = DEFAULT_MAXNEG;
  options->hofract = DEFAULT_HOFRACT;
  options->cand = false;
  options->seed = DEFAULT_SEED;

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
        options->allow_clobber = true;
        break;
      case OPT_TEXT: // Output text only
        options->output_text = true;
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
      case OPT_PVT:
        options->pvt = atof(optarg);
        options->nmotifs = 0;
        break;
      case OPT_NMOTIFS:
        options->nmotifs = atoi(optarg);
        if (options->nmotifs > 0) options->pvt = DEFAULT_PVT;
        break;
      case OPT_MMR:
	options->mmr_string = optarg;
        break;
      case OPT_MAXNEG:
        options->maxneg = atoi(optarg);
        break;
      case OPT_HOFRACT:
        options->hofract = atof(optarg);
        break;
      case OPT_CAND:
        options->cand = True;
        break;
      case OPT_SEED:
        options->seed = atoi(optarg);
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
    usage("The number of seeds of each width to evaluate must be positive.  neval = %d",
      options->neval);
  }
  if (options->pvt <= 0 || options->pvt >= 1) {
    usage("The value of pvt must be in the range (0, 1).  pvt = %f", options->pvt);
  }
  if (options->nmotifs < 0) {
    usage("The value of nmotifs may not be negative.  nmotifs = %f", options->nmotifs);
  }
  if (options->objfun == CD && options->negfile != NULL) {
    usage("You may not specify a negative sequence file (%s) when using objective function ce.", options->negfile);
  }
  // Set the MEME-style alphabet and set defaults if they were not give for --kmer and --mmr.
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

  // make enough space for all the command line options, with one space between each
  int line_length = 0;
  for (i = 0; i < argc; i++) line_length += strlen(i == 0 ? basename(argv[0]) : argv[i]);
  // add on argc to allow one char per word for separating space + terminal '\0'
  char *commandline = (char*) malloc(sizeof(char)*(line_length+argc));
  int nextpos = 0;
  for (i = 0; i < argc; i++) {
    // been here before? put in a space before adding the next word
    if (nextpos) {
      commandline[nextpos] = ' ';
      nextpos++;
    }
    char *nextword = (i == 0) ? basename(argv[0]) : argv[i];
    strcpy(&commandline[nextpos], nextword);
    nextpos += strlen (nextword);
  }
  return(commandline);
} // process_command_line

//
// Append the reverse complement sequences to the end
// of the sequences in a multisequence object.
//
void append_rc_to_multiseq ( Multiseq *multiseq )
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
  Multiseq *multiseq2		// sequences to append
) {
  int i;
  Uint numofsequences = multiseq->numofsequences + multiseq2->numofsequences;
  Uint totallength = multiseq->totallength + multiseq2->totallength + 1;
  Uint neglength;

  // Trim the second set of sequences if they are longer (on average).
  double avglen = (multiseq->totallength - multiseq->numofsequences + 1.0) / multiseq->numofsequences;
  double avglen2 = (multiseq2->totallength - multiseq2->numofsequences + 1.0) / multiseq2->numofsequences;
  double trim_fraction = (avglen2 > avglen) ? avglen/avglen2 : 1;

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
// Compute the 0-order background model of and set it in a multiseq object.
//
void set_multiseq_background(
  Multiseq *multiseq,
  ALPH_T *alph,
  BOOL do_rc
) {
  int i;
  Uchar *seq = multiseq->sequence;
  Uint alen = alph_size_core(alph);

  // Create and initialize the background model.
  multiseq->background = (double *) malloc(alen * sizeof(double));
  for (i=0; i<alen; i++) multiseq->background[i] = 1;	// avoid zeros

  // Count the number of each core letter in all sequences.
  Uint nletters = 0;
  for (i=0; i<multiseq->totallength; i++) {
    Uint aindex = A2I(seq[i]);
    if (aindex != alen) {
      multiseq->background[aindex]++;
      nletters++;
      if (do_rc) {
        multiseq->background[C2I(seq[i])]++;
        nletters++;
      }
    }
  }

  // Normalize.
  fprintf(stderr, "# Background:");
  if (nletters > 0) {
    for (i=0; i<alen; i++) {
      multiseq->background[i] /= (nletters + alen);
      fprintf(stderr, " %c %.3g", I2A(i), multiseq->background[i]);
    }
  }
  fprintf(stderr, "\n");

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
  double dtc = 0;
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
      if (! is_negative) {
        // positive sequence
        if (! ISIBITSET(ancestorstdptr->pos_seqno_bittab, seqno)) {
	  SETIBIT(ancestorstdptr->pos_seqno_bittab, seqno);
          if (cnt_state->objfun == CD) {
	    // Add the distance from site to sequence center to the ancestor's sum.
	    // Note that we are assumming all sequences have the same length.
	    //CD: note that only the one site's distance gets counted per sequence.
	    dtc = fabs(pos - avg_poslen/2);
	    ancestorstdptr->dtc_sum += dtc;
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
          std.dtc_sum = dtc;
	  std.log_pvalue = DEFAULT_LOG_PVALUE;	// flag as leaf
	  std.seqno = original_seqno;
	  std.seqpos = pos;
	  if (cnt_state->multiseq->do_rc) {
	    get_rc_head(std.rc_head, cnt_state->multiseq, original_seqno, pos, maxdepth);
	  } else {
	    std.rc_head = NULL;
	  }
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
          use_binomial, nodestdptr->pos_count, 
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
  Multiseq *multiseq = srch_state->multiseq;
  Branchinfo branchinfo;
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
    return(*s1-*s2);
  }
} // compare_node_pvalue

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

  // Initialize the MODEL counts array to background frequencies.
  if (update) {
    for (i=0; i<alen; i++) {
      for (j=0; j<maxwidth; j++) {
        model->counts[i][j] = PBM_COUNT_PRIOR * background[i];
      }
    }
  }
  // Get E_bkg[Pr_model(word)] for each width.
  COMPUTE_EXP_PR_MODEL(model, multiseq, maxwidth);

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
    double possites = npos * (avg_poslen - w + 1);
    double negsites = nneg * (avg_neglen - w + 1);
    double bernoulli = use_binomial ? possites / (possites + negsites) : -1;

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

    // Loop over the matching words in increasing p-value order,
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

//FIXME
//if (update) fprintf(stderr, "iter %d i %d word %*.*s log_pvalue %.2f added_pos_matches %.1f Z_ij %.1g wgt_pos_count %.1f wgt_pos_matches %.1f\n",
  //model->iter, i, w,w,word, mnptr->log_pvalue, added_pos_matches, Z_ij, wgt_pos_count, wgt_pos_matches[w]);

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
      model->wgt_dtc = (objfun==CD) ? wgt_dtc_sum[w]/wgt_pos_matches[w] : 0;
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
        fprintf(stderr, "No sites found (nsites: %f).\n", nsites);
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
  Multiseq **ho_multiseq_ptr		// hold-out set
) {
  char *posfile = options->posfile;	// name of FASTA file with positive sequences
  char *negfile = options->negfile; 	// name of FASTA file with negative sequences or NULL
  ALPH_T *alph = options->alph;		// the sequence alphabet
  Uint alen = alph_size_core(alph);	// length of alphabet
  int kmer = options->kmer;		// shuffle preserving k-mer frequences if creating
  int maxneg = options->maxneg;		// limit # of sequences in negative set; 0=all
  double hofract = options->hofract;	// size of hold-out set

  Multiseq *multiseq = (Multiseq *) malloc(sizeof(Multiseq));
  Multiseq *ho_multiseq = hofract > 0 ? (Multiseq *) malloc(sizeof(Multiseq)) : NULL;
  Multiseq *negmultiseq = (Multiseq *) malloc(sizeof(Multiseq));
  Multiseq *ho_negmultiseq = hofract > 0 ? (Multiseq *) malloc(sizeof(Multiseq)) : NULL;

  // Read in the primary positive sequences.
  if (read_fasta_to_multiseq(multiseq, 1-hofract, 0, posfile, alph) != 0) { 
    fprintf(stderr, "ERROR: Unable to read positive sequence file '%s'.\n", posfile); 
    exit(EXIT_FAILURE);
  }

  // Read in the hold-out positive sequences.
  int ho_size = ROUND(hofract * multiseq->numofsequences / (1-hofract));
  if (ho_multiseq) {
    if (ho_size < MIN_HO_SIZE) {
      // Skip hold-out set. Reread the ALL the positive sequences.
      free(ho_multiseq);
      free(ho_negmultiseq);
      ho_multiseq = ho_negmultiseq = NULL;
      freemultiseq(multiseq);
      (void) read_fasta_to_multiseq(multiseq, 1, 0, posfile, alph);
      fprintf(stderr, "# Positive sequences \"%s\" - primary: %d hold-out: %d\n", posfile, multiseq->numofsequences, 0);
    } else {
      // Read in hold-out sequences.
      if (read_fasta_to_multiseq(ho_multiseq, hofract, 0, posfile, alph) != 0) { 
	fprintf(stderr, "ERROR: Unable to read hold-out sequences from file '%s'.\n", posfile); 
	exit(EXIT_FAILURE);
      }
      fprintf(stderr, "# Positive sequences \"%s\" - primary: %d hold-out: %d\n", 
        posfile, multiseq->numofsequences, ho_multiseq->numofsequences);
      ho_multiseq->npos = ho_multiseq->numofsequences;
      ho_multiseq->pos_length = ho_multiseq->totallength;
    }
  }
  multiseq->npos = multiseq->numofsequences;
  multiseq->pos_length = multiseq->totallength;

  // Set the background frequencies.
  set_multiseq_background(multiseq, alph, do_rc);

  // Get the primary negative sequences.
  if (options->objfun == DE) {
    // Read in the primary negative sequences.
    if (negfile == NULL) negfile = posfile;
    if (read_fasta_to_multiseq(negmultiseq, (ho_multiseq==NULL ? 1 : 1-hofract), maxneg, negfile, alph) != 0) { 
      fprintf(stderr, "ERROR: Unable to read negative sequence file '%s'.\n", negfile); 
      exit(EXIT_FAILURE);
    }
    multiseq->nneg = negmultiseq->numofsequences;
    // Shuffle the negative sequences if they are the positive sequences.
    if (negfile == posfile) shuffle_multiseq(negmultiseq, kmer, SEPARATOR);

    // Read in the hold-out negative sequences.
    if (ho_multiseq) {
      // Read in negative hold-out sequences.
      if (read_fasta_to_multiseq(ho_negmultiseq, hofract, 0, negfile, alph) != 0) { 
	fprintf(stderr, "ERROR: Unable to read hold-out sequences from file '%s'.\n", negfile); 
	exit(EXIT_FAILURE);
      }
      ho_multiseq->nneg = ho_negmultiseq->numofsequences;
      // Shuffle the negative hold-out sequences if they are the positive hold-out sequences.
      if (negfile == posfile) shuffle_multiseq(ho_negmultiseq, kmer, SEPARATOR);
    } 
    if (negfile != posfile) {
      fprintf(stderr, "# Negative sequences \"%s\" - primary: %d hold-out: %d\n", 
	negfile, negmultiseq->numofsequences, ho_negmultiseq ? ho_negmultiseq->numofsequences : 0);
    } else {
      fprintf(stderr, "# Negative sequences are shuffled positives (kmer=%d) - primary: %d hold-out: %d\n",
	kmer, multiseq->numofsequences, ho_multiseq ? ho_multiseq->numofsequences : 0);
    }

    // Append the primary negative sequences to the primary positive sequences
    // trimming the negatives if they have longer average length.
    append_to_multiseq(multiseq, negmultiseq);
    freemultiseq(negmultiseq);
    // Append the hold-out negative sequences to the hold-out primary positive sequences.
    if (ho_multiseq) {
      append_to_multiseq(ho_multiseq, ho_negmultiseq);
      freemultiseq(ho_negmultiseq);
    }
  } else {
    // Copy the original sequences (which may be memory mapped).
    Uchar *sequence = (Uchar *) malloc(multiseq->totallength * sizeof(Uchar));
    memcpy(sequence, multiseq->sequence, multiseq->totallength * sizeof(Uchar));
    if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
    multiseq->sequence = sequence;
    multiseq->nneg = 0;
    multiseq->neg_length = 0;
    if (ho_multiseq) {
      // Copy the original hold-out sequences (which may be memory mapped).
      Uchar *sequence = (Uchar *) malloc(ho_multiseq->totallength * sizeof(Uchar));
      memcpy(sequence, ho_multiseq->sequence, ho_multiseq->totallength * sizeof(Uchar));
      if (DELETEMEMORYMAP(ho_multiseq->sequence) != 0) FREESPACE(ho_multiseq->sequence);
      ho_multiseq->sequence = sequence;
      ho_multiseq->nneg = 0;
      ho_multiseq->neg_length = 0;
    }
  } // get negative sequences

  // Check if hold-out set was not created even though requested.
  if (hofract > 0 && ho_multiseq == NULL) {
    fprintf(stderr, "# Warning: No hold-out set was created because the positive hold-out set \n"
      "#   would have had only %d sequences (minimum=%d).\n",  ho_size, MIN_HO_SIZE);
  }

  // Ignore <pvt> if there is no hold-out set for computing unbiased p-values.
  if (ho_multiseq == NULL && options->nmotifs == 0) {
    options->nmotifs = DEFAULT_NMOTIFS;
    if (options->pvt != DEFAULT_PVT) {
      fprintf(stderr, "# Warning: No hold-out set or it is too small (< %d). Ignoring <pvt> (%g).\n",
	MIN_HO_SIZE, options->pvt);
    }
    options->pvt = DEFAULT_PVT;
  }
  
  // Append the reverse complement sequences to the positive (and negative sequences).
  if (do_rc) {
    append_rc_to_multiseq(multiseq);
    multiseq->do_rc = True;
    if (ho_multiseq) {
      append_rc_to_multiseq(ho_multiseq);
      ho_multiseq->do_rc = True;
    }
  }

  // Initialize the lookup table of starts, lengths and 
  // minimum and maximum lengths.
  Uint seqno;
  int i;
  BOOL use_binomial = False;
  for (i=0; i<2; i++) {
    Multiseq *mseq = (i==0) ? multiseq : ho_multiseq;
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
	double possites = mseq->npos * (mseq->avg_poslen - avg_w + 1);
	double negsites = mseq->nneg * (mseq->avg_neglen - avg_w + 1);
	mseq->bernoulli = use_binomial ? possites / (possites + negsites) : -1;
      } else {
	mseq->bernoulli = -1;
      }
    }
  }
 
  // Check that sequence lengths are OK for objective function.
  if (options->objfun == CD && 
    (
      multiseq->min_poslen != multiseq->max_poslen ||
      (ho_multiseq && ho_multiseq->min_poslen != ho_multiseq->max_poslen)
    )
  ) {
    fprintf(stderr, "ERROR: All sequences must be the same length with --objfun cd.\n");
    exit(EXIT_FAILURE);
  }

  // Announce how p-values are computed.
  if (options->objfun == DE) {
    multiseq->use_binomial = use_binomial;
    if (ho_multiseq) ho_multiseq->use_binomial = use_binomial;
    if (use_binomial) {
      fprintf(stderr, "# Using Binomial test for p-values because positive and negative sequences\n"
                      "# have different average lengths: %g vs. %g\n",
        multiseq->avg_poslen, multiseq->avg_neglen);
      fprintf(stderr, "# WARNING: p-values will be inaccurate if positive and negative\n"
                      "#          sequences have different length distributions.\n");
    } else {
      fprintf(stderr, "# Using Fisher Exact test for p-values.\n");
      if (ho_multiseq && (ho_multiseq->avg_poslen > ho_multiseq->avg_neglen)) {
        fprintf(stderr, "# WARNING: p-values may be too small because positive hold-out sequences\n"
                        "#          are longer on average than negative hold-out sequences: %g > %g.\n",
          ho_multiseq->avg_poslen, ho_multiseq->avg_neglen);
      }
    }
  } else if (options->objfun == CD) {
    fprintf(stderr, "# Using Cumulative Bates distribution for p-values.\n");
  }

  *ho_multiseq_ptr = ho_multiseq;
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
  OBJFUN_T objfun			// objective function
) {
  int i, cnt;
  Uint npos = multiseq->npos;
  Uint nneg = multiseq->nneg;

  fprintf(stderr, "# Adding sequence counts and p-values to nodes using depth first search...\n");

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
  Subtreedata *vnptr;
  ArraySubtreedataptr *valid_nodes = (ArraySubtreedataptr *) malloc(sizeof(ArraySubtreedataptr));
  INITARRAY(valid_nodes, Subtreedataptr);
  for (cnt = 0; cnt < num_valid_nodes; cnt++) {
    Uint subtreeindex = *(PEEKARRAY(&(cnt_state.valid_node_indices), cnt, Uint));
    vnptr = PEEKARRAY(&(stree->subtreedata), subtreeindex, Subtreedata);
    PUSHARRAY(valid_nodes, Subtreedataptr, 128, vnptr);
  }
  PRINTTIME("ADDCOUNTS");

  // Sort the valid nodes by p-value.
  fprintf(stderr, "# Sorting %d initial seed nodes by p-value...\n", num_valid_nodes);
  SORTARRAY(valid_nodes, Subtreedataptr, compare_node_pvalue);
  PRINTTIME("SORTSEEDS");

  // free the count state
  FREEARRAY(&(cnt_state.mother), Bref);
  FREEARRAY(&(cnt_state.ancestor), Bref);
  FREEARRAY(&(cnt_state.valid_node_indices), Uint);

  return(valid_nodes);
} // add_counts_to_stree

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

  if (s1->score < s2->score) {
    return(+1);
  } else if (s1->score > s2->score) {
    return(-1);
  } else if (s1->is_positive) {
   return(+1);
  } else {
    return(-1);	// order doesn't matter if both sites are positive or negative
  }
} // compare_site_score

//
//
// Score the model's pspm and set the p-value(s) on the given sequences.
// If save_sites == True, saves the sites in the model.
//
void score_model_pssm(
  STREME_OPTIONS_T *options,		// STREME options
  Multiseq *multiseq,			// the positive and negative sequences
  Model *model,				// the model
  BOOL find_score_threshold, 		// find the best score threshold and set in model
  BOOL save_sites,			// Save the sites in the model.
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
  Uint w = model->width;
  Uint alen = model->alen;
  Uint nsites = 0;
  Site *sites = (Site *) malloc(ntot * sizeof(Site));
  double possites = npos * (avg_poslen - w + 1);
  double negsites = nneg * (avg_neglen - w + 1);
  double bernoulli = use_binomial ? possites / (possites + negsites) : -1;

  // Convert PSPM to PSSM.  Don't redo for the hold-out set.
  // This is important because the multiseq->background is different.
  if (! is_ho) {
    model->min_possible_score = 0;
    for (j=0; j<w; j++) {
      double min_possible_score_j = 0;
      for (i=0; i<alen; i++) {
	model->pssm[i][j] = log(model->probs[i][j] / multiseq->background[i]);
	if (model->pssm[i][j] < min_possible_score_j) min_possible_score_j = model->pssm[i][j];
      }
      model->min_possible_score += min_possible_score_j;
    }
  }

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
        if (do_rc) {
	  Uint rc_aindex = A2I(rc_word[i]);
	  rc_score += model->pssm[rc_aindex][i];
        }
      } // w
      // See if there was a separator character in the word.
      if (i < w) {
        // Move position to the separator character.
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
      }
    } // pos
    // Record the best site in the current sequence unless
    // there were no valid sites in it.
    if (best_pos != -1) {
      sites[nsites].seqno = seqno;
      sites[nsites].pos = best_pos;
      sites[nsites].score = best_score;
      sites[nsites].strand = best_strand;
      sites[nsites].is_positive = (seqno < npos);
      sites[nsites].dtc = fabs(best_pos - (avg_poslen + w)/2.0) + 0.5;
      nsites++;
    }
  } // seqno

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
      // See if we have passed the score threshold (and that
      // we have at least the minimum number of sites to allow
      // p-values < 1e-3).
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
    model->ho_pos_count = unbiased_pos_count;
    model->ho_neg_count = unbiased_neg_count;
    model->ho_dtc = unbiased_pos_count > 0 ? unbiased_dtc_sum/unbiased_pos_count : -1;

    get_pvalue(model->ho_log_pvalue, objfun, use_binomial, 
      unbiased_pos_count, unbiased_neg_count, npos, nneg, bernoulli, 
      unbiased_dtc_sum, w, avg_poslen, "score_model_pssm (ho)");
  } else {
    model->pos_count = best_pos_count;
    model->neg_count = best_neg_count;
    model->dtc = (best_pos_count > 0) ? best_dtc_sum/best_pos_count : -1;
    model->score_threshold = best_score_threshold;
    get_pvalue(model->train_log_pvalue, objfun, use_binomial, 
      best_pos_count, best_neg_count, npos, nneg, bernoulli, 
      best_dtc_sum, w, avg_poslen, "score_model_pssm (train)");
  }

  // Save the sites in the model for erasing later.
  if (save_sites) {
    model->sites = sites;
    model->nsites = nsites;
  } else {
    free(sites);
  }
  
} // score_model_pssm

//
// Compare two evaluated seed objects in increasing wgt_log_pvalue order.
// This function returns
//   1 if s1->wgt_log_pvalue < s2->wgt_log_pvalue,
//   -1 if s1->wgt_log_pvalue > s2->wgt_log_pvalue,
// Break ties by preferring wider motifs and larger mmr.
//
int compare_evaluated_seeds(
  void *v1,
  void *v2
) {
  const Evaluatedseed *s1 = (const Evaluatedseed *) v1;
  const Evaluatedseed *s2 = (const Evaluatedseed *) v2;
  if (s1->wgt_log_pvalue > s2->wgt_log_pvalue) {
    return(+1);
  } else if (s1->wgt_log_pvalue < s2->wgt_log_pvalue) {
    return(-1);
  } else if (s1->width < s2->width) {
    return(+1);
  } else if (s1->width > s2->width) {
    return(-1);
  } else if (s1->mmr < s2->mmr) {
    return(+1);
  } else if (s1->mmr > s2->mmr) {
    return(-1);
  } else {
    return(s1-s2);
  }
} // compare_evaluated_seeds

//
// Evaluate the initial seeds using penalty-based matching to find the best seed of each width.
// Updates an array containing the evaluated seeds.
//
void evaluate_initial_seeds(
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
  Multiseq *multiseq = srch_state->multiseq;		// the primary positive and negative sequences
  double mmr = srch_state->mmr;				// maximum rate of mismatches/position
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  Model *model = srch_state->model;			// the model
  double *best_wgt_log_pvalues = (double *) malloc((maxwidth+1) * sizeof(double));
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
  fprintf(stderr, "#   Searching for %g-approximate matches to top %d seeds of each width in range [%d, %d] ...\n", 
    mmr, options->neval, 1, maxwidth);

  //
  // Evaluate the initial seeds using penalty-based matching.
  // Only neval seeds of each seed->max_width are evaluated.
  //
  Uint num_initial_seeds = TOPINDEXARRAY(initial_seeds, Subtreedataptr) + 1;
  for (cnt = 0; cnt < num_initial_seeds; cnt++) {
    Subtreedata *seed = *(PEEKARRAY(initial_seeds, cnt, Subtreedataptr));
    Uchar *seed_word = seed->head;

//FIXME
    //fprintf(stderr, "Evaluating %*.*s npos %d nneg %d dtc %g logpv %g\n", seed->max_width, seed->max_width, seed_word, seed->pos_count, seed->neg_count, seed->dtc_sum/seed->pos_count, seed->log_pvalue);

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
    INIT_MODEL_TO_CONSENSUS(model, seed_word, EVAL_COUNT_PRIOR, gamma, multiseq->background);
    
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
        evaluated_seed.wgt_log_pvalue = pbmdata->wgt_log_pvalues[w];
        PUSHARRAY(evaluated_seeds, Evaluatedseed, 128, evaluated_seed);
      }
    } // w

  } // initial seeds

  // free space
  free_pbmdata(pbmdata);

} // evaluate_initial_seeds

// 
// Iteratively refine the final seed of each width using 
// penalty-based approximate matching.  
// Return the best overall model.
//
Model iterative_refinement(
  STREME_OPTIONS_T *options,		// the program options
  int motifno,				// number of current motif
  Searchstate *srch_state,		// state variable for penalty-based matching
  ArrayEvaluatedseed *evaluated_seeds	// array containing the evaluated initial seeds
) {
  int i, j, iter, w;
  Suffixtree *stree = srch_state->stree;		// the suffix tree
  Multiseq *multiseq = srch_state->multiseq;		// the primary positive and negative sequences
  Multiseq *ho_multiseq = srch_state->ho_multiseq;	// the hold-out positive and negative sequences
  BOOL use_binomial = multiseq->use_binomial;		// use the binomial distribution
  Model *model = srch_state->model;			// the model
  int niter = options->niter;				// maximum number of refinement iterations
  Uint minwidth = options->minwidth;			// the minimum length of words to add counts for
  Uint maxwidth = options->maxwidth;			// the maximum length of words to add counts for
  int num_widths = maxwidth - minwidth + 1;		// number of widths being tried
  Pbmdata *pbmdata = NULL;				// initialized in penalty_base_matching()
  Uint npos = multiseq->npos;				// number of positive primary sequences
  double best_log_pvalue = 1;				// always save a model
  Model final_model;

  // Get the number of candidate seeds for refinement.
  int num_evaluated_seeds = TOPINDEXARRAY(evaluated_seeds, Evaluatedseed) + 1;
  fprintf(stderr, "# Refining the %d best evaluated seeds of each width in range [%d, %d]\n"
    "#   using iterative penalty-based matching (%d evaluated seeds)...\n", 
    options->nref, minwidth, maxwidth, num_evaluated_seeds);

  // Sort the evaluated initial seeds.
  SORTARRAY(evaluated_seeds, Evaluatedseed, compare_evaluated_seeds);

  // Create a hash table to keep track of which words we have already evaluated.
  HASH_TABLE ht_words = hash_create(num_widths * options->nref, free);

  // Set the number of evaluated seeds remaining to refine.
  int n_evaluated_seeds[maxwidth+1];
  for (w = 1; w <= maxwidth; w++) {
    n_evaluated_seeds[w] = (w < minwidth) ? 0 :options->nref;
  }

  //
  // Refine nref of the best evaluated initial seeds of each width.
  //
  int num_refined_seeds;
  int max_refined_seeds = num_widths * options->nref;
  for (i=num_refined_seeds=0; i<num_evaluated_seeds && num_refined_seeds <= max_refined_seeds; i++) {

    // Get the next evaluated seed.
    Evaluatedseed *evaluated_seed = PEEKARRAY(evaluated_seeds, i, Evaluatedseed);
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
    fprintf(stderr, "#   Refining evaluated seed %d: %*.*s wgt_log_pvalue %g initial gamma %g mmr %g\n", 
      num_refined_seeds, w,w, search_word, evaluated_seed->wgt_log_pvalue, gamma, mmr);

    // Iteratively refine the best seed MODEL.
    double wgt_log_pvalue = 0;
    for (iter=0; iter<niter; iter++) {
      Model saved_model = *model;
      // Model is passed via srch_state.
      pbmdata = penalty_based_matching(options, true, wgt_log_pvalue, srch_state, stree, pbmdata);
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

    // Score the primary sequences using the PSSM to find the best site in each
    // and the best threshold to separate positives and negatives.
    // Compute objective function p-value of motif.  Save the sites in the model.
    score_model_pssm(options, multiseq, model, True, True, False);

    // Score the model on the hold-out sequences.
    if (ho_multiseq) {
      // Score the hold out sequences using the score_threshold in the model
      // to get an unbiased p-value.
      score_model_pssm(options, ho_multiseq, model, False, False, True);
    } else {
      // Set the p-value if there is no hold-out set.
      model->ho_log_pvalue = DEFAULT_LOG_PVALUE;
    }
    // Print the best model for the current width.
    double m1, e1, m2, e2, m3, e3, m4, e4, prec=1;
    exp10_logx(wgt_log_pvalue/log(10), m1, e1, prec);
    exp10_logx(model->train_log_pvalue/log(10), m2, e2, prec);
    exp10_logx(model->ho_log_pvalue/log(10), m4, e4, prec);
    if (options->objfun == CD) {
      fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' mmr %g iter %d sd_pos %d sd_dtc %.1f sd_pv %.2f wgt_npos %.1f wgt_dtc %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_dtc %.1f tr_pv %3.1fe%+04.0f ho_pos %d ho_dtc %.1f ho_pv %3.1fe%+04.0f width_ref_rank %d\n",
	motifno, w, seed->max_width, w, w, search_word, mmr, model->iter,
	seed->pos_count, seed->dtc_sum/seed->pos_count, seed->log_pvalue,
	model->wgt_pos_matches, model->wgt_dtc, model->gamma,
	m1, e1, model->pos_count, model->dtc, m2, e2, 
	model->ho_pos_count, model->ho_dtc, m4, e4,
	model->width_ref_rank
      );
    } else {
      if (use_binomial) {
	fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' mmr %g iter %d sd_pos %d sd_neg %d sd_pv %.2f wgt_npos %.1f wgt_nneg %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_neg %d tr_bern %g tr_pv %3.1fe%+04.0f ho_pos %d ho_neg %d ho_bern %g ho_pv %3.1fe%+04.0f width_ref_rank %d\n",
	  motifno, w, seed->max_width, w, w, search_word, mmr, model->iter,
	  seed->pos_count, seed->neg_count, seed->log_pvalue,
	  model->wgt_pos_matches, model->wgt_neg_matches, model->gamma,
	  m1, e1, model->pos_count, model->neg_count, multiseq->bernoulli, m2, e2, 
	  model->ho_pos_count, model->ho_neg_count, model->ho_bernoulli, m4, e4,
	  model->width_ref_rank
	);
      } else {
	fprintf(stderr, "#   CAND-%d w %d w0 %d '%*.*s' mmr %g iter %d sd_pos %d sd_neg %d sd_pv %.2f wgt_npos %.1f wgt_nneg %.1f gamma %.3g wgt_pv %3.1fe%+04.0f tr_pos %d tr_neg %d tr_pv %3.1fe%+04.0f ho_pos %d ho_neg %d ho_pv %3.1fe%+04.0f width_ref_rank %d\n",
	  motifno, w, seed->max_width, w, w, search_word, mmr, model->iter,
	  seed->pos_count, seed->neg_count, seed->log_pvalue,
	  model->wgt_pos_matches, model->wgt_neg_matches, model->gamma,
	  m1, e1, model->pos_count, model->neg_count, m2, e2, 
	  model->ho_pos_count, model->ho_neg_count, m4, e4,
	  model->width_ref_rank
	);
      }
    }

    // Print candidate motifs if requested.
    if (options->cand) PRINT_MOTIF(model, motifno, "C", mmr, stdout);

    // Save this model if it is the best overall based on 
    // the training set.
    if (model->train_log_pvalue < best_log_pvalue) {
      best_log_pvalue = model->train_log_pvalue;
      final_model = *model;
    } else {
      // Free the sites if we are not saving the model.
      free(model->sites);
      model->sites = NULL;
    }
      
  } // evaluated seed

  // free space
  free(pbmdata);
  hash_destroy(ht_words);

  return(final_model);
} // iterative_refinement

//
// 1) Evaluate the initial seeds using penalty-based matching to find the best seed of each width.
// 2) Refine the best seed of each width using iterative penalty-based matching.
// Returns the model with the best p-value on the training set.
//
Model find_best_model(
  STREME_OPTIONS_T *options,		// the program options
  int motifno,				// number of current motif
  Suffixtree *stree,			// the suffix tree
  Reference *rootref,			// the root
  Multiseq *multiseq,			// the primary positive and negative sequences
  Multiseq *ho_multiseq,		// the held-out positive and negative sequences
  ArraySubtreedataptr *initial_seeds	// the seeds to evaluate using approximate matching
) {
  int i, w, cnt;
  int maxwidth = options->maxwidth;

  // Initialize a model.
  Model model, final_model;
  model.alph = options->alph;
  model.alen = alph_size_core(model.alph);	// for convenience
  model.bernoulli = multiseq->bernoulli;
  model.ho_bernoulli = ho_multiseq ? ho_multiseq->bernoulli : -1;
  // Initialize the expected probabilities under the background of words of each legal width.
  COMPUTE_EXP_PR_BKG(model, multiseq, maxwidth);
  // Set the objective function in the model.
  model.objfun = options->objfun;
  model.use_binomial = multiseq->use_binomial;
  model.npos = multiseq->npos;
  model.nneg = multiseq->nneg;

  // Initialize the search state.
  Searchstate srch_state;
  srch_state.stree = stree;
  srch_state.rootref = rootref;
  srch_state.multiseq = multiseq;
  srch_state.ho_multiseq = ho_multiseq;
  srch_state.model = &model;			// initial MODEL of word being matched

  // Initialize the stack for keeping the depth and the number of mismatches.
  INITARRAY(&(srch_state.modelstate), Modelstate);
  Modelstate modelstate;
  modelstate.depth = 0;
  modelstate.errors = 0;
  PUSHARRAY(&(srch_state.modelstate), Modelstate, 128, modelstate);

  int mmr_index;
  int num_mmrs = TOPINDEXARRAY(&options->mmr, double) + 1;
  double best_log_pvalue = 0;
  ArrayEvaluatedseed evaluated_seeds;
  Uint num_initial_seeds = TOPINDEXARRAY(initial_seeds, Subtreedataptr) + 1;
  fprintf(stderr, "# Evaluating the %d initial seeds using penalty-based matching...\n", num_initial_seeds);
  for (mmr_index = 0; mmr_index < num_mmrs; mmr_index++) {
    // Evaluate initial seeds using penalty-based matching.
    srch_state.mmr = *(PEEKARRAY(&options->mmr, mmr_index, double));	// maximum rate of mismatches/position
    evaluate_initial_seeds(options, initial_seeds, &srch_state, motifno, mmr_index, &evaluated_seeds);
  } // mmr_index
  PRINTTIME("EVALUATESEEDS");

  // Find the best model by refining the best seeds 
  // using iterative penalty-based matching.
  final_model = iterative_refinement(options, motifno, &srch_state, &evaluated_seeds);
  PRINTTIME("REFINESEEDS");

  // Print the final motif.
  double m2, e2, m3, e3, m4, e4, prec=1;
  exp10_logx(final_model.train_log_pvalue/log(10), m2, e2, prec);
  exp10_logx(final_model.ho_log_pvalue/log(10), m4, e4, prec);
  w = final_model.width;
  Uchar *seed = final_model.seed;
  if (options->objfun == CD) {
    //CD
    fprintf(stderr, "# BEST-%d '%*.*s' w %d start_w %d mmr %g iter %d gamma %g pos_count %d dtc %.1f train_pvalue %3.1fe%+04.0f ho_pvalue %3.1fe%+04.0f width_ref_rank %d\n\n", 
      motifno, w, w, final_model.seed, w, final_model.initial_width, final_model.mmr, final_model.iter,
      final_model.gamma, final_model.pos_count, final_model.dtc, m2, e2, m4, e4, 
      final_model.width_ref_rank
    );
  } else {
    // DE
    fprintf(stderr, "# BEST-%d '%*.*s' w %d start_w %d mmr %g iter %d gamma %g pos_count %d neg_count %d train_pvalue %3.1fe%+04.0f ho_pvalue %3.1fe%+04.0f width_ref_rank %d\n\n", 
      motifno, w, w, final_model.seed, w, final_model.initial_width, final_model.mmr, final_model.iter,
      final_model.gamma, final_model.pos_count, final_model.neg_count, m2, e2, m4, e4, 
      final_model.width_ref_rank
    );
  }

  // Free storage.
  FREEARRAY(&(srch_state.modelstate), Modelstate);
  FREEARRAY(&evaluated_seeds, Evaluatedseed);

  return(final_model);
} // find_best_model

//
// Erase the sites of a model by setting them to SEPARATOR characters.
// Only the sites scoring better than the optimal score are erased.
//
void erase_sites(
  Model *model,
  Multiseq *multiseq
) {
  Uint nsites = model->nsites;
  Site *sites = model->sites;
  Sint npos = model->pos_count;
  Sint nneg = model->neg_count;
  Uint w = model->width;
  int i, j;
  if (model->seed) fprintf(stderr, "# Erasing %d positive and %d negative sites for motif from seed: %*.*s\n", npos, nneg, w, w, model->seed);
  for (i=0; i<nsites; i++) {
    if (npos == 0 && nneg == 0) {
      break; 
    }
    if (sites[i].is_positive) {
      if (npos == 0) continue;
      npos--;
    } else {
      if (nneg == 0) continue;
      nneg--;
    }
    Uint seqno = sites[i].seqno;
    Uint pos = sites[i].pos;
    Uint seqstart = multiseq->seqstarts[seqno];
    Uchar *head = multiseq->sequence+seqstart+pos;
    for (j=0; j<w; j++) {
      head[j] = SEPARATOR;
    }
    if (multiseq->do_rc) {
//FIXME Is this working ever?  Sites are always marked on the input sequence, not the revcomp.
      Uint seqlen = multiseq->seqlengths[seqno];
      Uint totallength = (multiseq->totallength/2);
      BOOL on_revcomp = IS_SEQUENCE_ON_REVCOMP(multiseq, seqno);
      Uint rc_seqstart = (on_revcomp) ? seqstart - totallength - 1 : seqstart + totallength + 1;
      Uchar *rc_head = multiseq->sequence+rc_seqstart+(seqlen-pos-w);
      for (j=0; j<w; j++) {
	rc_head[j] = SEPARATOR;
      }
    }
  }
} // erase_sites

//
// Update the model to reflect its sites.
//
void update_model_from_sites(
  Model *model,
  Multiseq *multiseq
) {
  Uint nsites = model->nsites;
  Site *sites = model->sites;
  Sint npos = model->pos_count;
  Sint nneg = model->neg_count;
  Uint w = model->width;
  int alen = model->alen;
  int i, j;
  
  // Initialize the MODEL counts array to background frequencies.
  for (i=0; i<alen; i++) {
    for (j=0; j<w; j++) {
      model->counts[i][j] = PBM_COUNT_PRIOR * multiseq->background[i];
    }
  }

  // Update the MODEL counts from the positive sites.
  for (i=0; i<nsites; i++) {
    if (npos == 0) break; 
    if (sites[i].is_positive) {
      npos--;
    } else {
      continue;
    }
    Uint seqno = sites[i].seqno;
    Uint pos = sites[i].pos;
    Uchar strand = sites[i].strand;
    Uchar *head;
    // Site on negative strand?
    if (strand == '-') {
      Uint seqlen = multiseq->seqlengths[seqno];
      Uint totallength = (multiseq->totallength/2);
      Uint seqstart = multiseq->seqstarts[seqno] + multiseq->totallength/2 + 1;
      head = multiseq->sequence + seqstart + (seqlen - pos) - w;
     } else {
      Uint seqstart = multiseq->seqstarts[seqno];
      head = multiseq->sequence+seqstart+pos;
    }
    // Update the model counts.
    for (j=0; j<w; j++) {
      Uint aindex = A2I(head[j]);
      model->counts[aindex][j] += 1;
    } // col
  } // site

  // Convert MODEL counts to frequencies.
  for (i=0; i<alen; i++) {
    for (j=0; j<w; j++) {
      model->probs[i][j] = model->counts[i][j] / (model->pos_count + PBM_COUNT_PRIOR);
    } // col
  } // row

} // update_model_from_sites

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
  }
  FREEARRAY(&(stree->subtreedata), Subtreedata);
  freestree(stree);
} // free_suffix_tree

//
// Free the storage and check for leaks.
//
void cleanup(
  STREME_OPTIONS_T *options,		// the program options
  char *commandline,
  Multiseq *multiseq,
  Multiseq *ho_multiseq
) {
  // Free the storage used.
  fprintf(stderr, "# Freeing storage...\n");

  // free the sequences
  FREESPACE_TLB(multiseq->sequence);
  freemultiseq(multiseq);
  if (ho_multiseq) { 
    FREESPACE_TLB(ho_multiseq->sequence);
    freemultiseq(ho_multiseq);
  }
  FREEARRAY(&(options->mmr), double);

  //
  // Print runtime statistics.
  //
  fprintf(stderr,"# COMMAND\t%s\n", commandline);
  //fprintf(stderr,"# PEAKSPACE\t%.2f Mbytes\n", MEGABYTES(getspacepeak()+mmgetspacepeak()));
  fprintf(stderr,"# FINALTIME\t%.2f seconds\n", getruntime());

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

/*
  This is the main function.
*/
int main(int argc, char *argv[])
{
  int i;
  STREME_OPTIONS_T options;
  Suffixtree stree;
  Reference rootref;
  initclock();

  // command line processing
  char *commandline = process_command_line(argc, argv, &options);

  srand_mt(options.seed);		// random seed for shuffling sequences
  set_randfunc((randfunc_t) random_mt); // for ushuffle
  INITPOWER2TABLE();			// needed by get_seqno_list()

  // Initialize the alphabet.
  Uint alen = initialize_st_alphabet(options.alph);
  BOOL do_rc = alph_has_complement(options.alph);

  // Input the sequences, converting non-core characters to SEPARATOR.
  Multiseq *ho_multiseq = NULL;
  Multiseq *multiseq = read_pos_neg_seqs(&options, do_rc, &ho_multiseq);

  // Create the output directory.
  if (create_output_directory(options.output_dirname, options.allow_clobber, False)) {
    exit(EXIT_FAILURE);
  }

//FIXME - check --text switch
  // Print the header of the text output.
  print_streme_header(options.alph, do_rc, multiseq->background, stdout);

  // Find motif, erase motif, output motif, repeat.
  int imotif;
  Model model;
  for (imotif=0; options.nmotifs==0 || imotif<options.nmotifs; imotif++) {
    // Construct the suffix tree with positive and negative sequences, and maybe reverse complements.
    fprintf(stderr, "# Building suffix tree of positive and negative sequences...\n");
    if (constructstree (&stree, multiseq->sequence, multiseq->totallength) != 0) { SIMPLESTANDARDMESSAGE; }
    rootref.toleaf = False;
    rootref.address = ROOT(&stree);
    PRINTTIME("SUFFIXTREE");

    // Add exact counts to stree to get the initial seeds.
    // Seeds of tiny (starting) width can be useful.
    ArraySubtreedataptr *initial_seeds = 
      add_counts_to_stree(&stree, &rootref, multiseq, MIN_SEED_WIDTH, options.maxwidth, options.objfun);

    // Evaluate initial seeds using penalty-based matching.
    // Refine the best seed of each width to find the best MODEL.
    model = find_best_model(&options, imotif+1, &stree, &rootref, multiseq, ho_multiseq, initial_seeds);
    PRINTTIME("FINDBESTMODEL");
    FREEARRAY(initial_seeds, Subtreedataptr);

    // Output the motif model in MEME format.
    if (options.nmotifs > 0 || exp(model.ho_log_pvalue) <= options.pvt) {
      PRINT_MOTIF(&model, imotif+1, "", model.mmr, stdout);
    }

    // Test and print the stopping criterion) {
    if (options.nmotifs == 0 && exp(model.ho_log_pvalue) > options.pvt) {
      fprintf(stderr, "# Stopped because p-value threshold (%g) reached.\n", options.pvt);
      break;
    } else if (options.nmotifs > 0 && imotif+1 == options.nmotifs) {
      fprintf(stderr, "# Stopped because nmotifs (%d) reached.\n", options.nmotifs);
      break;
    }

    // Erase the sites in the training set.
    erase_sites(&model, multiseq);

    // Erase the sites in the hold-out set.
    if (ho_multiseq) {
      if (model.sites) free(model.sites);	// free the training set sites
      score_model_pssm(&options, ho_multiseq, &model, False, True, True);
      model.seed = NULL;			// prevent bogus message in erase_sites
      erase_sites(&model, ho_multiseq);
    }

    // Free the sites and the tree.
    free(model.sites);
    free_suffix_tree(&stree);

  } // imotif

  // Free the sites and the tree.
  free(model.sites);
  free_suffix_tree(&stree);

  // Clean up.
  cleanup(&options, commandline, multiseq, ho_multiseq);

  return(EXIT_SUCCESS);
} // main
