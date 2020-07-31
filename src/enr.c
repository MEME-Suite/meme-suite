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
#include "st_symboldef.h"
#include "st_streetyp.h"
#include "st_streeacc.h"
#include "st_multidef.h"
#include "macros.h"
#include "matrix.h"
#include "motif.h"	// for motif2consensus
#include "projrel.h"	// for ARCHIVE_DATE
#include "red-black-tree.h"
#include "motif-db.h"

// Imported from st_mapfile.c
void mmcheckspaceleak(void);
// Imported from st_space.c
void checkspaceleak(void);

// Maximum allowed width of motifs.
#define MAX_WIDTH 30

// Size for switching from list to bit table.
#define LISTSIZE 200 

// Size of memory resize chunk for saving all sites.
#define RCHUNK 10000

// Alphabet types.
typedef enum {Dna, Rna, Protein, Custom} ALPHABET_T;

// Objective function types.
typedef enum {DE, CD} OBJFUN_T;

static char *DEFAULT_OUTPUT_DIRNAME = "enr_out";
const int DEFAULT_OBJFUN = DE;
const int DEFAULT_ALPHABET_TYPE = Dna;
const int DEFAULT_DNA_KMER = 3;
const int DEFAULT_RNA_KMER = 1;
const int DEFAULT_PROT_KMER = 1;
const int DEFAULT_MINWIDTH = 8;
const int DEFAULT_MAXWIDTH = 15;
const double DEFAULT_HOFRACT = 0.10;
const int DEFAULT_SEED = 0;
const double DEFAULT_PSEUDOCOUNT = 0;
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
#define COMP(a) COMPALPH[(Uint) a]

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
  double exp_pr_bkg[MAX_WIDTH+1];		// E_bkg[Pr_bkg(word)]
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
  Multiseq *multiseq;	// the input training sequences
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
  BOOL text_only;			// output text only; don't create directory
  char *posfile;			// positive sequences filename
  char *negfile;			// negative sequences filename
  OBJFUN_T objfun;			// objective function
  int kmer;				// preserve k-mers when shuffle sequences
  ALPHABET_T alphabet_type;		// alphabet type (Dna, Rna, Protein, Custom)
  ALPH_T *alph;				// alphabet for dataset 
  char *alph_file;			// custom alphabet file
  int minwidth;				// minimum motif width
  int maxwidth;				// maximum motif width
  int seed;				// random seed for choosing hold-out set
  double hofract;                       // fraction of sequences in hold-out set
// From AME
  ARRAYLST_T *motif_sources;		// filenames of the motif library
  ARRAYLST_T *include_patterns; 	// Wildcard patterns of motif names to include
  ARRAYLST_T *exclude_patterns; 	// Wildcard patterns of motif names to exclude
  double pseudocount;			// add to the motif frequency counts
  char* bg_source;			// file to get base freqs from
//
  Arraydouble mmr;			// derived options
  FILE *text_output;
  char *commandline;
} ENR_OPTIONS_T;

// For memesuite programs (global).
VERBOSE_T verbosity = NORMAL_VERBOSE;

/*****************************************************************************
 * Print a usage message with an optional reason for failure.
 *****************************************************************************/
static void usage(char *format, ...) {
  va_list argp;
  char *usage =
    "\n"
    "Usage: enr [options]\n"
    "\n"
    "   Options:\n"
    "     --m <filename>           motif file name (required, may be repeated)\n"
    "     --p <filename>           positive sequence file name (required)\n"
    "     --objfun ce|de           objective function (<objfun>)\n"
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
    "     --dna                    sequences use standard DNA alphabet (default)\n"
    "     --rna                    sequences use standard RNA alphabet\n"
    "     --protein                sequences use standard protein alphabet\n"
    "     --alph <alph_file>       sequences use alphabet defined in <alph_file>;\n"
    "                              converts to uppercase unless both cases in core\n"
    "     --hofract <hofract>      fraction of sequences in hold-out set;\n"
    "                              default: %g\n"
    "     --seed <seed>            random seed for shuffling sequences;\n"
    "                              default: %d\n"
    "     --bfile <bfile>          background model file; default: motif file freqs\n"
    "     --pseudocount <pc>       pseudocount for creating PWMs from motifs;\n"
    "                              default: %g\n"
    "     --inc <pattern>          name pattern to select as motif; may be\n"
    "                              repeated; default: all motifs are used\n"
    "     --exc <pattern>          name pattern to exclude as motif; may be\n"
    "                              repeated; default: all motifs are used\n"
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
    DEFAULT_HOFRACT, DEFAULT_SEED, DEFAULT_PSEUDOCOUNT, DEFAULT_VERBOSITY);
  fflush(stderr);
  exit(EXIT_FAILURE);
} // usage

// An easy way of assigning a number to each option.
// Be careful that there are not more than 62 options as otherwise the value
// of '?' will be used.
enum Opts {
  OPT_M, OPT_P, OPT_N, OPT_KMER, OPT_O, OPT_OC, OPT_TEXT, OPT_OBJFUN,
  OPT_DNA, OPT_RNA, OPT_PROTEIN, OPT_ALPH,
  OPT_BFILE, OPT_PSEUDOCOUNT, OPT_INC, OPT_EXC,
  OPT_HOFRACT, OPT_SEED, OPT_VERBOSITY, OPT_VERSION
};

/***********************************************************************
 Process command line options and return the command line string.
 ***********************************************************************/
static char *process_command_line(int argc, char* argv[], ENR_OPTIONS_T *options) {
  int i;
  struct option streme_options[] = {
    {"m", required_argument, NULL, OPT_M},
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
    {"hofract", required_argument, NULL, OPT_HOFRACT},
    {"seed", required_argument, NULL, OPT_SEED},
    {"bfile", required_argument, NULL, OPT_BFILE},
    {"pseudocount", required_argument, NULL, OPT_PSEUDOCOUNT},
    {"inc", required_argument, NULL, OPT_INC},
    {"exc", required_argument, NULL, OPT_EXC},
    {"verbosity", required_argument, NULL, OPT_VERBOSITY},
    {"version", no_argument, NULL, OPT_VERSION},
    {NULL, 0, NULL, 0} //boundary indicator
  };

  // Set options to defaults.
  memset(options, 0, sizeof(ENR_OPTIONS_T));
  options->output_dirname = DEFAULT_OUTPUT_DIRNAME;
  options->allow_clobber = True;
  options->text_only = false;
  options->posfile = NULL;
  options->negfile = NULL;
  options->objfun = DEFAULT_OBJFUN;
  options->kmer = -1;			// flags no option given
  options->alphabet_type = DEFAULT_ALPHABET_TYPE;
  options->alph = NULL;
  options->alph_file = NULL;
  options->minwidth = DEFAULT_MINWIDTH;
  options->maxwidth = DEFAULT_MAXWIDTH;
  options->hofract = DEFAULT_HOFRACT;
  options->seed = DEFAULT_SEED;
  options->motif_sources = arraylst_create();
  options->bg_source = NULL;
  options->pseudocount = DEFAULT_PSEUDOCOUNT;
  options->include_patterns = arraylst_create();
  options->exclude_patterns = arraylst_create();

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
      case OPT_M:
        arraylst_add(optarg, options->motif_sources);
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
      case OPT_HOFRACT:
        options->hofract = atof(optarg);
        break;
      case OPT_SEED:
        options->seed = atoi(optarg);
        break;
      case OPT_BFILE:
        options->bg_source = optarg;
        break;
      case OPT_PSEUDOCOUNT:
	options->pseudocount = atof(optarg);
        break;
      case OPT_INC:
        arraylst_add(optarg, options->include_patterns);
        break;
      case OPT_EXC:
        arraylst_add(optarg, options->exclude_patterns);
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
  if (options->objfun == CD && options->negfile != NULL) {
    usage("You may not specify a negative sequence file (%s) when using --objfun ce.", options->negfile);
  }
  if (arraylst_size(options->motif_sources) == 0) {
    usage("You must provide at least one motif file using --m.");
  }
  // Set the MEME-style alphabet and set defaults if they were not give for --kmer.
  if (options->alphabet_type == Dna) {
    options->alph = alph_dna();
    if (options->kmer == -1) options->kmer = DEFAULT_DNA_KMER;
  } else if (options->alphabet_type == Rna) {
    options->alph = alph_rna();
    if (options->kmer == -1) options->kmer = DEFAULT_RNA_KMER;
  } else if (options->alphabet_type == Protein) {
    options->alph = alph_protein();
    if (options->kmer == -1) options->kmer = DEFAULT_PROT_KMER;
  } else if (options->alphabet_type == Custom) {
    options->alph = alph_load(options->alph_file, True); // load custom alphabet
    // Die if a MEME-style alphabet did not load successfully.
    if (options->alph == NULL) exit(EXIT_FAILURE);
    // Use DNA defaults for custom alphabets.
    if (options->kmer == -1) options->kmer = DEFAULT_DNA_KMER;
  }
  if (verbosity < 1 || verbosity > 5) {
    usage("The verbosity level must be in the range [1, ..., 5]. verbosity = %d", verbosity);
  }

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

  // Normalize (and print to stderr).
  DEBUG_MSG(NORMAL_VERBOSE, "# Background:");
  if (nletters > 0) {
    for (i=0; i<alen; i++) {
      multiseq->background[i] /= (nletters + alen);
      DEBUG_FMT(NORMAL_VERBOSE, " %c %.3g", I2A(i), multiseq->background[i]);
    }
  }
  DEBUG_MSG(NORMAL_VERBOSE, "\n");

} // set_multiseq_background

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
  ENR_OPTIONS_T *options,
  BOOL do_rc 				// append reverse complement of pos+neg sequences
					// negative sequences by shuffling positive sequences
) {
  char *posfile = options->posfile;	// name of FASTA file with positive sequences
  char *negfile = options->negfile; 	// name of FASTA file with negative sequences or NULL
  ALPH_T *alph = options->alph;		// the sequence alphabet
  Uint alen = alph_size_core(alph);	// length of alphabet
  int kmer = options->kmer;		// shuffle preserving k-mer frequences if creating
  double hofract = options->hofract;    // size of test set

  Multiseq *multiseq = (Multiseq *) malloc(sizeof(Multiseq));
  Multiseq *negmultiseq = (Multiseq *) malloc(sizeof(Multiseq));

  // Read in the training positive sequences.
  if (read_fasta_to_multiseq(multiseq, 1-hofract, 0, posfile, alph) != 0) { 
    fprintf(stderr, "ERROR: Unable to read positive sequence file '%s'.\n", posfile); 
    exit(EXIT_FAILURE);
  }

  multiseq->npos = multiseq->numofsequences;
  multiseq->pos_length = multiseq->totallength;

  // Set the background frequencies.
  set_multiseq_background(multiseq, alph, do_rc);

  // Get the training negative sequences.
  if (options->objfun == DE) {
    // Read in the training negative sequences.
    if (negfile == NULL) negfile = posfile;
    if (read_fasta_to_multiseq(negmultiseq, 1-hofract, 0, negfile, alph) != 0) { 
      fprintf(stderr, "ERROR: Unable to read negative sequence file '%s'.\n", negfile); 
      exit(EXIT_FAILURE);
    }
    multiseq->nneg = negmultiseq->numofsequences;
    // Shuffle the negative sequences if they are the positive sequences.
    if (negfile == posfile) shuffle_multiseq(negmultiseq, kmer, SEPARATOR);

    if (negfile != posfile) {
      DEBUG_FMT(NORMAL_VERBOSE, "# Negative sequences \"%s\" - %d\n",
	negfile, negmultiseq->numofsequences);
    } else {
      DEBUG_FMT(NORMAL_VERBOSE, "# Negative sequences are shuffled positives (kmer=%d) - %d\n",
	kmer, multiseq->numofsequences);
    }

    // Append the training negative sequences to the training positive sequences
    // trimming the negatives if they have longer average length.
    append_to_multiseq(multiseq, negmultiseq, False);
    freemultiseq(negmultiseq);
  } else {
    // Copy the original sequences (which may be memory mapped).
    Uchar *sequence = (Uchar *) malloc(multiseq->totallength * sizeof(Uchar));
    memcpy(sequence, multiseq->sequence, multiseq->totallength * sizeof(Uchar));
    if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
    multiseq->sequence = sequence;
    multiseq->nneg = 0;
    multiseq->neg_length = 0;
  } // get negative sequences

  // Append the reverse complement sequences to the positive (and negative sequences).
  if (do_rc) {
    append_rc_to_multiseq(multiseq);
    multiseq->do_rc = True;
  }

  // Initialize the lookup table of starts, lengths and 
  // minimum and maximum lengths.
  Uint seqno;
  int i;
  BOOL use_binomial = False;
  Multiseq *mseq = multiseq;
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
 
  // Check that sequence lengths are OK for objective function.
  if (options->objfun == CD && multiseq->min_poslen != multiseq->max_poslen
  ) {
    fprintf(stderr, "ERROR: All sequences must be the same length with --objfun cd.\n");
    exit(EXIT_FAILURE);
  }

  // Announce how p-values are computed.
  if (options->objfun == DE) {
    multiseq->use_binomial = use_binomial;
    if (use_binomial) {
      DEBUG_FMT(NORMAL_VERBOSE, "# Using Binomial test for p-values because positive and negative sequences\n"
                      "# have different average lengths: %g vs. %g\n",
        multiseq->avg_poslen, multiseq->avg_neglen);
      DEBUG_MSG(NORMAL_VERBOSE, "# WARNING: p-values will be inaccurate if positive and negative\n"
                      "#          sequences have different length distributions.\n");
    } else {
      DEBUG_MSG(NORMAL_VERBOSE, "# Using Fisher Exact test for p-values.\n");
    }
  } else if (options->objfun == CD) {
    DEBUG_MSG(NORMAL_VERBOSE, "# Using Cumulative Bates distribution for p-values.\n");
  }

  return(multiseq);
} // read_pos_neg_seqs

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
// Score the given sequences using the model's PSPM the p-value(s) in the model.
// Also can return all matches with score >= model->score_threshold.
//
void score_model_pssm(
  ENR_OPTIONS_T *options,		// STREME options
  Multiseq *multiseq,			// the positive and negative sequences
  Model *model,				// the model
  BOOL find_score_threshold, 		// find the best score threshold and set in model
  BOOL save_all_matches,		// save all matches (score >= model->score_threshold) for erasing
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
  Site *sites = save_all_matches ? NULL : (Site *) malloc(ntot * sizeof(Site));
  Uint nmatches = 0;
  Site *matches = NULL;
  double pos_sites = npos * (avg_poslen - w + 1);
  double neg_sites = nneg * (avg_neglen - w + 1);
  double bernoulli = use_binomial ? pos_sites / (pos_sites + neg_sites) : -1;

  // Convert PSPM to PSSM.  Don't redo for the hold-out set.
  // This is important because the multiseq->background is different.
  if (! is_ho) {
    model->min_possible_score = 0;
    for (j=0; j<w; j++) {
      double min_possible_score_j = 0;
      for (i=0; i<alen; i++) {
	model->pssm[i][j] = log(model->probs[i][j] / multiseq->background[i])/log(2);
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
        // Save the site if it is a MATCH and we are saving all matches (for erasing).
	if (save_all_matches && score >= score_threshold) {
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
    // there were no valid sites in it or we are saving all matches.
    if (!save_all_matches && best_pos != -1) {
      sites[nsites].seqno = seqno;
      sites[nsites].pos = best_pos;
      sites[nsites].score = best_score;
      sites[nsites].strand = best_strand;
      sites[nsites].is_positive = (seqno < npos);
      sites[nsites].dtc = fabs(best_pos - (avg_poslen + w)/2.0) + 0.5;
      nsites++;
    }
  } // seqno

  // Done if just getting all the matches for erasing.
  // Save all the matches in the model.
  if (save_all_matches) {
    model->matches = matches;
    model->nmatches = nmatches;
    return;
  }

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
  model->pos_count = best_pos_count;
  model->neg_count = best_neg_count;
  model->dtc = (options->objfun == CD && best_pos_count > 0) ? best_dtc_sum/best_pos_count : -1;
  model->score_threshold = best_score_threshold;
  get_pvalue(model->train_log_pvalue, objfun, use_binomial, 
    best_pos_count, best_neg_count, npos, nneg, bernoulli, 
    best_dtc_sum, w, avg_poslen, "score_model_pssm (train)");
  model->train_ratio = (best_pos_count+1.0)/(best_neg_count+1);

  // Free space.
  free(sites);
  
} // score_model_pssm

//
// Free the storage and check for leaks.
//
void cleanup(
  ENR_OPTIONS_T *options,		// the program options
  Multiseq *multiseq
) {
  // Free the storage used.
  DEBUG_MSG(NORMAL_VERBOSE, "# Freeing storage...\n");

  // Free the things saved in options.
  alph_release(options->alph);
  arraylst_destroy(NULL, options->include_patterns);
  arraylst_destroy(NULL, options->exclude_patterns);
  arraylst_destroy(NULL, options->motif_sources);

  // free the sequences
  FREESPACE_TLB(multiseq->sequence);
  freemultiseq(multiseq);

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
  ALPH_T *alph                  // the MEME-style alphabet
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

/*************************************************************************
 * Read in the motif databases.
 *************************************************************************/
ARRAYLST_T *enr_load_motifs_and_background(
  ENR_OPTIONS_T *options,
  bool separate_namespaces,     // keep motif DB namespaces separate
  bool xalph,                   // convert motifs to alphabet specified in options
  ARRAY_T **background,         // OUT the background
  int *max_width                // OUT maximum motif width
)
{
  int i, num_motifs = 0;
  ARRAYLST_T *dbs = arraylst_create_sized(arraylst_size(options->motif_sources));
  RBTREE_T *motif_names = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, NULL);

  ALPH_T *alph = options->alph;
  assert(alph != NULL);
  bool use_rc = alph_has_complement(alph);

  bool stdin_used = false;      // set if path is "-"
  *max_width = 0;               // maximum motif width
  for (i = 0; i < arraylst_size(options->motif_sources); i++) {

    // Get the name of the next motif db.
    char *motif_source = (char*) arraylst_get(i, options->motif_sources);
    DEBUG_FMT(NORMAL_VERBOSE, "Loading motifs from file '%s'\n", motif_source);

    // Load the motifs from this file.
    MOTIF_DB_T *db = read_motifs_and_background(
      i,                        // id of DB file
      motif_source,             // motif file name (or special word)
      "Query motifs",           // type of database for error messages
      NULL,                     // get one motif by name
      NULL,                     // get one motif by index
      options->include_patterns,// get set of motifs by name (or NULL)
      options->exclude_patterns,// exclude this set of motifs by name (or NULL)
      true,                     // allow motifs with zero probability entries
      false,                    // don't create RC copies, appended
      options->pseudocount,     // multiply times background model
      false,                    // set_trim
      0,                        // trim_bit_threshold
      &(options->bg_source),    // background file; may be changed
      true,                     // make bg symmetrical if alph complementable
      background,               // will be set if id==0
      options->posfile,          // sequence file name
      alph,                     // sequence alphabet
      xalph,                    // set motif conversion alphabet
      false,                    // don't remove extension from name
      false,                    // don't remove ".meme" extension from name
      false,                    // don't replace underscores in name
      &stdin_used               // IN/OUT check and set if path is "-"
    );

    // Get maximum motif width and check for motif name uniqueness across all DBs.
    int warn_type = NO_WARNING;
    int i;
    for (i=0; i<arraylst_size(db->motifs); i++) {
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
    num_motifs += arraylst_size(db->motifs);

    if (warn_type && verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
  } // motif_files

  // Check that we found suitable motifs.
  if (num_motifs == 0) die("No acceptable motifs found.");

  // Cleanup
  rbtree_destroy(motif_names);

  return(dbs);
} // enr_load_motifs_and_background

/*************************************************************************
 * Convert motif to STREME model format.
 * Only sets the STREME PSPM matrix from the MEME motif frequency matrix.
 *************************************************************************/
Model *motif2streme(
  MOTIF_T *motif,
  Multiseq *multiseq
) {
  int i, j;
  Model *model = (Model *)malloc(sizeof(Model));
  model->alph = get_motif_alph(motif);
  model->alen = alph_size_core(model->alph);
  model->width = get_motif_length(motif);
  // PSPM
  for (i=0; i<model->alen; i++)
    for (j=0; j<model->width; j++)
      model->probs[i][j] = get_matrix_cell(j, i, get_motif_freqs(motif));
  model->score_threshold = 0;
  return(model);
} // motif2streme

/*
  Compute and print STREME objective function scores for each motif in the input.
*/
int main(int argc, char *argv[])
{
  int i, db_i, motif_i, num_motifs;
  ENR_OPTIONS_T options;
  ARRAY_T *background = NULL;           // the motif background
  ARRAYLST_T *dbs = NULL;               // the motif DBs
  Model **models = NULL;

  // command line processing
  options.commandline = process_command_line(argc, argv, &options);

  srand_mt(options.seed);		// random seed for shuffling sequences
  set_randfunc((randfunc_t) random_mt); // for ushuffle
  INITPOWER2TABLE();			// needed by get_seqno_list()

  // Initialize the alphabet.
  Uint alen = initialize_st_alphabet(options.alph);
  BOOL do_rc = alph_has_complement(options.alph);

  // Load the motifs and the background model.
  int max_width;
  dbs = enr_load_motifs_and_background(
    &options,
    true,               // keep motif DB namespaces separate
    false,              // convert motifs to the user-specified alphabet
    &background,        // OUT background model
    &max_width          // OUT maximum motif width
  );

  // Input the sequences, converting non-core characters to SEPARATOR.
  Multiseq *multiseq = read_pos_neg_seqs(&options, do_rc);

  // Score each motif.
  for (db_i = 0, i = 1; db_i < arraylst_size(options.motif_sources); db_i++) {
    MOTIF_DB_T *db = arraylst_get(db_i, dbs);
    num_motifs = arraylst_size(db->motifs); // number of motifs in this DB
    for (motif_i = 0; motif_i < num_motifs; motif_i++) {
      MOTIF_T *motif = (MOTIF_T *) arraylst_get(motif_i, db->motifs);
      // Create the PSSM.
      Model *model = motif2streme(motif, multiseq);
      // Score the motif.
      score_model_pssm(&options, multiseq, model, true, false, false);
      // Print the result.
      double m1, e1, prec=1; \
      exp10_logx((model)->train_log_pvalue/log(10), m1, e1, prec); \
      fprintf(stdout, "%s\t%s\tPOS= %d\tNEG= %d\tRATIO= %.3f\tP-VALUE= %3.1fe%+04.0f\tLOG10(P-VALUE)= %.2f\n", 
        get_motif_id(motif), get_motif_id2(motif), 
        model->pos_count, model->neg_count, model->train_ratio, m1,e1, (model)->train_log_pvalue);
      fflush(stdout);
      // Free the model.
      free(model);
    }
  }

  // Clean up.
  cleanup(&options, multiseq);

  return(EXIT_SUCCESS);
} // main
