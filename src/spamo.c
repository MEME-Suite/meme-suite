
#include <assert.h>
#include <errno.h>
#include <fnmatch.h>
#include <getopt.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

#include "matrix.h" // includes array.h with special defines set so must be first
#include "alphabet.h"
#include "array-list.h"
#include "config.h"
#include "dir.h"
#include "fasta-io.h"
#include "hash_table.h"
#include "io.h"
#include "linked-list.h"
#include "macros.h"
#include "motif-in.h"
#include "motif.h"
#include "projrel.h"
#include "spamo-cisml.h"
#include "spamo-matches.h"
#include "spamo-output.h"
#include "spamo-scan.h"
#include "red-black-tree.h"
#include "utils.h"
#include "xml-out.h"
#include "xml-util.h"

// default file names
#define SPAMO_XML_FILE "spamo.xml"
#define SPAMO_XSL_FILE "spamo-to-html.xsl"
#define SPAMO2_XSL_FILE "spamo2-to-html.xsl"
#define SPAMO_HTML_FILE "spamo.html"

// default verbosity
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

typedef struct SPAMO_OPTIONS {
  // pseudo random number generator seed
  unsigned int prng_seed;
  // program start time
  time_t start;
  // output directory
  char *outdir;
  // should existing output be overwritten?
  BOOLEAN_T clobber;
  // should EPS files be created?
  BOOLEAN_T create_eps;
  // should PNG files be created?
  BOOLEAN_T create_png;
  // should secondary sequences and motif files be loaded?
  BOOLEAN_T load_second_set;
  // should keep only the best match in each sequence?
  BOOLEAN_T keep_best_match;
  // should images be made for redundant motifs?
  BOOLEAN_T create_for_redundant;
  // should the matches be output for motifs declared significant?
  BOOLEAN_T dump_seqs;
  // if the same file is specified for the primary motif and the secondary 
  // motif should the primary be included?
  BOOLEAN_T keep_primary;
  // should the hits be loaded from CISML files?
  BOOLEAN_T load_cismls;
  // should the bin_size be optimized ?
  BOOLEAN_T optimize_binsize;
  // should the score threshold be optimized for the two motifs?
  BOOLEAN_T optimize_scores;
  // pseudocount added to motifs loaded
  double pseudocount;
  // the two motif background to run Bi-SpaMo
  ARRAYLST_T *bg_filenames;
  // motif background for distributing pseudocounts and creating pssms
  char *bg_filename;
  // second motif background for distributing pseudocounts and creating pssms
  char *bg_filename2;
  // should test the score found by SpaMo V2 and how many tests to run?
  int shuffle_matches;
  // maximum distance from primary motif to secondary motif and minimum 
  // distance to edge for primary motif.
  int margin;
  //size of x axis for eps histogram.
  int x_axis;
  // bin size for calculations (1 is highly recommended)
  int bin;
  // range for significance testing
  int test_range;
  // bit threshold for trimming motifs
  double trim_bit_threshold;
  // fraction of bases needed to be equal before they are considered redundant
  double sequence_similarity;
  // minimum score to be accepted by the scanning code
  double score_threshold;
  // minimum score to be accepted by the scanning code for the second motif
  double score_threshold2;
  // minimum optimized score to be accepted by the scanning code for the second motif
  double opt_score_threshold;
  // minimum optimized score to be accepted by the scanning code for the second motif
  double opt_score_threshold2;
  // pvalue threshold for spacings to be considered significant.
  double pvalue_cutoff;
  // Evalue threshold for reporting secondary motifs
  double motif_evalue_cutoff;
  // the minimum overlap in the best site
  int overlap;
  // the fraction of the intersection as relative to the smaller set
  double joint;
  // name of primary motif
  char *primary_name;
  // index of primary motif
  int primary_index;
  // name of secondary motif
  char *secondary_name;
  // index of secondary motif
  int secondary_index;
  // the two sets of sequence to run Bi-SpaMo
  ARRAYLST_T *sequence_files;
  // wildcard patterns for motif names to include
  ARRAYLST_T *include_patterns;
  // wildcard patterns for motif names to exclude
  ARRAYLST_T *exclude_patterns;
  // the sequences to be scanned
  char *sequences_file;
  // the second set of sequences to be scanned
  char *sequences2_file;
  // the two motif files to run Bi-SpaMo
  ARRAYLST_T *motif_files;
  // the primary motif file
  char *primary_file;
  // the secondary motif file
  char *secondary_file;
  // the files for the secondary motifs
  ARRAYLST_T *secondary_files;
  // the CISML files to run Bi-SpaMo
  ARRAYLST_T *CISML_files;
  // a CISML file containing the results of pre-scanning the sequences
  // with the secondary motif
  char *secondary_cisml;
  // a CISML file containing the results of pre-scanning the sequences
  // with the primary motif
  char *primary_cisml;
  // CISML files containing the results of pre-scanning the sequences
  // with the secondary meme files
  ARRAYLST_T *secondary_cismls;
  // Only dump sequences significant matches.
  BOOLEAN_T dump_sig_only;
  //DEVELOPER ONLY OPTIONS
  BOOLEAN_T output_peak_sets;
  BOOLEAN_T xslt;
} SPAMO_OPTIONS_T;

/**************************************************************************
 * Frees memory allocated to store the options.
 **************************************************************************/
static void cleanup_options(SPAMO_OPTIONS_T *options) {
  arraylst_destroy(NULL, options->include_patterns);
  arraylst_destroy(NULL, options->exclude_patterns);
  arraylst_destroy(NULL, options->secondary_files);
  arraylst_destroy(NULL, options->secondary_cismls);
  arraylst_destroy(NULL, options->sequence_files);
  arraylst_destroy(NULL, options->motif_files);
  arraylst_destroy(NULL, options->bg_filenames);
  arraylst_destroy(NULL, options->CISML_files);
}

/**************************************************************************
 * Prints a usage message and exits. 
 * If given an error message it prints that first and will exit with
 * return code of EXIT_FAILURE.
 **************************************************************************/
static void usage(SPAMO_OPTIONS_T *options, char *format, ...) {
  va_list argp;

  char *usage = 
    "Usage:\n" 
  	"   version 1\n"
    "              spamo [options] <sequences> <primary motif> <secondary motifs>+\n"
    "   or\n"
  	"   version 2 with option -loadsecondset \n"
  	"              spamo [options] <first sequences> <second sequences> <primary motif> <secondary motif>\n"
  	"\n"
    "Options:\n"
    "    -o <directory>       create the directory and write output files in it;\n"
    "                         not compatible with -oc\n"
    "    -oc <directory>      create the directory but if it already exists allow\n"
    "                         overwriting the contents; default: spamo_out\n"
    "    -loadcismls          load CISML files instead of scanning; if this flag\n"
    "                         is specified then each motif must have a CISML file\n"
    "                         specified after it; not compatible with -trim;\n"
    "                         default: scan sequences\n"
	  "	   -loadsecondset       load a second sequences file and a corresponding motif\n"
	  "					                file for running bispamo.\n"
  	"	   -keepbestmatch       keep only the best match found in each sequence like\n"
  	"					                SpaMo initially does.\n"
    "	   -optimizebinsize     calculates the bin_size that gives the best p_value\n"
    "					                default:user defined.\n"
  	"	   -optimizescore       calculates the score that gives the best p_value for each motifs\n"
  	"					                default:user defined.\n"
  	"    -shuffle <size>      the number of times randomize the match found by the \n"
  	"                         algorithm to obtain a empirical p-value\n"
    "    -eps                 output histograms in eps format; usable with -png\n"
    "    -png                 output histograms in png format; usable with -eps\n"
    "    -dumpseqs            dump matching trimmed sequences to output files;\n"
    "                         matches are initially in sequence name order;\n"
    "                         see documentation for column descriptions\n"
    "    -dumpsigs            same as above except only secondary matches in\n"
    "                         in significant bins are dumped\n"
    "                         matches are initially in sequence name order;\n"
    "                         see documentation for column descriptions\n"
    "    -numgen <seed>       specify the random seed for initializing the pseudo-\n"
    "                         random number generator used in breaking ties;\n"
    "                         the seed is included in the output so experiments\n"
    "                         can be repeated; special value 'time' seeds to the\n"
    "                         system clock; default: 1\n"
  	"    -x_axis <size>       size of the x axis in the eps histogram\n"
  	"                         (x axis - secondary motif length)=the maximum distance\n "
  	"                         from the primary motif to the secondary motif; default: 150\n"
  	"    -margin <size>       edge margin excluded for primary motif matches and\n"
    "                         the maximum distance from the primary motif to the\n"
    "                         secondary motif; default: 150\n"
    "    -minscore <value>    the minimum score (bits) to accept as a motif match;\n"
    "                         default: 7\n"
    "                         Note: if <value> is between 0 and -1, then the\n"
    "                         minimum score is set to: -<value>*pwm_maximum_score\n"
  	"    -minscore2 <value>   the minimum score (bits) to accept as a second motif match;\n"
  	"                         default: 7\n"
  	"    -minscoreopt <value> the minimum optimized score (bits) to accept as a motif match;\n"
  	"                         this score is used after the scan is performed with the default minscore just above\n"
  	"                         default: 7\n"
  	"                         Note: if <value> is between 0 and -1, then the\n"
  	"                         minimum score is set to: -<value>*pwm_maximum_score\n"
  	"    -minscoreopt2 <valu> the minimum optimized score (bits) to accept as \n"
  	"                         a second motif match;\n"
  	"                         default: 7\n"
    "    -bin <size>      		size of bins used for output; default: 1\n"
    "    -range <size>    		the range from the primary to include in significance\n"
    "                     		tests; default: 150\n"
    "    -shared <fract>  		fraction of shared trimmed sequence content that\n"
    "                     		is required to exclude the sequence as redundant;\n"
    "                     		default: 0.5\n"
    "    -cutoff <pvalue> 		cutoff for spacings to be considered significant;\n"
    "                     		default: 0.05\n"
    "    -evalue <evalue> 		minimum E-value for printing secondary motifs;\n"
    "                     		default: 10\n"
    "    -overlap <size>  		number of bases that the most significant spacing\n"
    "                     		must overlap before further redundancy testing is\n"
    "                     		done; default: 2\n"
    "    -joint <fract>   		fraction of sites making up the most significant\n"
    "                     		spacing that must be in both sets for the less\n"
    "                     		significant motif to be considered redundant;\n "
    "                     		default: 0.5\n"
    "    -pseudo <count>  		pseudocount added to loaded motifs;\n"
    "                     		default: 0.1\n"
    "    -bgfile <file>   		file containing background frequency information\n"
    "                     		used to apply pseudocounts to motifs and create the\n"
    "                     		scoring matricies; default: calculate from sequences\n"
    "    -bgfile2 <file>  		file containing background frequency information\n"
    "                     		used to apply pseudocounts to motifs and create the\n"
    "                     		scoring matricies; default: calculate from second sequences file\n"
    "    -trim <bits>     		trim the edges of motifs based on the information\n"
    "                     		content; positions on the edges with information\n"
    "                     		content less than bits will not be used in\n"
    "                     		scanning; ignored when loading CISML files;\n"
    "                     		default: 0.25\n"
    "    -primary <name>  		name of motif to select as the primary motif;\n"
    "                     		overrides -primaryi\n"
    "    -primaryi <num>  		index of motif to select as the primary motif\n"
    "                     		counting from 1; default: 1\n"
    "    -secondary <name>		name of motif to select as the secondary motif;\n"
    "                     		overrides -secondaryi\n"
    "    -secondaryi <num>		index of motif to select as the secondary motif\n"
    "                     		counting from 1; default: 1\n"
    "    -keepprimary     		if the same file is specified for the primary and\n"
    "                     		secondary motifs then by default the primary motif\n"
    "                     		is excluded but specifying this option keeps it\n"
    "    -inc <pattern>   		name pattern to select as secondary motif; may be\n"
    "                     		repeated; default: all motifs are used\n"
    "    -exc <pattern>   		name pattern to exclude as secondary motif; may be\n"
    "                     		repeated; default: all motifs are used\n"
    "    -help            		print this usage message\n"
    "    -verbosity <v>   		set the verbosity of the output: 1 (quiet) - 5 (dump);\n"
    "                     		default: 2 (normal)\n"
    "Description:\n"
    "    SpaMo looks for significant spacings between a primary motif and\n"
    "    each motif in a library of secondary motifs.\n";

  if (format) {
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
    fputs(usage, stderr);
    fflush(stderr);
  } else {
    puts(usage);
  }
  cleanup_options(options);
  if (format) exit(EXIT_FAILURE);
  exit(EXIT_SUCCESS);
}

// define constants for the arguments that would clash with others if given
// a single character code
#define OUTPUT 500
#define CLOBBER 501
#define CREATE_EPS 502
#define CREATE_PNG 503
#define PRIMARY_INDEX 504
#define PSEUDOCOUNT 505
#define ARG_BACKGROUND 506
#define DEV_PEAKS 507
#define MINSCORE 508
#define DEV_NOXSLT 509
#define LOAD_SECOND_SET 600
#define ARG_BACKGROUND2 601
#define SECONDARY_INDEX 602
#define SECONDARY_NAME 603
#define X_AXIS 604
#define SHUFFLE 605
#define KEEP_BEST_MATCH 606
#define OPTIMIZE_BIN_SIZE 607
#define MINSCORE2 608
#define OPTIMIZE_SCORE 609
#define OPT_SCORE1 610
#define OPT_SCORE2 611

/**************************************************************************
 * Checks the consistency of arguments and loads them into the options 
 * structure for easy access.
 **************************************************************************/
static void process_arguments(int argc, char **argv, SPAMO_OPTIONS_T *options) {
  int option_index = 1;
  BOOLEAN_T bad_argument = FALSE;
  // Note options are specified as follows:
  // <name> <has argument> <(not used)> <int to return>
  struct option spamo_options[] = {
    {"o", required_argument, NULL, OUTPUT},
    {"oc", required_argument, NULL, CLOBBER},
    {"loadcismls", no_argument, NULL, 'l'},
    {"loadsecondset",no_argument, NULL, LOAD_SECOND_SET},
    {"optimizebinsize",no_argument, NULL, OPTIMIZE_BIN_SIZE},
    {"optimizescore",no_argument, NULL, OPTIMIZE_SCORE},
    {"keepbestmatch",no_argument, NULL, KEEP_BEST_MATCH},
    {"shuffle",required_argument, NULL, SHUFFLE},
    {"eps", no_argument, NULL, CREATE_EPS},
    {"png", no_argument, NULL, CREATE_PNG},
    {"dumpseqs", no_argument, NULL, 'd'},
    {"dumpsigs", no_argument, NULL, 'z'},
    {"numgen", required_argument, NULL, 'n'},
    {"x_axis", required_argument, NULL, X_AXIS},
    {"margin", required_argument, NULL, 'm'},
    {"minscore", required_argument, NULL, MINSCORE},
    {"minscore2", required_argument, NULL, MINSCORE2},
    {"minscoreopt", required_argument, NULL, OPT_SCORE1},
    {"minscoreopt2", required_argument, NULL, OPT_SCORE2},
    {"bin", required_argument, NULL, 'b'},
    {"range", required_argument, NULL, 'r'},
    {"shared", required_argument, NULL, 's'},     //sequence similarity threshold
    {"cutoff", required_argument, NULL, 'c'},     //pvalue cutoff
    {"evalue", required_argument, NULL, 'e'},     //Evalue cutoff
    {"overlap", required_argument, NULL, 'o'},    //redundant site overlap
    {"joint", required_argument, NULL, 'j'},      //redundant joint fraction
    {"pseudocount", required_argument, NULL, PSEUDOCOUNT},
    {"bgfile", required_argument, NULL, ARG_BACKGROUND},
    {"bgfile2", required_argument, NULL, ARG_BACKGROUND2},
    {"trimmotifs", required_argument, NULL, 't'},
    {"primary", required_argument, NULL, 'p'},
    {"primaryi", required_argument, NULL, PRIMARY_INDEX},
    {"secondary", required_argument, NULL, SECONDARY_NAME},
    {"secondaryi", required_argument, NULL, SECONDARY_INDEX},
    {"keepprimary", no_argument, NULL, 'k'},
    {"include", required_argument, NULL, 'i'},
    {"exclude", required_argument, NULL, 'x'},
    {"help", no_argument, NULL, 'h'},
    {"verbosity", required_argument, NULL, 'v'},
    {"znoxslt", no_argument, NULL, DEV_NOXSLT},
    {"zpeaks", no_argument, NULL, DEV_PEAKS},
    {NULL, 0, NULL, 0} //boundary indicator
  };

  // set option defaults
  options->start = time(NULL);
  options->prng_seed = 1;
  options->clobber = TRUE;
  options->outdir = "spamo_out";
  options->load_cismls = FALSE;
  options->load_second_set = FALSE;
  options->optimize_binsize = FALSE;
  options->optimize_scores = FALSE;
  options->keep_best_match = FALSE;
  options->shuffle_matches = 0;
  options->create_eps = FALSE;
  options->create_png = FALSE;
  options->create_for_redundant = TRUE;
  options->dump_seqs = FALSE;
  options->x_axis = 150;
  options->margin = 150;
  options->bin = 1;
  options->test_range = 150;
  options->trim_bit_threshold = 0.25;
  options->sequence_similarity = 0.5;
  options->score_threshold = 7;
  options->score_threshold2 = 7;
  options->opt_score_threshold = 7;
  options->opt_score_threshold2 =7;
  options->pvalue_cutoff = 0.05;
  options->dump_sig_only = FALSE;
  options->motif_evalue_cutoff = 10.0;
  options->overlap = 2;
  options->joint = 0.5;
  options->primary_name = NULL;
  options->primary_index = 0;
  options->secondary_name = NULL;
  options->secondary_index = 0;
  options->keep_primary = FALSE;
  options->include_patterns = arraylst_create();
  options->exclude_patterns = arraylst_create();
  options->sequence_files = arraylst_create();
  options->sequences_file = NULL;
  options->sequences2_file = NULL;
  options->motif_files = arraylst_create();
  options->primary_file = NULL;
  options->secondary_file = NULL;
  options->secondary_files = arraylst_create();
  options->CISML_files = arraylst_create();
  options->primary_cisml = NULL;
  options->secondary_cisml = NULL;
  options->secondary_cismls = arraylst_create();
  //meme file loading defaults (same as FIMO)
  options->pseudocount = 0.1;
  options->bg_filenames = arraylst_create();
  options->bg_filename = NULL;
  options->bg_filename2 = NULL;
  
  // developer options
  options->xslt = TRUE;
  options->output_peak_sets = FALSE;

  // parse optional arguments
  while (1) {
    int opt = getopt_long_only(argc, argv, "", spamo_options, NULL);
    if (opt == -1) break;
    switch (opt) {
      case OUTPUT:        //-o <dir>
        options->clobber = FALSE;
        break;
      case CLOBBER:       //-oc <dir>
        options->outdir = optarg;
        break;
      case 'l':           //-loadcismls
        options->load_cismls = TRUE;
        break;
      case SHUFFLE://-shuffle
        options->shuffle_matches = strtol(optarg, NULL, 10);
        break;
      case KEEP_BEST_MATCH:
      	options->keep_best_match= TRUE;
      	break;
      case OPTIMIZE_BIN_SIZE:
        options->optimize_binsize= TRUE;
        options->bin=1;
        break;
      case OPTIMIZE_SCORE:
        options->optimize_scores= TRUE;
        options->score_threshold=7;
        options->score_threshold2=7;
        break;
      case LOAD_SECOND_SET://-loadsecondset
        options->load_second_set = TRUE;
        options->margin = 0;
        options->create_for_redundant = FALSE;
        break;
      case X_AXIS://-x_axis
        options->x_axis = strtol(optarg, NULL, 10);
        break;
      case CREATE_EPS:    //-eps
        options->create_eps = TRUE;
        break;
      case CREATE_PNG:    //-png
        options->create_png = TRUE;
        break;
      case MINSCORE:    //-minscore
        options->score_threshold = strtod(optarg, NULL);
        break;
      case MINSCORE2:    //-minscore
        options->score_threshold2 = strtod(optarg, NULL);
        break;
      case OPT_SCORE1:    //-minscore
        options->opt_score_threshold = strtod(optarg, NULL);
        break;
      case OPT_SCORE2:    //-minscore
        options->opt_score_threshold2 = strtod(optarg, NULL);
        break;
      case 'd':           //-dumpseqs
        options->dump_seqs = TRUE;
        break;
      case 'z':           //-dumpsigs
        options->dump_seqs = TRUE;
        options->dump_sig_only = TRUE;
        break;
      case 'n':           //-numgen <seed>|time
        if (strcmp(optarg, "time") == 0) {
          options->prng_seed = options->start;
        } else {
          options->prng_seed = strtoul(optarg, NULL, 10);
        }
        break;
      case 'm':           //-margin <num>
        options->margin = strtol(optarg, NULL, 10);
        break;
      case 'b':           //-bin <num>
        options->bin = strtol(optarg, NULL, 10);
        break;
      case 'r':           //-range <num>: pvalue testing range
        options->test_range = strtol(optarg, NULL, 10);
        break;
      case 's':           //-shared <fraction>: shared sequence
        options->sequence_similarity = strtod(optarg, NULL);
        break;
      case 'c':           //-cutoff <pvalue>: pvalue significance cutoff
        options->pvalue_cutoff = strtod(optarg, NULL);
        break;
      case 'e':           //-evalue <Evalue>: motif Evalue significance cutoff
        options->motif_evalue_cutoff = strtod(optarg, NULL);
        break;
      case 'o':           //-overlap <fraction>: minimum peak overlap
        options->overlap = (int)strtol(optarg, NULL, 10);
        break;
      case 'j':           //-joint <fraction>: minimum shared sites
        options->joint = strtod(optarg, NULL);
        break;
      case PSEUDOCOUNT:   //-pseudocount <fraction>: motif pseudocount
        options->pseudocount = strtod(optarg, NULL);
        if (options->pseudocount < 0) {
          usage(options, "Pseudocount must be positive but got \"%s\".", optarg);
        }
        break;
      case ARG_BACKGROUND:    //-bgfile <file>: background to distribute pseudocount
        options->bg_filename = optarg;
        arraylst_add(options->bg_filename, options->bg_filenames);

        break;
      case ARG_BACKGROUND2:    //-bgfile2 <file>: second background to distribute pseudocount
        options->bg_filename2 = optarg;
        arraylst_add(options->bg_filename2, options->bg_filenames);
        break;
      case 't':           //-trimmotifs <bits>: bit threshold for trimming
        options->trim_bit_threshold = strtod(optarg, NULL);
        break;
      case 'p':           //-primary <name>: name of primary motif
        options->primary_name = optarg;
        break;
      case SECONDARY_NAME:           //-secondary <name>: name of secondary motif
        options->primary_name = optarg;
        break;
      case PRIMARY_INDEX: //-primaryi <index>: index of primary motif
        options->primary_index = (int)strtol(optarg, NULL, 10);
        if (options->primary_index < 1) {
          usage(options, "Primary index must be larger than zero but got \"%s\".", optarg);
        }
        options->primary_index -= 1;
        break;
      case SECONDARY_INDEX: //-secondaryi <index>: index of secondary motif
        options->secondary_index = (int)strtol(optarg, NULL, 10);
        if (options->secondary_index < 1) {
          usage(options, "Secondary index must be larger than zero but got \"%s\".", optarg);
        }
        options->secondary_index -= 1;
        break;
      case 'k':           //-keepprimary: don't exclude the primary motif from the matched
        options->keep_primary = TRUE;
        break;
      case 'i':           //-include <pattern>
        arraylst_add(optarg, options->include_patterns);
        break;
      case 'x':           //-exclude <pattern>
        arraylst_add(optarg, options->exclude_patterns);
        break;
      case 'h':           //-help
        usage(options, NULL);
        break;
      case 'v':           //-verbosity <1-5>
        verbosity = (int)strtol(optarg, NULL, 10);
        if (verbosity < 1 || verbosity > 5) {
          usage(options, "Verbosity must be between 1 and 5 inclusive. Got \"%s\".", optarg);
        }
        break;
      case DEV_NOXSLT:
        options->xslt = FALSE;
        break;
      case DEV_PEAKS:     //-zpeaks
        options->output_peak_sets = TRUE;
        break;
      case '?':           //unrecognised or ambiguous argument
        bad_argument = TRUE;
        break;
    }
  }
  if (bad_argument) usage(options, "One or more unknown or ambiguous options were supplied.");
  option_index = optind;
  // parse required arguments

  // get sequences file
  if (option_index >= argc) usage(options, "No sequences file!");
  options->sequences_file = argv[option_index++];
  //add primary sequence file in a array list for bi-Spamo
  arraylst_add(options->sequences_file,options->sequence_files);
  if (!file_exists(options->sequences_file))
    usage(options, "Sequences file \"%s\" does not exist!", options->sequences_file);

  // get secondary sequence file
  if (options->load_second_set) {
    if (option_index >= argc) usage(options, "Expected secondary sequences file to be paired with primary sequence file \"%s\".", argv[option_index-1]);
    options->sequences2_file = argv[option_index++];
    //add secondary sequence file in a array list for bi-Spamo if the flag "load_second_set" is specified
    arraylst_add(options->sequences2_file,options->sequence_files);
    if (!file_exists(options->sequences2_file))
      usage(options, "secondary sequences file \"%s\" does not exist!", options->sequences2_file);
  }
  // get primary motif file
  if (option_index >= argc) usage(options, "No primary motif file!");
  options->primary_file = argv[option_index++];
  //add primary motif file in a array list for bi-Spamo
  arraylst_add(options->primary_file,options->motif_files);
  if (!file_exists(options->primary_file))
    usage(options, "Primary motif file \"%s\" does not exist!", options->primary_file);
  arraylst_add(options->primary_cisml,options->CISML_files);
  arraylst_add(options->secondary_cisml,options->CISML_files);

  // get primary motif CISML file
  if (options->load_cismls) {
    if (option_index >= argc) usage(options, "Expected CISML file to be paired with primary motif file \"%s\".", argv[option_index-1]);
    options->primary_cisml = argv[option_index++];
    arraylst_set(0,options->primary_cisml,options->CISML_files);
    if (!file_exists(options->primary_cisml))
      usage(options, "Primary motif CISML file \"%s\" does not exist!", options->primary_cisml);
  }

  // get secondary motif file
  if (options->load_second_set) {
    if (option_index >= argc) usage(options, "Expected secondary motif file to be paired with primary motif file \"%s\".", argv[option_index-1]);
    options->secondary_file = argv[option_index++];
    //add secondary motif file in a array list for bi-Spamo if the flag "load_second_set" is specified
    arraylst_add(options->secondary_file,options->motif_files);
    if (!file_exists(options->secondary_file))
      usage(options, "secondary motif file \"%s\" does not exist!", options->secondary_file);


  // get secondary motif CISML file
    if (options->load_cismls) {
      if (option_index >= argc) usage(options, "Expected CISML file to be paired with secondary motif file \"%s\".", argv[option_index-1]);
      options->secondary_cisml = argv[option_index++];
      arraylst_set(1,options->secondary_cisml,options->CISML_files);
      if (!file_exists(options->secondary_cisml)) usage(options, "Secondary motif CISML file \"%s\" does not exist!", options->primary_cisml);
    }

  }


  // get secondary motifs and CISML files
  if(!options->load_second_set){
  	if (option_index >= argc) usage(options, "No secondary motif files!");
  	while (option_index < argc) {
  		// get secondary motif file
  		if (!file_exists(argv[option_index]))
  			usage(options, "Secondary motif file \"%s\" does not exist!", argv[option_index]);
  		arraylst_add(argv[option_index++], options->secondary_files);
  		// get secondary motif CISML file
  		if (options->load_cismls) {
  			if (option_index >= argc) usage(options, "Expected CISML file to be paired with secondary motif file \"%s\".", argv[option_index-1]);
  			if (!file_exists(argv[option_index]))
  				usage(options, "Secondary motif CISML file \"%s\" does not exist!", argv[option_index]);
  			arraylst_add(argv[option_index++], options->secondary_cismls);
  		}
  	}
  }
}

/**************************************************************************
 * Create the output directory.
 **************************************************************************/
static void create_spamo_output_directory(SPAMO_OPTIONS_T *options) {
  //make output directory
  if (create_output_directory(options->outdir, options->clobber, verbosity >= NORMAL_VERBOSE)) {
    die("Can not continue without an output directory.\n");
  }
}

/**************************************************************************
 * Create the background.
 **************************************************************************/
static ARRAY_T* load_or_calculate_background(SPAMO_OPTIONS_T *options) {
  ARRAY_T *bg;
  ALPH_T alph;
  // SpaMo is DNA only
  alph = DNA_ALPH;
  //calculate the background from the sequences
  if (options->bg_filename) {
    bg = get_file_frequencies(&alph, options->bg_filename, NULL);
    DEBUG_FMT(NORMAL_VERBOSE, "Using supplied background: "
        "A %.5f C %.5f G %.5f T %.5f\n", get_array_item(0, bg),
        get_array_item(1, bg), get_array_item(2, bg), get_array_item(3, bg));
  } else {
    bg = calc_bg_from_file(alph, options->sequences_file, FALSE);
    DEBUG_FMT(NORMAL_VERBOSE, "Using calculated background: "
        "A %.5f C %.5f G %.5f T %.5f\n", get_array_item(0, bg),
        get_array_item(1, bg), get_array_item(2, bg), get_array_item(3, bg));
  }
  return bg;
}
/**************************************************************************
 * Create the background .
 **************************************************************************/
static ARRAYLST_T* load_or_calculate_backgrounds(SPAMO_OPTIONS_T *options) {

  int i;
  ARRAYLST_T* bgs;
  ALPH_T alph;

  // SpaMo is DNA only
  alph = DNA_ALPH;
  bgs= arraylst_create();
  i=0;

  //calculate the background from the sequences
  if (options->bg_filename2) {
	for (; i < arraylst_size(options->bg_filenames); ++i) {
		arraylst_add(get_file_frequencies(&alph, arraylst_get(i,options->bg_filenames), NULL),bgs);;
      DEBUG_FMT(NORMAL_VERBOSE, "Using supplied background: "
          "A %.5f C %.5f G %.5f T %.5f\n", get_array_item(0, arraylst_get(i,bgs)),
          get_array_item(1, arraylst_get(i,bgs)), get_array_item(2, arraylst_get(i,bgs)), get_array_item(3, arraylst_get(i,bgs)));
	}
  } else {

	  for (; i < arraylst_size(options->sequence_files); ++i) {
		arraylst_add(calc_bg_from_file(alph, arraylst_get(i,options->sequence_files), FALSE), bgs);
		DEBUG_FMT(NORMAL_VERBOSE, "Using calculated background: "
			"A %.5f C %.5f G %.5f T %.5f\n", get_array_item(0, arraylst_get(i,bgs)),
			get_array_item(1, arraylst_get(i,bgs)), get_array_item(2, arraylst_get(i,bgs)), get_array_item(3, arraylst_get(i,bgs)));
	  }
  }
  return bgs;
}



/**************************************************************************
 * Loads the primary motif and the secondary motif using the information specified in the options
 * and the pre-calculated background.
 **************************************************************************/
static void load_motifs(SPAMO_OPTIONS_T *options, ARRAYLST_T *background, ARRAYLST_T **motifs_db, ARRAYLST_T **motifs) {
  int i;
  int j;
  i=0;
  MREAD_T *mread;
  MOTIF_T *motif;
  *motifs_db = arraylst_create_sized(arraylst_size(options->motif_files));
  *motifs=arraylst_create();
  for (; i < arraylst_size(options->motif_files); ++i) {
  	if(i==0){
  	  DEBUG_MSG(NORMAL_VERBOSE, "Loading Primary Motif\n");
  	}
  	else{
  	  DEBUG_MSG(NORMAL_VERBOSE, "Loading Secondary Motif\n");
  	}
    arraylst_add(create_motif_db(i, arraylst_get(i,options->motif_files), arraylst_get(i,options->CISML_files)), *motifs_db);

    //load the motifs
    mread = mread_create(arraylst_get(i,options->motif_files), OPEN_MFILE);

    mread_set_background(mread, arraylst_get(i,background));

    mread_set_pseudocount(mread, options->pseudocount);

    if (!options->load_cismls) mread_set_trim(mread, options->trim_bit_threshold);

    j = 0;
    if (options->primary_name) {

      // select a motif with the requested name
      while (mread_has_motif(mread)) {
        motif = mread_next_motif(mread);
        if (strcmp(get_motif_id(motif), options->primary_name) == 0) {

          arraylst_add(motif,*motifs);
          break;
        } else {
          destroy_motif(motif);
        }
        j++;
      }
    } else {
      // select a motif at the selected index
      motif = mread_next_motif(mread);
      for (; j < options->primary_index; ++j) {

        if (!mread_has_motif(mread)) break;
        destroy_motif(motif);
        motif = mread_next_motif(mread);
      }
      arraylst_add(motif,*motifs);
      if (motif != NULL) ++j;
    }
    // count and destroy the remaining motifs

    while (mread_has_motif(mread)) {

      destroy_motif(mread_next_motif(mread));
      j++;
    }

    mread_destroy(mread);
    ((MOTIF_DB_T*)arraylst_get(i,*motifs_db))->loaded = j;
    if (arraylst_get(i,*motifs) == NULL) die("No acceptable primary motif found.\n");
    if (get_motif_alph(arraylst_get(i,*motifs)) != DNA_ALPH) die("Primary motif is not a DNA motif.\n");
    ((MOTIF_DB_T*)arraylst_get(i,*motifs_db))->excluded = ((MOTIF_DB_T*)arraylst_get(i,*motifs_db))->loaded - 1;
  }
}
/**************************************************************************
 * retrieve the chromosome number, the start and the end location in the
 * description of the sequence when the sequence comes from UCSC genome
 * browser as custom tracks.
**************************************************************************/
static void retrieve_seq_info(
  SEQUENCE_T *sequence
) {
  char chaine2[12];
  char *chaine;
  char chaine3[3];
  if (strlen(sequence->desc)!=0){
  	chaine=strstr(sequence->desc,"chr");
  	int h;
  	int g,j;
  	int len;
  	h=0;
  	g=0;
  	j=0;

  	while(chaine[h]!=':'){
  	  chaine2[g]=chaine[h];
  	  h++;
  	  g++;
  	  //if(g>2){
  	  	//chaine3[j]=chaine[h];
  	  	//j++;

  	  //}
  	}
  	chaine2[g]='\0';
  	len=strlen(chaine2);
  	char chaine3[len-3];
  	//printf("chaine2 %s\n len %d",chaine2,len);
  	sequence->chrom = mm_malloc(sizeof(char) * (len + 1));
  	memcpy(sequence->chrom, chaine2, sizeof(char) * len);
  	sequence->chrom[len]='\0';
  	if (len==5){
  		chaine3[0]=sequence->chrom[len-2];
  		chaine3[1]=sequence->chrom[len-1];
  		chaine3[2]='\0';

  	}
  	else{
  		chaine3[0]=sequence->chrom[len-1];
  		chaine3[1]='\0';
  		//printf("num_chrom:%s\n",chaine3);

  	}
  	//printf("num_chrom:%c\n",sequence->chrom[len-1]);
  	//printf("num_chrom:%s\n",chaine3);

  	h++;
  	g=0;
  	while(chaine[h]!='-'){

  		chaine2[g]=chaine[h];
  		h++;
  		g++;
    }
  	chaine2[g]='\0';

  	sequence->start=atoi(chaine2);

  	h++;
  	g=0;
  	while(chaine[h]!=' '){

  		chaine2[g]=chaine[h];

  		h++;
  	  g++;
  	}
  	chaine2[g]='\0';

  	sequence->end=atoi(chaine2);

  }
  else{
  	chaine=strstr(sequence->name,"chr");
  	int h;
  	int g;
  	int len;
  	h=0;
  	g=0;

  	while(chaine[h]!=':'){
  	  chaine2[g]=chaine[h];
  	  h++;
  	  g++;
  	}
  	chaine2[g]='\0';
  	len=strlen(chaine2);
  	sequence->chrom = mm_malloc(sizeof(char) * (len + 1));
  	memcpy(sequence->chrom, chaine2, sizeof(char) * len);
  	sequence->chrom[len]='\0';
  	//printf("num_chrom:%c\n",sequence->chrom[len-1]);

  	h++;
  	g=0;
  	while(chaine[h]!='-'){

  		chaine2[g]=chaine[h];
  		h++;
  		g++;
  	}
  	chaine2[g]='\0';

  	sequence->start=atoi(chaine2);

  	sequence->end=sequence->start+sequence->length;


  }

}
/**************************************************************************
 * Loads the two set of sequences, finds the primary and the secondary motif matches.
 * Also filters unmatched and redundant sequences.
 **************************************************************************/

static void calculate_filtered_sequences(
  SPAMO_OPTIONS_T *options,
  ARRAYLST_T *motifs,
  ARRAYLST_T *background,
  ARRAYLST_T **sequences_db,
  ARRAYLST_T **sequence_trees,
  ARRAYLST_T **best_score
) {
  RBTREE_T *seqs,*random_seqs;
  RBNODE_T *node, *node2, *next;
  SEQUENCE_T *sequence, *sequence2;
  SEQ_T **all_sequences, *current;
  int count, i=0,j,k, trim_len, match, match2, similarity, max_similarity, name_len,seq_len,desc_len,
      tooshort_count, nomatch_count, duplicate_count;
  char *seq_dest, *p1, *p2, *name,*raw_seq,*desc;
  FILE *fasta_fp;
  BOOLEAN_T created;
  //create array list that will contain the sequence db and the
  *sequences_db = arraylst_create_sized(arraylst_size(options->motif_files));
  //*sequence_trees=arraylst_create();
  *sequence_trees=arraylst_create_sized(arraylst_size(options->motif_files));
  *best_score = arraylst_create_sized(arraylst_size(options->motif_files));
  //printf("best_score %d\n",arraylst_size(*sequences_db));
  for (; i < arraylst_size(options->motif_files); ++i) {

    arraylst_add(create_sequence_db(arraylst_get(i,options->sequence_files)),*sequences_db);


    // calculate the trimmed length
    trim_len = 2 * options->margin + get_motif_trimmed_length(arraylst_get(i,motifs));
    max_similarity = trim_len * options->sequence_similarity;

    DEBUG_MSG(NORMAL_VERBOSE, "Loading All Sequences\n");
    // read the entire fasta file into memory...
    if (!open_file(arraylst_get(i,options->sequence_files), "r", FALSE, "FASTA sequences",
          "sequences", &fasta_fp)) exit(EXIT_FAILURE);
    read_many_fastas(DNA_ALPH, fasta_fp, MAX_SEQ, &count, &all_sequences);
    fclose(fasta_fp);

    DEBUG_FMT(NORMAL_VERBOSE, "Loaded %d Sequences\n", count);

    ((SEQUENCE_DB_T*)arraylst_get(i,*sequences_db))->loaded = count;

    tooshort_count = 0;

    // create our set, ensuring no duplicate ids

    seqs = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, free);
    random_seqs=rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, free);
    for (j = 0; j < count; ++j) {
      current = all_sequences[j];
      // check that the sequence is long enough to have at minimum a single site for the primary
      if (get_seq_length(current) < trim_len) {
        tooshort_count++;
        continue;
      }

      node = rbtree_lookup(seqs, get_seq_name(current), TRUE, &created);
      if (!created) die("Duplicate sequence identifier \"%s\" in FASTA file\n", get_seq_name(current));
      sequence = (SEQUENCE_T*)mm_malloc(sizeof(SEQUENCE_T));
      sequence->index = -1;
      sequence->length = get_seq_length(current);
      raw_seq=get_raw_sequence(current);
      seq_len=strlen(raw_seq);
      sequence->data = mm_malloc(sizeof(char) * (seq_len + 1));
      memcpy(sequence->data, raw_seq, sizeof(char) * seq_len);
      sequence->data[seq_len] = '\0';
      name=get_seq_name(current);
      name_len = strlen(name);
      sequence->name = mm_malloc(sizeof(char) * (name_len + 1));
      memcpy(sequence->name, name, sizeof(char) * name_len);
      sequence->name[name_len] = '\0';
      desc=get_seq_description(current);
      desc_len = strlen(desc);
      if(desc_len!=0){
      	//desc_len = strlen(desc);
        //DEBUG_FMT(QUIET_VERBOSE, "desc_len %d j%d.\n",desc_len,j);
      	sequence->desc =mm_malloc(sizeof(char) * (desc_len + 1));
      	memcpy(sequence->desc, desc, sizeof(char) * desc_len);
      	sequence->desc[desc_len] = '\0';
      }
      else{
      	sequence->desc = get_seq_description(current);
      }
      retrieve_seq_info(sequence);
      sequence->primary_match = 0;
      rbtree_set(seqs, node, sequence);
    }
    if (tooshort_count > 0) {
      DEBUG_FMT(QUIET_VERBOSE, "Warning: Eliminated %d sequences that were too "
          "short to be scanned with the current margin (%d) and primary motif "
          "length (%d). Sequences must be at minimum %d long.\n", tooshort_count,
          options->margin, get_motif_trimmed_length(arraylst_get(i,motifs)), trim_len);
    }
    ((SEQUENCE_DB_T*)arraylst_get(i,*sequences_db))->excluded_tooshort = tooshort_count;
    if(i==0){
    	DEBUG_MSG(NORMAL_VERBOSE, "Determining Best Primary Matches\n");
    }
    else{
    	DEBUG_MSG(NORMAL_VERBOSE, "Determining Best secondary Matches\n");
    }
    // if the primary has already been scanned then use the CISML input, otherwise we scan it ourselves
    if (options->load_cismls) {
      load_spamo_primary(options->margin, options->score_threshold, arraylst_get(i,background),
    	  arraylst_get(i,motifs), seqs, options->primary_cisml);
    } else {
    		if(options->keep_best_match){
    			if(i==0){
    				scan_spamo_primary(options->margin, options->score_threshold, arraylst_get(i,background),
    					arraylst_get(i,motifs), seqs);
    			}
    			else{
    				scan_spamo_primary(options->margin, options->score_threshold2, arraylst_get(i,background),
    				    					arraylst_get(i,motifs), seqs);

    			}
    		}
    		else{
    			scan_all_matches_spamo_motifs(options->margin, options->score_threshold, arraylst_get(i,background),
    	  arraylst_get(i,motifs), seqs);
    		}
    }
    if(i==0){
    	DEBUG_MSG(NORMAL_VERBOSE, "Eliminating Sequences Without Primary Matches\n");
    }
    else{
      DEBUG_MSG(NORMAL_VERBOSE, "Eliminating Sequences Without Secondary Matches\n");
    }
    //remove sequences that don't have a match
    nomatch_count = 0;
    node = rbtree_first(seqs);
    int number=0;
    while (node != NULL) {
      next = rbtree_next(node);
      sequence = (SEQUENCE_T*)rbtree_value(node);



      if (sequence->number_match==0) {
    	DEBUG_FMT(DUMP_VERBOSE, "Eliminating \"%s\": no match.\n", sequence->name);

        rbtree_delete(seqs, node, NULL, NULL);
        nomatch_count++;
      }
      else{


      	number++;
      	sequence->number=number;
      	//printf("sequence_number %d,sequence score %f, sequence pos %d\n",sequence->number,sequence->best_score,sequence->primary_match);

      }
      node = next;
    }



    //ARRAYLST_T *tmp_score = arraylst_create_sized(number);
    // number of sequence with a score greater than the optimized score defined by the user

   	int number2=0;
   	node = rbtree_first(seqs);
   	if(i==0){
   		ARRAYLST_T *tmp_score = arraylst_create_sized(number);
   		while (node != NULL) {
   			next = rbtree_next(node);
   			//sequence = (SEQUENCE_T*)rbtree_value(node);
   			//printf("i%d,seqname %s\n",i,((SEQUENCE_T*)rbtree_value(node))->name);
   			if(((SEQUENCE_T*)rbtree_value(node))->best_score>=options->opt_score_threshold){
   				number2++;
   				arraylst_add((SEQUENCE_T*)rbtree_value(node),tmp_score);
   			}
   			node = next;
   		}
   		arraylst_add(tmp_score,*best_score);
   	}
   	else{
   		ARRAYLST_T *tmp_score2 = arraylst_create_sized(number);
   		while (node != NULL) {
   			next = rbtree_next(node);
   			//sequence = (SEQUENCE_T*)rbtree_value(node);
   			//printf("i %d,seqname %s\n",i,((SEQUENCE_T*)rbtree_value(node))->name);
   			if(((SEQUENCE_T*)rbtree_value(node))->best_score>=options->opt_score_threshold2){
   				arraylst_add((SEQUENCE_T*)rbtree_value(node),tmp_score2);
   				number2++;
   			}
    		node = next;
    	}
    	arraylst_add(tmp_score2,*best_score);
    }
    if(options->optimize_scores){
    	nomatch_count+=number-number2;
    }


    DEBUG_FMT(NORMAL_VERBOSE, "Eliminated %d Sequences\n", nomatch_count);
    ((SEQUENCE_DB_T*)arraylst_get(i,*sequences_db))->excluded_nomatch = nomatch_count;

    ((SEQUENCE_DB_T*)arraylst_get(i,*sequences_db))->excluded_similar = 0;

    //now we have the name attribute allocated we must change the free function
    rbtree_alter_value_free(seqs, destroy_sequence);
    //deallocate the SEQ_T sequences
    DEBUG_MSG(NORMAL_VERBOSE, "Freeing Unneeded Sequences\n");
    for (j = 0; j < count; ++j) {
      current = all_sequences[j];
      free_seq(current);
    }
    free(all_sequences);
    arraylst_add(seqs,*sequence_trees);


  }

}
/**************************************************************************
 * Loads the primary motif using the information specified in the options
 * and the pre-calculated background.
 **************************************************************************/
static void load_primary_motif(SPAMO_OPTIONS_T *options, ARRAY_T *background, 
    MOTIF_DB_T **primary_db, MOTIF_T **primary_motif) {
  int i;
  MREAD_T *mread;
  MOTIF_T *motif;

  DEBUG_MSG(NORMAL_VERBOSE, "Loading Primary Motif\n");

  *primary_db = create_motif_db(0, options->primary_file, options->primary_cisml);

  //load the motifs
  mread = mread_create(options->primary_file, OPEN_MFILE);

  mread_set_background(mread, background);

  mread_set_pseudocount(mread, options->pseudocount);

  if (!options->load_cismls) mread_set_trim(mread, options->trim_bit_threshold);

  *primary_motif = NULL;

  i = 0;
  if (options->primary_name) {
    // select a motif with the requested name
    while (mread_has_motif(mread)) {
      motif = mread_next_motif(mread);
      if (strcmp(get_motif_id(motif), options->primary_name) == 0) {
        *primary_motif = motif;
        break;
      } else {
        destroy_motif(motif);
      }
      i++;
    }
  } else {
    // select a motif at the selected index
    motif = mread_next_motif(mread);
    for (; i < options->primary_index; ++i) {
      if (!mread_has_motif(mread)) break;
      destroy_motif(motif);
      motif = mread_next_motif(mread);
    }
    *primary_motif = motif;
    if (motif != NULL) ++i;
  }
  // count and destroy the remaining motifs

  while (mread_has_motif(mread)) {
    destroy_motif(mread_next_motif(mread));
    i++;
  }
  mread_destroy(mread);
  (*primary_db)->loaded = i;
  if (*primary_motif == NULL) die("No acceptable primary motif found.\n");
  if (get_motif_alph(*primary_motif) != DNA_ALPH) die("Primary motif is not a DNA motif.\n");
  (*primary_db)->excluded = (*primary_db)->loaded - 1;
}

/**************************************************************************
 * Loads the sequences, finds the primary motif matches and trims
 * the sequences to only the portion surrounding the best primary match.
 * Also filters unmatched and redundant sequences.
 **************************************************************************/
static void calculate_trimmed_filtered_sequences(
  SPAMO_OPTIONS_T *options, 
  MOTIF_T *primary_motif, 
  ARRAY_T *background, 
  char **trimmed_sequence_data, 
  SEQUENCE_DB_T **sequence_db,
  RBTREE_T **sequences
) {
  RBTREE_T *seqs;
  RBNODE_T *node, *node2, *next;
  SEQUENCE_T *sequence, *sequence2;
  SEQ_T **all_sequences, *current;
  int count, i, trim_len, match, match2, similarity, max_similarity, name_len, 
      tooshort_count, nomatch_count, duplicate_count;
  char *seq_dest, *p1, *p2, *name;
  FILE *fasta_fp;
  BOOLEAN_T created;
  
  *sequence_db = create_sequence_db(options->sequences_file);

  // calculate the trimmed length
  trim_len = 2 * options->margin + get_motif_trimmed_length(primary_motif);
  max_similarity = trim_len * options->sequence_similarity;

  DEBUG_MSG(NORMAL_VERBOSE, "Loading All Sequences\n");
  // read the entire fasta file into memory...
  if (!open_file(options->sequences_file, "r", FALSE, "FASTA sequences", 
        "sequences", &fasta_fp)) exit(EXIT_FAILURE);
  read_many_fastas(DNA_ALPH, fasta_fp, MAX_SEQ, &count, &all_sequences);
  fclose(fasta_fp);
  DEBUG_FMT(NORMAL_VERBOSE, "Loaded %d Sequences\n", count);
  (*sequence_db)->loaded = count;

  tooshort_count = 0;

  // create our set, ensuring no duplicate ids
  seqs = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, free);
  for (i = 0; i < count; ++i) {
    current = all_sequences[i];
    // check that the sequence is long enough to have at minimum a single site for the primary
    if (get_seq_length(current) < trim_len) {
      tooshort_count++;
      continue;
    }

    node = rbtree_lookup(seqs, get_seq_name(current), TRUE, &created);
    if (!created) die("Duplicate sequence identifier \"%s\" in FASTA file\n", get_seq_name(current));
    sequence = (SEQUENCE_T*)mm_malloc(sizeof(SEQUENCE_T));
    sequence->index = -1;
    sequence->length = get_seq_length(current);
    sequence->data = get_raw_sequence(current);
    sequence->name = get_seq_name(current);
    sequence->desc = get_seq_description(current);
    sequence->primary_match = 0;
    rbtree_set(seqs, node, sequence);
  }
  if (tooshort_count > 0) {
    DEBUG_FMT(QUIET_VERBOSE, "Warning: Eliminated %d sequences that were too "
        "short to be scanned with the current margin (%d) and primary motif "
        "length (%d). Sequences must be at minimum %d long.\n", tooshort_count, 
        options->margin, get_motif_trimmed_length(primary_motif), trim_len);
  }
  (*sequence_db)->excluded_tooshort = tooshort_count;

  DEBUG_MSG(NORMAL_VERBOSE, "Determining Best Primary Matches\n");
  // if the primary has already been scanned then use the CISML input, otherwise we scan it ourselves
  if (options->load_cismls) {
    load_spamo_primary(options->margin, options->score_threshold, background, 
        primary_motif, seqs, options->primary_cisml);
  } else {
    scan_spamo_primary(options->margin, options->score_threshold, background, 
        primary_motif, seqs);
  }
  DEBUG_MSG(NORMAL_VERBOSE, "Eliminating Sequences Without Primary Matches\n");
  //remove sequences that don't have a match
  nomatch_count = 0;
  node = rbtree_first(seqs);
  while (node != NULL) {
    next = rbtree_next(node);
    sequence = (SEQUENCE_T*)rbtree_value(node);
    if(!(sequence->primary_match==0)){
    	//DEBUG_FMT(NORMAL_VERBOSE, "Primary Match %d\n",sequence->primary_match);
    	//DEBUG_FMT(NORMAL_VERBOSE, "Primary desc %s\n",sequence->desc);
    	//DEBUG_FMT(NORMAL_VERBOSE, "Primary name %s\n",sequence->name);
    }
    //DEBUG_FMT(NORMAL_VERBOSE, "Primary Match %d\n",sequence->primary_match);
    if (!(sequence->primary_match)) {
    	DEBUG_FMT(DUMP_VERBOSE, "Eliminating \"%s\": no primary match.\n", sequence->name);
    	//DEBUG_FMT(NORMAL_VERBOSE, "Primary Match %d\n",sequence->primary_match);
      rbtree_delete(seqs, node, NULL, NULL);
      nomatch_count++;
    }
    node = next;
  }
  DEBUG_FMT(NORMAL_VERBOSE, "Eliminated %d Sequences\n", nomatch_count);
  (*sequence_db)->excluded_nomatch = nomatch_count;

  DEBUG_MSG(NORMAL_VERBOSE, "Eliminating Similar Sequences\n");
  duplicate_count = 0;
  //remove sequences that are too similar to each other in the margin around the match
  for (node = rbtree_first(seqs); node != NULL; node = rbtree_next(node)) {
    sequence = (SEQUENCE_T*)rbtree_value(node);
    match = sequence->primary_match;
    if (match < 0) match = -match;
    node2 = rbtree_next(node);
    while (node2 != NULL) {
      next = rbtree_next(node2);
      sequence2 = (SEQUENCE_T*)rbtree_value(node2);
      match2 = sequence->primary_match;
      if (match2 < 0) match2 = -match2;
      p1 = sequence->data+(match - options->margin - 1);
      p2 = sequence2->data+(match2 - options->margin - 1);
      similarity = 0;
      for (i = 0; i < trim_len; ++i, ++p1, ++p2) {
        if (*p1 == *p2) {
          ++similarity;
        } else if ((trim_len - i) < (max_similarity - similarity)) {
          // even if the rest of the sequence is identical it will not be similar enough
          break;
        }
      }
      if (similarity > max_similarity) {
        DEBUG_FMT(DUMP_VERBOSE, "Eliminating \"%s\": %d%% similarity to \"%s\".\n", sequence2->name, 
            (int)(((double)similarity / trim_len) * 100 + 0.5), sequence->name);
        rbtree_delete(seqs, node2, NULL, NULL);
        duplicate_count++;
      }
      node2 = next;
    }
  }
  DEBUG_FMT(NORMAL_VERBOSE, "Eliminated %d Sequences\n", duplicate_count);
  (*sequence_db)->excluded_similar = duplicate_count;

  DEBUG_MSG(NORMAL_VERBOSE, "Trimming Sequences\n");
  //allocate space for the trimmed sequences (in sequential memory)
  *trimmed_sequence_data = mm_malloc(sizeof(char) * rbtree_size(seqs) * (trim_len + 1));
  //trim the sequences down to the margin around the match and allocate an index to each node in the tree
  seq_dest = *trimmed_sequence_data;
  for (node = rbtree_first(seqs), i = 0; node != NULL; node = rbtree_next(node), ++i) {
    sequence = (SEQUENCE_T*)rbtree_value(node);
    //allocate an index
    sequence->index = i;
    //copy the sequence to trim
    match = sequence->primary_match;
    if (match < 0) match = -match;
    memcpy(seq_dest, sequence->data+(match - options->margin - 1), sizeof(char) * trim_len);
    sequence->data = seq_dest;
    sequence->length = trim_len;
    seq_dest+=trim_len;
    seq_dest[0] = '\0';
    seq_dest++;
    //copy the sequence name
    name = sequence->name;
    name_len = strlen(name);
    sequence->name = mm_malloc(sizeof(char) * (name_len + 1));
    memcpy(sequence->name, name, sizeof(char) * name_len);
    sequence->name[name_len] = '\0';
  }
  //now we have the name attribute allocated we must change the free function
  rbtree_alter_value_free(seqs, destroy_sequence);
  //deallocate the SEQ_T sequences
  DEBUG_MSG(NORMAL_VERBOSE, "Freeing Unneeded Sequences\n");
  for (i = 0; i < count; ++i) {
    current = all_sequences[i];
    free_seq(current); 
  }
  free(all_sequences);
  *sequences = seqs;
}

/**************************************************************************
 * Clumps together multiple motifs that have the same warning message.
 * Used by load_secondary_motifs.
 **************************************************************************/
static inline void clump_warning(int *current, int type, char *msg, char *file, char *motif_id) {
  if (*current != type) {//clump warnings of the same type
    if (verbosity >= NORMAL_VERBOSE) {
      //add a new line after a warning of a previous type
      if (*current)  fprintf(stderr, "\n");
      //output the message
      fprintf(stderr, msg, file);
    }
    *current = type;
  }
  if (verbosity >= NORMAL_VERBOSE) 
    fprintf(stderr, " %s", motif_id);
}

/**************************************************************************
 * Loads the secondary motifs filtering them with the information in the
 * options structure.
 **************************************************************************/
#define NO_WARNING 0
#define DUPLICATE_WARNING 1
#define MARGIN_WARNING 2
static void load_secondary_motifs(SPAMO_OPTIONS_T *options, ARRAY_T *background,
    ARRAYLST_T **secondary_dbs, RBTREE_T **secondary_motifs) {
  BOOLEAN_T check_primary, keep, created;
  RBNODE_T *node;
  MREAD_T *mread;
  int i, j, index, warn_type; 
  SECONDARY_KEY_T key;
  MOTIF_DB_T *db;
  MOTIF_T *motif;
  char *file, *cisml, *name_pattern;
  
  DEBUG_MSG(NORMAL_VERBOSE, "Loading Secondary Motifs\n");
  cisml = NULL;
  //load all the motifs
  *secondary_dbs = arraylst_create_sized(arraylst_size(options->secondary_files));
  *secondary_motifs = rbtree_create(secondary_key_compare, secondary_key_copy, 
      free, NULL, destroy_secondary_motif);
  for (i = 0; i < arraylst_size(options->secondary_files); ++i) {//loop over the motif db files
    //reset the warning type for the warning clumping
    warn_type = NO_WARNING;
    //get the file name of the next motif db (and CISML if specified)
    file = (char*)arraylst_get(i, options->secondary_files);
    if (options->load_cismls) { 
      cisml = (char*)arraylst_get(i, options->secondary_cismls);
    }
    //create a store of information about this motif database
    db = create_motif_db(i+1, file, cisml);//start the id at 1 because we use 0 for the primary
    arraylst_add(db, *secondary_dbs);

    //update the key to use this database
    key.db_id = db->id;
    //calculate if the primary motif needs to be checked for exclusion in this file
    check_primary = (options->keep_primary == FALSE && strcmp(options->primary_file, file) == 0);
    //load the next set of motifs
    mread = mread_create(file, OPEN_MFILE);
    mread_set_background(mread, background);
    mread_set_pseudocount(mread, options->pseudocount);
    if (!options->load_cismls) {
      mread_set_trim(mread, options->trim_bit_threshold);
    }
    //scan the arraylist
    for (index = 0; mread_has_motif(mread); ++index) {//loop over the motifs
      db->loaded += 1;
      //get the current motif
      motif = mread_next_motif(mread);
      //update the key to use this motif
      key.motif_id = get_motif_id(motif);
      //check if it is the primary motif (and should be excluded)
      if (check_primary) {
        if (options->primary_name) {
          if (strcmp(get_motif_id(motif), options->primary_name) == 0)
            goto destroy_motif;
        } else {
          if (index == options->primary_index) goto destroy_motif;
        }
      }
      //check for inclusion
      keep = (arraylst_size(options->include_patterns) == 0);
      for (j = 0; j < arraylst_size(options->include_patterns); j++) {
        name_pattern = (char*)arraylst_get(j, options->include_patterns);
        if (fnmatch(name_pattern, get_motif_id(motif), 0) == 0) {
          keep = TRUE;
          break;
        }
      }
      if (!keep) goto destroy_motif;
      //check for exclusion
      for (j = 0; j < arraylst_size(options->exclude_patterns); j++) {
        name_pattern = (char*)arraylst_get(j, options->exclude_patterns);
        if (fnmatch(name_pattern, get_motif_id(motif), 0) == 0) {
          goto destroy_motif;
        }
      }
      //check that it fits in the margin
      if ((options->margin - get_motif_trimmed_length(motif) + 1) < 1) {
        clump_warning(&warn_type, MARGIN_WARNING, "Warning, the following "
            "secondary motifs in \"%s\" were excluded as they didn't fit in "
            "the margin:", file, get_motif_id(motif));
        goto destroy_motif;
      }
      //check for duplicate ids
      node = rbtree_lookup(*secondary_motifs, &key, TRUE, &created);
      if (!created) {
        clump_warning(&warn_type, DUPLICATE_WARNING, "Warning, the following "
            "duplicate secondary motifs in \"%s\" were excluded:", file, 
            get_motif_id(motif));
        goto destroy_motif;
      }
      //success!
      rbtree_set(*secondary_motifs, node, 
          create_secondary_motif(options->margin, options->bin, db, motif));
      continue;
destroy_motif:
      //motif is not wanted
      destroy_motif(motif);
      db->excluded++;
    }
    if (warn_type && verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
    mread_destroy(mread);
  }
  //check that we found suitable motifs
  if (rbtree_size(*secondary_motifs) == 0) die("No acceptable secondary motifs found.");
}


/**************************************************************************
 * Loads the matches to the secondary motifs from either CISML files or by
 * directly interfacing with FIMO to scan the sequences.
 * Note that as the sequences stored in memory have been trimmed this
 * adjusts the positions in the CISML to be relative to the primary minus
 * the margin so as to match up with the trimmed variant.
 **************************************************************************/
static void load_secondary_matches(
  SPAMO_OPTIONS_T *options, 
  RBTREE_T *sequences, 
  MOTIF_T *primary_motif, 
  ARRAYLST_T *secondary_dbs,
  RBTREE_T *secondary_motifs, 
  ARRAY_T *background
) {
  RBNODE_T *node;
  MOTIF_DB_T *db;
  SECONDARY_MOTIF_T *smotif;
  int i, count, total, report_step, *matches, *hits, hits_size, test_max;

  test_max = (int)(options->test_range / options->bin) + (options->test_range % options->bin ? 1 : 0);
  //calculate the total tests (used for p-value correction later)
  //int total_tests = calculate_test_count(options->margin, options->bin, test_max, secondary_motifs);
  int total_tests = 0;
  int n_secondary_motifs = rbtree_size(secondary_motifs);


  if (options->load_cismls) {
    DEBUG_MSG(NORMAL_VERBOSE, "Loading Secondary Matches\n");
    //parse each cisml file
    for (i = 0; i < arraylst_size(secondary_dbs); ++i) {
      db = (MOTIF_DB_T*)arraylst_get(i, secondary_dbs);
      DEBUG_FMT(HIGH_VERBOSE, "Loading CISML \"%s\"\n", db->cisml);
      load_spamo_secondary(db->cisml, options->margin, 
        options->score_threshold, options->motif_evalue_cutoff, 
	options->pvalue_cutoff, options->bin, options->dump_sig_only,
        test_max, n_secondary_motifs, options->dump_seqs, options->outdir,
        sequences, primary_motif, secondary_motifs, background, db->id);
    }
    //check everything loaded
    for (node = rbtree_first(secondary_motifs), count = 0; node != NULL; node = rbtree_next(node), count++) {
      smotif = (SECONDARY_MOTIF_T*)rbtree_value(node);
      if (!(smotif->loaded)) {
        die("Missing CISML match data for \"%s\"\n", get_motif_id(smotif->motif));
      }
    }
  } else {
    DEBUG_MSG(NORMAL_VERBOSE, "Scanning For Secondary Matches\n");
    //any motifs without data are scanned with FIMO
    matches = (int*)mm_malloc(sizeof(int) * rbtree_size(sequences));
    hits_size = 4 * options->margin;
    hits = (int*)mm_malloc(sizeof(int) * hits_size);
    total = rbtree_size(secondary_motifs);
    report_step = (int)(((double)total / 100) + 0.5);
    if (report_step == 0) report_step = 1; // mod 0 causes Arithmetic exception
    for (node = rbtree_first(secondary_motifs), count = 0; node != NULL; node = rbtree_next(node), count++) {
      smotif = (SECONDARY_MOTIF_T*)rbtree_value(node);
      if (!(smotif->loaded)) {
        //scan
        scan_spamo_secondary(options->margin, options->score_threshold, background,
            smotif->motif, sequences, matches, hits, hits_size);
        //process
        process_matches(options->margin, options->bin, options->pvalue_cutoff, options->motif_evalue_cutoff,
            test_max, primary_motif, sequences, smotif, n_secondary_motifs, matches);
        //dump sequences (if requested)
        if (options->dump_seqs && smotif->sig_count > 0 && smotif->passes_evalue_cutoff) {
          output_sequence_matches(options->outdir, options->margin, 
          options->bin, options->pvalue_cutoff, options->dump_sig_only,
	  sequences, primary_motif, smotif, matches);
        }
      }
      if (count % report_step == 0) {
        DEBUG_FMT(HIGH_VERBOSE, "Scanned %d%% ", (int)(((double)(count + 1) / total) * 100 + 0.5));
      } else {
        DEBUG_MSG(HIGH_VERBOSE, ".");
      }
    }
    DEBUG_MSG(HIGH_VERBOSE, "\n");
    free(matches);
    free(hits);
  }
}

/**************************************************************************
 * Compares two secondary motifs by best pvalue
 **************************************************************************/
int secondary_motif_pvalue_comparator(void *v1, void *v2) {
  SECONDARY_MOTIF_T* smotif1 = (SECONDARY_MOTIF_T*)v1;
  SECONDARY_MOTIF_T* smotif2 = (SECONDARY_MOTIF_T*)v2;
  //if (smotif1->sigs->pvalue < smotif2->sigs->pvalue) {
  if (smotif1->min_pvalue < smotif2->min_pvalue) {
    return -1;
  //} else if (smotif1->sigs->pvalue == smotif2->sigs->pvalue) {
  } else if (smotif1->min_pvalue == smotif2->min_pvalue) {
    return 0;
  } else {
    return 1;
  }
}

/**************************************************************************
 * Returns a sorted array of the secondary motifs with a significant spacing, 
 * sorted by best spacing pvalue
 **************************************************************************/
LINKLST_T* sort_secondary_motifs(RBTREE_T *secondary_motifs) {
  RBNODE_T *node;
  LINKLST_T *list;
  SECONDARY_MOTIF_T *smotif;
  DEBUG_MSG(NORMAL_VERBOSE, "Sorting Significant Secondary Motifs\n");
  //copy entries with significant match into a list
  list = linklst_create();
  for (node = rbtree_first(secondary_motifs); node != NULL; node = rbtree_next(node)) {
    smotif = (SECONDARY_MOTIF_T*)rbtree_value(node);
    //if (smotif->sig_count) linklst_add(smotif, list);
    if (smotif->passes_evalue_cutoff) linklst_add(smotif, list);
  }
  //sort by pvalue
  linklst_sort(secondary_motif_pvalue_comparator, list);
  return list;
}

/**************************************************************************
 * Calculates the maximum value in a bin to be used in output histograms
 **************************************************************************/
int calculate_bin_max(LINKLST_T* sorted_secondary_motifs) {
  LINK_T *node;
  SECONDARY_MOTIF_T *smotif;
  int binmax; 
  //calculate the maximum histogram count
  binmax = 0;
  for (node = linklst_first(sorted_secondary_motifs); node != NULL; node = linklst_next(node)) {
    smotif = (SECONDARY_MOTIF_T*)linklst_get(node);
    if (smotif->max_in_one_bin > binmax) {
      binmax = smotif->max_in_one_bin;
    }
  }
  return binmax;
}

/**************************************************************************
 * Calculate the maximum overlap of the two best peaks
 **************************************************************************/
static inline int peak_overlap(int bin_size, SECONDARY_MOTIF_T *smot1, SECONDARY_MOTIF_T *smot2) {
  int mot1_closest, mot1_furthest, mot2_closest, mot2_furthest, overlap;

  mot1_closest = smot1->sigs->bin * bin_size + 1;
  mot1_furthest = (smot1->sigs->bin + 1) * bin_size + get_motif_trimmed_length(smot1->motif) - 1;

  mot2_closest = smot2->sigs->bin * bin_size + 1;
  mot2_furthest = (smot2->sigs->bin + 1) * bin_size + get_motif_trimmed_length(smot2->motif) - 1;

  //check for overlap
  if (mot1_furthest < mot2_closest) return FALSE; //no overlap
  if (mot2_furthest < mot1_closest) return FALSE; //no overlap

  if (mot1_closest < mot2_closest) {
    overlap = mot1_furthest - mot2_closest + 1;
  } else {
    overlap = mot2_furthest - mot1_closest + 1;
  }
  return overlap;
}

/**************************************************************************
 * Count the intersection of two sorted sets of numbers.
 **************************************************************************/
static inline int set_intersect_count(int *list1, int count1, int *list2, int count2) {
  int same = 0;
  while (count1 > 0 && count2 > 0) {
    if (*list1 == *list2) {
      ++same;
      ++list1;
      --count1;
      ++list2;
      --count2;
    } else if (*list1 < *list2) {
      ++list1;
      --count1;
    } else {
      ++list2;
      --count2;
    }
  }
  return same;
}

/**************************************************************************
 * Determines if a motif has a result set so similar that it should be
 * declared redundant.
 **************************************************************************/
int is_redundant(SPAMO_OPTIONS_T *options, SECONDARY_MOTIF_T *best, SECONDARY_MOTIF_T *other) {
  int same, overlap, i;
  double joint;

  // Retrun if either motif has no significant spacing
  if (best->sigs == NULL || other->sigs == NULL) return FALSE;

  //calculate the overlap
  //check that they're on the same side
  if (SIDE(best->sigs->quad) != SIDE(other->sigs->quad)) return FALSE;//different side

  //check that the overlap is large enough
  overlap = peak_overlap(options->bin, best, other);
  if (overlap < options->overlap) return FALSE;

  //check that the sequence set is similar enough
  same = set_intersect_count(best->seqs, best->seq_count, other->seqs, other->seq_count);
  if (best->seq_count < other->seq_count) {
    joint = (double)same / best->seq_count;
  } else {
    joint = (double)same / other->seq_count;
  }
  return joint > options->joint;
}

/**************************************************************************
 * Groups secondary motifs
 **************************************************************************/
void group_secondary_motifs(SPAMO_OPTIONS_T *options, LINKLST_T* sorted_secondary_motifs) {
  LINK_T *best_node, *other_node, *next_node;
  SECONDARY_MOTIF_T *other;
  GROUPED_MOTIF_T *group;
  DEBUG_MSG(NORMAL_VERBOSE, "Grouping Redundant Secondary Motifs\n");
  for (best_node = linklst_first(sorted_secondary_motifs); 
      best_node != NULL; best_node = linklst_next(best_node)) {
    group = create_grouped_motif((SECONDARY_MOTIF_T*)linklst_get(best_node));
    other_node = linklst_next(best_node);
    while (other_node != NULL) {
      next_node = linklst_next(other_node);
      other = (SECONDARY_MOTIF_T*)linklst_get(other_node);
      if (is_redundant(options, group->best, other)) {
        linklst_remove(other_node, sorted_secondary_motifs);
        linklst_add(other, group->others);
      }
      other_node = next_node;
    }
    linklst_set(group, best_node);
  }
}


/**************************************************************************
 * Debugging
 * Outputs a grid of similarity information. Currently not finished...
 **************************************************************************/
void output_similarity_grid(SPAMO_OPTIONS_T *options, LINKLST_T* sorted_secondary_motifs) {
  char *sim_file;
  FILE *sim_output;
  LINK_T *node1, *node2;
  SECONDARY_MOTIF_T *smot1, *smot2;
  int i, j;

  //make xml output file
  sim_file = make_path_to_file(options->outdir, "similarity_grid.txt");
  if ((sim_output = fopen(sim_file, "w")) == NULL) {
    die("Could not open similarity file \"%s\" for writing.\n", sim_file);
  }

  //print the position, strand, and extent of the peak, print the set of sequences (by id)
  for (j = 0, node1 = linklst_first(sorted_secondary_motifs); 
      node1 != NULL; j++, node1 = linklst_next(node1)) {
    smot1 = (SECONDARY_MOTIF_T*)linklst_get(node1);
    fprintf(sim_output, "%3d %50s len=%2d side=%s bin=%3d set:", j, get_motif_id(smot1->motif), get_motif_length(smot1->motif), 
        (SIDE(smot1->sigs->quad) ? "d" : "u"), smot1->sigs->bin);
    for (i = 0; i < smot1->seq_count; i++) {
      fprintf(sim_output, " %6d", smot1->seqs[i]); 
    }
    fputs("\n", sim_output);
  }


  for (node1 = linklst_first(sorted_secondary_motifs); 
      node1 != NULL; node1 = linklst_next(node1)) {
    smot1 = (SECONDARY_MOTIF_T*)linklst_get(node1);
    for (node2 = linklst_first(sorted_secondary_motifs);
        node2 != NULL; node2 = linklst_next(node2)) {
      smot2 = (SECONDARY_MOTIF_T*)linklst_get(node2);

    }
  }


  fclose(sim_output);
  free(sim_file);
}

/**************************************************************************
 * Outputs xml for the program parameters/model
 **************************************************************************/
void output_model(FILE *xml_output, int argc, char **argv, SPAMO_OPTIONS_T *options, int bin_max, 
    char *tab, int indent, char **buffer, int *buffer_len) {
  int i;
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "<model>\n");
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<command_line>spamo ");
  for (i = 1; i < argc; ++i) {
    char *arg;
    //note that this doesn't correctly handle the case of a " character in a filename
    //in which case the correct output would be an escaped quote or \"
    //but I don't think that really matters since you could guess the original command
    arg = replace_xml_chars2(argv[i], buffer, buffer_len, 0,  TRUE);
    if (strchr(argv[i], ' ')) {
      fprintf(xml_output, " &quot;%s&quot;", arg);
    } else {
      fprintf(xml_output, " %s", arg);
    }
  }
  fprintf(xml_output, "</command_line>\n");
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<seed>%u</seed>\n", options->prng_seed);
  output_indent(xml_output, tab, indent + 1);
  if (options->load_second_set){
  	fprintf(xml_output, "<margin>%d</margin>\n", options->x_axis);
  }
  else{
  	fprintf(xml_output, "<margin>%d</margin>\n", options->margin);
  }
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_size>%d</bin_size>\n", options->bin);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_pvalue_calc_range>%d</bin_pvalue_calc_range>\n", options->test_range);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_pvalue_cutoff>%g</bin_pvalue_cutoff>\n", options->pvalue_cutoff);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<motif_evalue_cutoff>%g</motif_evalue_cutoff>\n", options->motif_evalue_cutoff);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<seq_max_shared_fract>%g</seq_max_shared_fract>\n", options->sequence_similarity);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<seq_min_hit_score>%g</seq_min_hit_score>\n", options->score_threshold);
  output_indent(xml_output, tab, indent + 1);
  if (options->load_second_set){
  	fprintf(xml_output, "<seq_min_hit_score2>%g</seq_min_hit_score2>\n", options->score_threshold2);
  	output_indent(xml_output, tab, indent + 1);
  }
  fprintf(xml_output, "<redundant_overlap>%d</redundant_overlap>\n", options->overlap);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<redundant_joint>%g</redundant_joint>\n", options->joint);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<motif_pseudocount>%g</motif_pseudocount>\n", options->pseudocount);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<motif_trim>%g</motif_trim>\n", options->trim_bit_threshold);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_max>%d</bin_max>\n", bin_max);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<host>%s</host>\n", hostname());
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<when>%s</when>\n", strtok(ctime(&(options->start)),"\n"));
  output_indent(xml_output, tab, indent);
  fprintf(xml_output, "</model>\n");
}



/**************************************************************************
 * Outputs xml for the results
 **************************************************************************/
void output_results2(
  int argc,
  char **argv,
  SPAMO_OPTIONS_T *options,
  SECONDARY_MOTIF_T *smotif,
  MOTIF_T *primary_motif,
  ARRAYLST_T **sequences_db,
  ARRAYLST_T **motif_dbs,
  int n_secondary_motifs,
  time_t start_time,
  clock_t start_clock,
  double rank_p_value
) {
  int bin_max;
  SEQUENCE_DB_T *sequence_db;
  SEQUENCE_DB_T *sequence_db2;
  LINKLST_T *secondary_motifs;
  FILE *xml_output;
  char *xml_file, *buffer, *tab;
  int buffer_len;
  LINK_T *node;
  GROUPED_MOTIF_T *gmotif;
  int i;
  time_t end_time;
  clock_t end_clock;
  tab = "  ";
  buffer = NULL;
  buffer_len = 0;

  secondary_motifs = linklst_create();
  linklst_add(smotif, secondary_motifs);
  MOTIF_DB_T *primary_db=(MOTIF_DB_T*)arraylst_get(0, *motif_dbs);
  bin_max=smotif->max_in_one_bin;
  DEBUG_MSG(NORMAL_VERBOSE, "Outputting Results\n");
  sequence_db=(SEQUENCE_DB_T*)arraylst_get(0, *sequences_db);
  sequence_db2=(SEQUENCE_DB_T*)arraylst_get(1, *sequences_db);
  //create histograms
  create_histograms2(options->x_axis, options->bin, bin_max, options->pvalue_cutoff, options->outdir,
      primary_motif, secondary_motifs, options->create_eps, options->create_png, options->create_for_redundant);
  //make xml output file
  xml_file = make_path_to_file(options->outdir, SPAMO_XML_FILE);
  if ((xml_output = fopen(xml_file, "w")) == NULL) {
    die("Could not open output file \"%s\" for writing.\n", xml_file);
  }
  fputs(xml_indicator, xml_output);
  fputs(spamo_dtd, xml_output);
  fputs("<spamo version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">\n", xml_output);
  output_model(xml_output, argc, argv, options, bin_max, tab, 1, &buffer, &buffer_len);
  fprintf(xml_output, "%s<files>\n", tab);
  output_sequence_database2(xml_output, sequence_db,sequence_db2, tab, 2, &buffer, &buffer_len);
  output_motif_database(xml_output, primary_db, tab, 2, &buffer, &buffer_len);
  output_motif_database(xml_output, (MOTIF_DB_T*)arraylst_get(1, *motif_dbs), tab, 2, &buffer, &buffer_len);
  fprintf(xml_output, "%s</files>\n", tab);
  fprintf(xml_output, "%s<primary_motif>\n", tab);
  output_motif(xml_output, 0, primary_motif, tab, 2, &buffer, &buffer_len);
  output_secondary_motif2(xml_output, smotif, n_secondary_motifs,
      NULL, options->x_axis, options->bin, tab, 2, &buffer, &buffer_len,rank_p_value);

  fprintf(xml_output, "%s</primary_motif>\n", tab);
  time(&end_time);
  end_clock = clock();
  fprintf(xml_output, "%s<run_time cpu=\"%3.1f\" real=\"%3.1f\"/>\n", tab, ((double)(end_clock - start_clock)) / CLOCKS_PER_SEC, difftime(end_time, start_time));
  fputs("</spamo>\n", xml_output);
  fclose(xml_output);
  if (buffer != NULL) free(buffer);
  buffer = NULL;
  free(xml_file);

}
/**************************************************************************
 * Outputs xml for the results
 **************************************************************************/
void output_results(
  int argc, 
  char **argv, 
  SPAMO_OPTIONS_T *options, 
  int bin_max, 
  SEQUENCE_DB_T *sequence_db,
  MOTIF_DB_T *primary_db,
  MOTIF_T *primary_motif, 
  ARRAYLST_T *secondary_dbs,
  LINKLST_T *secondary_motifs, 
  int n_secondary_motifs,
  time_t start_time, 
  clock_t start_clock
) {
  FILE *xml_output;
  char *xml_file, *buffer, *tab;
  int buffer_len;
  LINK_T *node;
  GROUPED_MOTIF_T *gmotif;
  int i;
  time_t end_time;
  clock_t end_clock;
  tab = "  ";
  buffer = NULL;
  buffer_len = 0;

  DEBUG_MSG(NORMAL_VERBOSE, "Outputting Results\n");
  //create histograms
  create_histograms(options->margin, options->bin, bin_max, options->pvalue_cutoff, options->outdir, 
      primary_motif, secondary_motifs, options->create_eps, options->create_png, options->create_for_redundant);
  //make xml output file
  xml_file = make_path_to_file(options->outdir, SPAMO_XML_FILE);
  if ((xml_output = fopen(xml_file, "w")) == NULL) {
    die("Could not open output file \"%s\" for writing.\n", xml_file);
  }

  fputs(xml_indicator, xml_output);
  fputs(spamo_dtd, xml_output);
  fputs("<spamo version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">\n", xml_output);
  output_model(xml_output, argc, argv, options, bin_max, tab, 1, &buffer, &buffer_len);
  fprintf(xml_output, "%s<files>\n", tab);
  output_sequence_database(xml_output, sequence_db, tab, 2, &buffer, &buffer_len);
  output_motif_database(xml_output, primary_db, tab, 2, &buffer, &buffer_len);
  for (i = 0; i < arraylst_size(secondary_dbs); ++i) {
    output_motif_database(xml_output, (MOTIF_DB_T*)arraylst_get(i, secondary_dbs), tab, 2, &buffer, &buffer_len);
  }
  fprintf(xml_output, "%s</files>\n", tab);
  fprintf(xml_output, "%s<primary_motif>\n", tab);
  output_motif(xml_output, 0, primary_motif, tab, 2, &buffer, &buffer_len);
  for (node = linklst_first(secondary_motifs); node != NULL; node = linklst_next(node)) {
    gmotif = (GROUPED_MOTIF_T*)linklst_get(node);
    output_secondary_motif(xml_output, gmotif->best, n_secondary_motifs,
      gmotif->others, options->margin, options->bin, tab, 2, &buffer, &buffer_len);
  }
  fprintf(xml_output, "%s</primary_motif>\n", tab);
  time(&end_time);
  end_clock = clock();
  fprintf(xml_output, "%s<run_time cpu=\"%3.1f\" real=\"%3.1f\"/>\n", tab, ((double)(end_clock - start_clock)) / CLOCKS_PER_SEC, difftime(end_time, start_time));
  fputs("</spamo>\n", xml_output);
  fclose(xml_output);
  if (buffer != NULL) free(buffer);
  buffer = NULL;
  free(xml_file);
  
}

/**************************************************************************
 * Outputs html from xml
 **************************************************************************/
void output_html(SPAMO_OPTIONS_T *options) {
  char *xsl_path, *xml_path, *html_path;
  if (!options->xslt) return;
  xml_path = make_path_to_file(options->outdir, SPAMO_XML_FILE);
  //if (options->load_second_set){
  xsl_path = make_path_to_file(ETC_DIR, SPAMO_XSL_FILE);
  //}
  //else{
  	//xsl_path = make_path_to_file(ETC_DIR, SPAMO_XSL_FILE);
  //}
  html_path = make_path_to_file(options->outdir, SPAMO_HTML_FILE);
  //DEBUG_FMT(NORMAL_VERBOSE,"-----xsl %s xml %s html %s\n",xsl_path,xml_path,html_path);
  if (!file_exists(xsl_path)) {
    fprintf(stderr, "Warning: Can not find SpaMo xml to html stylesheet file \"%s\". Skiping creation of html.\n", xsl_path);
    goto cleanup;
  }
  if (!file_exists(xml_path)) {
    fprintf(stderr, "Warning: Can not find SpaMo xml file \"%s\". Skiping creation of html.\n", xsl_path);
    goto cleanup;
  }
  print_xml_filename_to_filename_using_stylesheet(xml_path, xsl_path, html_path);
cleanup:
  free(xsl_path);
  free(xml_path);
  free(html_path);
}

/**************************************************************************
 * Random_generator in a specific range
 **************************************************************************/
int GetRandom(int min, int max)
{
  static int Init = 0;
  int rc;

  if (Init == 0)
  {
    /*
     *  As Init is static, it will remember it's value between
     *  function calls.  We only want srand() run once, so this
     *  is a simple way to ensure that happens.
     */
    srand(time(NULL));
    Init = 1;
  }

  /*
   * Formula:
   *    rand() % N   <- To get a number between 0 - N-1
   *    Then add the result to min, giving you
   *    a random number between min - max.
   */
  rc = (rand() % (max - min + 1) + min);

  return (rc);
}
/**************************************************************************
 * convert matches into random matches
 **************************************************************************/
void convert_matches(
	ARRAYLST_T **random_sequence_trees,
	ARRAYLST_T *motifs,
	int num_set
) {
	RBTREE_T *random_matches_sequence;
	ARRAYLST_T *random_tree;
	ARRAY_T *prime_A, *prime_B;
	RBNODE_T *node, *node2, *next;
	int size_motif1,size_motif2,number_matches,range,i;
	SEQUENCE_T *sequence, *sequence2;
	sequence = (SEQUENCE_T*)mm_malloc(sizeof(SEQUENCE_T));
	random_tree=arraylst_create();

	for (node = rbtree_first(arraylst_get(num_set,*random_sequence_trees)); node != NULL; node = rbtree_next(node)) {
		size_motif1=get_motif_trimmed_length(arraylst_get(num_set,motifs));

		sequence = (SEQUENCE_T*)rbtree_value(node);
		range=(sequence->length)-get_motif_trimmed_length(arraylst_get(num_set,motifs));
	  for (i=0 ; i < sequence->number_match ; i++){
			int r;
			r = GetRandom(-range, range);
			sequence->matches[i]=r;

    }

	}
}
/**************************************************************************
 * Compares a key with an entry. The key is expected to be a pointer
 * to a double representing a spamo2 score. The entry is expected to be a
 * pointer to a double which also contains a spamo2 score. The two spamo2 scores
 * are compared and the function returns -1, 0 or 1 respectively if the
 * key's spamo2 score is smaller, equal to, or greater, than the entry's spamo2
 * score.
 **************************************************************************/
int bin_bsearch_compar(const void *key, const void *entry) {
  double score = *((double*)key);
  double score2 = *((double*)entry);
  if (score < score2) {
    return -1;
  } else if (score == score2) {
    return 0;
  }
  return 1;
}
/**************************************************************************
 * binary search for Spamo 2 to find a run that has the same score
 * or a score just larger than the key in entry.
 **************************************************************************/
int binary_search(double *key, ARRAY_T *array, int sizes, size_t size, int (*compar)(const void *, const void *)) {
  int low, high, mid, cmp;
  low = 0;
  high = sizes-1;
  while (low < high) {
    mid = low + ((high - low) / 2);
    if (compar(key, &(get_array_item(mid, array))) > 0) {
      low = mid + 1;
    } else {
      high = mid;
    }
  }
  if ((low < sizes) && (compar(key, &(get_array_item(low, array))) == 0)) {
    return low;
  } else {
    return -(low + 1);
  }
}
/*
int calculate_score_tested_correction(ARRAYLST_T **best_score){
	double tmp_score=0.00;
  int numscore1=0;
	int numscore2=0;
	int i=0;
	int j=0;
	for (; i < arraylst_size(best_score); ++i) {
		int cpt=0;
		j=0;
	 	arraylst_qsort(arraylst_compar_score, (ARRAYLST_T*)arraylst_get(i,best_score));
	 	for (; j < arraylst_size((ARRAYLST_T*)arraylst_get(i,best_score)); ++j) {
	 		SEQUENCE_T *seq_tmp=(SEQUENCE_T*)arraylst_get(j,(ARRAYLST_T*)arraylst_get(i,best_score));
		  	if (j!=0){
		 			if (tmp_score!=seq_tmp->best_score){
		 				cpt+=1;
	  				tmp_score=seq_tmp->best_score;
	  			}
		  	}
		  	else{
		  		double tmp_score= seq_tmp->best_score;
		  	}
		  }
		  if (i==0){
		  	numscore1=cpt;
		 	}
		 	else{
		 		numscore2=cpt;
		 	}
	  }
	  int numscoretested=numscore1*numscore2;

	  return numscoretested;


}

*/

/***************************************************************************
 * arraylst_compar_double
 * Can be passed to arraylst_qsort  as a comparator when
 * the items in the array are Sequence structure and key are double.
 ***************************************************************************/
int arraylst_compar_score(const void *v1, const void *v2) {
	const SEQUENCE_T *s1,*s2;
  s1 = *((SEQUENCE_T**)v1);
  s2 = *((SEQUENCE_T**)v2);
  if(s2->best_score>s1->best_score){
  	return 1;
  }
  else if(s2->best_score<s1->best_score){
  	return -1;
  }
  else{
  	return 0;
  }

}

/**************************************************************************
 * entry point for spamo
 **************************************************************************/
int main(int argc, char **argv) {
  SPAMO_OPTIONS_T options;
  char *trimmed_sequence_data;
  SEQUENCE_DB_T *sequence_db;
  RBTREE_T *sequences;
  MOTIF_DB_T *primary_db;
  MOTIF_T *primary_motif;
  SECONDARY_MOTIF_T* smotif;
  SECONDARY_MOTIF_T* smotif_for_test;
  ARRAYLST_T *motif_dbs;
  ARRAYLST_T *sequence_dbs;
  ARRAYLST_T *sequence_trees;
  ARRAYLST_T *random_sequence_trees;
  ARRAY_T *background;
  ARRAYLST_T *motifs;
  ARRAYLST_T *secondary_dbs;
  ARRAYLST_T *sequence_files;
  ARRAYLST_T *backgrounds;
  ARRAYLST_T *best_score;
  RBTREE_T *secondary_motifs;
  LINKLST_T *sorted_secondary_motifs;
  int bin_max,i,j;
  double rank_p_value=0.0;
  time_t start_time;
  clock_t start_clock;
  ARRAY_T *prime_A;

  time(&start_time);
  start_clock = clock();

  process_arguments(argc, argv, &options);
  
  srand(options.prng_seed);

  create_spamo_output_directory(&options);
  i=0;
  j=0;

  if (options.load_second_set){
  	backgrounds=load_or_calculate_backgrounds(&options);
    load_motifs(&options, backgrounds, &motif_dbs, &motifs);
	  calculate_filtered_sequences(&options, motifs, backgrounds, &sequence_dbs, &sequence_trees,&best_score);
	  //start_clock = clock();
	  int correction_score=0;
	  //correction_score=calculate_score_tested_correction(&best_score);

	  double tmp_score=0.00;
	  int numscore1=0;
	  int numscore2=0;
	  //sort the list of sequence by match score
	  for (; i < arraylst_size(best_score); ++i) {
	  	int cpt=0;
	  	j=0;
	  	arraylst_qsort(arraylst_compar_score, (ARRAYLST_T*)arraylst_get(i,best_score));
	  	//calculate the number of different score tested
	  	for (; j < arraylst_size((ARRAYLST_T*)arraylst_get(i,best_score)); ++j) {
	  		SEQUENCE_T *seq_tmp=(SEQUENCE_T*)arraylst_get(j,(ARRAYLST_T*)arraylst_get(i,best_score));
	  		if (j!=0){
	  			if (tmp_score!=seq_tmp->best_score){
	  				cpt+=1;
	  				tmp_score=seq_tmp->best_score;
	  			}
	  		}
	  		else{
	  			double tmp_score= seq_tmp->best_score;
	  		}
	  	}
	  	if (i==0){
	  		numscore1=cpt;
	  	}
	  	else{
	  		numscore2=cpt;
	  	}
	  }
	  correction_score=numscore1*numscore2;

	  int test_max = (int)(options.test_range / options.bin) + (options.test_range % options.bin ? 1 : 0);

	  //keep only the best match in each sequence rather than all matches
	  if(options.keep_best_match){
	  	int *bin_tmp=&options.bin;
	  	double *new_score1=&options.score_threshold;
	  	double *new_score2=&options.score_threshold2;

	  	smotif=process_distances_and_optimization(&sequence_dbs,&motifs,&motif_dbs,options.x_axis,bin_tmp,options.pvalue_cutoff,options.motif_evalue_cutoff,options.test_range,TRUE,best_score,options.optimize_binsize,options.optimize_scores,new_score1,new_score2,correction_score);
	  	DEBUG_FMT(NORMAL_VERBOSE, "After optimization \nEliminated %d sequences in first set and %d sequences in second set\n", ((SEQUENCE_DB_T*)arraylst_get(0,sequence_dbs))->excluded_nomatch,((SEQUENCE_DB_T*)arraylst_get(1,sequence_dbs))->excluded_nomatch);
	  	//printf("After optimization \n eliminated %d sequences in first set and %d sequences in second set",((SEQUENCE_DB_T*)arraylst_get(0,sequence_dbs))->excluded_nomatch,((SEQUENCE_DB_T*)arraylst_get(1,sequence_dbs))->excluded_nomatch);

	  }
	  else{
	  	smotif=process_distances(&sequence_trees,&motifs,&motif_dbs,options.x_axis,options.bin,options.pvalue_cutoff,options.motif_evalue_cutoff,test_max,TRUE);

	  }


	  //used as statistical test to see by random the matches how many times
	  //we found a better p-value when option --keepbestmatch is not specified (default option).
    if (options.shuffle_matches != 0){

      prime_A=allocate_array(options.shuffle_matches);
    	double *my_pvalue=&(smotif->min_pvalue);
    	for (i=0;i<options.shuffle_matches;i++){
    		for (j=0;j<2;j++){

    			convert_matches(&sequence_trees,motifs,j);
    		}
    		smotif_for_test=process_distances(&sequence_trees,&motifs,&motif_dbs,options.x_axis,options.bin,options.pvalue_cutoff,options.motif_evalue_cutoff,test_max,FALSE);
    		set_array_item(i,smotif_for_test->min_pvalue,prime_A);
    	}
    	sort_array(FALSE,prime_A);
    	int index=binary_search(my_pvalue,prime_A,options.shuffle_matches,sizeof(ARRAY_T),bin_bsearch_compar);
    	//printf("my score is %d per %d",-index,options.shuffle_matches );
    	rank_p_value=((double)(-index)/options.shuffle_matches);
    	//printf("rank_p_value %.2g",rank_p_value);
    	free_array(prime_A);
    }


    output_results2(argc, argv, &options, smotif,arraylst_get(0,motifs), &sequence_dbs,&motif_dbs,1, start_time, start_clock,rank_p_value);
	  arraylst_destroy(destroy_motif_db, motif_dbs);
	  arraylst_destroy(free, motifs);
	  arraylst_destroy(free, sequence_trees);
	  arraylst_destroy(free, sequence_dbs);
	  arraylst_destroy(free, backgrounds);
	  arraylst_destroy(free, best_score);
	  //create the html
	  output_html(&options);

	  cleanup_options(&options);
	  return EXIT_SUCCESS;
  }
  //original version of SpaMo
  else{
    background = load_or_calculate_background(&options);
    load_primary_motif(&options, background, &primary_db, &primary_motif);

    calculate_trimmed_filtered_sequences(&options, primary_motif, background,
      &trimmed_sequence_data, &sequence_db, &sequences);

    load_secondary_motifs(&options, background, &secondary_dbs, &secondary_motifs);

    load_secondary_matches(&options, sequences, primary_motif, secondary_dbs, secondary_motifs, background);

    sorted_secondary_motifs = sort_secondary_motifs(secondary_motifs);

    bin_max = calculate_bin_max(sorted_secondary_motifs);

  //debugging
    if (options.output_peak_sets) {
      output_similarity_grid(&options, sorted_secondary_motifs);
    }

    group_secondary_motifs(&options, sorted_secondary_motifs);

    output_results(argc, argv, &options, bin_max, sequence_db, primary_db, primary_motif, secondary_dbs, sorted_secondary_motifs, rbtree_size(secondary_motifs), start_time, start_clock);
  
  //cleanup
  //free the groupings of secondary motifs (but not the secondary motifs)
    linklst_destroy_all(sorted_secondary_motifs, destroy_grouped_motif);
    //free secondary motifs
    rbtree_destroy(secondary_motifs);
    arraylst_destroy(destroy_motif_db, secondary_dbs);
    //free sequences information (not including the actual trimmed sequences)
    rbtree_destroy(sequences);
    destroy_sequence_db(sequence_db);
    //free trimmed sequences
    free(trimmed_sequence_data);
    //free primary motif
    free_motif(primary_motif);
    free(primary_motif);
    free_array(background);
    destroy_motif_db(primary_db);

    //create the html
    output_html(&options);

    //free the command line options information
    cleanup_options(&options);

    return EXIT_SUCCESS;
  }
}

