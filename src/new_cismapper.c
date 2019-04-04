/********************************************************************
 * FILE: cismapper.c
 * AUTHOR: Timothy Bailey
 * CREATE DATE: 26/03/2011
 * PROJECT: MEME suite
 * COPYRIGHT: 2019, UNR
 ********************************************************************/

#define DEFINE_GLOBALS
#include <assert.h>
#include <getopt.h>
#include <stdio.h>
#include <stddef.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <libgen.h> // for basename
#include <regex.h>
#include "config.h"
#include "dir.h"
#include "html-monolith.h"
#include "io.h"
#include "bed-io.h"
#include "gtf-io.h"
#include "hash_table.h"
#include "macros.h"
#include "projrel.h"
#include "string-list.h"
#include "utils.h"
#include "regex-utils.h"
#include "string-builder.h"

#include <sys/resource.h>
#include <stdarg.h>
#include <unistd.h>
#include <dirent.h>

#define START_WORD "[[:<:]]"
#define END_WORD "[[:>:]]"

#define remove_trailing_slash(x) { \
  int len = strlen(x); \
  if ((x)[len-1] == '/') {(x)[len-1] = '\0';} \
}

const bool mouse = false;
char *out_dir = "new_cismapper_out";
char *tissue = "None";
char *tissues = mouse ? "Bat_MAdult24wks,Bcellcd43n_MAdlt8w,Bmarrow_MAdult8wks,Bmdm_FAdult8wks,Cbellum_MAdult8wks,Ch12_FImmortal,Cortex_MAdult8wks,Esb4_ME0,Ese14_ME0,Heart_MAdult8wks,Heart_UE14half,Kidney_MAdult8wks,Limb_UE14half,Liver_MAdult8wks,Liver_UE14half,Lung_MAdult8wks,Mef_MAdult8wks,Mel_MImmortal,Olfact_MAdult8wks,Plac_FAdult8wks,Smint_MAdult8wks,Spleen_MAdult8wks,Testis_MAdult8wks,Thymus_MAdult8wks,Wbrain_UE14half" : "Ag04450,Gm12878,H1hesc,Helas3,Hepg2,Huvec,K562";
char *hrd = mouse ? "cismapper_databases/Mouse/Encode/Histone" : "cismapper_databases/Human/Encode/Histone";
char *hnames = mouse ? "H3k27ac" : "H3k27ac,H3k4me3";
char *mlds = mouse ? "500000" : "500000,1000";
char *rna = mouse ? "LongPap" : "Cage";
char *rtype_list = "Cage LongPap";	// legal RNA expression types
char *erd = mouse ? "cismapper_databases/Mouse/Encode/Expression" : "cismapper_databases/Human/Encode/Expression";
char *afile = mouse ? "cismapper_databases/Mouse/Encode/mm9RefSeq.transcripts.named.gtf" : "cismapper_databases/Human/Annotation/gencode.v7.transcripts.gtf";
char *atype = "Gencode";
char *atype_list = "Gencode RefSeq";				// not an input argument
char *ttypes = "protein_coding,processed_transcript";
const int mfc = 7;
const double mme = 2.0;
const double mhs = 0.05;
const bool nomap = false;
const bool remove_map = false;

const char* TEMPLATE_FILENAME = "cismapper_template.html";
const char* TSV_FILENAME = "cismapper.tsv"; // Name of TSV cismapper output
const char* HTML_FILENAME = "cismapper.html"; // Name of HTML cismapper output

VERBOSE_T verbosity = NORMAL_VERBOSE;

// Structure for tracking cismapper command line parameters.
typedef struct options {
  char *locus_file; 		// name of file containing loci
  char *output_dirname; 	// name of the output directory
  bool allow_clobber; 		// allow overwriting of files in output directory
  char *tissues;		// comma-separated list of tissues
  char *histone_root;		// root directory for histone files
  char *histone_names;		// comma-separated list of histone mods
  char *max_link_distances;	// comma-separated list of max distance between RE and target
  char *rna_source;		// type of RNA expression data
  char *expression_root;	// root directory for expression files
  char *annotation_file_name;	// name of the file with gene and start site annotation
  char *transcript_types;	// allowed types of transcripts 
  int min_feature_count; 	// links must have this many tissues
  double min_max_expression; 	// max expression of target must be at least this
  double max_html_score; 	// only links with (unadjusted score) <= this in HTML output
  char *desc; 			// description of job
  char *fdesc;			// file containing description
  bool nomap; 			// don't create new map
  bool remove_map; 		// delete existing map
  STRING_LIST_T *tissue_names;	// not an option
  STRING_LIST_T *histones;	// not an option
} CISMAPPER_OPTIONS_T;

// Structure for holding expression data for one transcript.
typedef struct expression_array {
  double *expr;
} EXPRESSION_ARRAY_T;

bool test_word_in_list(
  char *name,			// name to print if error
  char *word,			// exact word to match
  char *word_list		// words separated by white space
);

STRING_LIST_T *list_directory(
  char *dir 			// path to directory
);

/*****************************************************************************
 * Print a usage message with an optional reason for failure.
 *****************************************************************************/
static void usage(bool msg, char *format, ...) {
  va_list argp;
  char *usage = 
    "\n"
    "Usage: cismapper [options] <locus_file>\n"
    "\n"
    "   Options:\n"
    "    --o <dir>                      output to the specified directory; default: %s\n"
    "    --oc <dir>                     output to the specified directory; default: %s\n"
    "    --tissues <tissues>            comma-separated list (no spaces) of tissue names that are the\n"
    "                                   sources of the histone and expression data;\n"
    "                                          default: %s\n"
    "    --histone-root <hrd>           histone root directory; default: %s\n"
    "                                          histone files must be in subfolders '<hrd>/<t>'\n"
    "                                          where <t> is one of the tissue names in <tissues>\n"
    "    --histone-names <hnames>       comma-separated list (no spaces) of histone names; default: %s\n"
    "                                          Note: histone file names must match '<hrd>/<t>/*<hname>*broadPeak'\n"
    "                                          where <t> is one of the tissue names in <tissues>\n"
    "                                          and <hname> is one of the histone names listed in <hnames>\n"
    "    --max-link-distances <mlds>    comma-separated list (no spaces) of maximum distances\n"
    "                                          between an RE and its target;\n"
    "                                          default: %s\n"
    "                                          Note: there must be one distance for each histone name in <hnames>\n"
    "    --rna-source [Cage|LongPap]    type of expression data in expression files; default: %s\n"
    "    --expression-root <erd>        expression root directory;\n"
    "                                          default: %s\n"
    "                                          Note: expression files must be in subfolders '<erd>/<t>'\n"
    "                                          where <t> is one of the tissue names in <tissues>, and have\n"
    "                                          extension '.gtf'\n"
    "    --annotation-file-name <afile> annotation file name;\n"
    "                                          default: %s\n"
    "    --transcript-types <ttypes>    comma-separated list of types of transcript to use from annotation file;\n"
    "                                          default: %s\n"
    "    --min-feature-count <mfc>      only consider links where there is both histone and\n"
    "                                   expression data for at least this many tissues: default: %d\n"
    "    --min-max-expression <mme>     maximum expression of a target must be at least <mme> for\n"
    "                                   the target to be included in the map; default: %f\n"
    "    --max-html-score <mhs>         only include links with this score or better in the HTML\n"
    "                                          output; default: %f\n"
    "    --desc <text>                  plain text description of the job\n"
    "    --fdesc <file>                 file containing plain text description of the job\n"
    "    --nomap                        use existing map file in output directory; default: build map\n"
    "    --remove-map                   delete the map file when done\n"
    "    --verbosity 1|2|3|4|5		level of information messages output to terminal\n"
    "    --help				display the usage message and exit\n"
    "    --version                      show version and exit\n"
    ;
  if (format) {
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
  }
  if (msg) {
    fprintf(stderr, usage, out_dir, out_dir, tissues, hrd, 
      hnames, mlds, rna, erd, afile, ttypes, mfc, mme, mhs);
  } else {
    fprintf(stderr, "Type 'cismapper --help' for more information.\n");
  }
  fflush(stderr);
  exit(EXIT_FAILURE);
} // usage

// An easy way of assigning a number to each option.
// Be careful that there are not more than 62 options as otherwise the value
// of '?' will be used.
enum Opts {
  OPT_LOCUS_FILE, OPT_RNA_SOURCE,
  OPT_O, OPT_OC,
  OPT_TISSUES, OPT_HISTONE_ROOT, OPT_HISTONE_NAMES, OPT_MAX_LINK_DISTANCES, 
  OPT_EXPRESSION_ROOT, OPT_EXPRESSION_FILE_TYPE, 
  OPT_ANNOTATION_FILE_NAME, OPT_ANNOTATION_TYPE, OPT_TRANSCRIPT_TYPES, 
  OPT_MIN_FEATURE_COUNT, OPT_MIN_MAX_EXPRESSION, OPT_MAX_HTML_SCORE, 
  OPT_DESC, OPT_FDESC, OPT_NOMAP, OPT_REMOVE_MAP,
  OPT_VERBOSITY, OPT_HELP, OPT_VERSION
};

/***********************************************************************
 Process command line options and return the command line string.
 ***********************************************************************/
static char *process_command_line(int argc, char* argv[], CISMAPPER_OPTIONS_T *options) {
  struct option cismapper_options[] = {
    {"o", required_argument, NULL, OPT_O},
    {"oc", required_argument, NULL, OPT_OC},
    {"tissues", required_argument, NULL, OPT_TISSUES},
    {"histone-root", required_argument, NULL, OPT_HISTONE_ROOT},
    {"histone-names", required_argument, NULL, OPT_HISTONE_NAMES},
    {"max-link-distances", required_argument, NULL, OPT_MAX_LINK_DISTANCES},
    {"expression-root", required_argument, NULL, OPT_EXPRESSION_ROOT},
    {"annotation-file-name", required_argument, NULL, OPT_ANNOTATION_FILE_NAME},
    {"transcript-types", required_argument, NULL, OPT_TRANSCRIPT_TYPES},
    {"min-feature-count", required_argument, NULL, OPT_MIN_FEATURE_COUNT},
    {"min-max-expression", required_argument, NULL, OPT_MIN_MAX_EXPRESSION},
    {"max-html-score", required_argument, NULL, OPT_MAX_HTML_SCORE},
    {"desc", required_argument, NULL, OPT_DESC},
    {"fdesc", required_argument, NULL, OPT_FDESC},
    {"nomap", no_argument, NULL, OPT_NOMAP},
    {"remove-map", no_argument, NULL, OPT_REMOVE_MAP},
    {"verbosity", required_argument, NULL, OPT_VERBOSITY},
    {"help", no_argument, NULL, OPT_HELP},
    {"version", no_argument, NULL, OPT_VERSION},
    {NULL, 0, NULL, 0} //boundary indicator
  };
  // Make sure options are set to defaults.
  memset(options, 0, sizeof(CISMAPPER_OPTIONS_T));
  options->output_dirname = out_dir;
  options->allow_clobber = true;
  options->locus_file = NULL;
  options->tissues = tissues;
  options->histone_root = hrd;
  options->histone_names = hnames;
  options->max_link_distances = mlds;
  options->rna_source = rna;
  options->expression_root = erd;
  options->annotation_file_name = afile;
  options->transcript_types = ttypes;
  options->min_feature_count = mfc;
  options->min_max_expression = mme;
  options->max_html_score = mhs;
  options->desc = NULL;
  options->fdesc = NULL;
  options->nomap = nomap;
  verbosity = NORMAL_VERBOSE;

  // process arguments
  int i, j;
  while (1) {
    int opt = getopt_long_only(argc, argv, "", cismapper_options, NULL);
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
      case OPT_TISSUES:
        options->tissues = optarg;
        break;
      case OPT_HISTONE_ROOT:
        options->histone_root = optarg;
        break;
      case OPT_HISTONE_NAMES:
        options->histone_names = optarg;
        break;
      case OPT_MAX_LINK_DISTANCES:
        options->max_link_distances = optarg;
        break;
      case OPT_RNA_SOURCE:
        options->rna_source = optarg;
        break;
      case OPT_EXPRESSION_ROOT:
        options->expression_root = optarg;
        break;
      case OPT_ANNOTATION_FILE_NAME:
        options->annotation_file_name = optarg;
        break;
      case OPT_TRANSCRIPT_TYPES:
        options->transcript_types = optarg;
        break;
      case OPT_MIN_FEATURE_COUNT:
	options->min_feature_count = atoi(optarg);
        break;
      case OPT_MIN_MAX_EXPRESSION:
	options->min_max_expression = atof(optarg);
        break;
      case OPT_MAX_HTML_SCORE:
	options->max_html_score = atof(optarg);
        break;
      case OPT_DESC:
        options->desc = optarg;
        break;
      case OPT_FDESC:
        options->fdesc = optarg;
        break;
      case OPT_NOMAP:
	options->nomap = true;
        break;
      case OPT_REMOVE_MAP:
	options->remove_map = true;
        break;
      case OPT_VERBOSITY:
        verbosity = atoi(optarg);
        break;
      case OPT_HELP:
        usage(true, NULL);
        break;
      case OPT_VERSION:
        fprintf(stdout, VERSION "\n");
        exit(EXIT_SUCCESS);
        break;
      case '?':
        usage(true, NULL);
        break;
      default: // just in case we forget to handle an option
        die("Unhandled option %d", opt);
    }
  }

  // Get the locus_file and rna_source.
  if (optind < argc) options->locus_file = argv[optind++];

  // locus_file
  if (! options->locus_file) {
    usage(false, "You must specify a BED file with chromosomal loci on the command line with <locus_file>."); 
  }

  // --tissues
  if (! strcmp(options->tissues, "")) {
    usage(false, "You must specify a (comma-separated) list of tissues with --tissues <tissues>\n"
      "(e.g., '%s').", tissues);
  }
  STRING_LIST_T *tissue_names = new_string_list_char_split(',', options->tissues);
  int num_tissues = get_num_strings(tissue_names);
  options->tissue_names = tissue_names;

  // --histone-root
  remove_trailing_slash(options->histone_root);
  if (!file_directory(options->histone_root)) {
    usage(false, "Histone root directory '%s' does not exist or is not a directory.\n"
      "You must specify a valid histone root directory with --histone-root <hrd>.", options->histone_root);
  }

  // --histone-names
  if (strcmp(options->histone_names, "") == 0) {
    usage(false, "You must specify a valid list of histone names with --histone-names <hnames>\n"
      "(e.g., '%s').", hnames);
  }
  STRING_LIST_T *histones = new_string_list_char_split(',', options->histone_names);
  int num_histones = get_num_strings(histones);
  options->histones = histones;

  // rna_source
  if (! options->rna_source || !test_word_in_list("rna_source", options->rna_source, rtype_list)) {
    usage(false, "You must specify a valid RNA source type on the command line.\n"
      "Valid RNA source types are: %s", rtype_list); 
  }

  // --expression-root
  remove_trailing_slash(options->expression_root);
  if (!file_directory(options->expression_root)) {
    usage(false, "Expression root directory '%s' does not exist or is not a directory.\n"
      "You must specify a valid expression root directory with --expression-root <erd>.", options->expression_root);
  }

  // --expression-file-type
  //if (strcmp(options->expression_file_type, "") == 0) {
  //  usage(false, "You must specify an expression file type with --expression-file-type <eft>\n"
  //    "(e.g., '%s').", eft);
  //}

  // --max-link-distance
  STRING_LIST_T *distances = new_string_list_char_split(',', options->max_link_distances);
  int num_distances = get_num_strings(distances);
  for (i=0; i<num_distances; i++) {
    int distance = atoi(get_nth_string(i, distances));
    if (distance <= 1) usage(false, "Illegal value for value-%d in --max-link-distances <mlds>: %s\n"
        "Must be > 0.", i+1, get_nth_string(i, distances));
  } 
  free_string_list(distances);
  if (num_distances != num_histones) {
    usage(false, "There must be the same number of (comma-separated) values in -max-link-distances as -histone-names:\n"
     "  '%s' (%d) vs '%s' (%d)\n.", options->max_link_distances, num_distances,
     options->histone_names, num_histones);
  }

  // --annotation-file-name
  if (! file_exists(options->annotation_file_name)) {
    usage(false, "Annotation file '%s' not found.\n"
      "You must specify a valid annotation file with --annotation-file-name <afile>.", 
      options->annotation_file_name);
  }

  // --annotation-type
  //if (!test_word_in_list("annotation_type", options->annotation_type, atype_list)) {
  //  usage(false, "Invalid annotation type: '%s'.\n"
  //    "Valid types are: %s\n", options->annotation_type, atype_list);
  //}

  // min-feature-count
  if (options->min_feature_count <= 2) {
    usage(false, "Illegal value for --min-feature-count <mfc>: %d.  Must be > 2.", 
      options->min_feature_count);
  }

  // min-max-expression
  if (options->min_max_expression < 1) {
    usage(false, "Illegal value for --min-max-expression <mme>: %f.  Must be >= 1.", 
      options->min_max_expression);
  }

  // max-html-score
  if (options->max_html_score <= 0 || options->max_html_score > 1) {
    usage(false, "Illegal value for --max-html-score <mhs>: %f.  Must be >0 and <=1.",
      options->max_html_score);
  }

  //fprintf(stderr, "d: %d\n", distance);
  //write_string_list("\n", distances, stderr);
  // check that there are enough histone and expression files for the given tissues
  int histone_root_len = strlen(options->histone_root);
  STR_T *dir = str_create(1000);
  STR_T *regex = str_create(100);
  char *eq = "====================";
  for (i=0; i<num_histones; i++) {
    char *histone = get_nth_string(i, histones);
    int n_both = 0;
    int n_expression = 0;
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Checking for histone (%s) and expression data for the given tissues...\n\n", histone);
      fprintf(stderr, "%-20s %10s %10s %10s %10s\n", "TISSUE", "HISTONE", "EXPRESSION", "BOTH", "N_BOTH");
      fprintf(stderr, "%-20.20s %10.10s %10.10s %10.10s %10.10s\n", eq, eq, eq, eq, eq);
    }
    for (j=0; j<num_tissues; j++) {
      char *tissue = get_nth_string(j, tissue_names);
      // get listing of histone directory for current tissue
      // and test if a broadPeak file is in the listing
      str_setf(dir, "%s/%s", options->histone_root, tissue);
      STRING_LIST_T *histone_listing = list_directory(str_internal(dir));
      str_setf(regex, "^.*%s.*broadPeak.*$", histone);
      bool found_histone = have_regex(str_internal(regex), histone_listing);
      free_string_list(histone_listing);

      // get listing of expression directory for current tissue
      // and test if it contains a file with the correct name: <expression_root>/<tissue>/<rna_source>.<eft>
      str_setf(dir, "%s/%s", options->expression_root, tissue);
      STRING_LIST_T *expression_listing = list_directory(str_internal(dir));
      str_setf(regex, "^.*%s.*[.]gtf$", options->rna_source); //, options->expression_file_type);
      bool found_expression = have_regex(str_internal(regex), expression_listing);
      free_string_list(expression_listing);

      bool found_both = (found_histone && found_expression);
      if (found_both) n_both++;
      if (found_expression) n_expression++;
      if (verbosity >= NORMAL_VERBOSE) {
        fprintf(stderr, "%-20s %10s %10s %10s %10d\n", 
          tissue, found_histone ? "yes" : "no", 
          found_expression ? "yes" : "no", found_both ? "yes" : "no", 
          n_both);
      }
    } // tissue
    if (verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
    // check that there are enough tissues with both expression and histone data
    if (n_both < options->min_feature_count) {
      if (num_histones == 0) {
        fprintf(stderr,  
  	  "No histone files found.\n"
	  "Based on your command line, histone files must be in the path\n\t'%s/<t>/*%s*broadPeak*'\n."
	  "where <t> is one of the tissues in the list\n\t'%s'.\n",
	  options->histone_root, histone, options->tissues
        );
      } else if (n_expression == 0) {
        fprintf(stderr,  
  	  "No expression files found.\n"
	  "Based on your command line, expression files must be in the path\n\t'%s/<t>/*%s*.gtf',\n"
	  "where <t> is one of the tissues in the list\n\t'%s'.\n",
	  options->expression_root, options->rna_source, //options->expression_file_type,
	  options->tissues
        );
      } else {
	fprintf(stderr,  
	  "The number of tissues with both histone and expression data is too small (%d < %d).\n"
	  "Check that your files are in the correct locations or lower --min-feature-count.\n",
	  n_both, options->min_feature_count);
      }
      fprintf(stderr, "\n"); 
      usage(false, NULL);
    }
  } // histone
  (void) str_destroy(dir, false);
  (void) str_destroy(regex, false);

  // return the command line in a string
  return(get_command_line(argc, argv));

} // process_command_line

/*************************************************************************
 * Setup the JSON writer and output a lot of pre-calculation data
 *************************************************************************/
static void start_json(CISMAPPER_OPTIONS_T* options, int argc, char** argv, 
  HTMLWR_T** html_out, JSONWR_T** json_out) {
  int i;
  HTMLWR_T *html;
  JSONWR_T *json;
  // setup html monolith writer
  json = NULL;
  if ((html = htmlwr_create(get_meme_data_dir(), TEMPLATE_FILENAME, false))) {
    htmlwr_set_dest_name(html, options->output_dirname, HTML_FILENAME);
    htmlwr_replace(html, "cismapper_data.js", "data");
    json = htmlwr_output(html);
    if (json == NULL) die("Template does not contain data section.\n");
  } else {
    DEBUG_MSG(QUIET_VERBOSE, "Failed to open html template file\n");
    *html_out = NULL;
    *json_out = NULL;
    return;
  }
  // now output some json
  // output some top level variables
  jsonwr_str_prop(json, "version", VERSION);
  jsonwr_str_prop(json, "revision", REVISION);
  jsonwr_str_prop(json, "release", ARCHIVE_DATE);
  jsonwr_str_prop(json, "program", "CisMapper");
  // output cmd, have
  jsonwr_args_prop(json, "cmd", argc, argv);
  jsonwr_property(json, "options");
  jsonwr_start_object_value(json);
  jsonwr_end_object_value(json);
  // output description
  jsonwr_desc_prop(json, "job_description", options->fdesc, options->desc);
  // return the html and json writers
  *html_out = html;
  *json_out = json;
} // start_json

/*************************************************************************
 * Finish up JSON output and HTML output
 *************************************************************************/
static void end_json(HTMLWR_T* html, JSONWR_T* json) {
  // finish writing motifs
  if (json) jsonwr_end_array_value(json);
  // finish writing html file
  if (html) {
    if (htmlwr_output(html) != NULL) {
      die("Found another JSON replacement!\n");
    }
    htmlwr_destroy(html);
  }
} // end_json


/*************************************************************************
 * Test for exact presence of a word in list of words separated by whitespace.
 *************************************************************************/
bool test_word_in_list(
  char *name,			// name to print if error
  char *word,			// exact word to match
  char *word_list		// words separated by white space
) {
  regex_t preg;
  regmatch_t pmatch[1];
  STR_T *regex = str_create(100);

  str_setf(regex, "%s%s%s", START_WORD, word, END_WORD);
  regcomp_or_die(name, &preg, str_internal(regex), REG_EXTENDED);
  bool found = regexec_or_die(name, &preg, word_list, 1, pmatch, 0);
  (void) str_destroy(regex, false); 
  regfree(&preg);

  return found;
} // test_word_in_list

/*************************************************************************
 * Get listing of files in directory.
 *************************************************************************/
STRING_LIST_T *list_directory(
  char *dir 			// path to directory
) {
  STRING_LIST_T *listing = new_string_list();
  struct dirent *de;

  DIR *dr = opendir(dir);
  if (dr == NULL) die("Could not open directory %s.\n", dir);
  while ((de = readdir(dr)) != NULL) add_string(de->d_name, listing);
  closedir(dr);

  return(listing);
} // list directory

/*************************************************************************
 * Entry point for cismapper
 *************************************************************************/
int main(int argc, char *argv[]) {

  CISMAPPER_OPTIONS_T options;
  HTMLWR_T *html;
  JSONWR_T *json;
  
  // command line processing
  char *commandline = process_command_line(argc, argv, &options);

  // Create output directory
  if (create_output_directory(options.output_dirname, options.allow_clobber,
    (verbosity >= NORMAL_VERBOSE))) {
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }

  // Read the locus file.
  FILE *locus_file;
  if ((locus_file = fopen(options.locus_file, "r")) == NULL) {
    die("Unable to open locus file \"%s\" for reading.\n", options.locus_file);
  }
  BED_ENTRY_T **bed_entries = NULL;		// array of bed entry pointers
  int n_entries = read_bed_file(locus_file, BED3, &bed_entries);

  //int n_entries = read_bed_file(locus_file, BROADPEAK, NULL);
  //int n_entries = read_bed_file(locus_file, NARROWPEAK, NULL);

  // Read the annotation file.
  FILE *annotation_file;
  if ((annotation_file = fopen(options.annotation_file_name, "r")) == NULL) {
    die("Unable to open annotation file \"%s\" for reading.\n", options.annotation_file_name);
  }
  GTF_ENTRY_T **gtf_entries = NULL;		// array of gtf entry pointers
  n_entries = read_gtf_file(annotation_file, GENCODE, &gtf_entries);

#define HTSIZE 100000
  // Create an array to hold the expression table (transcript X tissue),
  // and create a hash table to indexed it by transcript_id.
  EXPRESSION_ARRAY_T *expression_table = mm_malloc(sizeof(EXPRESSION_ARRAY_T) * n_entries);
  int num_tissues = get_num_strings(options.tissue_names);
  double *expression_data =  mm_malloc(sizeof(double) * n_entries * num_tissues);
  HASH_TABLE expression_ht = hash_create(HTSIZE, free);
  for (int i=0, offset=0; i<n_entries; i++, offset+=num_tissues) {
    expression_table[i].expr = expression_data + offset;
    char *key = gtf_entries[i]->transcript_id;
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, expression_ht);
    if (hte) {
      die("Annotation file entry 1 contains the non-unique transcript_id \"%\".\n", key);
    } else {
      EXPRESSION_ARRAY_T *value = expression_table+i;
      hash_insert_str_value(key, value, expression_ht);
//FIXME
fprintf(stderr, "inserting %s\n", key);
    }
  }
exit(0);

  //n_entries = read_gtf_file(annotation_file, CAGE, &gtf_entries);
  //n_entries = read_gtf_file(annotation_file, LONGPAP, &gtf_entries);
//FIXME
if (1) {
  for (int i=0; i<n_entries; i++) {
    fprintf(stderr, "i %d: chrom %s start %ld end %ld gene_id %s gene_name %s transcript_id %s transcript_type %s expr %g\n", 
      i,
      gtf_entries[i]->seqname,
      gtf_entries[i]->start,
      gtf_entries[i]->end,
      gtf_entries[i]->gene_id,
      gtf_entries[i]->gene_name,
      gtf_entries[i]->transcript_id,
      gtf_entries[i]->transcript_type,
      gtf_entries[i]->expr
    );
  }
}

  //text_out = start_cismapper_text(&options);
  //start_json(&options, argc, argv, &html, &json);

  // finish writing files
  //end_json(html, json);

  // Clean up.

  // Free stuff
  myfree(commandline);
  free_string_list(options.tissue_names);
  free_string_list(options.histones);
  myfree(expression_data);
  myfree(expression_table);

  DEBUG_MSG(NORMAL_VERBOSE, "Program ends correctly\n");
  return EXIT_SUCCESS;
} // main
