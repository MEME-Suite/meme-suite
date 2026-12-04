/********************************************************************
 * FILE: fimo.c
 * AUTHOR: William Stafford Noble, Charles E. Grant, Timothy Bailey
 * CREATE DATE: 12/17/2004
 * PROJECT: MEME suite
 * COPYRIGHT: 2004-2007, UW
 ********************************************************************/

#ifdef MAIN
#define DEFINE_GLOBALS
#endif

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "alphabet.h"
#include "cisml.h"
#include "config.h"
#include "dir.h"
#include "fasta-io.h"
#include "fimo.h"
#include "fimo-output.h"
#include "heap.h"
#include "io.h"
#include "matrix.h"
#include "motif-in.h"
#include "pssm.h"
#include "prior-reader-from-psp.h"
#include "prior-reader-from-wig.h"
#include "reservoir.h"
#include "seq-reader-from-fasta.h"
#include "simple-getopt.h"
#include "string-list.h"
#include "utils.h"
#include "wiggle-reader.h"

char* program_name = "fimo";

const char *threshold_type_to_string(THRESHOLD_TYPE type) {
  switch(type) {
    case PV_THRESH:
      return "p-value";
      break;
    case QV_THRESH:
      return "q-value";
      break;
    default:
      return "invalid";
      break;
  }
}

static DATA_BLOCK_READER_T *get_psp_reader(
  const char * prior_filename,
  double default_prior,
  bool parse_genomic_coord
) {
  DATA_BLOCK_READER_T *psp_reader = NULL;

  // If suffix for file is '.wig' assume it's a wiggle file
  size_t len = strlen(prior_filename);
  if (strcmp(prior_filename + len - 4, ".wig") == 0) {
    psp_reader = new_prior_reader_from_wig(
      prior_filename, 
      default_prior
    );
  }
  else {
    psp_reader = new_prior_reader_from_psp(
        parse_genomic_coord,
        prior_filename,
        default_prior
      );
  }
  
  return psp_reader;
}

/***********************************************************************
  Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(FIMO_OPTIONS_T options) {
  myfree(options.command_line);
  myfree(options.html_path);
  myfree(options.text_path);
  myfree(options.gff_path);
  myfree(options.best_site_path);
  myfree(options.xml_path);
  myfree(options.cisml_path);
  free_string_list(options.selected_motifs);
  alph_release(options.alphabet);
}

/***********************************************************************
  Process command line options
 ***********************************************************************/
static FIMO_OPTIONS_T process_fimo_command_line(
  int argc,
  char* argv[]
) {

  FIMO_OPTIONS_T options;

  // Define command line options.
  cmdoption const fimo_options[] = {
    {"alpha", REQUIRED_VALUE},
    {"bfile", REQUIRED_VALUE},
    {"bgfile", REQUIRED_VALUE},
    {"max-stored-scores", REQUIRED_VALUE},
    {"max-strand", NO_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"norc", NO_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"no-qvalue", NO_VALUE},
    {"no-pgc", NO_VALUE},
    {"parse-genomic-coord", NO_VALUE}, // backward compatibility
    {"psp", REQUIRED_VALUE},
    {"prior-dist", REQUIRED_VALUE},
    {"qv-thresh", NO_VALUE},
    {"text", NO_VALUE},
    {"best-site", NO_VALUE},
    {"skip-matched-sequence", NO_VALUE},
    {"thresh", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
    {"pval-lookup", REQUIRED_VALUE} // This option is hidden from users.
  };
  const int num_options = sizeof(fimo_options) / sizeof(cmdoption);

  // Define the usage message.
  options.usage =
    "Usage: fimo [options] <motif file> <sequence file>\n"
    "\n"
    "   Options:\n"
    "     --o <output dir> (default: fimo_out)\n"
    "     --oc <output dir> (default: fimo_out)\n"
    "     --text\n"
    "     --skip-matched-sequence\n"
    "     --best-site\n"
    "     --motif <id> (default: all)\n"
    "     --motif-pseudo <float> (default: 0.1)\n"
    "     --no-pgc\n"
    "     --bfile <background file> (DNA and protein use NRDB by default)\n"
    "     --psp <PSP filename> (default: none)\n"
    "     --alpha <double> (default 1.0)\n"
    "     --prior-dist <PSP distribution filename> (default: none)\n"
    "     --thresh <float> (default: 1e-4)\n"
    "     --qv-thresh\n"
    "     --no-qvalue\n"
    "     --norc\n"
    "     --max-strand\n"
    "     --max-stored-scores <int> (default: 100000)\n"
    "     --version (print the version and exit)\n"
    "     --verbosity [1|2|3|4|5] (default: 2)\n"
    "\n"
    "   When scanning with a single motif use \'-\' for <sequence file> to\n"
    "     read the database from standard input.\n"
    "   Use \'--bfile --motif--\' to read the background from the motif file.\n"
    "   Use \'--bfile --uniform--\' to use a uniform background.\n"
    "   Use \'--bfile --nrdb--\' to use a NRDB background.\n"
    "\n";

  int option_index = 0;

  /* Make sure various options are set to NULL or defaults. */
  options.allow_clobber = true;
  options.compute_qvalues = true;
  options.max_strand = false;
  options.parse_genomic_coord = true;
  options.threshold_type = PV_THRESH;
  options.text_only = false;
  options.best_site_only = false;
  options.scan_both_strands = true;
  options.skip_matched_sequence = false;

  options.bg_filename = NULL;
  options.command_line = NULL;
  options.meme_filename = NULL;
  options.output_dirname = "fimo_out";
  options.psp_filename = NULL;
  options.prior_distribution_filename = NULL;
  options.seq_filename = NULL;

  options.max_stored_scores = 100000;

  options.alpha = 1.0;
  options.pseudocount = 0.1;
  options.pseudocount = 0.1;
  options.output_threshold = 1e-4;

  options.selected_motifs = new_string_list();
  options.pval_lookup_filename = NULL;
  verbosity = 2;

  simple_setopt(argc, argv, num_options, fimo_options);

  // Parse the command line.
  while (true) {
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char* message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    }
    else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options: %s\n", message);
    }
    if (strcmp(option_name, "bfile") == 0 || strcmp(option_name, "bgfile") == 0){
      options.bg_filename = option_value;
    }
    else if (strcmp(option_name, "psp") == 0){
      options.psp_filename = option_value;
    }
    else if (strcmp(option_name, "prior-dist") == 0){
      options.prior_distribution_filename = option_value;
    }
    else if (strcmp(option_name, "alpha") == 0) {
      options.alpha = atof(option_value);
    }
    else if (strcmp(option_name, "max-stored-scores") == 0) {
      // Use atof and cast to be able to read things like 1e8.
      options.max_stored_scores = (int)atof(option_value);
    }
    else if (strcmp(option_name, "max-strand") == 0) {
      // Turn on the max-strand option
      options.max_strand = true;
    }
    else if (strcmp(option_name, "motif") == 0){
      if (options.selected_motifs == NULL) {
        options.selected_motifs = new_string_list();
      }
      add_string(option_value, options.selected_motifs);
    }
    else if (strcmp(option_name, "motif-pseudo") == 0){
      options.pseudocount = atof(option_value);
    }
    else if (strcmp(option_name, "norc") == 0){
      options.scan_both_strands = false;
    }
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      options.output_dirname = option_value;
      options.allow_clobber = false;
    }
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      options.output_dirname = option_value;
      options.allow_clobber = true;
    }
    else if (strcmp(option_name, "parse-genomic-coord") == 0){
      options.parse_genomic_coord = true;
    }
    else if (strcmp(option_name, "no-pgc") == 0){
      options.parse_genomic_coord = false;
    }
    else if (strcmp(option_name, "thresh") == 0){
      options.output_threshold = atof(option_value);
    }
    else if (strcmp(option_name, "qv-thresh") == 0){
      options.threshold_type = QV_THRESH;
    }
    else if (strcmp(option_name, "no-qvalue") == 0){
      options.compute_qvalues = false;
    }
    else if (strcmp(option_name, "skip-matched-sequence") == 0){
      options.skip_matched_sequence = true;
      options.text_only = true;
    }
    else if (strcmp(option_name, "text") == 0){
      options.text_only = true;
    }
    else if (strcmp(option_name, "best-site") == 0){
      options.best_site_only = true;
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
    else if (strcmp(option_name, "version") == 0) {
      fprintf(stdout, VERSION "\n");
      exit(EXIT_SUCCESS);
    }
    else if (strcmp(option_name, "pval-lookup") == 0) {
      options.pval_lookup_filename = option_value;
    }
  }

  // Check that positiion specific priors options are consistent
  if (options.psp_filename != NULL 
      && options.prior_distribution_filename == NULL) {
    die(
      "Setting the --psp option requires that the"
      " --prior-dist option be set as well.\n"
    );
  }
  if (options.psp_filename == NULL 
      && options.prior_distribution_filename != NULL) {
    die(
      "Setting the --prior-dist option requires that the"
      " --psp option be set as well.\n");
  }

  // Check that qvalue options are consistent
  if (options.compute_qvalues == false && options.threshold_type == QV_THRESH) {
    die("The --no-qvalue option cannot be used with the --qv-thresh option");
  }

  // --text and --best-site are incompatible. 
  if (options.text_only == true && options.best_site_only) {
      die("The --text option cannot be used with the --best-site option");
  }

  // Turn off q-values if text only.
  if (options.text_only == true) {
    if (options.threshold_type == QV_THRESH) {
      die("The --text option cannot be used with the --qv-thresh option");
    }
    if (options.compute_qvalues) {
      fprintf(stderr, "Warning: text mode turns off computation of q-values\n");
    }
    options.compute_qvalues = false;
  }

  // Must have sequence and motif file names
  if (argc != option_index + 2) {
    fprintf(stderr, "%s", options.usage);
    exit(EXIT_FAILURE);
  }
  // Record the command line
  options.command_line = get_command_line(argc, argv);

  // Record the input file names
  options.meme_filename = argv[option_index];
  option_index++;
  options.seq_filename = argv[option_index];
  option_index++;

  // Set up path values for needed stylesheets and output files.
  options.HTML_FILENAME = "fimo.html";
  options.TSV_FILENAME = "fimo.tsv";
  options.GFF_FILENAME = "fimo.gff";
  options.BEST_SITE_FILENAME = "best_site.narrowPeak";
  options.XML_FILENAME = "fimo.xml";
  options.CISML_FILENAME = "cisml.xml";
  options.html_path = make_path_to_file(options.output_dirname, options.HTML_FILENAME);
  options.text_path = make_path_to_file(options.output_dirname, options.TSV_FILENAME);
  options.gff_path = make_path_to_file(options.output_dirname, options.GFF_FILENAME);
  options.best_site_path = make_path_to_file(options.output_dirname, options.BEST_SITE_FILENAME);
  options.xml_path = make_path_to_file(options.output_dirname, options.XML_FILENAME);
  options.cisml_path = make_path_to_file(options.output_dirname, options.CISML_FILENAME);

  return options;
} // process_fimo_command_line

/**********************************************
* Read the motifs from the motif file.
**********************************************/
static void fimo_read_motifs(
  FIMO_OPTIONS_T *options, 
  ARRAYLST_T **motifs, 
  ARRAY_T **bg_freqs) {

  MREAD_T *mread;

  mread = mread_create(options->meme_filename, OPEN_MFILE, options->scan_both_strands);
  mread_set_bg_source(mread, options->bg_filename, NULL);
  mread_set_pseudocount(mread, options->pseudocount);

  *motifs = mread_load(mread, NULL);
  options->alphabet = alph_hold(mread_get_alphabet(mread));

  // Check that the reading of the motif file was successful.
  if (options->alphabet == NULL) {
    die("An error occurred reading the motif file.\n");
  }

  *bg_freqs = mread_get_background(mread);
  options->bg_filename = mread_get_other_bg_src(mread);
  mread_destroy(mread);

  // Check that we got back some motifs
  int num_motif_names = arraylst_size(*motifs);
  if (num_motif_names == 0) {
    die("No motifs could be read.\n");
  }

  // If motifs use protein alphabet we will not scan both strands
  if (!alph_has_complement(options->alphabet)) {
    options->scan_both_strands = false;
  }

  if (options->scan_both_strands == true) {
    add_reverse_complements(*motifs); // Make reverse complement motifs.
  }

}

/*************************************************************************
 * Write a motif match to the appropriate output files.
 *************************************************************************/
bool fimo_record_score(
  const FIMO_OPTIONS_T options,
  PATTERN_T *pattern,
  SCANNED_SEQUENCE_T *scanned_seq,
  RESERVOIR_SAMPLER_T *reservoir,
  MATCHED_ELEMENT_T *match
) {

  double pvalue = get_matched_element_pvalue(match);
  if (!options.text_only) {
    // Keep count of how may positions we've scanned.
    add_scanned_sequence_scanned_position(scanned_seq);
    reservoir_sample(reservoir, pvalue);
  }

  bool score_recorded = false;
  if (pvalue <= options.output_threshold) {
    if (options.text_only) {
      print_site_as_tsv(stdout, false, match, scanned_seq);
    } else {
      score_recorded = add_pattern_matched_element(pattern, match);
    }
  }

  return score_recorded;
}

/*************************************************************************
 * Build and store the matched element of a site with p-value <= output
 * threshold.
 *************************************************************************/
static void fimo_record_hit(
  const FIMO_OPTIONS_T options,
  PATTERN_T *pattern,
  SCANNED_SEQUENCE_T *scanned_seq,
  int start,
  int stop,
  char strand,
  char *raw_seq,
  int width,
  double score,
  double pvalue
) {
  MATCHED_ELEMENT_T *match = allocate_matched_element(start, stop, scanned_seq);
  if (!options.skip_matched_sequence) {
    if (strand == '+') {
      set_matched_element_sequence(match, raw_seq);
    }
    else {
      char *rc_seq = strndup(raw_seq, width);
      if (!rc_seq) {
        die("Unable to allocate memory for RC sequence string.\n");
      }
      invcomp_seq(options.alphabet, rc_seq, width, false);
      set_matched_element_sequence(match, rc_seq);
      myfree(rc_seq);
    }
  }
  set_matched_element_strand(match, strand);
  set_matched_element_score(match, score);
  set_matched_element_pvalue(match, pvalue);
  if (!add_pattern_matched_element(pattern, match)) {
    free_matched_element(match);
  }
}

/*************************************************************************
 * Count one scored site and sample its p-value; build and store a matched
 * element only for a site that can be kept (p-value <= output threshold).
 *************************************************************************/
static void fimo_record_site(
  const FIMO_OPTIONS_T options,
  PATTERN_T *pattern,
  SCANNED_SEQUENCE_T *scanned_seq,
  RESERVOIR_SAMPLER_T *reservoir,
  int start,
  int stop,
  char strand,
  char *raw_seq,
  int width,
  double score,
  double pvalue
) {
  add_scanned_sequence_scanned_position(scanned_seq);
  reservoir_sample(reservoir, pvalue);
  if (!(pvalue <= options.output_threshold)) {
    return;
  }
  fimo_record_hit(options, pattern, scanned_seq, start, stop, strand,
    raw_seq, width, score, pvalue);
}

/*************************************************************************
 * Rounded raw score and p-value for each integer scaled score of one PSSM,
 * filled on first use by the same code as the direct path.
 *************************************************************************/
typedef struct {
  int n;
  char *filled;
  double *score;
  double *pvalue;
} SITE_CACHE_T;

static SITE_CACHE_T *new_site_cache(PSSM_T *pssm) {
  SITE_CACHE_T *cache = NULL;
  if (pssm != NULL) {
    int n = get_array_length(pssm->pv);
    cache = (SITE_CACHE_T *) mm_malloc(sizeof(SITE_CACHE_T));
    cache->n = n;
    cache->filled = (char *) mm_calloc(n, sizeof(char));
    cache->score = (double *) mm_malloc(n * sizeof(double));
    cache->pvalue = (double *) mm_malloc(n * sizeof(double));
  }
  return cache;
}

static void free_site_cache(SITE_CACHE_T *cache) {
  if (cache != NULL) {
    myfree(cache->filled);
    myfree(cache->score);
    myfree(cache->pvalue);
    myfree(cache);
  }
}

/*************************************************************************
 * Turn the scaled log-odds sum of a scorable window into its raw score and
 * p-value.
 *************************************************************************/
static inline void fimo_finish_site(
  const FIMO_OPTIONS_T options,
  double scaled_log_odds,
  double prior,
  PSSM_T *pssm,
  SITE_CACHE_T *cache,
  double *pvalue, // OUT
  double *score // OUT
) {
  ARRAY_T* pv_lookup = pssm->pv;

  int w = pssm->w;

  if (!isnan(prior)) {
    *score = get_unscaled_pssm_score(scaled_log_odds, pssm);
  // Use the prior to adjust the motif site score.
  // Using the log-odds prior increases the width
  // of the scaled score table by 1.
    ++w;
    double prior_log_odds = (options.alpha) * prior;
    prior_log_odds = my_log2(prior_log_odds / (1.0 - prior_log_odds));
    *score += prior_log_odds;
    scaled_log_odds = raw_to_scaled(*score, w, pssm->scale, pssm->offset);
  }

  // Handle scores that are out of range
  // This should never happen and indicates a bug has been
  // introduced in the code if it does.
  int max_log_odds = get_array_length(pv_lookup) - 1;
  if (scaled_log_odds < 0.0 ) {
    fprintf(stderr, "Scaled log-odds score out of range: %d\n", (int) scaled_log_odds);
    fprintf(stderr, "Assigning 0 to scaled log-odds score.\n");
    scaled_log_odds = 0.0;
  }
  else if ((int) scaled_log_odds > max_log_odds) {
    fprintf(stderr, "Scaled log-odds score out of range: %d\n", (int) scaled_log_odds);
    fprintf(stderr, "Assigning %d to scaled log-odds score.\n", max_log_odds);
    scaled_log_odds = (float) max_log_odds;
  }
  // Round scores and pvalues to 10 significant digits so they will be consistent across platforms
  // (especially cross-compiled Docker).
  // Without a prior the scaled score is an integer, so both results depend only on it.
  int index = (int) scaled_log_odds;
  bool use_cache = isnan(prior) && cache != NULL && (double) index == scaled_log_odds;
  if (use_cache && cache->filled[index]) {
    *score = cache->score[index];
    *pvalue = cache->pvalue[index];
  } else {
    *score = scaled_to_raw(scaled_log_odds, w, pssm->scale, pssm->offset);
    RND(*score, 10, *score);
    *pvalue = get_array_item(index, pv_lookup);
    RND(*pvalue, 10, *pvalue);
    if (use_cache) {
      cache->score[index] = *score;
      cache->pvalue[index] = *pvalue;
      cache->filled[index] = 1;
    }
  }
}

/*************************************************************************
 * Calculate the log odds score for a single motif-sized window.
 *************************************************************************/
static inline bool fimo_score_site(
  const FIMO_OPTIONS_T options,
  char *seq,
  double prior,
  PSSM_T *pssm,
  SITE_CACHE_T *cache,
  double *pvalue, // OUT
  double *score // OUT
) {

  MATRIX_T* pssm_matrix = pssm->matrix;
  bool scorable_site = true;
  double scaled_log_odds = 0.0;

  // For each position in the site
  int motif_position;
  for (motif_position = 0; motif_position < pssm->w; motif_position++) {
    char c = seq[motif_position];
    int aindex = alph_indexc(options.alphabet, c);

    // Check for gaps and ambiguity codes at this site
    if (aindex == -1) {
      scorable_site = false;
      break;
    }
    scaled_log_odds += get_matrix_cell(motif_position, aindex, pssm_matrix);
  } // position

  if (scorable_site == true) {
    fimo_finish_site(options, scaled_log_odds, prior, pssm, cache, pvalue, score);
  }

  return scorable_site;
} // fimo_score_site


/*************************************************************************
 * Whole-sequence scoring: the windows of a stretch of sequence are scored
 * one motif column at a time, adding column j's cell for every window start
 * in one pass. Each window's sum is formed in column order from 0.0, as in
 * fimo_score_site, so the sums are bit-identical.
 *************************************************************************/
#define FIMO_CHUNK_POSITIONS 4096

typedef struct {
  int w;
  int nsym;          // core alphabet size; code nsym marks an unscorable character
  int *cells;        // w rows of nsym + 1 cells (integer-valued after scaling), the last cell of each row unused
  int groups;        // nsym == 4: w / 4 groups of four columns, else 0
  int *quad;         // groups tables of 256 sums, indexed by a 4-mer code (3 levels of base-4 digits, first column highest)
} COLUMN_TABLE_T;

static COLUMN_TABLE_T *new_column_table(PSSM_T *pssm, int nsym) {
  COLUMN_TABLE_T *t = (COLUMN_TABLE_T *) mm_malloc(sizeof(COLUMN_TABLE_T));
  int j, a;
  t->w = pssm->w;
  t->nsym = nsym;
  t->cells = (int *) mm_calloc((size_t) t->w * (nsym + 1), sizeof(int));
  for (j = 0; j < t->w; j++) {
    for (a = 0; a < nsym; a++) {
      t->cells[(size_t) j * (nsym + 1) + a] = (int) get_matrix_cell(j, a, pssm->matrix);
    }
  }
  t->groups = 0;
  t->quad = NULL;
  if (nsym == 4) {
    int g, code;
    t->groups = t->w / 4;
    t->quad = (int *) mm_malloc(((size_t) t->groups * 256 + 1) * sizeof(int));
    for (g = 0; g < t->groups; g++) {
      const int *r0 = t->cells + (size_t) (4 * g) * 5;
      for (code = 0; code < 256; code++) {
        t->quad[(size_t) g * 256 + code] =
          r0[code >> 6] + r0[5 + ((code >> 4) & 3)] + r0[10 + ((code >> 2) & 3)] + r0[15 + (code & 3)];
      }
    }
  }
  return t;
}

static void free_column_table(COLUMN_TABLE_T *t) {
  if (t != NULL) {
    myfree(t->cells);
    if (t->quad != NULL) myfree(t->quad);
    myfree(t);
  }
}

// sums[i] = sum over columns j (in order) of the cell for codes[i + j].
static void fimo_column_sums(
  const COLUMN_TABLE_T *t,
  const unsigned char *codes,
  const unsigned char *code4,   // 4-mer codes of codes, used when t->groups > 0
  int n,
  int *sums
) {
  int i, j;
  int stride = t->nsym + 1;
  int j0 = 0;
  for (i = 0; i < n; i++) {
    sums[i] = 0;
  }
  if (t->groups > 0) {
    int g;
    for (g = 0; g < t->groups; g++) {
      const int *tab = t->quad + (size_t) g * 256;
      const unsigned char *c4 = code4 + 4 * g;
      for (i = 0; i < n; i++) {
        sums[i] += tab[c4[i]];
      }
    }
    j0 = 4 * t->groups;
  }
  for (j = j0; j < t->w; j++) {
    const int *row = t->cells + (size_t) j * stride;
    const unsigned char *c = codes + j;
    for (i = 0; i < n; i++) {
      sums[i] += row[c[i]];
    }
  }
}

/*************************************************************************
 * Calculate and record the log-odds score and p-value for each 
 * possible motif site in the sequence.
 *
 * Returns the length of the sequence.
 *************************************************************************/
static long fimo_score_sequence(
  const FIMO_OPTIONS_T options,
  RESERVOIR_SAMPLER_T *reservoir,
  DATA_BLOCK_READER_T *fasta_reader,
  const FASTA_RECORD_T *record,   // when not NULL, the record to score instead of reading
  DATA_BLOCK_READER_T *psp_reader,
  MOTIF_T* motif,
  MOTIF_T* rev_motif,
  ARRAY_T* bg_freqs,
  PSSM_T*  pssm,
  PSSM_T*  rev_pssm,
  SITE_CACHE_T *pos_cache,
  SITE_CACHE_T *rev_cache,
  PATTERN_T* pattern,
  const COLUMN_TABLE_T *fwd_table,   // per-motif tables, used when scoring by column
  const COLUMN_TABLE_T *rev_table
)
{
  assert(motif != NULL);
  assert(bg_freqs != NULL);
  assert(pssm != NULL);

  long num_positions = 0L;

  char strand = (!alph_has_complement(options.alphabet) ? '.' : '+');
  char *fasta_seq_name = NULL;
  bool fasta_result = true;
  if (record != NULL) {
    fasta_seq_name = strdup(record->name);
    if (fasta_seq_name == NULL) {
      die("Unable to allocate memory for the sequence name.\n");
    }
  }
  else {
    fasta_result = fasta_reader->get_seq_name(fasta_reader, &fasta_seq_name);
  }

  if (psp_reader != NULL) {

    // Check current seq in psp_reader
    bool psp_result = false;
    char *psp_seq_name = NULL;
    psp_result = psp_reader->get_seq_name(psp_reader, &psp_seq_name);
    if (!psp_seq_name || strcmp(fasta_seq_name, psp_seq_name) != 0) {
      // The seq name for the seq reader doesn't match the seq name for the psp reader.
      // Try moving to the next sequence in the psp reader
      psp_result = psp_reader->go_to_next_sequence(psp_reader);
      if (psp_result) {
        // Replace old seq name with new seq name
        myfree(psp_seq_name); 
        psp_result = psp_reader->get_seq_name(psp_reader, &psp_seq_name);
        if (!psp_result) {
          die("Unable to read sequence name from psp reader");
        }
      }

      // Sequences must be in the same order in the FASTA file and PSP file.
      // So the seq names from the psp reader and seq reader had better match
      // now.
      if (!psp_result || strcmp(fasta_seq_name, psp_seq_name) != 0) {
        die(
          "Sequence name %s from PSP file %s doesn't match\n"
          "sequence name %s from FASTA file %s.\n",
          psp_seq_name,
          options.psp_filename,
          fasta_seq_name,
          options.seq_filename
        );
      }
    }
    myfree(psp_seq_name);

  }

  // Create a scanned_sequence record and record it in pattern.
  SCANNED_SEQUENCE_T* scanned_seq = 
    allocate_scanned_sequence(fasta_seq_name, fasta_seq_name, pattern);

  // Score and record each possible motif site in the sequence

  // Reserve memory for incoming sequence and prior data
  DATA_BLOCK_T *seq_block = (record != NULL) ? NULL : new_sequence_block(pssm->w);
  DATA_BLOCK_T  *prior_block = NULL;

  MATCHED_ELEMENT_T *fwd_match = NULL;
  MATCHED_ELEMENT_T *rev_match = NULL;

  if (options.text_only) {
    // In text only mode we only allocate one match and reuse it
    fwd_match = allocate_matched_element(0, 0, scanned_seq);
    if (rev_pssm) {
      rev_match = allocate_matched_element(0, 0, scanned_seq);
    }
  }

  // Without priors or text output, score the sequence in chunks, column by
  // column, and record sites in the same order as the per-window loop below.
  bool by_column = (psp_reader == NULL && !options.text_only);
  if (by_column) {
    int w = pssm->w;
    int nsym = alph_size_core(options.alphabet);
    assert(fwd_table != NULL);
    char *chunk = (record != NULL) ? NULL : (char *) mm_malloc(FIMO_CHUNK_POSITIONS + w);
    long windows_done = 0;
    long total_windows = 0;
    if (record != NULL) {
      total_windows = (record->length >= w) ? record->length - w + 1 : 0;
    }
    unsigned char *codes = (unsigned char *) mm_malloc(FIMO_CHUNK_POSITIONS + w);
    unsigned char *code4 = (unsigned char *) mm_malloc(FIMO_CHUNK_POSITIONS + w);
    int *bad = (int *) mm_malloc((FIMO_CHUNK_POSITIONS + w + 1) * sizeof(int));
    int *fwd_sums = (int *) mm_malloc(FIMO_CHUNK_POSITIONS * sizeof(int));
    int *rev_sums = (rev_pssm != NULL) ? (int *) mm_malloc(FIMO_CHUNK_POSITIONS * sizeof(int)) : NULL;
    double *pvs = (double *) mm_malloc(2 * FIMO_CHUNK_POSITIONS * sizeof(double));
    int *hit_site = (int *) mm_malloc(2 * FIMO_CHUNK_POSITIONS * sizeof(int));
    double *hit_score = (double *) mm_malloc(2 * FIMO_CHUNK_POSITIONS * sizeof(double));
    double *hit_pvalue = (double *) mm_malloc(2 * FIMO_CHUNK_POSITIONS * sizeof(double));
    bool more = true;
    while (more) {
      int n = 0;
      int first_start = 0;
      if (record != NULL) {
        // The chunk is a window into the stored residues.
        long left = total_windows - windows_done;
        n = (left < FIMO_CHUNK_POSITIONS) ? (int) left : FIMO_CHUNK_POSITIONS;
        chunk = (char *) record->seq + windows_done;
        first_start = record->start + 1 + (int) windows_done;
        windows_done += n;
        more = (windows_done < total_windows);
      }
      while (record == NULL && n < FIMO_CHUNK_POSITIONS) {
        if (!fasta_reader->get_next_block(fasta_reader, seq_block)) {
          more = false;
          break;
        }
        char *window = get_sequence_from_data_block(seq_block);
        if (n == 0) {
          memcpy(chunk, window, w);
          first_start = get_start_pos_for_data_block(seq_block);
        }
        else {
          chunk[n + w - 1] = window[w - 1];
        }
        ++n;
      }
      if (n == 0) break;
      num_positions += n;

      // Encode the stretch once; code nsym marks a gap or ambiguity code.
      int len = n + w - 1;
      int k;
      bad[0] = 0;
      for (k = 0; k < len; k++) {
        int a = alph_indexc(options.alphabet, chunk[k]);
        codes[k] = (unsigned char) ((a == -1) ? nsym : a);
        bad[k + 1] = bad[k] + (a == -1);
      }
      if (fwd_table->groups > 0) {
        // 4-mer codes; an ambiguity code counts as 0, its windows are dropped via bad[]
        for (k = 0; k + 3 < len; k++) {
          code4[k] = (unsigned char) (((codes[k] & 3) << 6) | ((codes[k + 1] & 3) << 4)
            | ((codes[k + 2] & 3) << 2) | (codes[k + 3] & 3));
        }
      }
      fimo_column_sums(fwd_table, codes, code4, n, fwd_sums);
      if (rev_table != NULL) {
        fimo_column_sums(rev_table, codes, code4, n, rev_sums);
      }

      if (!(rev_pssm != NULL && options.max_strand)) {
        // Pass 1: score the chunk, collecting every p-value in recording
        // order and the sites that will be kept; pass 2 samples the
        // p-values in bulk, then records the kept sites in the same order.
        // (--max-strand interleaves tie draws with the reservoir's draws,
        // so it takes the per-site loop below.)
        int m = 0;
        int nh = 0;
        int h;
        for (k = 0; k < n; k++) {
          if (bad[k + w] != bad[k]) continue;  // unscorable site
          double fwd_score = NAN, fwd_pvalue = NAN, rev_score = NAN, rev_pvalue = NAN;
          fimo_finish_site(options, (double) fwd_sums[k], NAN, pssm, pos_cache, &fwd_pvalue, &fwd_score);
          pvs[m++] = fwd_pvalue;
          if (fwd_pvalue <= options.output_threshold) {
            hit_site[nh] = k << 1;
            hit_score[nh] = fwd_score;
            hit_pvalue[nh++] = fwd_pvalue;
          }
          if (rev_pssm != NULL) {
            fimo_finish_site(options, (double) rev_sums[k], NAN, rev_pssm, rev_cache, &rev_pvalue, &rev_score);
            pvs[m++] = rev_pvalue;
            if (rev_pvalue <= options.output_threshold) {
              hit_site[nh] = (k << 1) | 1;
              hit_score[nh] = rev_score;
              hit_pvalue[nh++] = rev_pvalue;
            }
          }
        }
        add_scanned_sequence_scanned_positions(scanned_seq, m);
        reservoir_sample_block(reservoir, pvs, m);
        for (h = 0; h < nh; h++) {
          int hk = hit_site[h] >> 1;
          int fwd_start = first_start + hk;
          int fwd_stop = fwd_start + w - 1;
          if (hit_site[h] & 1) {
            fimo_record_hit(options, pattern, scanned_seq,
              fwd_stop, fwd_start, '-', chunk + hk, w, hit_score[h], hit_pvalue[h]);
          }
          else {
            fimo_record_hit(options, pattern, scanned_seq,
              fwd_start, fwd_stop, '+', chunk + hk, w, hit_score[h], hit_pvalue[h]);
          }
        }
        continue;
      }
      for (k = 0; k < n; k++) {
        if (bad[k + w] != bad[k]) continue;  // unscorable site
        char *raw_seq = chunk + k;
        int fwd_start = first_start + k;
        int fwd_stop = fwd_start + w - 1;
        int rev_start = fwd_stop;
        int rev_stop = fwd_start;
        double fwd_score = NAN, fwd_pvalue = NAN, rev_score = NAN, rev_pvalue = NAN;
        fimo_finish_site(options, (double) fwd_sums[k], NAN, pssm, pos_cache, &fwd_pvalue, &fwd_score);
        if (rev_pssm != NULL) {
          fimo_finish_site(options, (double) rev_sums[k], NAN, rev_pssm, rev_cache, &rev_pvalue, &rev_score);
        }
        if (rev_pssm != NULL && options.max_strand) {
          if (rev_score > fwd_score || (rev_score == fwd_score && drand_mt()>0.5)) {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              rev_start, rev_stop, '-', raw_seq, w, rev_score, rev_pvalue);
          }
          else {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              fwd_start, fwd_stop, '+', raw_seq, w, fwd_score, fwd_pvalue);
          }
        }
        else {
          fimo_record_site(options, pattern, scanned_seq, reservoir,
            fwd_start, fwd_stop, '+', raw_seq, w, fwd_score, fwd_pvalue);
          if (rev_pssm != NULL) {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              rev_start, rev_stop, '-', raw_seq, w, rev_score, rev_pvalue);
          }
        }
      }
    }
    if (record == NULL) myfree(chunk);
    myfree(codes);
    myfree(code4);
    myfree(bad);
    myfree(pvs);
    myfree(hit_site);
    myfree(hit_score);
    myfree(hit_pvalue);
    myfree(fwd_sums);
    if (rev_sums != NULL) myfree(rev_sums);
  }

  while (!by_column && record == NULL && fasta_reader->get_next_block(fasta_reader, seq_block) != false) {

    double prior = NAN;
    ++num_positions;

    int fwd_start = get_start_pos_for_data_block(seq_block);
    int rev_stop = fwd_start;
    int fwd_stop = fwd_start + get_motif_length(motif) - 1;
    int rev_start = fwd_stop;
    if (options.text_only) {
      // Set the values for the current match
      set_matched_element_start(fwd_match, fwd_start);
      set_matched_element_stop(fwd_match, fwd_stop);
      if (rev_pssm) {
        set_matched_element_start(rev_match, rev_start);
        set_matched_element_stop(rev_match, rev_stop);
      }
    }
    // Get sequence data
    char *raw_seq = get_sequence_from_data_block(seq_block);
    char *rc_seq = NULL;
    if (options.text_only) {
      if (!options.skip_matched_sequence) {
        set_matched_element_sequence(fwd_match, raw_seq);
      }
      set_matched_element_strand(fwd_match, '+');
      if (rev_pssm) {
        // Since we're using the reverse complemment motif
        // convert sequence to reverse complment for output.
        if (!options.skip_matched_sequence) {
          rc_seq = strdup(raw_seq);
          if (!rc_seq) {
            die("Unable to allocate memory for RC sequence string.\n");
          }
          invcomp_seq(options.alphabet, rc_seq, get_motif_length(motif), false);
          set_matched_element_sequence(rev_match, rc_seq);
        }
        set_matched_element_strand(rev_match, '-');
      }
    }

    // Get corresponding priors.
    if (psp_reader) { 
      get_prior_from_reader(
        psp_reader, 
        fasta_seq_name, 
        fwd_start,
        &prior_block,
        &prior
      ); 
    }

    bool scoreable_site = false;
    double fwd_score = NAN;
    double fwd_pvalue = NAN;
    double rev_score = NAN;
    double rev_pvalue = NAN;

    // Always score forward strand
    scoreable_site = fimo_score_site(options, raw_seq, prior, pssm, pos_cache, &fwd_pvalue, &fwd_score);
    if (scoreable_site && options.text_only) {
      set_matched_element_score(fwd_match, fwd_score);
      set_matched_element_pvalue(fwd_match, fwd_pvalue);
    }
    if (scoreable_site && rev_pssm != NULL) {
      // Score reverse strand if reverse PSSM available.
      scoreable_site = fimo_score_site(options, raw_seq, prior, rev_pssm, rev_cache, &rev_pvalue, &rev_score);
      if (scoreable_site && options.text_only) {
        set_matched_element_score(rev_match, rev_score);
        set_matched_element_pvalue(rev_match, rev_pvalue);
      }
    }

    if (scoreable_site) {
      if (options.text_only) {
        if (rev_match && options.max_strand) {
          if (rev_score > fwd_score || (rev_score == fwd_score && drand_mt()>0.5)) {
            fimo_record_score(options, pattern, scanned_seq, reservoir, rev_match);
          }
          else {
            fimo_record_score(options, pattern, scanned_seq, reservoir, fwd_match);
          }
        }
        else {
          fimo_record_score(options, pattern, scanned_seq, reservoir, fwd_match);
          if (rev_match) {
            fimo_record_score(options, pattern, scanned_seq, reservoir, rev_match);
          }
        }
      }
      else {
        int w = get_motif_length(motif);
        if (rev_pssm != NULL && options.max_strand) {
          // Report the larger of the two scores for this site or choose 
          // randomly if tied..
          if (rev_score > fwd_score || (rev_score == fwd_score && drand_mt()>0.5)) {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              rev_start, rev_stop, '-', raw_seq, w, rev_score, rev_pvalue);
          }
          else {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              fwd_start, fwd_stop, '+', raw_seq, w, fwd_score, fwd_pvalue);
          }
        }
        else {
          fimo_record_site(options, pattern, scanned_seq, reservoir,
            fwd_start, fwd_stop, '+', raw_seq, w, fwd_score, fwd_pvalue);
          if (rev_pssm != NULL) {
            fimo_record_site(options, pattern, scanned_seq, reservoir,
              rev_start, rev_stop, '-', raw_seq, w, rev_score, rev_pvalue);
          }
        }
      }
    }

    if (rev_pssm != NULL) {
      myfree(rc_seq);
    }
  }

  if (options.text_only) {
    free_matched_element(fwd_match);
    if (rev_match) {
        free_matched_element(rev_match);
    }
  }

  // Count remaining positions in the sequence.
  if (record != NULL) {
    // What the reader's last, short block would have counted.
    int w = pssm->w;
    num_positions += (record->length >= w) ? w - 1 : record->length;
  }
  else {
    num_positions += get_num_read_into_data_block(seq_block);
    free_data_block(seq_block);
  }
  if (prior_block) free_data_block(prior_block);
  myfree(fasta_seq_name);

  return  num_positions;

}

static void fimo_build_pssms(
  MOTIF_T *motif,
  MOTIF_T *rev_motif,
  const FIMO_OPTIONS_T options,
  ARRAY_T *bg_freqs,
  PRIOR_DIST_T *prior_dist,
  PSSM_T **pos_pssm,
  PSSM_T **rev_pssm
) {
  // Build PSSM for motif and tables for p-value calculation.
  // TODO: the non-averaged freqs should be used for p-values
  *pos_pssm = build_motif_pssm(
     motif, 
     bg_freqs, 
     bg_freqs, 
     prior_dist, 
     options.alpha,
     PSSM_RANGE, 
     0,    // no GC bins
     false // make log-likelihood pssm
  );

  // Open the output file for the p-value lookup table, if requested.
  FILE* pval_lookup_file = NULL;
  if (options.pval_lookup_filename != NULL) {
  }

  if (options.pval_lookup_filename != NULL) {

    FILE *pval_lookup_file = NULL;
    if (open_file(options.pval_lookup_filename, "w", false,
      "p-value lookup table",
      "p-value lookup table", &pval_lookup_file) == 0) {
      exit(EXIT_FAILURE);
    }
    // Print the cumulative lookup table.
    print_array((*pos_pssm)->pv, 8, 6, true, pval_lookup_file);
    // Also print the non-cumulative version.
    int i;
    for (i = 1; i < get_array_length((*pos_pssm)->pv); i++) {
      fprintf(pval_lookup_file, "%g ",
      get_array_item(i-1, (*pos_pssm)->pv) - get_array_item(i, (*pos_pssm)->pv));
    }
    fprintf(pval_lookup_file, "\n");
  }

  // If needed, build the PSSM for the reverse complement motif.
  if (options.scan_both_strands) {
    // TODO: the non-averaged freqs should be used for p-values
    *rev_pssm = build_motif_pssm(
      rev_motif, 
      bg_freqs, 
      bg_freqs, 
      prior_dist, 
      options.alpha,
      PSSM_RANGE, 
      0, // GC bins
      false
    );
  }
}

/**************************************************************
 * Score each of the sites for each of the selected motifs.
 **************************************************************/
static void fimo_score_each_motif(
  const FIMO_OPTIONS_T options,
  ARRAY_T *bg_freqs,
  ARRAYLST_T *motifs,
  CISML_T *cisml,
  PRIOR_DIST_T *prior_dist,
  DATA_BLOCK_READER_T *fasta_reader,
  DATA_BLOCK_READER_T *psp_reader,
  int *num_scanned_sequences,
  long *num_scanned_positions
) {

  // Create p-value sampling reservoir
  RESERVOIR_SAMPLER_T *reservoir = NULL;
  if (!options.text_only) {
    reservoir = new_reservoir_sampler(10000, NULL);
  }

  // Iterate over all motifs (including rev. comp).
  bool first_motif = true;
  bool need_reset = false;
  bool store_tried = false;
  FASTA_STORE_T *store = NULL;
  int num_motifs = arraylst_size(motifs);
  int num_selected_motifs = get_num_strings(options.selected_motifs);
  int motif_index = 0;
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {

    MOTIF_T* motif = (MOTIF_T *) arraylst_get(motif_index, motifs);
    char* motif_id = get_motif_st_id(motif);
    char* bare_motif_id = get_motif_id(motif);
    char* bare_motif_id2 = get_motif_id2(motif);
    int motif_length = get_motif_length(motif);

    // Is this a selected motif?
    if (num_selected_motifs > 0 
         && have_string(bare_motif_id, options.selected_motifs) == false ) {
      if (verbosity >= NORMAL_VERBOSE) {
        fprintf(stderr, "Skipping motif %s.\n", motif_id);
      }
      continue;
    }

    // Only count sequences and positions once.
    if (first_motif) {
      *num_scanned_sequences = 0;
      *num_scanned_positions = 0;
    } else {
      first_motif = false;
    }

    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Using motif %s of width %d.\n", motif_id, motif_length);
    }

    MOTIF_T* rev_motif = NULL;
    if (options.scan_both_strands) {
      ++motif_index;
      rev_motif = (MOTIF_T *) arraylst_get(motif_index, motifs);
      char * rev_motif_id = get_motif_st_id(rev_motif);
      if (verbosity >= NORMAL_VERBOSE) {
        fprintf(stderr, "Using motif %s of width %d.\n", rev_motif_id, motif_length);
      }
    }

    // Without priors or text output, every motif scores the same FASTA
    // records, parsed once into a store.
    if (!store_tried && psp_reader == NULL && !options.text_only) {
      store_tried = true;
      store = fasta_reader_load_store(fasta_reader);
    }

    // Only do this if we have more than one motif so users can
    // actually use "-" for sequences with one motif
    if (need_reset) {
      // Reset to start of sequence data. 
      if (store == NULL) fasta_reader->reset(fasta_reader);
      if (psp_reader) {
         psp_reader->reset(psp_reader);
      }

      if (!options.text_only) {
        clear_reservoir(reservoir);
      }
    }

    PSSM_T* pos_pssm = NULL;
    PSSM_T* rev_pssm = NULL;
    fimo_build_pssms(motif, rev_motif, options, bg_freqs, prior_dist, &pos_pssm, &rev_pssm);

    SITE_CACHE_T *pos_cache = new_site_cache(pos_pssm);
    SITE_CACHE_T *rev_cache = new_site_cache(rev_pssm);

    //if (first_motif) *num_scanned_sequences = 0;

    // Create cisml pattern for this motif.
    PATTERN_T* pattern = allocate_pattern(bare_motif_id, bare_motif_id2);
    if (!options.text_only) {
      add_cisml_pattern(cisml, pattern);
      set_pattern_max_stored_matches(pattern, options.max_stored_scores);
      set_pattern_max_pvalue_retained(pattern, options.output_threshold);
    }

    COLUMN_TABLE_T *fwd_table = NULL;
    COLUMN_TABLE_T *rev_table = NULL;
    if (psp_reader == NULL && !options.text_only) {
      int table_nsym = alph_size_core(options.alphabet);
      fwd_table = new_column_table(pos_pssm, table_nsym);
      if (rev_pssm != NULL) rev_table = new_column_table(rev_pssm, table_nsym);
    }

    // Read the FASTA file one sequence at a time.
    long record_index = 0;
    while (
      store != NULL
        ? record_index < store->count
        : fasta_reader->go_to_next_sequence(fasta_reader) != false
    ) {

      long scanned_positions = fimo_score_sequence(
        options,
        reservoir,
        fasta_reader,
        (store != NULL) ? store->records + record_index : NULL,
        psp_reader,
        motif,
        rev_motif,
        bg_freqs,
        pos_pssm,
        rev_pssm,
        pos_cache,
        rev_cache,
        pattern,
        fwd_table,
        rev_table
      );
      record_index++;
      if (first_motif) {
        ++(*num_scanned_sequences);
        *num_scanned_positions += scanned_positions;
      }

    }  // All sequences parsed

    free_column_table(fwd_table);
    free_column_table(rev_table);

    // The pattern is complete.
    if (!options.text_only) {
      set_pattern_is_complete(pattern);
      // Compute best site per sequence.
      pattern_find_best_site(pattern);
      // Compute q-values, if requested.
      if (options.compute_qvalues) {
        int num_samples = get_reservoir_num_samples_retained(reservoir);
        ARRAY_T *sampled_pvalues = allocate_array(num_samples);
        fill_array(get_reservoir_samples(reservoir), sampled_pvalues);
        pattern_calculate_qvalues(pattern, sampled_pvalues);
        free_array(sampled_pvalues);
      }
    }
    else {
      free_pattern(pattern);
    }

    // Free memory associated with this motif.
    free_site_cache(pos_cache);
    free_site_cache(rev_cache);
    free_pssm(pos_pssm);
    free_pssm(rev_pssm);

    need_reset = true;

  } // All motifs parsed

  if (reservoir != NULL) {
    free_reservoir(reservoir);
  }
  free_fasta_store(store);

}

/*************************************************************************
 * Entry point for fimo
 *************************************************************************/
int main(int argc, char *argv[]) {

  // Get command line arguments
  FIMO_OPTIONS_T options = process_fimo_command_line(argc, argv);

  // Set up motif input
  ARRAYLST_T *motifs = NULL;
  ARRAY_T *bg_freqs = NULL;
  fimo_read_motifs(&options, &motifs, &bg_freqs);

  // Set up sequence input
  DATA_BLOCK_READER_T *fasta_reader = new_seq_reader_from_fasta(
    options.parse_genomic_coord,
    options.alphabet, 
    options.seq_filename
  );

  // Set up priors input
  DATA_BLOCK_READER_T *psp_reader = NULL;
  PRIOR_DIST_T *prior_dist = NULL;
  if (options.psp_filename && options.prior_distribution_filename) {
    prior_dist = new_prior_dist(options.prior_distribution_filename);
    double default_prior = get_prior_dist_median(prior_dist);
    psp_reader =  get_psp_reader(options.psp_filename, default_prior, options.parse_genomic_coord);
  }

  // Create cisml data structure for recording results
  CISML_T *cisml = allocate_cisml("fimo", options.command_line, options.meme_filename, options.seq_filename);
  if (options.threshold_type == PV_THRESH) {
    set_cisml_site_pvalue_cutoff(cisml, options.output_threshold);
  }
  else if (options.threshold_type == QV_THRESH) {
    set_cisml_site_qvalue_cutoff(cisml, options.output_threshold);
  }

  // Initialize tracking variables
  int num_scanned_sequences = 0;
  long num_scanned_positions = 0;

  // Scan all sequences using each motif
  fimo_score_each_motif(
    options, 
    bg_freqs, 
    motifs, 
    cisml,
    prior_dist,
    fasta_reader,
    psp_reader,
    &num_scanned_sequences,
    &num_scanned_positions
  );

  if (options.text_only != true) {
    print_fimo_results(
      cisml, 
      options, 
      bg_freqs,
      motifs,
      num_scanned_sequences,
      num_scanned_positions
    );
  }

  // Clean up.
  free_cisml(cisml);

  fasta_reader->close(fasta_reader);
  free_data_block_reader(fasta_reader);

  if (psp_reader != NULL) {
    psp_reader->close(psp_reader);
    free_data_block_reader(psp_reader);
  }
  if (prior_dist != NULL) {
    free_prior_dist(prior_dist);
  }

  free_motifs(motifs);
  free_array(bg_freqs);
  cleanup_options(options);

  return 0;

}

