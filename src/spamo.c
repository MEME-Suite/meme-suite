
#include <assert.h>
#include <fnmatch.h>
#include <getopt.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

#include "matrix.h" // includes array.h with special defines set so must be first
#include "array-list.h"
#include "config.h"
#include "dir.h"
#include "fasta-io.h"
#include "io.h"
#include "linked-list.h"
#include "macros.h"
#include "meme-io.h"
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

#define SPAMO_XML_FILE "spamo.xml"
#define SPAMO_XSL_FILE "spamo-to-html.xsl"
#define SPAMO_HTML_FILE "spamo.html"

VERBOSE_T verbosity = QUIET_VERBOSE; // HIGHER_VERBOSE; // FIXME: set via command line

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
  unsigned int prng_seed;
  time_t start;
  char *outdir;
  BOOLEAN_T clobber;
  BOOLEAN_T create_eps;
  BOOLEAN_T create_png;
  BOOLEAN_T dump_seqs;
  int verbosity;
  /*
   * pseudocount added to meme
   * files loaded
   */
  double pseudocount;
  /*
   * background file
   */
  char *bg_filename;
  /*
   * maximum distance from primary motif
   * to secondary motif and minimum distance
   * to edge for primary motif.
   */
  int margin;
  /*
   * bin size for calculations
   */
  int bin;
  /*
   * fraction of bases needed to 
   * be equal before they are 
   * considered redundant
   */
  double sequence_similarity;
  /*
   * minimum score to be
   * accepted by the scanning
   * code
   */
  double score_threshold;
  /*
   * cut-off threshold for
   * spacings to be considered
   * significant.
   */
  double cutoff;
  /*
   * the overlap in the best site
   */
  int overlap;
  /*
   * the fraction of the intersection
   * as relative to the smaller set
   */
  double joint;
  /*
   * names and wildcard patterns
   * for motif names
   */
  char *primary_name;
  ARRAYLST_T *include_patterns;
  ARRAYLST_T *exclude_patterns;
  /*
   * input files
   */
  char *sequences_file;
  char *primary_file;
  ARRAYLST_T *secondary_files;
  /*
   * optional files that
   * can be generated using the
   * sequences and motifs
   */
  char *primary_cisml;
  ARRAYLST_T *secondary_cismls;
} SPAMO_OPTIONS_T;

/**************************************************************************
 * Frees memory allocated to store the options.
 **************************************************************************/
static void cleanup_options(SPAMO_OPTIONS_T *options) {
  arraylst_destroy(options->include_patterns);
  arraylst_destroy(options->exclude_patterns);
  arraylst_destroy(options->secondary_files);
  arraylst_destroy(options->secondary_cismls);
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
    "    spamo [options] <sequences> <primary motif> <secondary motifs>+\n"
    "Options:\n"
    "    -o <directory>   create the directory and write output files in it;\n"
    "                     not compatible with -oc\n"
    "    -oc <directory>  create the directory but if it already exists allow\n"
    "                     overwriting the contents; default: spamo_out\n"
    "    -eps             output histograms in eps format; usable with -png\n"
    "    -png             output histograms in png format; usable with -eps\n"
    "    -margin <size>   edge margin excluded for primary motif matches and\n"
    "                     the maximum distance from the primary motif to the\n"
    "                     secondary motif; default: 150\n"
    "    -bin <size>      size of bins used for tests; default: 1\n"    
    "    -shared <fract>  fraction of shared trimmed sequence content that\n"
    "                     is required to exclude the sequence as redundant;\n"
    "                     default: 0.9\n"    
    "    -cutoff <pvalue> threshold for spacings to be considered significant;\n"
    "                     default: 0.05\n"
    "    -overlap <size>  number of bases that the most significant spacing\n"
    "                     must overlap before further redundancy testing is\n"
    "                     done; default: 5\n"
    "    -joint <fract>   fraction of sites making up the most significant\n"
    "                     spacing that must be in both sets for the less\n"
    "                     significant motif to be considered redundant;\n "
    "                     default: 0.7\n"
    "    -primary <name>  name of motif to select as the primary motif;\n"
    "                     default: the first motif will be selected\n"
    "    -inc <pattern>   name pattern to select as secondary motif; may be\n"
    "                     repeated; default: all motifs are used\n"
    "    -exc <pattern>   name pattern to exclude as secondary motif; may be\n"
    "                     repeated; default: all motifs are used\n"
    "    -query <CISML>   existing CISML search data for the primary motif\n"
    "    -target <CISML>  existing CISML search data for the secondary motifs;\n"
    "                     may be repeated\n"
    "    -help            print this usage message\n"
    "Description:\n"
    "    SpaMo looks for significant spacings between a primary motif and a\n"
    "    library of secondary motifs.\n";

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

#define OUTPUT 500
#define CLOBBER 501
#define CREATE_EPS 502
#define CREATE_PNG 503

/**************************************************************************
 * Checks the consistancy of arguments and loads them into the options 
 * structure for easy access.
 **************************************************************************/
static void process_arguments(int argc, char **argv, SPAMO_OPTIONS_T *options) {
  int option_index = 1;
  // Note options are specified as follows:
  // <name> <has argument> <(not used)> <int to return>
  struct option spamo_options[] = {
    {"rseed", required_argument, NULL, 'r'},
    {"margin", required_argument, NULL, 'm'},
    {"o", required_argument, NULL, OUTPUT},
    {"oc", required_argument, NULL, CLOBBER},
    {"bin", required_argument, NULL, 'b'},
    {"shared", required_argument, NULL, 's'},     //sequence similarity threshold
    {"cutoff", required_argument, NULL, 'c'},     //pvalue cutoff
    {"overlap", required_argument, NULL, 'o'},    //redundant site overlap
    {"joint", required_argument, NULL, 'j'},      //redundant joint fraction
    {"primary", required_argument, NULL, 'p'},
    {"include", required_argument, NULL, 'i'},
    {"exclude", required_argument, NULL, 'x'},
    {"query", required_argument, NULL, 'q'},
    {"target", required_argument, NULL, 't'},
    {"help", no_argument, NULL, 'h'},
    {"eps", no_argument, NULL, CREATE_EPS},
    {"png", no_argument, NULL, CREATE_PNG},
    {"dumpseqs", no_argument, NULL, 'd'},
    {"verbosity", required_argument, NULL, NORMAL_VERBOSE},
    {NULL, 0, NULL, 0} //boundary indicator
  };

  // set option defaults
  options->start = time(NULL);
  options->prng_seed = options->start;
  options->clobber = TRUE;
  options->outdir = "spamo_out";
  options->create_eps = FALSE;
  options->create_png = FALSE;
  options->dump_seqs = FALSE;
  options->verbosity = NORMAL_VERBOSE;
  options->margin = 150;
  options->bin = 1;
  options->sequence_similarity = 0.9;
  options->score_threshold = 7; //TODO find good default
  options->cutoff = 0.05;
  options->overlap = 5;
  options->joint = 0.7;
  options->primary_name = NULL;
  options->include_patterns = arraylst_create();
  options->exclude_patterns = arraylst_create();
  options->sequences_file = NULL;
  options->primary_file = NULL;
  options->secondary_files = arraylst_create();
  options->primary_cisml = NULL;
  options->secondary_cismls = arraylst_create();
  //meme file loading defaults (same as FIMO)
  options->pseudocount = 0.1; //TODO expose this as a command line param
  options->bg_filename = NULL; //TODO expose this as a command line param


  // parse optional arguments
  while (1) {
    int opt = getopt_long_only(argc, argv, "", spamo_options, NULL);
    if (opt == -1) break;
    switch (opt) {
      case OUTPUT:
        options->clobber = FALSE;
      case CLOBBER:
        options->outdir = optarg;
        break;
      case 'r'://random seed
        options->prng_seed = strtol(optarg, NULL, 10);
        break;
      case 'm'://margin
        options->margin = strtol(optarg, NULL, 10);
        break;
      case 'b'://bin
        options->bin = strtol(optarg, NULL, 10);
        break;
      case 's'://sequence similarity
        options->sequence_similarity = strtod(optarg, NULL);
        break;
      case 'c'://pvalue cutoff for spacing significance
        options->cutoff = strtod(optarg, NULL);
        break;
      case 'o'://best site overlap
        options->overlap = (int)strtol(optarg, NULL, 10);
        break;
      case 'j'://best site overlap
        options->joint = strtod(optarg, NULL);
        break;
      case 'p'://primary motif name
        options->primary_name = optarg;
        break;
      case 'i'://include secondary motifs matching
        arraylst_add(optarg, options->include_patterns);
        break;
      case 'x'://exclude secondary motifs matching
        arraylst_add(optarg, options->exclude_patterns);
        break;
      case 'q'://CISML data from previous FIMO scan for primary motif
        options->primary_cisml = optarg;
        break;
      case 't'://CISML data from previous FIMO scan for secondary motifs
        arraylst_add(optarg, options->secondary_cismls);
        break;
      case CREATE_EPS:
        options->create_eps = TRUE;
        break;
      case CREATE_PNG:
        options->create_png = TRUE;
        break;
      case 'd':
        options->dump_seqs = TRUE;
        break;
      case 'h':
        usage(options, NULL);
    }
  }
  option_index = optind;
  // parse required arguments
  if (option_index >= argc) usage(options, "No sequences file!");
  options->sequences_file = argv[option_index++];
  if (!file_exists(options->sequences_file))
    usage(options, "Sequences file \"%s\" does not exist!", options->sequences_file);
  if (option_index >= argc) usage(options, "No primary motif file!");
  options->primary_file = argv[option_index++];
  if (!file_exists(options->primary_file))
    usage(options, "Primary motif file \"%s\" does not exist!", options->primary_file);
  if (option_index >= argc) usage(options, "No secondary motifs!");
  while (option_index < argc) {
    if (!file_exists(argv[option_index]))
      usage(options, "Secondary motif file \"%s\" does not exist!", argv[option_index]);
    arraylst_add(argv[option_index++], options->secondary_files);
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
 * Loads the primary motif using the information specified in the options.
 **************************************************************************/
static void load_primary_motif(SPAMO_OPTIONS_T *options, MOTIF_T **primary_motif, ARRAY_T **background) {
  BOOLEAN_T has_reverse_strand = FALSE;
  int i;

  DEBUG_MSG(NORMAL_VERBOSE, "Loading Primary Motif\n");

  //load the motifs
  ARRAYLST_T *motifs = arraylst_create();
  read_meme_file2(
      options->primary_file,
      options->bg_filename,
      options->pseudocount,
      REQUIRE_PSPM,
      motifs,
      NULL, //motif occurrances (not used)
      &has_reverse_strand,
      background
  );

  *primary_motif = NULL;
  if (options->primary_name) {
    //select a motif with the requested name
    for (i = 0; i < arraylst_size(motifs); ++i) {
      MOTIF_T *motif = (MOTIF_T*)arraylst_get(i, motifs);
      if (strcmp(get_motif_id(motif), options->primary_name) == 0) {
        *primary_motif = motif;
        ++i;
        break;
      } else {
        //not the motif we want
        free_motif(motif);
        free(motif);
      }
    }
  } else {
    //select the first motif
    if (arraylst_size(motifs) > 0) *primary_motif = (MOTIF_T*)arraylst_get(0, motifs);
    i = 1;
  }
  //clean up remaining motifs
  for (; i < arraylst_size(motifs); ++i) {
    MOTIF_T *motif = (MOTIF_T*)arraylst_get(i, motifs);
    free_motif(motif);
    free(motif);
  }
  arraylst_destroy(motifs);
  if (*primary_motif == NULL) die("No acceptable primary motif found.");
}

/**************************************************************************
 * Loads the sequences, finds the primary motif matches and trims
 * the sequences to only the portion surounding the best primary match.
 * Also filters unmatched and redundant sequences.
 **************************************************************************/
static void calculate_trimmed_filtered_sequences(
  SPAMO_OPTIONS_T *options, 
  MOTIF_T *primary_motif, 
  ARRAY_T *background, 
  char **trimmed_sequence_data, 
  RBTREE_T **sequences
) {
  RBTREE_T *seqs;
  RBNODE_T *node, *node2, *next;
  SEQUENCE_T *sequence, *sequence2;
  SEQ_T **all_sequences, *current;
  int count, i, trim_len, match, match2, similarity, max_similarity, name_len, nomatch_count, duplicate_count;
  char *seq_dest, *p1, *p2, *name;
  FILE *fasta_fp;
  BOOLEAN_T created;
  // calculate the trimmed length
  trim_len = 2 * options->margin + get_motif_length(primary_motif);
  max_similarity = trim_len * options->sequence_similarity;

  DEBUG_MSG(NORMAL_VERBOSE, "Loading All Sequences\n");
  // read the entire fasta file into memory...
  if (!open_file(options->sequences_file, "r", FALSE, "FASTA sequences", "sequences", &fasta_fp)) exit(EXIT_FAILURE);
  read_many_fastas(fasta_fp, MAX_SEQ, &count, &all_sequences);
  fclose(fasta_fp);
  DEBUG_FMT(NORMAL_VERBOSE, "Loaded %d Sequences\n", count);

  // create our set, ensuring no duplicate ids
  seqs = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, free);
  for (i = 0; i < count; ++i) {
    current = all_sequences[i];
    node = rbtree_lookup(seqs, get_seq_name(current), TRUE, &created);
    if (!created) die("Duplicate sequence identifier \"%s\" in FASTA file\n", get_seq_name(current));
    sequence = (SEQUENCE_T*)mm_malloc(sizeof(SEQUENCE_T));
    sequence->index = -1;
    sequence->length = get_seq_length(current);
    sequence->data = get_raw_sequence(current);
    sequence->name = get_seq_name(current);
    sequence->primary_match = 0;
    rbtree_set(seqs, node, sequence);
  }

  DEBUG_MSG(NORMAL_VERBOSE, "Determining Best Primary Matches\n");
  // if the primary has already been scanned then use the CISML input, otherwise we scan it ourselves
  if (options->primary_cisml) {
    load_spamo_primary(options->primary_cisml, options->margin, options->score_threshold, seqs, primary_motif);
  } else {
    scan_spamo_primary(options->margin, options->score_threshold, background, primary_motif, seqs);
  }
  DEBUG_MSG(NORMAL_VERBOSE, "Eliminating Sequences Without Primary Matches\n");
  nomatch_count = 0;
  //remove sequences that don't have a match
  node = rbtree_first(seqs);
  while (node != NULL) {
    next = rbtree_next(node);
    sequence = (SEQUENCE_T*)rbtree_value(node);
    if (!(sequence->primary_match)) {
      DEBUG_FMT(DUMP_VERBOSE, "Eliminating \"%s\": no primary match.\n", sequence->name);
      rbtree_delete(seqs, node, NULL, NULL);
      nomatch_count++;
    }
    node = next;
  }
  DEBUG_FMT(NORMAL_VERBOSE, "Eliminated %d Sequences\n", nomatch_count);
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
 * Loads the secondary motifs filtering them with the information in the
 * options structure.
 **************************************************************************/
static void load_secondary_motifs(SPAMO_OPTIONS_T *options, RBTREE_T **secondary_motifs, ARRAY_T **secondary_background) {
  BOOLEAN_T has_reverse_strand;
  int i, j, k, offset; 
  ARRAYLST_T *motif_list;
  RBTREE_T *smotifs;
  
  DEBUG_MSG(NORMAL_VERBOSE, "Loading Secondary Motifs\n");
  //load all the motifs
  offset = 0;
  motif_list = arraylst_create();
  smotifs = rbtree_create(rbtree_strcmp, NULL, NULL, NULL, destroy_secondary_motif);
  for (i = 0; i < arraylst_size(options->secondary_files); ++i) {
    BOOLEAN_T duplicate_warning = FALSE;
    BOOLEAN_T margin_exceeded_warning = FALSE;
    char *file = (char*)arraylst_get(i, options->secondary_files);

    read_meme_file2(
        file,
        options->bg_filename,
        options->pseudocount,
        REQUIRE_PSPM,
        motif_list,
        NULL, //motif occurrances (not used)
        &has_reverse_strand,
        secondary_background
    );

    //scan the arraylist
    for (j = arraylst_size(motif_list)-1; j >= 0; j--) {
      MOTIF_T *motif = (MOTIF_T*)arraylst_get(j, motif_list);
      BOOLEAN_T keep = (arraylst_size(options->include_patterns) == 0);
      //check for inclusion
      for (k = 0; k < arraylst_size(options->include_patterns); k++) {
        if (fnmatch((char*)arraylst_get(k, options->include_patterns), get_motif_id(motif), 0) == 0) {
          keep = TRUE;
          break;
        }
      }
      if (keep) {
        //check for exclusion
        for (k = 0; k < arraylst_size(options->exclude_patterns); k++) {
          if (fnmatch((char*)arraylst_get(k, options->exclude_patterns), get_motif_id(motif), 0) == 0) {
            keep = FALSE;
            break;
          }
        }
        if (keep) {
          //check that it fits in the margin
          if ((options->margin - get_motif_length(motif) + 1) < 1) {
            keep = FALSE;
            //warn the user
            if (duplicate_warning) {
              if (verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
              duplicate_warning = FALSE;
            }
            if (!margin_exceeded_warning) {
              if (verbosity >= NORMAL_VERBOSE) {
                fprintf(
                  stderr, 
                  "Warning, the following secondary motifs in \"%s\" were excluded as they didn't fit in the margin:", 
                  file
                );
              }
              margin_exceeded_warning = TRUE;
            }
            if (verbosity >= NORMAL_VERBOSE) 
              fprintf(stderr, " %s", get_motif_id(motif));
          }
          if (keep) {
            //check for duplicate ids
            BOOLEAN_T created;
            RBNODE_T *node;
            node = rbtree_lookup(smotifs, get_motif_id(motif), TRUE, &created);
            if (created) {
              //success! make a secondary motif datastructure
              rbtree_set(smotifs, node, create_secondary_motif(options->margin, options->bin, motif));
            } else {
              keep = FALSE;
              //this is a duplicate, warn 
              if (margin_exceeded_warning) {
                if (verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
                margin_exceeded_warning = FALSE;
              }
              if (!duplicate_warning) {
                if (verbosity >= NORMAL_VERBOSE) {
                  fprintf(
                    stderr, 
                    "Warning, the following duplicate secondary motifs in \"%s\" were excluded:", 
                    file
                  );
                }
                duplicate_warning = TRUE;
              }
              if (verbosity >= NORMAL_VERBOSE) 
                fprintf(stderr, " %s", get_motif_id(motif));
            }
          }
        }
      }
      if (!keep) {
        free_motif(motif);
        free(motif);
      }
    }
    arraylst_clear(motif_list);
    if ((duplicate_warning || margin_exceeded_warning) && verbosity >= NORMAL_VERBOSE) fprintf(stderr, "\n");
  }
  arraylst_destroy(motif_list);
  //check that we found suitable motifs
  if (rbtree_size(smotifs) == 0) die("No acceptable secondary motifs found.");
  *secondary_motifs = smotifs;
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
  RBTREE_T *secondary_motifs, 
  ARRAY_T *secondary_background
) {
  RBNODE_T *node;
  SECONDARY_MOTIF_T *smotif;
  int i, count, total, report_step, *matches, *hits, hits_size;
  if (arraylst_size(options->secondary_cismls) > 0) {
    DEBUG_MSG(NORMAL_VERBOSE, "Loading Secondary Matches\n");
    //parse each cisml file
    for (i = 0; i < arraylst_size(options->secondary_cismls); ++i) {
      DEBUG_FMT(HIGH_VERBOSE, "Loading CISML \"%s\"\n", (char*)arraylst_get(i, options->secondary_cismls));
      load_spamo_secondary((char*)arraylst_get(i, options->secondary_cismls), 
          options->margin, options->score_threshold, options->bin, options->cutoff, 
          options->dump_seqs, options->outdir,
          sequences, primary_motif, secondary_motifs);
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
        scan_spamo_secondary(options->margin, options->score_threshold, secondary_background,
            smotif->motif, sequences, matches, hits, hits_size);
        //process
        process_matches(options->margin, options->bin, options->cutoff, 
            primary_motif, secondary_motifs, sequences, smotif, matches);
        //dump sequences (if requested)
        if (options->dump_seqs && smotif->sig_count > 0) {
          output_sequence_matches(options->outdir, options->margin, sequences, 
              primary_motif, smotif, matches);
        }
      }
      if (count % report_step == 0) {
        DEBUG_FMT(HIGH_VERBOSE, "Scanned %d%%", (int)(((double)(count + 1) / total) * 100 + 0.5));
      } else {
        DEBUG_MSG(HIGH_VERBOSE, ".");
      }
    }
    DEBUG_MSG(NORMAL_VERBOSE, "\n");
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
  if (smotif1->sigs->pvalue < smotif2->sigs->pvalue) {
    return -1;
  } else if (smotif1->sigs->pvalue == smotif2->sigs->pvalue) {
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
    if (smotif->sig_count) linklst_add(smotif, list);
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
 * Determines if a motif has a result set so similar that it should be
 * declared redundant.
 **************************************************************************/
int is_redundant(SPAMO_OPTIONS_T *options, SECONDARY_MOTIF_T *best, SECONDARY_MOTIF_T *other) {
  int *seq1, *seq2, seq1c, seq2c, same, seq1_closest, seq1_furtherest, seq2_closest, seq2_furtherest, overlap, joint, i;
  //calculate the overlap
  //check that they're on the same side
  if (SIDE(best->sigs->quad) != SIDE(other->sigs->quad)) return FALSE;//different side

  seq1_closest = best->sigs->bin * options->bin + 1;
  seq1_furtherest = (best->sigs->bin + 1) * options->bin + get_motif_length(best->motif) - 1;

  seq2_closest = other->sigs->bin * options->bin + 1;
  seq2_furtherest = (other->sigs->bin + 1) * options->bin + get_motif_length(other->motif) - 1;

  //check for overlap
  if (seq1_furtherest < seq2_closest) return FALSE; //no overlap
  if (seq2_furtherest < seq1_closest) return FALSE; //no overlap

  if (seq1_closest < seq2_closest) {
    overlap = seq1_furtherest - seq2_closest + 1;
  } else {
    overlap = seq2_furtherest - seq1_closest + 1;
  }

  //check that the overlap is large enough
  if (overlap < options->overlap) return FALSE;

  //check that the sequence set is similar enough
  seq1 = best->seqs;
  seq1c = best->seq_count;
  seq2 = other->seqs;
  seq2c = other->seq_count;
  same = 0;
  while (seq1c > 0 && seq2c > 0) {
    if (*seq1 == *seq2) {
      ++same;
      ++seq1;
      --seq1c;
      ++seq2;
      --seq2c;
    } else if (*seq1 < *seq2) {
      ++seq1;
      --seq1c;
    } else {
      ++seq2;
      --seq2c;
    }
  }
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
  fprintf(xml_output, "<margin>%d</margin>\n", options->margin);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_size>%d</bin_size>\n", options->bin);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<bin_max>%d</bin_max>\n", bin_max);
  output_indent(xml_output, tab, indent + 1);
  fprintf(xml_output, "<cutoff>%g</cutoff>\n", options->cutoff);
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
void output_results(
  int argc, 
  char **argv, 
  SPAMO_OPTIONS_T *options, 
  int bin_max, 
  MOTIF_T * primary_motif, 
  LINKLST_T *secondary_motifs, 
  time_t start_time, 
  clock_t start_clock
) {
  FILE *xml_output;
  char *xml_file, *buffer, *tab;
  int buffer_len;
  LINK_T *node;
  GROUPED_MOTIF_T *gmotif;
  time_t end_time;
  clock_t end_clock;
  tab = "  ";
  buffer = NULL;
  buffer_len = 0;
  DEBUG_MSG(NORMAL_VERBOSE, "Outputting Results\n");
  //create histograms
  create_histograms(options->margin, options->bin, bin_max, options->cutoff, options->outdir, 
      primary_motif, secondary_motifs, options->create_eps, options->create_png);
  //make xml output file
  xml_file = make_path_to_file(options->outdir, SPAMO_XML_FILE);
  if ((xml_output = fopen(xml_file, "w")) == NULL) {
    die("Could not open output file \"%s\" for writing.\n", xml_file);
  }

  fputs(xml_indicator, xml_output);
  fputs(spamo_dtd, xml_output);
  fputs("<spamo version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">\n", xml_output);
  output_model(xml_output, argc, argv, options, bin_max, tab, 1, &buffer, &buffer_len);
  fprintf(xml_output, "%s<primary_motif>\n", tab);
  output_motif(xml_output, primary_motif, tab, 2, &buffer, &buffer_len);
  for (node = linklst_first(secondary_motifs); node != NULL; node = linklst_next(node)) {
    gmotif = (GROUPED_MOTIF_T*)linklst_get(node);
    output_secondary_motif(xml_output, gmotif->best, gmotif->others, options->margin, options->bin, tab, 2, &buffer, &buffer_len);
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
  xml_path = make_path_to_file(options->outdir, SPAMO_XML_FILE);
  xsl_path = make_path_to_file(ETC_DIR, SPAMO_XSL_FILE);
  html_path = make_path_to_file(options->outdir, SPAMO_HTML_FILE);
  if (file_exists(xsl_path) && file_exists(xml_path)) {
    print_xml_filename_to_filename_using_stylesheet(xml_path, xsl_path, html_path);
  }
  free(xsl_path);
  free(xml_path);
  free(html_path);
}


/**************************************************************************
 * entry point for spamo
 **************************************************************************/
int main(int argc, char **argv) {
  SPAMO_OPTIONS_T options;
  char *trimmed_sequence_data;
  RBTREE_T *sequences;
  MOTIF_T *primary_motif;
  ARRAY_T *primary_background;
  RBTREE_T *secondary_motifs;
  ARRAY_T *secondary_background;
  LINKLST_T *sorted_secondary_motifs;
  int bin_max;
  time_t start_time;
  clock_t start_clock;

  time(&start_time);
  start_clock = clock();

  process_arguments(argc, argv, &options);
  
  srand(options.prng_seed);

  create_spamo_output_directory(&options);

  load_primary_motif(&options, &primary_motif, &primary_background);

  calculate_trimmed_filtered_sequences(&options, primary_motif, primary_background, &trimmed_sequence_data, &sequences);

  load_secondary_motifs(&options, &secondary_motifs, &secondary_background);

  load_secondary_matches(&options, sequences, primary_motif, secondary_motifs, secondary_background);

  sorted_secondary_motifs = sort_secondary_motifs(secondary_motifs);

  bin_max = calculate_bin_max(sorted_secondary_motifs);

  group_secondary_motifs(&options, sorted_secondary_motifs);

  output_results(argc, argv, &options, bin_max, primary_motif, sorted_secondary_motifs, start_time, start_clock);
  
  //cleanup
  //free the groupings of secondary motifs (but not the secondary motifs)
  linklst_destroy_all(sorted_secondary_motifs, destroy_grouped_motif);
  //free secondary motifs
  rbtree_destroy(secondary_motifs);
  free_array(secondary_background);
  //free sequences information (not including the actual trimmed sequences)
  rbtree_destroy(sequences);
  //free trimmed sequences
  free(trimmed_sequence_data);
  //free primary motif
  free_motif(primary_motif);
  free(primary_motif);
  free_array(primary_background);

  //create the html
  output_html(&options);

  //free the command line options information
  cleanup_options(&options);

  return EXIT_SUCCESS;
}

