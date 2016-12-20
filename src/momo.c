/********************************************************************
 * MOMO Portal
 ********************************************************************/

#define DEFINE_GLOBALS

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "macros.h"
#include "display.h"
#include "display_globals.h"
#include "alphabet.h"
#include "config.h"
#include "ceqlogo.h"
#include "dir.h"
#include "fasta-io.h"
#include "momo.h"
#include "momo-output.h"
#include "array-list.h"
#include "io.h"
#include "matrix.h"
#include "motif-in.h"
#include "motif-spec.h"
#include "seq-reader-from-fasta.h"
#include "simple-getopt.h"
#include "utils.h"
#include "binomial.h"
#include "meme.h"
#include "read_seq_file.h"
#include <time.h>

char* program_name = "momo";

/* local variables */
#define DATA_HASH_SIZE 100003

int num_processed = 0;

/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(MOMO_OPTIONS_T options) {
  myfree(options.command_line);
  myfree(options.html_path);
  myfree(options.text_path);
  if (options.filter) {
    myfree(options.filter_field);
  }
  arraylst_destroy(NULL, options.psm_filenames);
}

/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_summary(SUMMARY_T summary) {
  alph_release(summary.alph);
  free_array(summary.bg_freqs);
  int i;
  int j;
  for (i = 0; i < arraylst_size(summary.mod_table_keys); ++i) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, summary.mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    
    unsigned long num_passing = arraylst_size(mod_entry->seq_array);
    // TODO: Replace this with cleaning up arraylist of motifs
/*    if (mod_entry->freqs) {
      free_matrix(mod_entry->freqs);
    }
    if (mod_entry->motif_file_name) {
      myfree(mod_entry->motif_file_name);
    }*/
    
    for (j = 0; j < arraylst_size(mod_entry->seq_array); ++j) {
      free_seq(mod_entry->seq_table == NULL ? arraylst_get(j, mod_entry->seq_array) : hash_get_entry_value(arraylst_get(j, mod_entry->seq_array)));
    }

    arraylst_destroy(NULL, mod_entry->seq_array);
    if (mod_entry->seq_table != NULL) {
      hash_destroy(mod_entry->seq_table);
    }
    myfree(mod_entry);
  }
  arraylst_destroy(NULL, summary.mod_table_keys);
  hash_destroy(summary.mod_table);
  if (summary.hash_fasta_table != NULL) {
    for (i = 0; i < arraylst_size(summary.hash_fasta_table_keys); ++i) {
      HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, summary.hash_fasta_table_keys);
      ARRAYLST_T * currlist = (ARRAYLST_T *) hash_get_entry_value(hash_entry);
      arraylst_destroy(free, currlist);
    }
    arraylst_destroy(NULL, summary.hash_fasta_table_keys);
    hash_destroy(summary.hash_fasta_table);
  }
}

static char* getUsageMessage(int argc, char* argv[], ALGORITHM_T algorithm) {
  if (algorithm == simple) {
    return "Usage: momo simple [options] <psm file>+\n"
    "\n"
    "   Options:\n"
    "     --eliminate-repeats [positive odd integer or 0 for no elimination] (default 7)\n"
    "     --fg-filetype psm|prealigned (default psm)\n"
    "     --filter [field],lt|le|eq|ge|gt,[threshold] (default no filter)\n"
    "     --hash-fasta [positive integer. 0 for linear search] (default 6)\n"
    "     --min-occurrences [positive integer] (default 5)\n"
    "     --o <output dir> (default=momo_out)\n"
    "     --oc <output dir> (default=momo_out)\n"
    "     --protein-database <protein fasta file> (default none)\n"
    "     --remove-unknowns T|F (default F)\n"
    "     --single-motif-per-mass T|F (default F)\n"
    "     --verbosity 1|2|3|4 (default 2)\n"
    "     --version (print the version and exit)\n"
    "     --width [positive odd integer] (default 7)\n"
    "\n";
  } else if (algorithm == motifx) {
    return "Usage: momo motifx [options] <psm file>+\n"
    "\n"
    "   Options:\n"
//    "     --bg-filetype fasta|prealigned (default fasta)\n"
    "     --bg-filetype fasta (default fasta)\n"
    "     --count-threshold [positive integer] (default 20)\n"
    "     --eliminate-repeats [positive odd integer or 0 for no elimination] (default 7)\n"
//    "     --fg-filetype psm|fasta|prealigned (default psm)\n"
    "     --fg-filetype psm|prealigned (default psm)\n"
    "     --filter [field],lt|le|eq|ge|gt,[threshold] (default no filter)\n"
    "     --hash-fasta [positive integer. 0 for linear search] (default 6)\n"
    "     --o <output dir> (default=momo_out)\n"
    "     --oc <output dir> (default=momo_out)\n"
    "     --protein-database <protein fasta file> (default none)\n"
    "     --remove-unknowns T|F (default T)\n"
    "     --score-threshold [positive value] (default 10E-6)\n"
    "     --single-motif-per-mass T|F (default F)\n"
    "     --verbosity 1|2|3|4 (default 2)\n"
    "     --version (print the version and exit)\n"
    "     --width [positive odd integer] (default 7)\n"
    "\n";
  } /*else if (algorithm == meme) {
    return "Usage: momo meme [options] <psm file>+\n"
    "\n"
    "   Options:\n"
    "     --minw [positive integer] (default 6)\n"
    "     --maxw [positive integer] (default 50)\n"
    "     --nmotifs [positive integer] (default 5)\n"
    "     --fg-filetype psm|fasta|prealigned (default psm)\n"
    "     --o <output dir> (default=momo_out)\n"
    "     --oc <output dir> (default=momo_out)\n"
    "     --protein-database <protein fasta file> (default none)\n"
    "     --remove-unknowns T|F (default T)\n"
    "     --single-motif-per-mass T|F (default F)\n"
    "     --verbosity 1|2|3|4 (default 2)\n"
    "     --version (print the version and exit)\n"
    "\n";

  }*/
  
  return "Usage: momo <algorithm> [options] <arguments>\n"
    "\n"
    "momo supports the following algorithms:\n"
    "simple\n"
    "motifx\n"
    "\n"
    "Options and arguments are specific to each command.\n"
    "Type \'momo <command>\' for details.\n";
}

/***********************************************************************
 Process command line options
 ***********************************************************************/
static MOMO_OPTIONS_T process_momo_command_line(
                                              int argc,
                                              char* argv[]
                                              ) {
  
  ALGORITHM_T algorithm = none;
  if (argc >= 2 && strcmp(argv[1], "simple") == 0) {
    algorithm = simple;
  } else if (argc >= 2 && strcmp(argv[1], "motifx") == 0) {
    algorithm = motifx;
  } else if (argc >= 2 && strcmp(argv[1], "meme") == 0) {
    algorithm = meme;
  }
  
  MOMO_OPTIONS_T options;
  options.algorithm = algorithm;
  
  // Define command line options.
  cmdoption const momo_simple_options[] = {
    {"eliminate-repeats", REQUIRED_VALUE},
    {"fg-filetype", REQUIRED_VALUE},
    {"filter", REQUIRED_VALUE},
    {"hash-fasta", REQUIRED_VALUE},
    {"min-occurrences", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"protein-database", REQUIRED_VALUE},
    {"remove-unknowns", REQUIRED_VALUE},
    {"single-motif-per-mass", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
    {"width", REQUIRED_VALUE},
  };
  cmdoption const momo_motifx_options[] = {
    {"bg-filetype", REQUIRED_VALUE},
    {"count-threshold", REQUIRED_VALUE},
    {"eliminate-repeats", REQUIRED_VALUE},
    {"fg-filetype", REQUIRED_VALUE},
    {"filter", REQUIRED_VALUE},
    {"hash-fasta", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"protein-database", REQUIRED_VALUE},
    {"remove-unknowns", REQUIRED_VALUE},
    {"score-threshold", REQUIRED_VALUE},
    {"single-motif-per-mass", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
    {"width", REQUIRED_VALUE},
  };
  cmdoption const momo_meme_options[] = {
    {"eliminate-repeats", REQUIRED_VALUE},
    {"width", REQUIRED_VALUE},
    {"nmotifs", REQUIRED_VALUE},
    {"fg-filetype", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"protein-database", REQUIRED_VALUE},
    {"remove-unknowns", REQUIRED_VALUE},
    {"single-motif-per-mass", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
    {"width", REQUIRED_VALUE},
  };
  
  // Define the usage message.
  options.usage = getUsageMessage(argc, argv, algorithm);
  
  int option_index = 0;
  
  /* Make sure various options are set to NULL or defaults. */
  options.protein_database_filename = NULL;
  options.command_line = NULL;
  options.psm_filenames = arraylst_create();
  options.output_dirname = "momo_out";
  verbosity = 2;
  options.filter = FALSE;
  options.eliminate_repeats = TRUE;
  options.eliminate_repeat_width = 7;
  options.single_motif_per_mass = FALSE;
  options.width = 7;
  options.min_occurrences = (algorithm == motifx) ? 0 : 5;
  options.hash_fasta = TRUE;
  options.hash_fasta_width = 6;
  options.count_threshold = 20;
  options.score_threshold = 0.000001;
  options.remove_unknowns = !(algorithm == simple);
  options.bg_filetype = fasta;
  options.fg_filetype = psm;
  options.minw = "7";
  options.maxw = "7";
  options.nmotifs = "5";
  
  if (algorithm == simple) {
    const int num_options = sizeof(momo_simple_options) / sizeof(cmdoption);
    simple_setopt(argc - 1, argv + 1, num_options, momo_simple_options);
  } /*else if (algorithm == meme) {
    const int num_options = sizeof(momo_meme_options) / sizeof(cmdoption);
    simple_setopt(argc - 1, argv + 1, num_options, momo_meme_options);
  }*/ else { // algorithm == none or algorithm == motifx
    const int num_options = sizeof(momo_motifx_options) / sizeof(cmdoption);
    simple_setopt(argc - 1, argv + 1, num_options, momo_motifx_options);
  }
  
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
      die("Error processing command line options (%s)\n", message);
    }
    if (strcmp(option_name, "bg-filetype") == 0) {
      if (strcmp(option_value, "fasta") != 0 && strcmp(option_value, "prealigned") != 0) {
        die("Bg-filetype must be fasta or prealigned");
      }
//      if (strcmp(option_value, "prealigned") == 0) {
//        options.bg_filetype = prealigned;
//        options.hash_fasta = FALSE;
//      }
    }
    else if (strcmp(option_name, "count-threshold") == 0) {
      options.count_threshold = atoi(option_value);
    }
    else if (strcmp(option_name, "eliminate-repeats") == 0) {
      options.eliminate_repeat_width = atoi(option_value);
      options.eliminate_repeats = (options.eliminate_repeat_width > 0);
      if (options.eliminate_repeats && options.eliminate_repeat_width % 2 != 1) {
        die("Eliminate-repeats must be odd or 0.");
      }
    }
    else if (strcmp(option_name, "fg-filetype") == 0) {
      if (strcmp(option_value, "psm") != 0 && strcmp(option_value, "prealigned") != 0) {
        die("Fg-filetype must be psm or prealigned");
      }
      if (strcmp(option_value, "prealigned") == 0) {
        options.fg_filetype = prealigned;
        options.hash_fasta = FALSE;
      }
//      if (strcmp(option_value, "psm") != 0 && strcmp(option_value, "fasta") != 0 && strcmp(option_value, "prealigned") != 0) {
//        die("Fg-filetype must be psm or fasta or prealigned");
//      }
//      if (strcmp(option_value, "fasta") == 0) {
//        options.fg_filetype = fasta;
//        options.hash_fasta = FALSE;
//      } else if (strcmp(option_value, "prealigned") == 0) {
//        options.fg_filetype = prealigned;
//        options.hash_fasta = FALSE;
//      }
    }
    else if (strcmp(option_name, "filter") == 0){
      options.filter = TRUE;
      char * value = strdup(option_value);
      char * pch = strtok(value, ",");
      options.filter_field = pch;
      pch = strtok(NULL, ",");
      if (strcmp(pch, "le") == 0) {
        options.filter_type = le;
      } else if (strcmp(pch, "lt") == 0) {
        options.filter_type = lt;
      } else if (strcmp(pch, "eq") == 0) {
        options.filter_type = eq;
      } else if (strcmp(pch, "gt") == 0) {
        options.filter_type = gt;
      } else if (strcmp(pch, "ge") == 0) {
        options.filter_type = ge;
      } else {
        die ("Error reading filter argument");
      }
      pch = strtok(NULL, ",");
      options.filter_threshold = atof(pch);
    }
    else if (strcmp(option_name, "hash-fasta") == 0){
      options.hash_fasta_width = atoi(option_value);
      options.hash_fasta = (options.hash_fasta_width > 0) ? TRUE : FALSE;
    }
    else if (strcmp(option_name, "minw") == 0){
      options.minw = option_value;
    }
    else if (strcmp(option_name, "maxw") == 0){
      options.maxw = option_value;
    }
    else if (strcmp(option_name, "min-occurrences") == 0){
      options.min_occurrences = atoi(option_value);
    }
    else if (strcmp(option_name, "nmotifs") == 0){
      options.nmotifs = option_value;
    }
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      options.output_dirname = option_value;
      options.allow_clobber = FALSE;
    }
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      options.output_dirname = option_value;
      options.allow_clobber = TRUE;
    }
    else if (strcmp(option_name, "protein-database") == 0){
      options.protein_database_filename = option_value;
    }
    else if (strcmp(option_name, "score-threshold") == 0){
      options.score_threshold = atof(option_value);
    }
    else if (strcmp(option_name, "single-motif-per-mass") == 0){
      if (!(strcmp(option_value, "T") == 0 || strcmp(option_value, "F") == 0)) {
        die("Error reading single-motif-per-mass");
      }
      options.single_motif_per_mass = (strcmp(option_value, "T") == 0);
    }
    else if (strcmp(option_name, "remove-unknowns") == 0){
      if (!(strcmp(option_value, "T") == 0 || strcmp(option_value, "F") == 0)) {
        die("Error reading remove-unknowns");
      }
      options.remove_unknowns = (strcmp(option_value, "T") == 0);
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
    else if (strcmp(option_name, "version") == 0) {
      fprintf(stdout, VERSION "\n");
      exit(EXIT_SUCCESS);
    }
    else if (strcmp(option_name, "width") == 0){
      options.width = atoi(option_value);
      options.minw = option_value;
      options.maxw = option_value;
      if (options.width % 2 != 1) {
        die("Width must be odd");
      }
    }
  }
  option_index++;
  // Must have algorithm
  if (algorithm == none) {
    fprintf(stderr, "%s", options.usage);
    exit(EXIT_FAILURE);
  }
  
  // Must have peptide-spectrum-match (psm) file name
  if (argc < option_index + 1) {
    fprintf(stderr, "%s", options.usage);
    exit(EXIT_FAILURE);
  }
  
  // Motif X must have protein database
  if (algorithm == motifx && ! options.protein_database_filename) {
    die("Must provide protein-database if using motif-x algorithm");
  }
  
  // Record the command line
  options.command_line = get_command_line(argc, argv);
  
  // Record the input file names
  while (option_index != argc) {
    arraylst_add(argv[option_index], options.psm_filenames);
    option_index++;
  }
  
  // Set up path values for needed stylesheets and output files.
  options.HTML_FILENAME = "momo.html";
  options.TEXT_FILENAME = "momo.txt";
  
  options.html_path = make_path_to_file(options.output_dirname, options.HTML_FILENAME);
  options.text_path = make_path_to_file(options.output_dirname, options.TEXT_FILENAME);
  
  return options;
  
}

static ARRAYLST_T* get_bg_seqs_from_protein_database(SEQ_T** protein_database_sequences, int num_sequences, const char* alph_letters, BOOLEAN_T* amino_acids, MOMO_OPTIONS_T options, BOOLEAN_T sequences_are_hash_entries) {
  int i;
  int j;
  int k;
	
  ARRAYLST_T* bg_seqs = arraylst_create();
  HASH_TABLE bgTable = hash_create(DATA_HASH_SIZE);
  
  for (i = 0; i < num_sequences; ++i) {
    char* protein = get_raw_sequence(protein_database_sequences[i]);
    for (j = 0; j < strlen(protein); ++j) {
      if (strchr(alph_letters, protein[j])) {
        int aa_idx = strchr(alph_letters, protein[j]) - alph_letters;
        if (amino_acids[aa_idx]) {
          BOOLEAN_T add_sequence = TRUE;
          
          int motifWidth = options.width;
          int eliminateRepeatWidth = options.eliminate_repeat_width;
          char * eliminate_repeat_str = mm_malloc(eliminateRepeatWidth + 1);
          char * motif_str = mm_malloc(motifWidth + 1);
          char* start_of_mod = protein + j;
          int pos = start_of_mod - protein;
          int length = strlen(protein) - pos;
          
          for (k = 0; k < motifWidth; k++) {
            int idx = pos - ((motifWidth / 2) - k);
            if (idx < 0 || idx > strlen(protein) - 1) {
              motif_str[k] = 'X';
              add_sequence = FALSE;
            } else {
              motif_str[k] = protein[idx];
            }
          }
          motif_str[motifWidth] = '\0';
          
          for (k = 0; k < eliminateRepeatWidth; k++) {
            int idx = pos - ((eliminateRepeatWidth / 2) - k);
            if (idx < 0 || idx > strlen(protein) - 1) {
              eliminate_repeat_str[k] = 'X';
            } else {
              eliminate_repeat_str[k] = protein[idx];
            }
          }
          eliminate_repeat_str[eliminateRepeatWidth] = '\0';
          
          if (!options.remove_unknowns || add_sequence) {
            SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motif_str);
            if (sequences_are_hash_entries) {
              if (!hash_lookup_str(eliminate_repeat_str, bgTable)) {
                hash_insert_str_value(eliminate_repeat_str, newsequence, bgTable);
                arraylst_add(hash_lookup_str(eliminate_repeat_str, bgTable), bg_seqs);
              } else {
                // call free statements
              }
            } else {
              arraylst_add(newsequence, bg_seqs);
            }
          }
        }
      }
    }
  }
  return bg_seqs;
}

/**
 * Using an array list of sequences (or hash table entries), creates and returns a count matrix.
 */
static MATRIX_T* get_count_matrix(MATRIX_T* count, ARRAYLST_T* sequences, ARRAYLST_T* status, MOMO_OPTIONS_T options, const char* alph_letters, BOOLEAN_T sequences_are_hash_entries) {
  int i;
  int j;
  
  if (!count) {
    count = allocate_matrix(options.width, strlen(alph_letters));
  }
  init_matrix(0.0, count);
  
  for (i = 0; i < arraylst_size(sequences); ++i) {
    if (!status || *((STATUS_T*) arraylst_get(i, status)) == ACTIVE) {
      SEQ_T* seqobject = sequences_are_hash_entries ? hash_get_entry_value(arraylst_get(i, sequences)) : arraylst_get(i, sequences);
      char* raw_sequence = get_raw_sequence(seqobject);
      
      for (j = 0; j < options.width; j++) {
        if (strchr(alph_letters, raw_sequence[j])) {
          int aa_idx = strchr(alph_letters, raw_sequence[j]) - alph_letters;
          set_matrix_cell_defcheck(j, aa_idx, get_matrix_cell_defcheck(j, aa_idx, count) + 1.0, count);
        }
      }
    }
  }
  return count;
}

/**
 * Given a bg frequency matrix and a phospho count matrix, we will convert the bg
 * freq matrix into a binomial matrix. No reason to keep a bg freq matrix, so we will recycle.
 */
static void convert_bg_freqs_to_binomial(MATRIX_T* phospho_count, MATRIX_T* bg_freqs, int num_phospho_seqs) {
  int i;
  int j;
  for (i = 0; i < get_num_rows(bg_freqs); ++i) {
    for (j = 0; j < get_num_cols(bg_freqs); ++j) {
      double p = get_matrix_cell_defcheck(i, j, bg_freqs);
      double cxj = get_matrix_cell_defcheck(i, j, phospho_count);
      int n = num_phospho_seqs;
      
      double log_value = log_betai(cxj, n-cxj+1, p);
//      double log_value = one_minus_binomial_cdf(get_matrix_cell_defcheck(i, j, bg_freqs), get_matrix_cell_defcheck(i, j, phospho_count), num_phospho_seqs);
//      double log_value = binomial_log(get_matrix_cell_defcheck(i, j, phospho_count), num_phospho_seqs, get_matrix_cell_defcheck(i, j, bg_freqs));
      set_matrix_cell_defcheck(i, j, log_value, bg_freqs);
    }
  }
}

/**
 * Given a matrix, find the row idx and column idx of the minimum value
 */
static void find_most_significant_within_matrix(MATRIX_T* binomial, MATRIX_T* phospho_count, int* row_idx, int* col_idx, double* lowest, MOMO_OPTIONS_T options) {
  int i;
  int j;
  for (i = 0; i < get_num_rows(binomial); ++i) {
    for (j = 0; j < get_num_cols(binomial); ++j) {
      double binomial_value = get_matrix_cell_defcheck(i, j, binomial);
      double count_value = get_matrix_cell_defcheck(i, j, phospho_count);
      // 1. value cannot be nan
      // 2. log(value) < log(options.score_threshold)
      // 3. value should not be th modified location
//      printf("binomial value: %.12f, log comparison: %.12f, count value: %.12f, count threshold: %d\n", binomial_value, log(options.score_threshold), count_value, options.count_threshold);
      if (i != options.width/2 && !isnan(binomial_value) && !isinf(binomial_value) && binomial_value < log(options.score_threshold) && count_value >= options.count_threshold) {
        if (binomial_value < *lowest || isnan(*lowest)) {
          *row_idx = i;
          *col_idx = j;
          *lowest = get_matrix_cell_defcheck(i, j, binomial);
        }
      }
      
    }
  }
}

/**
 * Remove sequences do not match a pattern from phospho and bg lists and update their respective count matrix
 */
void removeSequencesAndUpdateMatrices(char letter, int pos, ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, int* num_active, int* num_bg_active, MATRIX_T* phospho_count, MATRIX_T* bg_count, const char* alph_letters, MOMO_OPTIONS_T options) {
  
  int i;
  // Look through phospho_seqs and remove sequences. Update phospho_seqs
  for (i = arraylst_size(phospho_seqs) - 1; i >= 0; --i) {
    char* currSeq = get_raw_sequence((SEQ_T*) (options.eliminate_repeats ? hash_get_entry_value((HASH_TABLE_ENTRY*) arraylst_get(i, phospho_seqs)) : arraylst_get(i, phospho_seqs)));
    
    // For anything active that does not match the pattern, turn it inactive.
    STATUS_T* active = (STATUS_T*) arraylst_get(i, phospho_status);
    
    if (*active == ACTIVE && currSeq[pos] != letter) {
      *num_active = *num_active - 1;
      *active = INACTIVE;
    }
  }
  
  phospho_count = get_count_matrix(phospho_count, phospho_seqs, phospho_status, options, alph_letters, options.eliminate_repeats);
  
  // Do the same with bg_seqs/bg_count
  for (i = arraylst_size(bg_seqs) - 1; i >= 0; --i) {
    char* currSeq = get_raw_sequence((SEQ_T*) (options.eliminate_repeats ? hash_get_entry_value((HASH_TABLE_ENTRY*) arraylst_get(i, bg_seqs)) : arraylst_get(i, bg_seqs)));
    // For anything active that does not match the pattern, turn it inactive.
    STATUS_T* active = (STATUS_T*) arraylst_get(i, bg_status);
    if (*active == ACTIVE && currSeq[pos] != letter) {
      *num_bg_active = *num_bg_active - 1;
      *active = INACTIVE;
    }
  }
  
  bg_count = get_count_matrix(bg_count, bg_seqs, bg_status, options, alph_letters, options.eliminate_repeats);
}

static void printMatrix(MATRIX_T* matrix, MOMO_OPTIONS_T options, const char* alph_letters) {
  int k;
  int l;
  for (k = 0; k < options.width; k++) {
    for (l = 0; l < strlen(alph_letters); l++) {
      printf("%.10f\t", get_matrix_cell_defcheck(k, l, matrix));
    }
    printf("\n");
  }
  printf("\n");
}

// While there is a significant residue/position pair, will update pattern to motif and return a frequency matrix for this pattern.
static MATRIX_T* add_to_pattern(char* pattern, ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, int* num_active, int* num_bg_active, MATRIX_T* phospho_count, MATRIX_T* bg_count, double* motif_score, const char* alph_letters, MOMO_OPTIONS_T options) {
  int i;
  // Set binomial to bgFrequency and then convert it into a binomial matrix
  MATRIX_T* binomial = duplicate_matrix(bg_count);	// at this point it is a bg count matrix
  normalize_rows(0.0, binomial);				// at this point it is a bg freq matrix
  
  convert_bg_freqs_to_binomial(phospho_count, binomial, *num_active);
  
  // Find minimum, and update if passes thresholds.
  int row_idx = -1;
  int col_idx = -1;
  double minimum = NAN;
  find_most_significant_within_matrix(binomial, phospho_count, &row_idx, &col_idx, &minimum, options);
  
  if (row_idx >= 0 && col_idx >= 0) {
    pattern[row_idx] = alph_letters[col_idx];
    
    *motif_score = *motif_score - (minimum / log(10));
    
    removeSequencesAndUpdateMatrices(alph_letters[col_idx], row_idx, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active, num_bg_active, phospho_count, bg_count, alph_letters, options);
    
    return add_to_pattern(pattern, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active, num_bg_active, phospho_count, bg_count, motif_score, alph_letters, options);
  }
  return phospho_count;
}

// Recursively store any passing pattern + frequency matrix until no more are left.
void create_motif(ARRAYLST_T* phospho_seqs, ARRAYLST_T* bg_seqs, ARRAYLST_T* phospho_status, ARRAYLST_T* bg_status, MATRIX_T* phospho_count, MATRIX_T* bg_count, int* num_active, int* num_bg_active, char* modname, MOD_INFO_T* mod_info, const char* alph_letters, MOMO_OPTIONS_T options, SUMMARY_T* summary) {
  int i;
  int j;
  char* pattern = mm_malloc(options.width + 1);
  for (i = 0; i < options.width; ++i) {
    pattern[i] = 'X';
  }
  pattern[options.width] = '\0';
  
  int* num_active_copy = mm_malloc(sizeof(int));
  *num_active_copy = *num_active;
  
  int* num_bg_active_copy = mm_malloc(sizeof(int));
  *num_bg_active_copy = *num_bg_active;

  double* motif_score = mm_malloc(sizeof(double));
  *motif_score = 0;
  
  MATRIX_T* resultSeqs = add_to_pattern(pattern, phospho_seqs, bg_seqs, phospho_status, bg_status, num_active_copy, num_bg_active_copy, phospho_count, bg_count, motif_score, alph_letters, options);
  
  BOOLEAN_T found_pattern = FALSE;
  for (i = 0; i < options.width; ++i) {
    if (pattern[i] != 'X') {
      found_pattern = TRUE;
    }
  }
  if (found_pattern) {
    char* actual_pattern = mm_malloc(options.width + 1);
    for (i = 0; i < options.width; i++) {
      actual_pattern[i] = 'X';
    }
    actual_pattern[options.width] = '\0';
    for (i = 0; i < options.width; i++) {
      for (j = 0; j < strlen(alph_letters); j++) {
        if ((int) get_matrix_cell_defcheck(i, j, resultSeqs) == *num_active_copy) {
          actual_pattern[i] = alph_letters[j];
        }
      }
    }
    
    // create the pattern name
    char* pattern_name = mm_malloc(strlen(actual_pattern) + strlen(modname) + 3);
    pattern_name[0] = '\0';
    strncat(pattern_name, actual_pattern, strlen(actual_pattern)/2);
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, modname, strlen(modname));
    strncat(pattern_name, "_", 1);
    strncat(pattern_name, actual_pattern + strlen(actual_pattern)/2 + 1, strlen(actual_pattern)/2);
    
//    printf("score: %.12f final_pattern: %s foreground_matches: %d foreground_size: %d bg_matches: %d bg_size: %d\n", *motif_score, pattern_name, *num_active_copy, *num_active, *num_bg_active_copy, *num_bg_active);
/*    for (i = 0; i < arraylst_size(phospho_status); ++i) {
      STATUS_T* status = (STATUS_T*) arraylst_get(i, phospho_status);
      if (*status == ACTIVE) {
        printf("%s\n", get_raw_sequence(hash_get_entry_value(arraylst_get(i, phospho_seqs))));
      }
    }*/
//    printf("foreground match: %d, foreground size: %d, bg match: %d, bg size: %d, score: %.12f\n", *num_active_copy, *num_active, *num_bg_active_copy, *num_bg_active, *motif_score);
    
    // duplciate the frequency matrix.
    MATRIX_T* frequencies = duplicate_matrix(resultSeqs);
    // lets create a biomial matrix for this count matrix...
//    MATRIX_T* bgScoreMatrix = get_count_matrix(bg_count, bg_seqs, NULL, options, alph_letters, FALSE);
//    normalize_rows(0.0, bgScoreMatrix);
//    convert_bg_freqs_to_binomial(frequencies, bgScoreMatrix, *num_active_copy);
//    printf("num active: %d\n", *num_active_copy);
//    printMatrix(frequencies, options, alph_letters);
//    printMatrix(bgScoreMatrix, options, alph_letters);
    
    
    normalize_rows(0.0, frequencies);
    
    MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
    MOTIF_T* motif = allocate_motif(pattern_name, "", summary->alph, frequencies, NULL);
    set_motif_nsites(motif, *num_active_copy);
    motifinfo->motif = motif;
    motifinfo->seqs = arraylst_create();
    motifinfo->score = *motif_score;
    motifinfo->fg_match = *num_active_copy;
    motifinfo->fg_size = *num_active;
    motifinfo->bg_match = *num_bg_active_copy;
    motifinfo->bg_size = *num_bg_active;
    for (i = 0; i < arraylst_size(phospho_status); ++i) {
      STATUS_T* status = (STATUS_T*) arraylst_get(i, phospho_status);
      if (*status == ACTIVE) {
        arraylst_add(get_raw_sequence(hash_get_entry_value(arraylst_get(i, phospho_seqs))), motifinfo->seqs);
      }
    }
    arraylst_add(motifinfo, mod_info->motifinfos);
    
    char* motif_file = mm_malloc(strlen(options.output_dirname) + strlen(pattern_name) + 2);
    motif_file[0] = '\0';
    strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
    strncat(motif_file, "/", 1);
    strncat(motif_file, pattern_name, strlen(pattern_name));
    CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
    //  arraylst_add(motif, mod_info->motifinfos);
    
    // Add this motif, remove sequences matching pattern, and search for more motifs
    //    add resultFreq to list of frequencies that will be made into motifs
    //    add a name for this motif. this will include both the pattern, and mod mass. will need to figure out how to represent this.
    
    // Remove inactive
    for (j = 0; j < arraylst_size(phospho_status); ++j) {
      STATUS_T* status = (STATUS_T*) arraylst_get(j, phospho_status);
      if (*status == ACTIVE) {
        *status = DELETED;
      } else if (*status == INACTIVE) {
        *status = ACTIVE;
      }
    }
    
    for (j = 0; j < arraylst_size(bg_status); ++j) {
      STATUS_T* status = (STATUS_T*) arraylst_get(j, bg_status);
      if (*status == ACTIVE) {
        *status = DELETED;
      } else if (*status == INACTIVE) {
        *status = ACTIVE;
      }
    }
    
    *num_active = *num_active - *num_active_copy;
    *num_bg_active = *num_bg_active - *num_bg_active_copy;

    phospho_count = get_count_matrix(phospho_count, phospho_seqs, phospho_status, options, alph_letters, options.eliminate_repeats);
    bg_count = get_count_matrix(bg_count, bg_seqs, bg_status, options, alph_letters, options.eliminate_repeats);
    create_motif(phospho_seqs, bg_seqs, phospho_status, bg_status, phospho_count, bg_count, num_active, num_bg_active, modname, mod_info, alph_letters, options, summary);
  }
}

/**
 * Returns whether the given value in the filter field passes
 * the filter threshold specified by the user
 */
static BOOLEAN_T check_filter_threshold(char * value_str,
                                      MOMO_OPTIONS_T options) {
  if (!options.filter) {
    return true;
  } else {
    FILTERTYPE_T filter_type = options.filter_type;
    double filter_threshold = options.filter_threshold;
    double value = atof(value_str);
    if (filter_type == le) {
      return (value <= filter_threshold);
    } else if (filter_type == lt) {
      return (value < filter_threshold);
    } else if (filter_type == eq) {
      return (value == filter_threshold);
    } else if (filter_type == gt) {
      return (value > filter_threshold);
    } else { // filter_type = ge
      return (value >= filter_threshold);
    }
  }
}

/**
 * Returns a kmer info object for a given mod.
 */
static KMER_INFO_T* find_fasta(SUMMARY_T* summary,
                              MOMO_OPTIONS_T options,
                              SEQ_T **all_sequences,
                              int num_sequences,
                              char* modless) {
  int i;
  KMER_INFO_T* kmerinfo = mm_malloc(sizeof(KMER_INFO_T));
  int hash_fasta_width = options.hash_fasta_width;
  char* result = NULL;
  HASH_TABLE hash_fasta_table = summary->hash_fasta_table;
  
  // Use the O(1) lookup table to find the location of the peptide within the protein database.
  // Returns a kmer info object if found.
  if (options.hash_fasta && options.protein_database_filename && strlen(modless) >= hash_fasta_width) {
    char* subseq = mm_malloc(hash_fasta_width + 1);
    strncpy(subseq, modless, hash_fasta_width);
    subseq[hash_fasta_width] = '\0';
    
    HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(subseq, hash_fasta_table);
    if (hash_entry) {
      ARRAYLST_T * firstlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
      
      int arrayidx;
      for (arrayidx = 0; arrayidx < arraylst_size(firstlist); arrayidx++) {
        KMER_LOC_T* firstkmer = (KMER_LOC_T*) arraylst_get(arrayidx, firstlist);
        BOOLEAN_T correctkmer = TRUE;
        
        for (i = 1; i < strlen(modless) - hash_fasta_width + 1; ++i) {
          strncpy(subseq, modless + i, hash_fasta_width);
          subseq[hash_fasta_width] = '\0';
          hash_entry = hash_lookup_str(subseq, hash_fasta_table);
          if (hash_entry) {
            ARRAYLST_T * currlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
            int j;
            BOOLEAN_T correct_next_kmer = FALSE;
            for (j = 0; j < arraylst_size(currlist); ++j) {
              KMER_LOC_T* kmer = (KMER_LOC_T*) arraylst_get(j, currlist);
              if (kmer->seqidx == firstkmer->seqidx || kmer->kmeridx == firstkmer->kmeridx + j) {
                correct_next_kmer = TRUE;
              }
            }
            if (!correct_next_kmer) {
              correctkmer = FALSE;
            }
          } else {
            correctkmer = FALSE;
          }
        }
        
        if (correctkmer) {
          kmerinfo->protein = get_raw_sequence(all_sequences[firstkmer->seqidx]);
          kmerinfo->peptide = kmerinfo->protein + firstkmer->kmeridx;
          myfree(subseq);
          return kmerinfo;
        }
      }
    }
    myfree(subseq);
  }
  
  // Use linear search to find the location of a peptide within
  // the protein database. Returns a kmer info object if found.
  for (i = 0; i < num_sequences; i++) {
    char* raw_sequence = get_raw_sequence(all_sequences[i]);
    result = strstr(raw_sequence, modless);
    if (result) {
      kmerinfo->protein = raw_sequence;
      kmerinfo->peptide = strstr(kmerinfo->protein, modless);
      return kmerinfo;
    }
  }
  
  // If no protein database is provided, or we cannot find the peptide
  // within the protein database, then we will simply use the peptide.
  kmerinfo->protein = modless;
  kmerinfo->peptide = kmerinfo->protein;
  return kmerinfo;
}

/**
 * Add a single mod with its flanking amino acids to the mod table
 */
static void add_mod(HASH_TABLE mod_table,
                   char* modless,
                   int mod_index,
                   char* mod_name,
                   char* protein_id,
                   char* scan,
                   SEQ_T **all_sequences,
                   int num_sequences,
                   MOMO_OPTIONS_T options,
                   SUMMARY_T* summary,
                   BOOLEAN_T passes_threshold) {
  int i;
  
  // Set up variables
  MOD_INFO_T * modinfo = hash_get_entry_value(hash_lookup_str(mod_name, mod_table));
  int motif_width = options.width;
  int eliminate_repeat_width = options.eliminate_repeat_width;
  
  // For this mod, we will create a kmerinfo object.
  KMER_INFO_T* kmerinfo = find_fasta(summary, options, all_sequences, num_sequences, modless);
  char * protein = kmerinfo->protein;
  char * start_of_mod = kmerinfo->peptide + mod_index;

  int pos = start_of_mod - protein;
  int length = strlen(protein) - pos;
  
  // Create eliminate_repeat_str and motif_str. This is the mod
  // along with its flanking amino acids for the respective length.
  char * eliminate_repeat_str = mm_malloc(eliminate_repeat_width + 1);
  char * motif_str = mm_malloc(motif_width + 1);
  
  BOOLEAN_T add_sequence = TRUE;
  
  for (i = 0; i < eliminate_repeat_width; i++) {
    int idx = pos - ((eliminate_repeat_width / 2) - i);
    if (idx < 0 || idx > strlen(protein) - 1) {
      eliminate_repeat_str[i] = 'X';
    } else {
      eliminate_repeat_str[i] = protein[idx];
    }
  }
  eliminate_repeat_str[eliminate_repeat_width] = '\0';
  
  for (i = 0; i < motif_width; i++) {
    int idx = pos - ((motif_width / 2) - i);
    if (idx < 0 || idx > strlen(protein) - 1) {
      motif_str[i] = 'X';
      add_sequence = FALSE;
    } else {
      motif_str[i] = protein[idx];
    }
  }
  motif_str[motif_width] = '\0';
  
  // Store the sequence.
  if (!options.remove_unknowns || add_sequence) {
    SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motif_str);
    if (options.eliminate_repeats) {
      if (!hash_lookup_str(eliminate_repeat_str, modinfo->seq_table) && passes_threshold) {
        hash_insert_str_value(eliminate_repeat_str, newsequence, modinfo->seq_table);
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(eliminate_repeat_str, modinfo->seq_table);
        arraylst_add(hash_entry, modinfo->seq_array);
      } else {
        free_seq(newsequence);
      }
    } else {
      if (passes_threshold) {
        arraylst_add(newsequence, modinfo->seq_array);
      }
    }
  }
  
  // Clean Up
  myfree(eliminate_repeat_str);
  myfree(motif_str);
}

/**
 * If a protein database is provided, we will parse the sequences
 */
static void set_fasta_sequences(char* fasta_filename,
                                SEQ_T*** all_sequences,
                                ALPH_T* alph,
                                int* num_sequences) {
  if (fasta_filename) {
    FILE *fasta_fp;
    fasta_fp = fopen(fasta_filename, "r");
    read_many_fastas(alph, fasta_fp, MAX_SEQ, num_sequences, all_sequences);
    fclose(fasta_fp);
  }
}

/**
 * Sets the O(1) lookup table. This hashes from every unique kmer within
 * the protein database to an arraylist of KMER_LOC_T objects.
 */
static void create_hash_fasta(MOMO_OPTIONS_T options,
                            SUMMARY_T* summary,
                            SEQ_T** all_sequences,
                            int num_sequences) {
  int i;
  int j;
  int k;
  HASH_TABLE hash_fasta_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * hash_fasta_table_keys = arraylst_create(); // hash table keys
  int hash_fasta_width = options.hash_fasta_width;
  char * kmer = mm_malloc(hash_fasta_width + 1);
  for (i = 0; i < num_sequences; i++) {
    char * raw_sequence = get_raw_sequence(all_sequences[i]);
    int raw_sequence_length = strlen(raw_sequence);
    for (j = 0; j < raw_sequence_length - hash_fasta_width + 1; ++j) {
      for (k = 0; k < hash_fasta_width; ++k) {
        kmer[k] = raw_sequence[k + j];
      }
      kmer[hash_fasta_width] = '\0';
      KMER_LOC_T * kmerloc = mm_malloc(sizeof(KMER_LOC_T));
      kmerloc->seqidx = i;
      kmerloc->kmeridx = j;
      if (!hash_lookup_str(kmer, hash_fasta_table)) {
        ARRAYLST_T * locations = arraylst_create();
        arraylst_add(kmerloc, locations);
        hash_insert_str_value(kmer, locations, hash_fasta_table);
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(kmer, hash_fasta_table);
        arraylst_add(hash_entry, hash_fasta_table_keys);
      } else {
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(kmer, hash_fasta_table);
        ARRAYLST_T * locations = hash_get_entry_value(hash_entry);
        arraylst_add(kmerloc, locations);
      }
    }
  }
  summary->hash_fasta_table = hash_fasta_table;
  summary->hash_fasta_table_keys = hash_fasta_table_keys;

  // Clean up
  myfree(kmer);
}

/**
 * Sets the frequency matrix and creates a motif for a given mod.
 */
static void create_simple_motif(SUMMARY_T* summary,
                                     MOMO_OPTIONS_T options,
                                     MOD_INFO_T * mod_info,
                                     const char* alph_letters) {
  int i;
  int j;
  
  // Create the frequency matrix
  MATRIX_T* freqs = NULL;
  freqs = get_count_matrix(freqs, mod_info->seq_array, NULL, options, alph_letters, options.eliminate_repeats);
  
  normalize_rows(0.0, freqs);
  
  // Create the motif
  char* motif_file = mm_malloc(strlen(options.output_dirname) + strlen(mod_info->mod_name) + 2);
  motif_file[0] = '\0';
  strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
  strncat(motif_file, "/", 1);
  strncat(motif_file, mod_info->mod_name, strlen(mod_info->mod_name));
  motif_file[strlen(options.output_dirname) + strlen(mod_info->mod_name) + 1] = '\0';
  
  MOTIF_INFO_T* motifinfo = mm_malloc(sizeof(MOTIF_INFO_T));
  MOTIF_T* motif = allocate_motif(mod_info->mod_name, "", summary->alph, freqs, NULL);
  motifinfo->motif = allocate_motif(mod_info->mod_name, "", summary->alph, freqs, NULL);
  motifinfo->seqs = arraylst_create();
  for (i = 0; i < arraylst_size(mod_info->seq_array); ++i) {
    SEQ_T* seqobject = options.eliminate_repeats ? hash_get_entry_value(arraylst_get(i, mod_info->seq_array)) : arraylst_get(i, mod_info->seq_array);
    arraylst_add(get_raw_sequence(seqobject), motifinfo->seqs);
  }
  motifinfo->fg_size = arraylst_size(mod_info->seq_array);
  
  arraylst_add(motifinfo, mod_info->motifinfos);
  CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
  
  // Cleanup
//  destroy_motif(motif);
//  myfree(motif_file);
}

static void create_motifx_motifs(SUMMARY_T* summary,
                                 MOMO_OPTIONS_T options,
                                 MOD_INFO_T * mod_info,
                                 const char* alph_letters,
                                 SEQ_T** all_sequences,
                                 int num_sequences) {
  
  int i;
  ARRAYLST_T* phospho_seqs = mod_info->seq_array;
  ARRAYLST_T* bg_seqs = get_bg_seqs_from_protein_database(all_sequences, num_sequences, alph_letters, mod_info->amino_acids, options, options.eliminate_repeats);

  // Boolean arraylists for whether sequence indices are active/inactive.
  ARRAYLST_T* phospho_status = arraylst_create();
  ARRAYLST_T* bg_status = arraylst_create();

  for (i = 0; i < arraylst_size(phospho_seqs); ++i) {
    BOOLEAN_T* status = mm_malloc(sizeof(STATUS_T));
    *status = ACTIVE;
    arraylst_add(status, phospho_status);
  }

  for (i = 0; i < arraylst_size(bg_seqs); ++i) {
    BOOLEAN_T* status = mm_malloc(sizeof(STATUS_T));
    *status = ACTIVE;
    arraylst_add(status, bg_status);
  }

  int* num_active = mm_malloc(sizeof(int));
  *num_active = arraylst_size(phospho_seqs);
  int* num_bg_active = mm_malloc(sizeof(int));
  *num_bg_active = arraylst_size(bg_seqs);

  // Initialize count matrices
  MATRIX_T* phospho_count = NULL;
  phospho_count = get_count_matrix(phospho_count, phospho_seqs, NULL, options, alph_letters, options.eliminate_repeats);
  MATRIX_T* bg_count = NULL;
  bg_count = get_count_matrix(bg_count, bg_seqs, NULL, options, alph_letters, options.eliminate_repeats);

  create_motif(phospho_seqs, bg_seqs, phospho_status, bg_status, phospho_count, bg_count, num_active, num_bg_active, mod_info->mod_name, mod_info, alph_letters, options, summary);
}

/**
 * For a given PSM file, we will add all the modifications and respective flanking acid
 * information into the mod table.
 */
static void add_prealigned_file_to_table(char* psm_filename,
                                         MOMO_OPTIONS_T options,
                                         SUMMARY_T* summary,
                                         ALPH_T* alph,
                                         const char* alph_letters) {

  int i;

  // open and prepare file for reading
  FILE * fp;
  char * line = NULL;
  size_t len = 0;
  ssize_t read;
  fp = fopen(psm_filename, "r");
  if (fp == NULL)
    exit(EXIT_FAILURE);

  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;

  // for each body line (PSM) inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
  // strip new line and make a copy
    line = strtok(line, "\n");

    if (strlen(line) != options.width) {
        die("Found a line with width != specified options width: %s. Strlen: %d, but specified width is: %d", line, strlen(line), options.width);
    }
    char* sequence = strdup(line);

    char* mod_name = mm_malloc(2);
    mod_name = strncpy(mod_name, line + options.width/2, 1);
    mod_name[1] = '\0';

    // update the mod_table
    if (!hash_lookup_str(mod_name, mod_table)) {
  
      MOD_INFO_T * currmodinfo = mm_malloc(sizeof(MOD_INFO_T));
  
      // Create and init an entry inside the mod table
      HASH_TABLE seq_table = (options.eliminate_repeats) ? hash_create(DATA_HASH_SIZE) : NULL;
      ARRAYLST_T * seq_array = arraylst_create();
      currmodinfo->mod_occurrences = 1;
      currmodinfo->seq_table = seq_table;
      currmodinfo->seq_array = seq_array;
      currmodinfo->motifinfos = arraylst_create();
      BOOLEAN_T* amino_acids = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN) * strlen(alph_letters));
      for (i = 0; i < strlen(alph_letters); ++i) {
        amino_acids[i] = false;
      }
      amino_acids[strchr(alph_letters, mod_name[0]) - alph_letters] = true;
      currmodinfo->amino_acids = amino_acids;

      // we are adding an entry to the hash table
      hash_insert_str_value(mod_name, (void *) currmodinfo, mod_table);

      HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);

      arraylst_add(hash_entry, mod_table_keys);

    } else {
      // Update the entry within the mod info
      HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
      MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
      currmodinfo->amino_acids[strchr(alph_letters, mod_name[0]) - alph_letters] = true;
      currmodinfo->mod_occurrences++;
    }

    add_mod(mod_table,
           sequence,
           options.width/2,
           mod_name,
           NULL,
           NULL,
           NULL,
           0,
           options,
           summary,
           TRUE);
  }

  // clean up
  myfree(line);
  fclose(fp);
  
}


/**
 * For a given Peptide-Spectrum Match (PSM) file, we will add all the modifications 
 * and respective flanking acid information into the mod table.
 */
static void add_PSM_file_to_table(char* psm_filename,
                              MOMO_OPTIONS_T options,
                              SUMMARY_T* summary,
                              SEQ_T** all_sequences,
                              int num_sequences,
                              ALPH_T* alph,
                              const char* alph_letters) {
  
  // open and prepare file for reading
  FILE * fp;
  char * line = NULL;
  size_t len = 0;
  ssize_t read;
  fp = fopen(psm_filename, "r");
  if (fp == NULL)
    exit(EXIT_FAILURE);
  
  // parse header to find the indices of required data
  int index_of_filter = -1;           // the tab-delimited index of filter;
  int index_of_sequence = -1;         // the tab-delimited index of column sequence
  int index_of_scan = -1;             // the tab-delimited index of scan;
  int index_of_protein = -1;          // the tab-delimited index of protein id;
  read = getline(&line, &len, fp);    // read the first line, this should be the header
  line = strtok(line, "\n");          // strip new line
  
  int i = 0;
  char *token;
  token = strtok(line, "\t");
  while(token != NULL) {
    if (strcmp(token, "sequence") == 0) {
      index_of_sequence = i;
    }
    if (options.filter && strcmp(token, options.filter_field) == 0) {
      index_of_filter = i;
    }
    if (strcmp(token, "scan") == 0) {
      index_of_scan = i;
    }
    if (strcmp(token, "protein id") == 0) {
      index_of_protein = i;
    }
    token = strtok(NULL, "\t");
    i++;
  }
  
  // ensure that input file has required columns
  if (index_of_sequence == -1) {
    die("Could not find a sequence column inside the psm file.");
  }
  if (index_of_scan == -1) {
    die("Could not find scan number inside the psm file.");
  }
  if (index_of_protein == -1) {
    die("Could not find a protein id column inside the psm file.");
  }
  if (options.filter && index_of_filter == -1) {
    die("Could not find the filter column inside the psm file.");
  }
  
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;
  
  // for each body line (PSM) inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line and make a copy
    line = strtok(line, "\n");
    
    char* sequence;
    char* filter_value;
    
    // These are currently not used.
    char* scan;
    char* protein_id;
    
    char* token;
    token = strtok(line, "\t");
    i = 0;
    while (token != NULL) {
      if (i == index_of_sequence) {
        sequence = token;
      }
      if (i == index_of_scan) {
        scan = strdup(token);
      }
      if (i == index_of_protein) {
        protein_id = strdup(token);
      }
      if (options.filter && i == index_of_filter) {
        filter_value = token;
      }
      token = strtok(NULL, "\t");
      i++;
    }
    
    // check whether or not this psm passes the filter threshold.
    BOOLEAN_T passes_threshold = check_filter_threshold(filter_value, options);
    
    // NOTE: mod_name = X[mod_mass] when we create a mod per aminoacid + mod pair,
    // and simply [mod_mass] when we create a single mod per mass.
    
    // we will now create a modless version of sequence, while:
    // 1. update mod_table / mod_table_keys. This is a hash table
    // mapping from mod_name => MOD_INFO_T.
    // 2. create an arraylist: This stores the mod_name of mods that pass the threshold
    // at the index they are located inside the modless string.
    
    size_t seq_len = strlen(sequence);
    char * modless = mm_malloc(seq_len + 1); // after the whileloop and final concatenation,
                                          // this will hold the modless sequence
    modless[0] = '\0';
    
    // initialize the array list, we will treat this as an array.
    ARRAYLST_T * mod_array = arraylst_create_sized(seq_len);
    for (i = 0; i < seq_len; i++) {
      arraylst_add(NULL, mod_array);
    }
    
    char* sequence_mod_copy = strdup(sequence);
    char* sequence_mod_iterator = sequence_mod_copy;
    char *ptr1 = strchr(sequence_mod_iterator, '[');
    char *ptr2 = strchr(sequence_mod_iterator, ']');
    
    // while mod has been found
    while (ptr1 && ptr2) {
      // find the length of the mod_name
      int mod_len = options.single_motif_per_mass ? ptr2-ptr1-1 : ptr2-ptr1;
      
      // create a copy of the mod_name
      char * mod_name = mm_malloc(mod_len + 1);
      if (options.single_motif_per_mass) {
        strncpy(mod_name, ptr1+1, mod_len);
      } else {
        strncpy(mod_name, ptr1-1, 1);
        strncpy(mod_name+1, ptr1+1, mod_len - 1);
      }
      mod_name[mod_len] = '\0';
      
      // update the modless sequence
      strncat(modless, sequence_mod_iterator, ptr1-sequence_mod_iterator);
      
      // update the mod_table
      if (!hash_lookup_str(mod_name, mod_table)) {
        
        MOD_INFO_T * currmodinfo = mm_malloc(sizeof(MOD_INFO_T));
        
        // Create and init an entry inside the mod table
        HASH_TABLE seq_table = (options.eliminate_repeats) ? hash_create(DATA_HASH_SIZE) : NULL;
        ARRAYLST_T * seq_array = arraylst_create();
        currmodinfo->mod_occurrences = 1;
        currmodinfo->seq_table = seq_table;
        currmodinfo->seq_array = seq_array;
        currmodinfo->motifinfos = arraylst_create();
        BOOLEAN_T* amino_acids = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN) * strlen(alph_letters));
        for (i = 0; i < strlen(alph_letters); ++i) {
          amino_acids[i] = false;
        }
        amino_acids[strchr(alph_letters, (ptr1-1)[0]) - alph_letters] = true;
        currmodinfo->amino_acids = amino_acids;
        
        // we are adding an entry to the hash table
        hash_insert_str_value(mod_name, (void *) currmodinfo, mod_table);
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
        arraylst_add(hash_entry, mod_table_keys);
      } else {
        // Update the entry within the mod info
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
        MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
        currmodinfo->amino_acids[strchr(alph_letters, (ptr1-1)[0]) - alph_letters] = true;
        currmodinfo->mod_occurrences++;
      }
      
      // store the mod at its proper index.
      arraylst_put(strlen(modless) - 1, mod_name, mod_array);
      
      //update
      sequence_mod_iterator = ptr2+1;
      ptr1 = strchr(sequence_mod_iterator, '[');
      ptr2 = strchr(sequence_mod_iterator, ']');
    }
    // add the remaining amino acids to the end of modless
    strncat(modless, sequence_mod_iterator, strlen(sequence_mod_iterator));
    
    // update the tables for each valid mod:
    for (i = 0; i < seq_len; i++) {
      if (arraylst_get(i, mod_array) != NULL) {
        add_mod(mod_table, modless, i, arraylst_get(i, mod_array), protein_id, scan, all_sequences, num_sequences, options, summary, passes_threshold);
      }
    }

    // clean up
    arraylst_destroy(free, mod_array);
    myfree(modless);
    myfree(sequence_mod_copy);
    
  }
  
  // clean up
  myfree(line);
  fclose(fp);

}

/**
 * For each mod inside the mod table that passes all the
 * filters specified by the user, create a motif.
 */
static void create_motifs(MOMO_OPTIONS_T options,
                         SUMMARY_T* summary,
                         SEQ_T** all_sequences,
                         int num_sequences,
                         ALPH_T* alph,
                         const char* alph_letters) {
  
  int i;
  
  // Get the mod table
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;
  
  // Initialize statistic counters.
  unsigned long num_mods = 0;
  unsigned long num_types = 0;
  unsigned long pass_mods = 0;
  unsigned long pass_types = 0;
  
  // For each mod inside the mod table
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    // Get the mod entry
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    mod_entry->mod_name = hash_get_entry_key(hash_entry);
    
    // Count the number of mods and mod types and add to overall counter
    unsigned long num_occurrences = mod_entry->mod_occurrences;
    num_mods += num_occurrences;
    num_types++;
    
    // For each passing mod, we will add to passing mod and mod type counter and create a motif
    unsigned long num_passing = arraylst_size(mod_entry->seq_array);
    if (num_passing >= options.min_occurrences) {
      // Increment counters
      pass_mods += num_passing;
      pass_types++;
      
      // Create motif
      if (options.algorithm == simple) {
        create_simple_motif(summary, options, mod_entry, alph_letters);
      } else if (options.algorithm == motifx) {
        create_motifx_motifs(summary, options, mod_entry, alph_letters, all_sequences, num_sequences);
      } /*else if (options.algorithm == meme) {
        char* arguments[] = {"meme", arraylst_get(0, options.psm_filenames), "-protein", "-oc", options.output_dirname, "-time", "18000", "-maxsize", "60000", "-mod", "zoops", "-nmotifs", options.nmotifs, "-minw", options.minw, "-maxw", options.maxw};
        meme_main(17, arguments, mod_entry->seq_array, options.width, options.eliminate_repeats);
//      meme nbtPhospho.fasta -protein -oc meme_out -time 18000 -maxsize 60000 -mod zoops -nmotifs 5 -minw 6 -maxw 50
        exit(EXIT_SUCCESS);
      }*/
      
      // Store the png filename for the motif.
/*      char * motif_file_name = mm_malloc(sizeof(hash_get_entry_key(hash_entry)) + 5);
      motif_file_name[0] = '\0';
      strncat(motif_file_name, hash_get_entry_key(hash_entry), strlen(hash_get_entry_key(hash_entry)));
      strncat(motif_file_name, ".png", 4);
      motif_file_name[strlen(hash_get_entry_key(hash_entry)) + 4] = '\0';
      mod_entry->motif_file_name = motif_file_name;*/
    }
  }
  
  summary->num_mod = num_mods;
  summary->num_modtype = num_types;
  summary->num_mod_passing = pass_mods;
  summary->num_modtype_passing = pass_types;
}

/**
 * Sets the background frequencies. If protein database is provided, will count the number of 
 * occurrences of each amino acid and normalize. Otherwise will use NRDB frequencies.
 */
static void initialize_background_frequencies(MOMO_OPTIONS_T options,
                                            SUMMARY_T* summary,
                                            SEQ_T** all_sequences,
                                            int num_sequences,
                                            const char* alph_letters) {
  int i;
  int j;
  
  ARRAY_T * bg_freqs = NULL;
  
  if (options.protein_database_filename) {
    bg_freqs = allocate_array(strlen(alph_letters));
    init_array(0.0, bg_freqs);
    
    for (i = 0; i < num_sequences; ++i) {
      char* currseq = get_raw_sequence(all_sequences[i]);
      for (j = 0; j < strlen(currseq); ++j) {
        if (strchr(alph_letters, currseq[j])) {
          int idx = strchr(alph_letters, currseq[j]) - alph_letters;
          if (idx >= 0) {
            set_array_item_defcheck(idx, get_array_item_defcheck(idx, bg_freqs) + 1, bg_freqs);
          }
        }
      }
    }
    normalize(0.0, bg_freqs);
  } else {
    bg_freqs = get_nrdb_frequencies(summary->alph, bg_freqs);
  }
  summary->bg_freqs = bg_freqs;
}

/**
 * Analyzes the Peptide-Spectrum Match (PSM) files, create motifs, and returns a summary
 * on the results
 */
static SUMMARY_T get_summary(MOMO_OPTIONS_T options) {
  int i;
  
  // Initialize the summary object
  SUMMARY_T summary;
  summary.hash_fasta_table = NULL;
  summary.hash_fasta_table_keys = NULL;
  HASH_TABLE mod_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * mod_table_keys = arraylst_create(); // hash table keys
  summary.mod_table = mod_table;
  summary.mod_table_keys = mod_table_keys;
  
  // Initalize the protein alphabet within summary
  ALPH_T* alph = alph_protein();
  summary.alph = alph;
  
  // If a protein database is provided, we will read it into
  // an array of sequences.
  SEQ_T** all_sequences = NULL;
  int num_sequences = 0;
  set_fasta_sequences(options.protein_database_filename, &all_sequences, alph, &num_sequences);
  
  // Get list of amino acids
  STR_T* alph_letters_string = str_create(MAX_ALPH_SIZE);
  const char* alph_letters = alph_string(summary.alph, alph_letters_string);
  
  // If a protein database is provided and the user specified to use
  // an O(1) lookup table to speed up the process of finding a peptide
  // within the protein database, we initialize the O(1) lookup table.
  if (options.hash_fasta && options.protein_database_filename) {
    create_hash_fasta(options, &summary, all_sequences, num_sequences);
  }
  
  // Initialize background frequencies
  initialize_background_frequencies(options, &summary, all_sequences, num_sequences, alph_letters);
  
  // For each psm file, we will add the information to a mod table. Each mod is hashed
  // to its mod entry.
  for (i = 0; i < arraylst_size(options.psm_filenames); ++i) {
    if (options.fg_filetype == prealigned) {
      add_prealigned_file_to_table((char*) arraylst_get(i, options.psm_filenames), options, &summary, alph, alph_letters);
//    } else if (options.fg_filetype == fasta) {
//      addFastaFileToTable((char*) arraylst_get(i, options.psm_filenames), options, &summary, alph, alph_letters);
    } else { // options.fg_filetype == psm
      add_PSM_file_to_table((char*) arraylst_get(i, options.psm_filenames), options, &summary, all_sequences, num_sequences, alph, alph_letters);
    }
  }
  
  // Using the mod table, we will generate frequencies and create motifs for each mod.
  create_motifs(options, &summary, all_sequences, num_sequences, alph, alph_letters);
  
  myfree(alph_letters);
  
  // Free up the memory used by sequences
  for (i = 0; i < num_sequences; ++i) {
    free_seq(all_sequences[i]);
  }
  if (all_sequences) {
    myfree(all_sequences);
  }
  
  return summary;
  
}

/*************************************************************************
 * Entry point for momo
 *************************************************************************/
int main(int argc, char *argv[]) {
  // Start timing
  clock_t start = clock(), diff;
  
  // Get command line arguments
  MOMO_OPTIONS_T options = process_momo_command_line(argc, argv);
  
  // Create directory for motifs to have a location
  create_directory(options);
  
  // Create motifs and obtain summary
  SUMMARY_T summary = get_summary(options);
  
  // Print results
  print_momo_results(options, summary);

  // Clean up.
  cleanup_options(options);
  cleanup_summary(summary);
  
  // Print timing
  diff = clock() - start;
  int msec = diff * 1000 / CLOCKS_PER_SEC;
//  printf("Time taken %d seconds %d milliseconds\n", msec/1000, msec%1000);
  
  return 0;
}
