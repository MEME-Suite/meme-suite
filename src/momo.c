/********************************************************************
 * MOMO Portal
 ********************************************************************/

#define DEFINE_GLOBALS

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
#include <time.h>

char* program_name = "momo";
VERBOSE_T verbosity = NORMAL_VERBOSE;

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
  free_array(summary.bgfreqs);
  int i;
  int j;
  for (i = 0; i < arraylst_size(summary.mod_table_keys); ++i) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, summary.mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    
    unsigned long num_passing = arraylst_size(mod_entry->seq_array);
    if (mod_entry->freqs) {
      free_matrix(mod_entry->freqs);
    }
    if (mod_entry->motif_file_name) {
      myfree(mod_entry->motif_file_name);
    }
    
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

/***********************************************************************
 Process command line options
 ***********************************************************************/
static MOMO_OPTIONS_T process_momo_command_line(
                                              int argc,
                                              char* argv[]
                                              ) {
  
  MOMO_OPTIONS_T options;
  
  // Define command line options.
  cmdoption const momo_options[] = {
    {"eliminate-repeats", REQUIRED_VALUE},
    {"filter", REQUIRED_VALUE},
    {"hash-fasta", REQUIRED_VALUE},
    {"min-occurrences", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"protein-database", REQUIRED_VALUE},
    {"single-motif-per-mass", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
    {"width", REQUIRED_VALUE},
  };
  const int num_options = sizeof(momo_options) / sizeof(cmdoption);
  
  // Define the usage message.
  options.usage =
  "Usage: momo [options] <list of psm files>\n"
  "\n"
  "   Options:\n"
  "     --eliminate-repeats [positive odd integer or 0 for no elimination] (default 7)\n"
  "     --filter [field],lt|le|eq|ge|gt,[threshold] (default no filter)\n"
  "     --hash-fasta [positive integer. 0 for linear search] (default 6)\n"
  "     --min-occurrences [positive integer] (default 5)\n"
  "     --o <output dir> (default=momo_out)\n"
  "     --oc <output dir> (default=momo_out)\n"
  "     --protein-database <protein fasta file> (default none)\n"
  "     --single-motif-per-mass T|F (default F)\n"
  "     --verbosity 1|2|3|4 (default 2)\n"
  "     --version (print the version and exit)\n"
  "     --width [positive odd integer] (default 7)\n"
  "\n";
  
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
  options.min_occurrences = 5;
  options.hash_fasta = TRUE;
  options.hash_fasta_width = 6;
  
  simple_setopt(argc, argv, num_options, momo_options);
  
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
    if (strcmp(option_name, "eliminate-repeats") == 0) {
      options.eliminate_repeat_width = atoi(option_value);
      options.eliminate_repeats = (options.eliminate_repeat_width > 0);
      if (options.eliminate_repeats && options.eliminate_repeat_width % 2 != 1) {
        die("Eliminate-repeats must be odd or 0.");
      }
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
    else if (strcmp(option_name, "min-occurrences") == 0){
      options.min_occurrences = atoi(option_value);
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
    else if (strcmp(option_name, "single-motif-per-mass") == 0){
      if (!(strcmp(option_value, "T") == 0 || strcmp(option_value, "F") == 0)) {
        die("Error reading single-motif-per-mass");
      }
      options.single_motif_per_mass = (strcmp(option_value, "T") == 0);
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
      if (options.width % 2 != 1) {
        die("Width must be odd");
      }
    }
  }
  
  // Must have peptide-spectrum-match (psm) file name
  if (argc < option_index + 1) {
    fprintf(stderr, "%s", options.usage);
    exit(EXIT_FAILURE);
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
  
  // Create eliminateRepeatStr and motifStr. This is the mod
  // along with its flanking amino acids for the respective length.
  char * eliminate_repeat_str = mm_malloc(eliminate_repeat_width + 1);
  char * motif_str = mm_malloc(motif_width + 1);
  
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
    } else {
      motif_str[i] = protein[idx];
    }
  }
  motif_str[motif_width] = '\0';
  
  // Store the sequence.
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
  
  // Clean Up
  myfree(eliminate_repeat_str);
  myfree(motif_str);
}

/**
 * If a protein database is provided, we will parse the sequences
 */
static void set_fasta_sequences(MOMO_OPTIONS_T options,
                              SEQ_T*** all_sequences,
                              ALPH_T* alph,
                              int* num_sequences) {
  char* fasta_filename = options.protein_database_filename;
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
static MATRIX_T* create_motif(MOMO_OPTIONS_T options,
                             char* mod_name,
                             MOD_INFO_T * modinfo,
                             unsigned long num_sequences,
                             ALPH_T* alph,
                             const char* aa_list) {
  int i;
  int j;
  
  // Create the frequency matrix
  MATRIX_T* freqs = allocate_matrix(options.width, strlen(aa_list));
  init_matrix(0.0, freqs);

  for (i = 0; i < num_sequences; ++i) {
    SEQ_T* seqobject = options.eliminate_repeats ? hash_get_entry_value(arraylst_get(i, modinfo->seq_array)) : arraylst_get(i, modinfo->seq_array);
    char* raw_sequence = get_raw_sequence(seqobject);
    
    for (j = 0; j < options.width; j++) {
      if (strchr(aa_list, raw_sequence[j])) {
        int aa_idx = strchr(aa_list, raw_sequence[j]) - aa_list;
        set_matrix_cell_defcheck(j, aa_idx, get_matrix_cell_defcheck(j, aa_idx, freqs) + 1.0, freqs);
      }
    }
  }
  
  normalize_rows(0.0, freqs);
  
  // Create the motif
  char* motif_file = mm_malloc(strlen(options.output_dirname) + strlen(mod_name) + 2);
  motif_file[0] = '\0';
  strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
  strncat(motif_file, "/", 1);
  strncat(motif_file, mod_name, strlen(mod_name));
  motif_file[strlen(options.output_dirname) + strlen(mod_name) + 1] = '\0';

  MOTIF_T* motif = allocate_motif(mod_name, "", alph, freqs, NULL);
  CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
  
  // Cleanup
  destroy_motif(motif);
  myfree(motif_file);
  
  return freqs;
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
                              ALPH_T* alph) {
  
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
        currmodinfo->freqs = NULL;
        currmodinfo->motif_file_name = NULL;
        
        // we are adding an entry to the hash table
        hash_insert_str_value(mod_name, (void *) currmodinfo, mod_table);
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
        arraylst_add(hash_entry, mod_table_keys);
      } else {
        // Update the entry within the mod info
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
        MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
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
                         ALPH_T* alph) {

  int i;
  
  // Get the mod table
  HASH_TABLE mod_table = summary->mod_table;
  ARRAYLST_T * mod_table_keys = summary->mod_table_keys;
  
  // Initialize statistic counters.
  unsigned long num_mods = 0;
  unsigned long num_types = 0;
  unsigned long pass_mods = 0;
  unsigned long pass_types = 0;
  
  // Get list of amino acids
  STR_T* alph_letters_string = str_create(MAX_ALPH_SIZE);
  const char* alph_letters = alph_string(summary->alph, alph_letters_string);
  
  // For each mod inside the mod table
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    // Get the mod entry
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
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
      mod_entry->freqs = create_motif(options, hash_get_entry_key(hash_entry), mod_entry, num_passing, alph, alph_letters);
      
      // Store the png filename for the motif.
      char * motif_file_name = mm_malloc(sizeof(hash_get_entry_key(hash_entry)) + 5);
      motif_file_name[0] = '\0';
      strncat(motif_file_name, hash_get_entry_key(hash_entry), strlen(hash_get_entry_key(hash_entry)));
      strncat(motif_file_name, ".png", 4);
      motif_file_name[strlen(hash_get_entry_key(hash_entry)) + 4] = '\0';
      mod_entry->motif_file_name = motif_file_name;
    }
  }
  
  myfree(alph_letters);
  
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
                                            int num_sequences) {
  int i;
  int j;
  
  STR_T* alph_letters_string = str_create(MAX_ALPH_SIZE);
  const char* alph_letters = alph_string(summary->alph, alph_letters_string);
  
  ARRAY_T * bgfreqs = NULL;
  
  if (options.protein_database_filename) {
    bgfreqs = allocate_array(strlen(alph_letters));
    init_array(0.0, bgfreqs);
    
    for (i = 0; i < num_sequences; ++i) {
      char* currseq = get_raw_sequence(all_sequences[i]);
      for (j = 0; j < strlen(currseq); ++j) {
        int idx = strchr(alph_letters, currseq[j]) - alph_letters;
        if (idx < strlen(alph_letters)) {
          set_array_item_defcheck(idx , get_array_item_defcheck(idx, bgfreqs) + 1, bgfreqs);
        }
      }
    }
    normalize(0.0, bgfreqs);
  } else {
    bgfreqs = get_nrdb_frequencies(summary->alph, bgfreqs);
  }
  summary->bgfreqs = bgfreqs;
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
  set_fasta_sequences(options, &all_sequences, alph, &num_sequences);
  
  // If a protein database is provided and the user specified to use
  // an O(1) lookup table to speed up the process of finding a peptide
  // within the protein database, we initialize the O(1) lookup table.
  if (options.hash_fasta && options.protein_database_filename) {
    create_hash_fasta(options, &summary, all_sequences, num_sequences);
  }
  
  // Initialize background frequencies
  initialize_background_frequencies(options, &summary, all_sequences, num_sequences);
  
  // For each psm file, we will add the information to a mod table. Each mod is hashed
  // to its mod entry.
  for (i = 0; i < arraylst_size(options.psm_filenames); ++i) {
    add_PSM_file_to_table((char*) arraylst_get(i, options.psm_filenames), options, &summary, all_sequences, num_sequences, alph);
  }
  
  // Using the mod table, we will generate frequencies and create motifs for each mod.
  create_motifs(options, &summary, all_sequences, num_sequences, alph);
  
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
