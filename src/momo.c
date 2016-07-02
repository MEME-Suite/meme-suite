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

char* program_name = "make-momo-motifs";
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
      free(mod_entry->motif_file_name);
    }
    
    for (j = 0; j < arraylst_size(mod_entry->seq_array); ++j) {
      free_seq(mod_entry->seq_table == NULL ? arraylst_get(j, mod_entry->seq_array) : hash_get_entry_value(arraylst_get(j, mod_entry->seq_array)));
    }

    arraylst_destroy(NULL, mod_entry->seq_array);
    if (mod_entry->seq_table != NULL) {
      hash_destroy(mod_entry->seq_table);
    }
    free(mod_entry);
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
  "Usage: momo [options] <psm file>\n"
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
  options.psm_filename = NULL;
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
  
  // Must have psm file name
  if (argc != option_index + 1) {
    fprintf(stderr, "%s", options.usage);
    exit(EXIT_FAILURE);
  }
  // Record the command line
  options.command_line = get_command_line(argc, argv);
  
  // Record the input file names
  options.psm_filename = argv[option_index];
  
  // Set up path values for needed stylesheets and output files.
  options.HTML_FILENAME = "momo.html";
  options.TEXT_FILENAME = "momo.txt";
  
  options.html_path = make_path_to_file(options.output_dirname, options.HTML_FILENAME);
  options.text_path = make_path_to_file(options.output_dirname, options.TEXT_FILENAME);
  
  return options;
  
}

static BOOLEAN_T checkFilterThreshold(char * valueStr, MOMO_OPTIONS_T options) {
  if (!options.filter) {
    return true;
  } else {
    FILTERTYPE_T filter_type = options.filter_type;
    double filter_threshold = options.filter_threshold;
    double value = atof(valueStr);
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

static KMER_INFO_T* findFasta(SUMMARY_T* summary, MOMO_OPTIONS_T options, SEQ_T **all_sequences, int num_sequences, char* modless) {
  KMER_INFO_T* kmerinfo = malloc(sizeof(KMER_INFO_T));
  
  if (num_processed % 1000 == 0) {
//    printf("num processed: %d\n", num_processed);
  }
  num_processed++;
  // Use the hash table
    // 1. options.hash_fasta == true
    // 2. length of modless >= hash_fasta_width
  // Use linear search over all sequences
    // 1.
  // Use original sequence
    // If still null after all of the above.
  
  int i;
  int hash_fasta_width = options.hash_fasta_width;
  char* result = NULL;
  
  HASH_TABLE hash_fasta_table = summary->hash_fasta_table;
//  ARRAYLST_T hash_fasta_table_keys = summary->hash_fasta_table_keys;
  
//  printf("modless: %s\n", modless);
  
  if (options.hash_fasta && options.protein_database_filename && strlen(modless) >= hash_fasta_width) {
    char* subseq = malloc(hash_fasta_width + 1);
    strncpy(subseq, modless, hash_fasta_width);
    subseq[hash_fasta_width] = '\0';
//    printf("%s\n", subseq);
    
    HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(subseq, hash_fasta_table);
//    free(subseq);
    if (hash_entry) {
      ARRAYLST_T * firstlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
      
      int arrayidx;
      for (arrayidx = 0; arrayidx < arraylst_size(firstlist); arrayidx++) {
        KMER_LOC_T* firstkmer = (KMER_LOC_T*) arraylst_get(arrayidx, firstlist);
        BOOLEAN_T correctKmer = TRUE;
  //      printf("kmer: %d %d\n", firstkmer->seqidx, firstkmer->kmeridx);
        
        for (i = 1; i < strlen(modless) - hash_fasta_width + 1; ++i) {
//          subseq = malloc(hash_fasta_width + 1);
          strncpy(subseq, modless + i, hash_fasta_width);
          subseq[hash_fasta_width] = '\0';
          hash_entry = hash_lookup_str(subseq, hash_fasta_table);
//          free(subseq);
          if (hash_entry) {
            ARRAYLST_T * currlist = (ARRAYLST_T*) hash_get_entry_value(hash_entry);
    //        printf("%s\n", subseq);
            int j;
            BOOLEAN_T correctNextKmer = FALSE;
            for (j = 0; j < arraylst_size(currlist); ++j) {
              KMER_LOC_T* kmer = (KMER_LOC_T*) arraylst_get(j, currlist);
              if (kmer->seqidx == firstkmer->seqidx || kmer->kmeridx == firstkmer->kmeridx + j) {
                correctNextKmer = TRUE;
              }
    //          printf("kmer: %d %d\n", kmer->seqidx, kmer->kmeridx);
            }
            if (!correctNextKmer) {
              correctKmer = FALSE;
            }
          } else {
            correctKmer = FALSE;
          }
        }
        
        if (correctKmer) {
          kmerinfo->fasta = get_raw_sequence(all_sequences[firstkmer->seqidx]);
          kmerinfo->result = kmerinfo->fasta + firstkmer->kmeridx;
          free(subseq);
          return kmerinfo;
        }
      }
    }
    free(subseq);
  }
  
  for (i = 0; i < num_sequences; i++) {
    char * raw_sequence = get_raw_sequence(all_sequences[i]);
    result = strstr(raw_sequence, modless);
    if (result) {
      kmerinfo->fasta = raw_sequence;
      kmerinfo->result = strstr(kmerinfo->fasta, modless);
      return kmerinfo;
    }
  }
  
  kmerinfo->fasta = modless;
  kmerinfo->result = kmerinfo->fasta;
  return kmerinfo;
}

static void addMod(HASH_TABLE mod_table, char* modless, int mod_index, char* mod_name, char* protein_id, char* scan, SEQ_T **all_sequences, int num_sequences, MOMO_OPTIONS_T options, SUMMARY_T* summary, BOOLEAN_T passesThreshold) {
  
  MOD_INFO_T * modinfo = hash_get_entry_value(hash_lookup_str(mod_name, mod_table));
  
  int motifWidth = options.width;
  int eliminateRepeatWidth = options.eliminate_repeat_width;
  
  KMER_INFO_T* kmerinfo = findFasta(summary, options, all_sequences, num_sequences, modless);
  char * fasta = kmerinfo->fasta;
  char * result = kmerinfo->result + mod_index;
  int i;
/*  for (i = 0; i < num_sequences; i++) {
    char * raw_sequence = get_raw_sequence(all_sequences[i]);
    result = strstr(raw_sequence, modless);
    if (result) {
      fasta = raw_sequence;
    }
  }
  if (!fasta) {
    fasta = modless;
  }*/
  
//  result = strstr(fasta, modless) + mod_index;
  int pos = result - fasta;
  int length = strlen(fasta) - pos;
  
  char * eliminateRepeatStr = malloc(eliminateRepeatWidth + 1);
  char * motifStr = malloc(motifWidth + 1);
  
  for (i = 0; i < eliminateRepeatWidth; i++) {
    int idx = pos - ((eliminateRepeatWidth / 2) - i);
    if (idx < 0 || idx > strlen(fasta) - 1) {
      eliminateRepeatStr[i] = 'X';
    } else {
      eliminateRepeatStr[i] = fasta[idx];
    }
  }
  eliminateRepeatStr[eliminateRepeatWidth] = '\0';
  
  for (i = 0; i < motifWidth; i++) {
    int idx = pos - ((motifWidth / 2) - i);
    if (idx < 0 || idx > strlen(fasta) - 1) {
      motifStr[i] = 'X';
    } else {
      motifStr[i] = fasta[idx];
    }
  }
  motifStr[motifWidth] = '\0';
  
  SEQ_T * newsequence = allocate_seq("tempname", "tempdescription", 0, motifStr);
  if (options.eliminate_repeats) {
    if (!hash_lookup_str(eliminateRepeatStr, modinfo->seq_table) && passesThreshold) {
      hash_insert_str_value(eliminateRepeatStr, newsequence, modinfo->seq_table);
      HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(eliminateRepeatStr, modinfo->seq_table);
      arraylst_add(hash_entry, modinfo->seq_array);
    } else {
      free_seq(newsequence);
    }
  } else {
    if (passesThreshold) {
      arraylst_add(newsequence, modinfo->seq_array);
    }
  }
  
  free(eliminateRepeatStr);
  free(motifStr);
}

static void setFastaSequences(MOMO_OPTIONS_T options, SEQ_T*** all_sequences, ALPH_T* alph, int* num_sequences) {
  char* fasta_filename = options.protein_database_filename;
  if (fasta_filename) {
    FILE *fasta_fp;
    fasta_fp = fopen(fasta_filename, "r");
    read_many_fastas(alph, fasta_fp, MAX_SEQ, num_sequences, all_sequences);
    fclose(fasta_fp);
//    printf("number of sequences in protein database: %d\n", *num_sequences);
  }
}

static void createHashFasta(MOMO_OPTIONS_T options, SUMMARY_T* summary, SEQ_T** all_sequences, int num_sequences) {
  HASH_TABLE hash_fasta_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * hash_fasta_table_keys = arraylst_create(); // hash table keys
  int hash_fasta_width = options.hash_fasta_width;
  char * kmer = malloc(hash_fasta_width + 1);
  int i;
  for (i = 0; i < num_sequences; i++) {
    char * raw_sequence = get_raw_sequence(all_sequences[i]);
    int raw_sequence_length = strlen(raw_sequence);
    int j;
    for (j = 0; j < raw_sequence_length - hash_fasta_width + 1; ++j) {
      int k;
      for (k = 0; k < hash_fasta_width; ++k) {
        kmer[k] = raw_sequence[k + j];
      }
      kmer[hash_fasta_width] = '\0';
      KMER_LOC_T * kmerloc = malloc(sizeof(KMER_LOC_T));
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
  free(kmer);
  summary->hash_fasta_table = hash_fasta_table;
  summary->hash_fasta_table_keys = hash_fasta_table_keys;
/*  for (i = 0; i < arraylst_size(hash_fasta_table_keys); ++i) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, hash_fasta_table_keys);
    printf("key: %s\n", hash_get_entry_key(hash_entry));
    ARRAYLST_T * list = hash_get_entry_value(hash_entry);
    int j;
    for (j = 0; j < arraylst_size(list); ++j) {
      KMER_LOC_T * kmer = arraylst_get(j, list);
      printf("pair: %d,%d\n", kmer->seqidx, kmer->kmeridx);
    }
  }*/
}

static MATRIX_T* createMotif(MOMO_OPTIONS_T options, char* mod_name, MOD_INFO_T * modinfo, unsigned long num_sequences, ALPH_T* alph, char* aa_list) {
  MATRIX_T* freqs = allocate_matrix(options.width, strlen(aa_list));
  init_matrix(0.0, freqs);
  
  int i;
  for (i = 0; i < num_sequences; ++i) {
    SEQ_T * seqobject = options.eliminate_repeats ? hash_get_entry_value(arraylst_get(i, modinfo->seq_array)) : arraylst_get(i, modinfo->seq_array);
    char * raw_sequence = get_raw_sequence(seqobject);
    
    int j;
    for (j = 0; j < options.width; j++) {
      if (strchr(aa_list, raw_sequence[j])) {
        int aa_idx = strchr(aa_list, raw_sequence[j]) - aa_list;
        set_matrix_cell_defcheck(j, aa_idx, get_matrix_cell_defcheck(j, aa_idx, freqs) + 1.0, freqs);
      }
    }
  }
  
  normalize_rows(0.0, freqs);
  
  char* motif_file = malloc(strlen(options.output_dirname) + strlen(mod_name) + 2);
  motif_file[0] = '\0';
  strncat(motif_file, options.output_dirname, strlen(options.output_dirname));
  strncat(motif_file, "/", 1);
  strncat(motif_file, mod_name, strlen(mod_name));
  motif_file[strlen(options.output_dirname) + strlen(mod_name) + 1] = '\0';

  MOTIF_T* motif = allocate_motif(mod_name, "", alph, freqs, NULL);
  CL_create1(motif, FALSE, FALSE, "MOMO", motif_file, FALSE, TRUE);
  destroy_motif(motif);
  
  free(motif_file);
  
  return freqs;
}

static void createMotifs(MOMO_OPTIONS_T options, SUMMARY_T* summary, SEQ_T** all_sequences, int num_sequences, ALPH_T* alph) {
  
  // open and prepare file for reading
  char* psm_filename = options.psm_filename;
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
  
  // initialize hash table for original file
  HASH_TABLE mod_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * mod_table_keys = arraylst_create(); // hash table keys
  
  summary->mod_table = mod_table;
  summary->mod_table_keys = mod_table_keys;
  
  // for each body line inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line and make a copy
    line = strtok(line, "\n");
    
    char* sequence;
    char* filter_value;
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
    
    // check whether or not this psm passes the threshold.
    BOOLEAN_T passesThreshold = checkFilterThreshold(filter_value, options);
    
    // NOTE: mod_name = X[mod_mass] when we create a mod per aminoacid + mod pair,
    // and simply [mod_mass] when we create a single mod per mass.
    
    // we will now create a modless version of sequence, while:
    // 1. update original_mod_table / original_mod_table_keys. This is a hash table
    // mapping from mod_name => # of occurrences.
    // 2. create an arraylist: This stores the mod_name of mods that pass the threshold
    // at the index they are located inside the modless string.
    
    size_t seq_len = strlen(sequence);
    char * modless = malloc(seq_len + 1); // after the whileloop and final concatenation,
    modless[0] = '\0';
    // this will hold the modless sequence
    
    // initialize the array list, we will treat this as an array.
    ARRAYLST_T * mod_array = arraylst_create_sized(seq_len);
    for (i = 0; i < seq_len; i++) {
      arraylst_add(NULL, mod_array);
    }
    
    char* sequenceModCopy = strdup(sequence);
    char* sequenceModIterator = sequenceModCopy;
    char *ptr1 = strchr(sequenceModIterator, '[');
    char *ptr2 = strchr(sequenceModIterator, ']');
    // while mod has been found
    while (ptr1 && ptr2) {
      // find the length of the mod_name
      int mod_len = options.single_motif_per_mass ? ptr2-ptr1-1 : ptr2-ptr1;
      
      // create a copy of the mod_name
      char * mod_name = malloc(mod_len + 1);
      if (options.single_motif_per_mass) {
        strncpy(mod_name, ptr1+1, mod_len);
      } else {
        strncpy(mod_name, ptr1-1, 1);
        strncpy(mod_name+1, ptr1+1, mod_len - 1);
      }
//      strncpy(mod_name, options.single_motif_per_mass ? ptr1+1 : ptr1-1, mod_len);
      mod_name[mod_len] = '\0';
      // update the modless sequence
      strncat(modless, sequenceModIterator, ptr1-sequenceModIterator);
      
      // update the mod_table
      if (!hash_lookup_str(mod_name, mod_table)) {
        
        MOD_INFO_T * currmodinfo = malloc(sizeof(MOD_INFO_T));
        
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
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod_name, mod_table);
        MOD_INFO_T * currmodinfo = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
        currmodinfo->mod_occurrences++;
      }
      
      // store the mod at its proper index.
      arraylst_put(strlen(modless) - 1, mod_name, mod_array);
      
      //update
      sequenceModIterator = ptr2+1;
      ptr1 = strchr(sequenceModIterator, '[');
      ptr2 = strchr(sequenceModIterator, ']');
    }
    // add the end
    strncat(modless, sequenceModIterator, strlen(sequenceModIterator));
    
    // update the tables for each valid mod:
    for (i = 0; i < seq_len; i++) {
      if (arraylst_get(i, mod_array) != NULL) {
        addMod(mod_table, modless, i, arraylst_get(i, mod_array), protein_id, scan, all_sequences, num_sequences, options, summary, passesThreshold);
      }
    }
 
    arraylst_destroy(free, mod_array);
    free(modless);
    free(sequenceModCopy);
    
  }
  
  free(line);
  fclose(fp);

  unsigned long num_mods = 0;
  unsigned long num_types = 0;
  unsigned long pass_mods = 0;
  unsigned long pass_types = 0;
  
  char* aa_list = malloc(strlen(alph->symbols) - 4);
  strncpy(aa_list, alph->symbols + 1, strlen(alph->symbols) - 5);
  aa_list[strlen(alph->symbols) - 5] = '\0';
  
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    unsigned long num_occurrences = mod_entry->mod_occurrences;
    num_mods += num_occurrences;
    num_types++;
    unsigned long num_passing = arraylst_size(mod_entry->seq_array);
    if (num_passing >= options.min_occurrences) {
      pass_mods += num_passing;
      pass_types++;
      mod_entry->freqs = createMotif(options, hash_get_entry_key(hash_entry), mod_entry, num_passing, alph, aa_list);
      
      char * motif_file_name = malloc(sizeof(hash_get_entry_key(hash_entry)) + 5);
      motif_file_name[0] = '\0';
      strncat(motif_file_name, hash_get_entry_key(hash_entry), strlen(hash_get_entry_key(hash_entry)));
      strncat(motif_file_name, ".png", 4);
      motif_file_name[strlen(hash_get_entry_key(hash_entry)) + 4] = '\0';
      
      mod_entry->motif_file_name = motif_file_name;
    }
  }
  
  free(aa_list);
  
  summary->num_mod = num_mods;
  summary->num_modtype = num_types;
  summary->num_mod_passing = pass_mods;
  summary->num_modtype_passing = pass_types;
//  printf("num mod: %lu, num type: %lu, num pass: %lu, num passtype: %lu\n", num_mods, num_types, pass_mods, pass_types);
}

static SUMMARY_T getSummary(MOMO_OPTIONS_T options) {
  SUMMARY_T summary;
  summary.hash_fasta_table = NULL;
  summary.hash_fasta_table_keys = NULL;
  
  // Read the FASTA file into an array of sequences.
  ALPH_T* alph = alph_protein();
  SEQ_T** all_sequences = NULL;
  int num_sequences = 0;
  
  setFastaSequences(options, &all_sequences, alph, &num_sequences);
  if (options.hash_fasta && options.protein_database_filename) {
    createHashFasta(options, &summary, all_sequences, num_sequences);
  }
  summary.alph = alph;
  
  char* alph_letters = alph->symbols + 1;
  ARRAY_T * bgfreqs = NULL;
  int i;
  int j;
  
  if (options.protein_database_filename) {
    bgfreqs = allocate_array(strlen(alph_letters) - 4);
    init_array(0.0, bgfreqs);
    
    for (i = 0; i < num_sequences; ++i) {
      char* currseq = get_raw_sequence(all_sequences[i]);
      for (j = 0; j < strlen(currseq); ++j) {
        int idx = strchr(alph_letters, currseq[j]) - alph_letters;
        if (idx < strlen(alph_letters) - 4) {
          set_array_item_defcheck(idx , get_array_item_defcheck(idx, bgfreqs) + 1, bgfreqs);
        }
      }
    }
    normalize(0.0, bgfreqs);
  } else {
    bgfreqs = get_nrdb_frequencies(alph, bgfreqs);
  }
  summary.bgfreqs = bgfreqs;
  
  // Read in PSM file to generate file for purging, update summary.
  createMotifs(options, &summary, all_sequences, num_sequences, alph);
  
  for (i = 0; i < num_sequences; ++i) {
    free_seq(all_sequences[i]);
  }
  if (all_sequences) {
    free(all_sequences);
  }
  
  return summary;
  
}

/*************************************************************************
 * Entry point for momo
 *************************************************************************/
int main(int argc, char *argv[]) {
  clock_t start = clock(), diff;
  
  // Get command line arguments
  MOMO_OPTIONS_T options = process_momo_command_line(argc, argv);
//  printf("hashing fasta: %s\n", options.hash_fasta ? "true" : "false");
  
  create_directory(options);
  
  SUMMARY_T summary = getSummary(options);
  
  print_momo_results(options, summary);

  // Clean up.
  cleanup_options(options);
  cleanup_summary(summary);
  
  diff = clock() - start;
  
  int msec = diff * 1000 / CLOCKS_PER_SEC;
//  printf("Time taken %d seconds %d milliseconds\n", msec/1000, msec%1000);
  
  return 0;
}
