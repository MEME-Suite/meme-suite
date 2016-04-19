/********************************************************************
 * PTM Portal
 ********************************************************************/

#define DEFINE_GLOBALS

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "alphabet.h"
#include "config.h"
#include "dir.h"
#include "fasta-io.h"
#include "ptm.h"
#include "ptm-output.h"
#include "heap.h"
// #include "filters/purge/purge.h"
#include "array-list.h"
#include "hash_table.h"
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

char* program_name = "ptm";
VERBOSE_T verbosity = NORMAL_VERBOSE;

/* local variables */
#define DATA_HASH_SIZE 100003


/***********************************************************************
 Free memory allocated in options processing
 ***********************************************************************/
static void cleanup_options(PTM_OPTIONS_T options) {
  myfree(options.command_line);
  myfree(options.html_path);
  myfree(options.text_path);
}

/***********************************************************************
 Process command line options
 ***********************************************************************/
static PTM_OPTIONS_T process_ptm_command_line(
                                                int argc,
                                                char* argv[]
                                                ) {
  
  PTM_OPTIONS_T options;
  
  // Define command line options.
  cmdoption const ptm_options[] = {
    {"filter", REQUIRED_VALUE},
    {"min-width", REQUIRED_VALUE},
    {"max-width", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"occurences", REQUIRED_VALUE},
    {"protein-database", REQUIRED_VALUE},
    {"purge", REQUIRED_VALUE},
    {"single-motif-per-mass", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE},
  };
  const int num_options = sizeof(ptm_options) / sizeof(cmdoption);
  
  // Define the usage message.
  options.usage =
  "Usage: ptm [options] <psm file>\n"
  "\n"
  "   Options:\n"
  "     --filter [field],[<|<=|=|>=|>],[threshold] (default no filter)\n"
  "     --min_width [positive odd integer <= max_width] (default 7)\n"
  "     --max_width [positive odd integer >= min_width] (default 7)\n"
  "     --o <output dir> (default=ptm_out)\n"
  "     --oc <output dir> (default=ptm_out)\n"
  "     --occurences [positive integer] (default 5)\n"
  "     --protein-database <protein fasta file> (default none)\n"
  "     --purge [positive integer, 0 for no purge] (default 150)\n"
  "     --single-motif-per-mass [T|F] (default F)\n"
  "     --verbosity [1|2|3|4] (default 2)\n"
  "     --version (print the version and exit)\n"
  "\n";
  
  int option_index = 0;
  
  /* Make sure various options are set to NULL or defaults. */
  options.protein_database_filename = NULL;
  options.command_line = NULL;
  options.psm_filename = NULL;
  options.output_dirname = "ptm_out";
  verbosity = 2;
  options.filter = FALSE;
  options.purge = TRUE;
  options.purge_threshold = 150;
  options.single_motif_per_mass = FALSE;
  options.min_width = 7;
  options.max_width = 7;
  options.occurences = 5;
  
  simple_setopt(argc, argv, num_options, ptm_options);
  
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
    if (strcmp(option_name, "filter") == 0){
      options.filter = TRUE;
      char * value = strdup(option_value);
      char * pch = strtok(value, ",");
      options.filter_field = pch;
      pch = strtok(NULL, ",");
      if (strcmp(pch, "<=") == 0) {
        options.filter_type = lteq;
      } else if (strcmp(pch, "<") == 0) {
        options.filter_type = lt;
      } else if (strcmp(pch, "=") == 0) {
        options.filter_type = eq;
      } else if (strcmp(pch, ">") == 0) {
        options.filter_type = gt;
      } else if (strcmp(pch, ">=") == 0) {
        options.filter_type = gteq;
      } else {
        die ("Error reading filter argument");
      }
      pch = strtok(NULL, ",");
      options.filter_threshold = atof(pch);
    }
    else if (strcmp(option_name, "min-width") == 0){
      options.min_width = atoi(option_value);
    }
    else if (strcmp(option_name, "max-width") == 0){
      options.max_width = atoi(option_value);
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
    else if (strcmp(option_name, "occurences") == 0){
      options.occurences = atoi(option_value);
    }
    else if (strcmp(option_name, "protein-database") == 0){
      options.protein_database_filename = option_value;
    }
    else if (strcmp(option_name, "purge") == 0){
      options.purge_threshold = atoi(option_value);
      options.purge = (options.purge_threshold > 0);
    }
    else if (strcmp(option_name, "single-motif-per-mass") == 0){
      if (!(strcmp(option_value, "T") == 0 || strcmp(option_value, "F") == 0)) {
        die("Error reading single-motif-per-mass");
      }
//      options.single_motif_per_mass = (strcmp(option_value, "T") == 0) ? TRUE : FALSE;
      options.single_motif_per_mass = (strcmp(option_value, "T") == 0);
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
    else if (strcmp(option_name, "version") == 0) {
      fprintf(stdout, VERSION "\n");
      exit(EXIT_SUCCESS);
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
  options.HTML_FILENAME = "ptm.html";
  options.TEXT_FILENAME = "ptm.txt";

  options.html_path = make_path_to_file(options.output_dirname, options.HTML_FILENAME);
  options.text_path = make_path_to_file(options.output_dirname, options.TEXT_FILENAME);
  
  return options;
  
}

static BOOLEAN_T checkFilterThreshold(char * valueStr, PTM_OPTIONS_T options) {
  if (!options.filter) {
    return true;
  } else {
    FILTERTYPE_T filter_type = options.filter_type;
    double filter_threshold = options.filter_threshold;
    double value = atof(valueStr);
    if (filter_type == lteq) {
      return (value <= filter_threshold);
    } else if (filter_type == lt) {
      return (value < filter_threshold);
    } else if (filter_type == eq) {
      return (value == filter_threshold);
    } else if (filter_type == gt) {
      return (value > filter_threshold);
    } else { // filter_type = gteq
      return (value >= filter_threshold);
    }
  }
}

static void printMod(FILE * tempfp, char * modless, int mod_index, char * mod_name, SEQ_T **all_sequences, int num_sequences, PTM_OPTIONS_T options) {
  int motifWidth = 7;
  int purgeWidth = 31;
  
  char * fasta = NULL;
  char * result;
  int i;
  for (i = 0; i < num_sequences; i++) {
    char * raw_sequence = get_raw_sequence(all_sequences[i]);
    result = strstr(raw_sequence, modless);
    if (result) {
      fasta = raw_sequence;
    }
  }
  if (!fasta) {
    fasta = modless;
  }
  
//  printf("fasta: %s\n", fasta);
  
  result = strstr(fasta, modless) + mod_index;
  int pos = result - fasta;
  int length = strlen(fasta) - pos;
  
  char purgeStr[purgeWidth];
  char motifStr[motifWidth];
  
  for (i = 0; i < purgeWidth; i++) {
    int idx = pos - ((purgeWidth / 2) - i);
    if (idx < 0 || idx > strlen(fasta) - 1) {
      purgeStr[i] = 'X';
    } else {
      purgeStr[i] = fasta[idx];
    }
  }
  
  for (i = 0; i < motifWidth; i++) {
    int idx = pos - ((motifWidth / 2) - i);
    if (idx < 0 || idx > strlen(fasta) - 1) {
      motifStr[i] = 'X';
    } else {
      motifStr[i] = fasta[idx];
    }
  }
  
  fprintf(tempfp, ">%s,%s\n", mod_name, motifStr);
  fprintf(tempfp, "%s\n\n", purgeStr);
}

static SUMMARY_T getSummary(PTM_OPTIONS_T options) {
  SUMMARY_T summary;
  // Read the FASTA file into an array of sequences.
  char* fasta_filename = options.protein_database_filename;
  SEQ_T **all_sequences;
  int num_sequences = 0;
  if (fasta_filename) {
    ALPH_T *alph = alph_protein();
    FILE *fasta_fp;
    fasta_fp = fopen(fasta_filename, "r");
    read_many_fastas(alph, fasta_fp, MAX_SEQ, &num_sequences, &all_sequences);
    
    fclose(fasta_fp);
  }
/*  printf("num sequences in fasta: %d\n", num_sequences);
  int i;
  for (i = 0; i < num_sequences; i++) {
    printf("seq: %s\n",get_raw_sequence(all_sequences[i]));
  }*/
  
  char* psm_filename = options.psm_filename;
  
  FILE * fp;
  char * line = NULL;
  size_t len = 0;
  ssize_t read;
  
  fp = fopen(psm_filename, "r");
  if (fp == NULL)
    exit(EXIT_FAILURE);
  
  int index_of_filter = -1;   // the tab-delimited index of filter;
  int index_of_sequence = -1; // the tab-delimited index of column sequence
  read = getline(&line, &len, fp); // read the first line, this should be the header
  line = strtok(line, "\n"); // strip new line
  
  // Find the index of sequence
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
    token = strtok(NULL, "\t");
    i++;
  }
  if (index_of_sequence == -1) {
    die("Could not find a sequence column inside the psm file.");
  }
  if (options.filter && index_of_filter == -1) {
    die("Could not find the filter column inside the psm file.");
  }
  
  FILE * tempfp = fopen(options.text_path, "w");
  
  // initialize hash table for original file
  HASH_TABLE original_mod_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * original_mod_table_keys = arraylst_create(); // hash table keys
  
  // for each body line inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line and make a copy
    line = strtok(line, "\n");
    char *linecopy = strdup(line);
    
    // obtain sequence and filter value. Note that this destroys line/linecopy
    char* sequence;
    sequence = strtok(line, "\t");
    for (i = 0; i < index_of_sequence; i++) {
      sequence = strtok(NULL, "\t");
    }
    
    char* filter_value;
    if (options.filter) {
      filter_value = strtok(linecopy, "\t");
      for (i = 0; i < index_of_filter; i++) {
        filter_value = strtok(NULL, "\t");
      }
    }
    
    // check whether or not this psm passes the threshold.
    BOOLEAN_T passesThreshold = checkFilterThreshold(filter_value, options);
    
    // NOTE: mod_name = X[mod_mass] when we create a mod per aminoacid + mod pair,
    // and simply mod_mass when we create a single mod per mass.
    
    // we will now create a modless version of sequence, while:
    // 1. update original_mod_table / original_mod_table_keys. This is a hash table
    // mapping from mod_name => # of occurences.
    // 2. create an arraylist: This stores the mod_name of mods that pass the threshold
    // at the index they are located inside the modless string.
    
    size_t seq_len = strlen(sequence);
    char * modless = malloc(seq_len + 1); // after the whileloop and final concatenation,
                                      // this will hold the modless sequence
    
    // initialize the array list, we will treat this as an array.
    ARRAYLST_T * mod_array = arraylst_create_sized(seq_len);
    for (i = 0; i < seq_len; i++) {
      arraylst_add(NULL, mod_array);
    }
    
    char *ptr1 = strchr(sequence, '[');
    char *ptr2 = strchr(sequence, ']');
    // while mod has been found
    while (ptr1 && ptr2) {
      // find the length of the mod_name
      int mod_len = options.single_motif_per_mass ? ptr2-ptr1-1 : ptr2-ptr1+2;
      
      // create a copy of the mod_name
      char * mod = malloc(mod_len + 1);
      strncpy(mod, options.single_motif_per_mass ? ptr1+1 : ptr1-1, mod_len);
      mod[mod_len] = '\0';
      
      // update the modless sequence
      strncat(modless, sequence, ptr1-sequence);
      
      // update the original_mod_table
      if (!hash_lookup_str(mod, original_mod_table)) {
        hash_insert_str_value(mod, (void *) 1, original_mod_table);
        // we are adding an entry to the hash table
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod, original_mod_table);
        arraylst_add(hash_entry, original_mod_table_keys);
      } else {
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod, original_mod_table);
        hash_set_entry_value(hash_get_entry_value(hash_entry) + 1, hash_entry);
      }
      
      // store the mod at its proper index.
      arraylst_put(strlen(modless) - 1, mod, mod_array);
      
      //update
      sequence = ptr2+1;
      ptr1 = strchr(sequence, '[');
      ptr2 = strchr(sequence, ']');
    }
    // add the end
    strncat(modless, sequence, strlen(sequence));
    
    // print out each valid mod:
    for (i = 0; i < seq_len; i++) {
      if (arraylst_get(i, mod_array) != NULL) {
        printMod(tempfp, modless, i, arraylst_get(i, mod_array), all_sequences, num_sequences, options);
      }
    }
  }
  
    
    
    // count the number of mods inside this sequence and add to hash table.
/*    char *ptr1 = strchr(sequence, '[');
    char *ptr2 = strchr(sequence, ']');
    while (ptr1 && ptr2) {
      int mod_len = options.single_motif_per_mass ? ptr2-ptr1-1 : ptr2-ptr1+2;
      char mod[mod_len+1];
      memcpy( mod, options.single_motif_per_mass ? ptr1+1 : ptr1-1, mod_len );
      mod[mod_len] = '\0';
      
      //      printf("mod: %s\n", mod);
      
      if (!hash_lookup_str(mod, mod_table)) {
        hash_insert_str_value(mod, (void *) 1, mod_table);
        
        // we are adding an entry to the hash table
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod, mod_table);
        arraylst_add(hash_entry, mod_table_keys);
      } else {
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod, mod_table);
        hash_set_entry_value(hash_get_entry_value(hash_entry) + 1, hash_entry);
      }
      //update
      sequence = ptr2+1;
      ptr1 = strchr(sequence, '[');
      ptr2 = strchr(sequence, ']');
    }
  }*/
  
  int num_mods = 0;
  int num_types = 0;
  
  for (i = 0; i < arraylst_size(original_mod_table_keys); i++) {
    num_mods += (int) hash_get_entry_value(arraylst_get(i, original_mod_table_keys));
//    printf("mod: %s", hash_get_entry_key(arraylst_get(i, original_mod_table_keys)));
    num_types++;
  }

  fclose(tempfp);
  
  fclose(fp);
  if (line)
    free(line);
  
  summary.num_mod = num_mods;
  summary.num_modtype = num_types;
  
//  printf("num mods: %d\n", summary.num_mod);
//  printf("num types: %d\n", summary.num_modtype);
  
  return summary;
  
}

/*************************************************************************
 * Entry point for ptm
 *************************************************************************/
int main(int argc, char *argv[]) {
  
  // Get command line arguments
  PTM_OPTIONS_T options = process_ptm_command_line(argc, argv);
  
  SUMMARY_T summary = getSummary(options);
  
  print_ptm_results(options, summary);
  
//  printf("num mods: %d\n", summary.num_mod);
//  printf("num types: %d\n", summary.num_modtype);
  
/*  char modarr[3];
  modarr[0] = 'A';
  modarr[1] = 'B';
  modarr[2] = 'C';
  
  printf("debug seg1");
  
  char mychar = modarr[1];
  
  printf("testing: %s\n", &mychar);
  
  HASH_TABLE mod_table = hash_create(DATA_HASH_SIZE);
  hash_insert_value("A", 5, (void *) 6, mod_table);
  hash_insert_value("B", 3, (void *) 4, mod_table);
  
  HASH_TABLE_ENTRY * hash_entry = hash_lookup("A", 5, mod_table);
  (hash_entry->value)++;
  
  int result = (int) hash_get_entry_value(hash_entry);
  printf("hash value obtained: %d\n", (int) hash_entry->value);
  printf("hash entries obtained: %d\n", mod_table->n_entries);*/
  
  // Clean up.
//  cleanup_options(options);
  
  return 0;
}


