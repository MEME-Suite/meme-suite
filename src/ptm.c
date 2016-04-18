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

static SUMMARY_T countMods(PTM_OPTIONS_T options, BOOLEAN_T clean) {
  SUMMARY_T summary;
  char* psm_filename = options.psm_filename;
  
  FILE * fp;
  char * line = NULL;
  size_t len = 0;
  ssize_t read;
  
  fp = fopen(psm_filename, "r");
  if (fp == NULL)
    exit(EXIT_FAILURE);
  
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
    token = strtok(NULL, "\t");
    i++;
  }
  if (index_of_sequence == -1) {
    die("Could not find a sequence column inside the psm file.");
  }
  
//  int num_mods = 0;
  
  HASH_TABLE mod_table = hash_create(DATA_HASH_SIZE);	// hash table of mods
  ARRAYLST_T * mod_table_keys = arraylst_create(); // hash table keys
  
  // for each body line inside the file:
  while ((read = getline(&line, &len, fp)) != -1) {
    // strip new line
    line = strtok(line, "\n");
    // obtain sequence
    char* sequence = NULL;
    char* sequence2 = NULL;
    sequence = strtok(line, "\t");
    for (int i = 0; i < index_of_sequence; i++) {
      sequence = strtok(NULL, "\t");
    }
    sequence2 = strtok(line, "\t");
    for (i = 0; i < index_of_sequence; i++) {
      sequence2 = strtok(NULL, "\t");
    }
    
    // count the number of mods inside this sequence and add to hash table.
    char *ptr1 = strchr(sequence, '[');
    char *ptr2 = strchr(sequence, ']');
    while (ptr1 && ptr2) {
      int mod_len = options.single_motif_per_mass ? ptr2-ptr1-1 : ptr2-ptr1+2;
      char mod[mod_len+1];
      memcpy( mod, options.single_motif_per_mass ? ptr1+1 : ptr1-1, mod_len );
      mod[mod_len] = '\0';
      
//      printf("mod: %s\n", mod);
      
      if (!hash_lookup_str(mod, mod_table)) {
        // create a new array list holding the sequence this mod is from.
        ARRAYLST_T * origin_sequences = arraylst_create();
        arraylst_add(sequence2, origin_sequences);
        hash_insert_str_value(mod, (void *) origin_sequences, mod_table);
        
        // we are adding an entry to the hash table
        HASH_TABLE_ENTRY * hash_entry = hash_lookup_str(mod, mod_table);
        arraylst_add(hash_entry, mod_table_keys);
      } else {
        arraylst_add(sequence2, hash_get_entry_value(hash_lookup_str(mod, mod_table)));
      }
//      num_mods++;
      //update
      sequence = ptr2+1;
      ptr1 = strchr(sequence, '[');
      ptr2 = strchr(sequence, ']');
    }
  }
  
  int num_mods = 0;
  int num_types = 0;
  
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    ARRAYLST_T * origin_sequences = hash_get_entry_value(arraylst_get(i, mod_table_keys));
    int occ = arraylst_size(origin_sequences);
    // if this is a valid mod
    if (clean || occ >= options.occurences) {
      num_mods += occ;
      num_types++;
    }
  }
  
//  printf("number of mods in file: %d\n", num_mods);
//  HASH_TABLE_ENTRY * hash_entry = hash_lookup_str("79.9", mod_table);
//  printf("hash value obtained: %d\n", (int) hash_entry->value);
//  printf("hash entries obtained: %d\n", arraylst_size(mod_table_keys));
  
//  printf("num mods: %d\n", num_mods);
//  printf("num types: %d\n", num_types);
  
  
//  HASH_TABLE_ENTRY **table = mod_table->table;
//  HASH_TABLE_ENTRY hash_entry = (*table)[0];
//  printf("value: %d\n", (int) hash_entry.value);
  
/*  for (i = 0; i < mod_table->n_entries; ++i) {
    HASH_TABLE_ENTRY * hash_entry = mod_table->table[i];
//    printf("key: %s, value: %d\n", hash_entry->key1, (int) hash_entry->value);
    printf("value: %d\n", (int) hash_entry->value);
  }*/
  
  fclose(fp);
  if (line)
    free(line);
  
  summary.num_mod = num_mods;
  summary.num_modtype = num_types;
  
  printf("num mods: %d\n", summary.num_mod);
  printf("num types: %d\n", summary.num_modtype);
  
  return summary;
}

static SUMMARY_T getSummary(PTM_OPTIONS_T options) {
//  countMods(options, summary, TRUE);
  
  // purge protein database if required, note that this will overwrite the database file.
  if (options.protein_database_filename && options.purge) {
  }
//  printf("protein database: %s\n", options.protein_database_filename ? "yes" : "no");
//  printf("purge: %s\n", options.purge ? "yes" : "no");
  
  /*
   int num_mod;                          // Number of Modifications
   int num_modtype;                      // Number of Types of Modification
   int num_mod_passing;                  // Number of Modifications After Filtering
   int num_modtype_passing;              // Number of Types of Modifications After Filtering
   */
  
//  printf("num mods: %d\n", summary.num_mod);
//  printf("num types: %d\n", summary.num_modtype);
  
  return countMods(options, TRUE);

}

/*************************************************************************
 * Entry point for ptm
 *************************************************************************/
int main(int argc, char *argv[]) {
  
  // Get command line arguments
  PTM_OPTIONS_T options = process_ptm_command_line(argc, argv);
  
  SUMMARY_T summary = getSummary(options);
  
  print_ptm_results(options, summary);
  
  printf("num mods: %d\n", summary.num_mod);
  printf("num types: %d\n", summary.num_modtype);
  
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


