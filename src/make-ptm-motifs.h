#ifndef MAKE_PTM_MOTIFS_H
#define MAKE_PTM_MOTIFS_H

#include "alphabet.h"
#include "array-list.h"
#include "projrel.h"
#include "string-list.h"
#include "utils.h"
#include "hash_table.h"

// Structure for tracking ptm command line parameters.
typedef enum filtertype {
  le,                                 // <=
  lt,                                   // <
  eq,                                   // =
  gt,                                   // >
  ge                                  // >=
} FILTERTYPE_T;


// Structure for tracking ptm command line parameters.
typedef struct options {
  BOOLEAN_T allow_clobber;              // Allow overwritting of files in output directory.
  
  char* psm_filename;                   // Name of file containg psms.
  char* protein_database_filename;      // Name of file file containg protein fasta database.
  BOOLEAN_T filter;                          // Filter?
  char* filter_field;                   // Field to filter on
  FILTERTYPE_T filter_type;             // Type to filter
  double filter_threshold;              // Threshold to Filter on
  int min_occurences;                   // Number of Occurences
  int width;                            // Motif Width
  BOOLEAN_T single_motif_per_mass;           // Create a single motif per mass ?
  BOOLEAN_T eliminate_repeats;               // Eliminate Repeats ?
  int eliminate_repeat_width;                // Eliminate Repeat length
  
  char* command_line;                   // Full command line
  char* output_dirname;                 // Name of the output directory
  
  char *html_path;                      // Path to PTM HTML output file
  char *text_path;                      // Path to PTM plain-text output file
  
  const char* HTML_FILENAME;            // Name of HTML output file.
  const char* TEXT_FILENAME;            // Name of plain-text output file.
  
  const char* usage; // Usage statment
  
} PTM_OPTIONS_T;

// Structure for tracking summary of results
typedef struct summary {
  unsigned long num_mod;                          // Number of Modifications
  unsigned long num_modtype;                      // Number of Types of Modification
  unsigned long num_mod_passing;                  // Number of Modifications After Filtering
  unsigned long num_modtype_passing;              // Number of Types of Modifications After Filtering
  HASH_TABLE mod_table;                           // Hashes mod name to a modinfo strcut
  ARRAYLST_T * mod_table_keys;                    // Arraylist containing pointers to mod_table key entries
  ALPH_T * alph;                                  // Alphabet Used
  ARRAY_T * bgfreqs;                              // Background frequencies (from protein database if provided)
} SUMMARY_T;

// Structure containing information for a given mod type
typedef struct modinfo {
  unsigned long mod_occurrences;                  // Number of times this mod occurs in the file
  ARRAYLST_T * seq_array;                         // If eliminate repeats, then this will be the keys
                                                  //   for seq_table. Otherwise, it is a list of sequences
  HASH_TABLE seq_table;                         // If eliminate repeats, will hash from char* representation
                                                  //   for sequences of length eliminate_repeats to respective
                                                  //   sequences.
  MATRIX_T * freqs;
  char* motif_file_name;
} MOD_INFO_T;



#endif
