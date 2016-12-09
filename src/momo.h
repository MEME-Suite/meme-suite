#ifndef MAKE_MOMO_MOTIFS_H
#define MAKE_MOMO_MOTIFS_H

#include "alphabet.h"
#include "array-list.h"
#include "projrel.h"
#include "string-list.h"
#include "utils.h"
#include "hash_table.h"

static const int MAX_ALPH_SIZE = 100;

// Structure for tracking momo command line parameters.
typedef enum filtertype {
  le,                                 // <=
  lt,                                   // <
  eq,                                   // =
  gt,                                   // >
  ge                                  // >=
} FILTERTYPE_T;


// Structure for tracking momo command line parameters.
typedef struct options {
  BOOLEAN_T allow_clobber;              // Allow overwritting of files in output directory.
  
  ARRAYLST_T* psm_filenames;            // List of filenames containg psms.
  char* protein_database_filename;      // Name of file file containg protein fasta database.
  BOOLEAN_T filter;                     // Filter?
  char* filter_field;                   // Field to filter on
  FILTERTYPE_T filter_type;             // Type to filter
  double filter_threshold;              // Threshold to Filter on
  int min_occurrences;                  // Number of Occurrences
  int width;                            // Motif Width
  BOOLEAN_T single_motif_per_mass;      // Create a single motif per mass ?
  BOOLEAN_T eliminate_repeats;          // Eliminate Repeats ?
  int eliminate_repeat_width;           // Eliminate Repeat length
  
  char* command_line;                   // Full command line
  char* output_dirname;                 // Name of the output directory
  
  char *html_path;                      // Path to MOMO HTML output file
  char *text_path;                      // Path to MOMO plain-text output file
  
  const char* HTML_FILENAME;            // Name of HTML output file.
  const char* TEXT_FILENAME;            // Name of plain-text output file.
  
  const char* usage;                    // Usage statment
  
  BOOLEAN_T hash_fasta;                 // Use a O(1) lookup table on protein database to speed up search
  int hash_fasta_width;                 // Kmer length used for O(1) lookup table
  
} MOMO_OPTIONS_T;

// Structure for tracking summary of results
typedef struct summary {
  unsigned long num_mod;                          // Number of Modifications
  unsigned long num_modtype;                      // Number of Types of Modification
  unsigned long num_mod_passing;                  // Number of Modifications After Filtering
  unsigned long num_modtype_passing;              // Number of Types of Modifications After Filtering
  HASH_TABLE mod_table;                           // Hashes mod name to a modinfo struct
  ARRAYLST_T * mod_table_keys;                    // Arraylist containing pointers to mod_table key entries
  HASH_TABLE hash_fasta_table;                    // O(1) lookup table for sequences in protein database
  ARRAYLST_T * hash_fasta_table_keys;             // Arraylist containing pointers to hash_fasta_table key enetries
  ALPH_T * alph;                                  // Alphabet Used
  ARRAY_T * bgfreqs;                              // Background frequencies (from protein database if provided)
} SUMMARY_T;

// Structure containing information for a given mod type
typedef struct modinfo {
  unsigned long mod_occurrences;                  // Number of times this mod occurs in the file
  ARRAYLST_T * seq_array;                         // If eliminate repeats, then this will be the keys
                                                  //   for seq_table. Otherwise, it is a list of sequences
  HASH_TABLE seq_table;                           // If eliminate repeats, will hash from char* representation
                                                  //   for sequences of length eliminate_repeats to respective
                                                  //   sequences.
  MATRIX_T * freqs;                               // Frequency for this mod
  char* motif_file_name;                          // Filename for this mod
} MOD_INFO_T;

// Structure for hash_fasta. seqidx represents the index of the the sequence within the protein database. kmeridx
// represents the index of the kmer within the sequence.
typedef struct kmerloc {
  int seqidx;                                     // Index of within FASTA file
  int kmeridx;                                    // Index of the kmer within sequence
} KMER_LOC_T;

// Structure containing the results of searching up a peptide within
typedef struct kmerinfo {
  char * protein;                                 // pointer to the protein (if no protein database is specified,
                                                  // then it will just point to the peptide)
  char * peptide;                                 // a pointer to the location within protein where the peptide starts
} KMER_INFO_T;

#endif
