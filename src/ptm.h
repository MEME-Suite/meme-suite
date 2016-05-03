#ifndef PTM_H
#define PTM_H

#include "alphabet.h"
#include "array-list.h"
#include "projrel.h"
#include "string-list.h"
#include "utils.h"

// Structure for tracking ptm command line parameters.
typedef enum filtertype {
  lteq,                                 // <=
  lt,                                   // <
  eq,                                   // =
  gt,                                   // >
  gteq                                  // >=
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
  int occurences;                   // Number of Occurences
  int min_width;                        // Minimum Width
  int max_width;                        // Maximum Width
  BOOLEAN_T single_motif_per_mass;           // Create a single motif per mass ?
  BOOLEAN_T purge;                        // Purge?
  char* purge_threshold;                  // Purge Threshold
  
  char* command_line;                   // Full command line
  char* output_dirname;                 // Name of the output directory
  
  char *html_path;                      // Path to PTM HTML output file
  char *text_path;                      // Path to PTM plain-text output file
  
  const char* HTML_FILENAME;            // Name of HTML output file.
  const char* TEXT_FILENAME;            // Name of plain-text output file.
  
  const char* usage; // Usage statment
  
} PTM_OPTIONS_T;

// Structure for tracking ptm command line parameters.
typedef struct summary {
  unsigned long num_mod;                          // Number of Modifications
  unsigned long num_modtype;                      // Number of Types of Modification
  unsigned long num_mod_passing;                  // Number of Modifications After Filtering
  unsigned long num_modtype_passing;              // Number of Types of Modifications After Filtering
} SUMMARY_T;


#endif
