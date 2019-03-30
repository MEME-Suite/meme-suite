/****************************************************************************
 * FILE: bed-io.c
 * AUTHOR: Timothy L. Bailey
 * CREATE DATE: 3/28/19
 * COPYRIGHT: 2019 UNR
 ****************************************************************************/
#include <stdio.h>
#include <ctype.h>
#include <string.h>
#include "bed-io.h"
#include "io.h"
#include "utils.h"
#include "regex-utils.h"

#define NUM_ALLOC 1000 /* Allocate how many BED lines at once? */

// REGULAR EXPRESSION FRAGMENTS
#define SPACES "[ ]*"			// allow leading spaces
#define TAB "[ ]*\t[ ]*"		// allow spaces on either side of tab
#define TAB_OR_END "($|[ ]*\t[ ]*)"	// enforce end of entry or an new field
#define WORD "([^ \t]+)"		// names are pretty free: just no spaces or tabs
#define INT "([0-9]*)"			// positive integer
#define M1_OR_INT "(-1|[0-9]*)"		// -1 or positive integer
#define NUM "([+-]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?)"	// floating point number
#define STRAND "([+-.])"		// +/- or "."

// REGULAR EXPRESSIONS
// Match broadPeak BED entries
// match[1] = chrom
// match[2] = chromStart
// match[3] = chromEnd
// match[4] = name
// match[5] = score
// match[6] = strand
// match[7] = signalValue
// match[8] = pValue
// match[9] = qValue
// match[10] = peak
static const char* BED3_RE = "^" SPACES WORD TAB INT TAB INT TAB_OR_END;
static const char* BROADPEAK_RE = "^" SPACES WORD TAB INT TAB INT TAB WORD TAB INT TAB STRAND TAB NUM TAB NUM TAB NUM SPACES "$";
static const char* NARROWPEAK_RE = "^" SPACES WORD TAB INT TAB INT TAB WORD TAB INT TAB STRAND TAB NUM TAB NUM TAB NUM TAB M1_OR_INT SPACES "$";

//
// Read a BED file into memory.  
// Returns the number of entries or -1 if there was a problem.
//
int read_bed_file(
  FILE *bed_file,
  BED_TYPE type,		// type of BED file
  BED_ENTRY_T*** bed_entries
) {
  bool error = false;

  // Create the regex for parsing lines for this type of BED file.
  regex_t preg;
  regmatch_t matches[11];
  int expected_matches;
  switch (type) {
    case BED3:
      regcomp_or_die("BED3", &preg, BED3_RE, REG_EXTENDED);
      expected_matches = 3;
      break;
    case BROADPEAK:
      regcomp_or_die("broadPeak", &preg, BROADPEAK_RE, REG_EXTENDED);
      expected_matches = 9;
      break;
    case NARROWPEAK:
      regcomp_or_die("narrowPeak", &preg, NARROWPEAK_RE, REG_EXTENDED);
      expected_matches = 10;
      break;
    default:
      die("Unknown BED file type."); 
  }

  // Allocate space for the BED entries.
  int num_allocated = NUM_ALLOC;
  *bed_entries = (BED_ENTRY_T**)mm_malloc(sizeof(BED_ENTRY_T*) * num_allocated);

  // Read in the BED file.
  char *line = NULL;
  int n_entries = 0;
  while ((line = getline2(bed_file)) != NULL) {
    int len = strlen(line);
    if (line[len-1] == '\n') line[strlen(line)-1] = '\0';	// chomp()
    memset(matches, 0, sizeof(regmatch_t)*(expected_matches)+1);
    if (! regexec_or_die("BED file line", &preg, line, 10, matches, 0)) {
      error = true;
      fprintf(stderr, "BED file entry %d did not match the expected format.\n", n_entries+1);
      fprintf(stderr, "Entry: '%s'\n", line);
      break;
    }

    // Create the BED entry.
    BED_ENTRY_T *bed_entry = mm_malloc(sizeof(BED_ENTRY_T));
    bed_entry->chrom = regex_str(matches+1, line);
    bed_entry->chrom_start = regex_int(matches+2, line, 0);
    bed_entry->chrom_end = regex_int(matches+3, line, 0);
    if (type != BED3) {
      bed_entry->signal_value = regex_dbl(matches+7, line);
    }
    free(line);

    // Save the BED entry, allocating more space if necessary.
    if (n_entries == num_allocated) {
      num_allocated += NUM_ALLOC;
      *bed_entries = (BED_ENTRY_T**)mm_realloc(*bed_entries, sizeof(BED_ENTRY_T*) * num_allocated);
    }
    (*bed_entries)[n_entries++] = bed_entry;
  } // read BED file

  // Return.
  if (error) { 
    free(line);
    // Free space used by BED entries since there was an error;
    for (int i=0; i<n_entries; i++) free((*bed_entries)[i]);
    if (*bed_entries) free(*bed_entries);
    *bed_entries = NULL; 
    return -1;			// error occurred
  } else {
    return n_entries;		// success
  }
} // read_bed_file
