/****************************************************************************
 * FILE: gtf-io.c
 * AUTHOR: Timothy L. Bailey
 * CREATE DATE: 3/28/19
 * COPYRIGHT: 2019 UNR
 ****************************************************************************/
#include <stdio.h>
#include <ctype.h>
#include <string.h>
#include "gtf-io.h"
#include "io.h"
#include "utils.h"
#include "regex-utils.h"

#define NUM_ALLOC 1000 /* Allocate how many GTF lines at once? */

// REGULAR EXPRESSION FRAGMENTS
#define SPACES "[ ]*"			// allow leading spaces
#define TAB "[ ]*\t[ ]*"		// allow spaces on either side of tab
#define NON_TAB "([^\t]*)"		// non-tab field
#define WORD "([^ \t]+)"		// WORDs are pretty free: just no spaces or tabs
#define INT "([0-9]+)"			// positive integer
#define SCORE "([.]|[+-]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?)"	// floating point number or "."
#define STRAND "([+-.])"		// +/- or "."
#define FRAME "([012.])"		// 0-2 or "."
// QUOTED RE FRAGMENTS
#define ID "\"([^\".]+)([.][0-9]+)?\"[;]?"	// quoted ID
#define FIRST_ID "\"([^\".,]+)([.][0-9]+)?,"	// first ID in a quoted list
#define GENE "\"([^\"]+)\"[;]?"			// quoted gene name is anything but a quote
#define NUM "\"([+-]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?)\"[;]?" // quoted floating point number

// GTF REGULAR EXPRESSION
// Match GTF entries
// match[1] = seqname
// match[2] = source 
// match[3] = feature
// match[4] = start
// match[5] = end
// match[6,7] = score (or ".")
// match[8] = strand ([+-.])
// match[9] = frame ([012.])
// match[9] = gene_id (BED format)
// match[10] = attributes (list each entry ending in ";" and separated by one space)
// match[10] = expression (BED format)
static const char* GTF_RE = "^" SPACES WORD TAB WORD TAB WORD TAB INT TAB INT TAB SCORE TAB STRAND TAB FRAME TAB NON_TAB "$"; 
static const char* BED_RE = "^" SPACES WORD TAB WORD TAB WORD TAB INT TAB INT TAB SCORE TAB STRAND TAB WORD TAB SCORE SPACES "$"; 

//
// Read a GTF file into memory.  
// Returns the number of entries or -1 if there was a problem.
//
int read_gtf_file(
  FILE *gtf_file,
  GTF_TYPE type,		// type of GTF file
  GTF_ENTRY_T*** gtf_entries
) {
  bool error = false;
  bool is_bed = false;
  regmatch_t matches[100];

  switch (type) {
    case LONGPAP_BED:
      is_bed = true;
      break;
    default:
      is_bed = false;
  }
//FIXME
//fprintf(stderr, "is_bed %d\n", is_bed);

  // Create the regex for parsing lines for this type of GTF file.
  regex_t gtf_reg;
  int expected_gtf_matches = 10;
  if (is_bed) {
    regcomp_or_die("BED", &gtf_reg, BED_RE, REG_EXTENDED);
  } else {
    regcomp_or_die("GTF", &gtf_reg, GTF_RE, REG_EXTENDED);
  }

  // Create regular expression for gene_id attribute.
  regex_t gid_reg;
  int expected_gid_matches = 1;
  if (is_bed) {
    expected_gid_matches = 0;
  } else {
    regcomp_or_die("gene id", &gid_reg, "gene_id " ID, REG_EXTENDED);
  }

  // Create regular expression for transcript_id attribute.
  regex_t tid_reg;
  int expected_tid_matches = 1;
  switch (type) {
    case LONGPAP:
    case LONGPAPMOUSE:
    case LONGPAM:
    case SHORT:
    case GENCODE:
    case REFSEQ:
      regcomp_or_die("transcript id", &tid_reg, "transcript_id " ID, REG_EXTENDED);
      break;
    case CAGE:
      // just get first transcript_id in list
      regcomp_or_die("transcript id", &tid_reg, "trlist " FIRST_ID, REG_EXTENDED);
      break;
    case LONGPAP_BED:
      expected_tid_matches = 0;
      break;
    default:
      die("Unknown GTF file type."); 
  }
 
  // Create regular expression for gene_name attribute.
  // Create regular expression for transcript_type.
  regex_t gnm_reg;
  int expected_gnm_matches = 1;
  regex_t tty_reg;
  int expected_tty_matches = 1;
  switch (type) {
    case GENCODE:
    case REFSEQ:
      regcomp_or_die("gene name", &gnm_reg, "gene_name " GENE, REG_EXTENDED);
      regcomp_or_die("transcript type", &tty_reg, "transcript_type " ID, REG_EXTENDED);
      break;
    default:
      expected_gnm_matches = 0;
      expected_tty_matches = 0;
  }

  // Create regular expression for expression attribute(s).
  regex_t expr_reg;
  int expected_expr_matches = 1;
  switch (type) {
    case LONGPAP:
    case LONGPAPMOUSE:
    case LONGPAM:
      regcomp_or_die("expression", &expr_reg, "[RF]PKM[12]? " NUM, REG_EXTENDED);
      break;
    case SHORT:
    case CAGE:
      regcomp_or_die("expression", &expr_reg, "rpm[12] " NUM, REG_EXTENDED);
      break;
    case LONGPAP_BED:
    case GENCODE:
    case REFSEQ:
      expected_expr_matches = 0;
      break;
  }
    
  // Allocate space for the GTF entries.
  int num_allocated = NUM_ALLOC;
  *gtf_entries = (GTF_ENTRY_T**)mm_malloc(sizeof(GTF_ENTRY_T*) * num_allocated);

  // Read in the GTF file.
  char *line = NULL;
  int n_entries = 0;
  while ((line = getline2(gtf_file)) != NULL) {
    int len = strlen(line);
    if (line[len-1] == '\n') line[strlen(line)-1] = '\0';	// chomp()
    memset(matches, 0, sizeof(regmatch_t)*(expected_gtf_matches+1));

    // Parse the GTF line fields.
    if (! regexec_or_die("GTF file line", &gtf_reg, line, expected_gtf_matches+1, matches, 0)) {
      error = true;
      fprintf(stderr, "GTF file entry %d did not match the expected format.\n", n_entries+1);
      fprintf(stderr, "Entry: '%s'\n", line);
      break;
    }

    // Create the GTF entry and fill in from the non-attribute fields.
    GTF_ENTRY_T *gtf_entry = mm_malloc(sizeof(GTF_ENTRY_T));
    gtf_entry->seqname = regex_str(matches+1, line);
    gtf_entry->start = regex_int(matches+4, line, 0);
    gtf_entry->end = regex_int(matches+5, line, 0);
    gtf_entry->gene_id = is_bed ? regex_str(matches+9, line) : NULL;
    gtf_entry->gene_name = NULL;
    gtf_entry->transcript_id = NULL;
    gtf_entry->transcript_type = NULL;
    gtf_entry->expr = is_bed ? regex_dbl(matches+10, line) : -1;
    char *attributes = is_bed ? NULL : regex_str(matches+10, line); 

    // Parse the attributes and add values to the GTF entry.
    // gene_id
    if (expected_gid_matches > 0) {
      memset(matches, 0, sizeof(regmatch_t)*(expected_gid_matches+1));
      if (! regexec_or_die("GTF attr gene id", &gid_reg, attributes, expected_gid_matches+1, matches, 0)) {
	error = true;
	fprintf(stderr, "GTF gene_id attribute in line %d did not match the expected format.\n", n_entries+1);
	fprintf(stderr, "Attributes: '%s'\n", attributes);
	break;
      }
      gtf_entry->gene_id = regex_str(matches+1, attributes);
    }
//FIXME
//fprintf(stderr, "gid: %s\n", gtf_entry->gene_id);

    // gene_name (optional)
    if (expected_gnm_matches > 0) {
      memset(matches, 0, sizeof(regmatch_t)*(expected_gnm_matches+1));
      //if (! regexec_or_die("GTF attr gene name", &gnm_reg, attributes, expected_gnm_matches+1, matches, 0)) {
	//error = true;
	////fprintf(stderr, "GTF gene_name attribute in line %d did not match the expected format.\n", n_entries+1);
	//fprintf(stderr, "Attributes: '%s'\n", attributes);
	//break;
      //}
      if (regexec_or_die("GTF attr gene name", &gnm_reg, attributes, expected_gnm_matches+1, matches, 0)) {
        gtf_entry->gene_name = regex_str(matches+1, attributes);
      }
    } 
//FIXME
//fprintf(stderr, "gnm: %s\n", gtf_entry->gene_name);

    // transcript_id
    if (expected_tid_matches > 0) {
      memset(matches, 0, sizeof(regmatch_t)*(expected_tid_matches+1));
      if (! regexec_or_die("GTF attr transcript id", &tid_reg, attributes, expected_tid_matches+1, matches, 0)) {
	error = true;
	fprintf(stderr, "GTF transcript_id attribute in line %d did not match the expected format.\n", n_entries+1);
	fprintf(stderr, "Attributes: '%s'\n", attributes);
	break;
      }
      gtf_entry->transcript_id = regex_str(matches+1, attributes);
    }
//FIXME
//fprintf(stderr, "tid: %s\n", gtf_entry->transcript_id);

    // transcript_type
    if (expected_tty_matches > 0) {
      memset(matches, 0, sizeof(regmatch_t)*(expected_tty_matches+1));
      if (! regexec_or_die("GTF attr transcript id", &tty_reg, attributes, expected_tty_matches+1, matches, 0)) {
	error = true;
	fprintf(stderr, "GTF transcript_type attribute in line %d did not match the expected format.\n", n_entries+1);
	fprintf(stderr, "Attributes: '%s'\n", attributes);
	break;
      }
      gtf_entry->transcript_type = regex_str(matches+1, attributes);
    }
//FIXME
//fprintf(stderr, "tty: %s\n", gtf_entry->transcript_type);

    // expression
    if (expected_expr_matches > 0) {
      double expr1 = 0;
      double expr2 = 0;
      memset(matches, 0, sizeof(regmatch_t)*(expected_expr_matches+1));
      if (! regexec_or_die("GTF attr expression1", &expr_reg, attributes, expected_expr_matches+1, matches, 0)) {
	error = true;
	fprintf(stderr, "GTF expression attribute in line %d did not match the expected format.\n", n_entries+1);
	fprintf(stderr, "Attributes: '%s'\n", attributes);
	break;
      }
      expr1 = regex_dbl(matches+1, attributes);
      // Look for possible second expression value in remainder of attribute.
      int offset = matches[0].rm_eo;
      memset(matches, 0, sizeof(regmatch_t)*(expected_expr_matches+1));
      if (regexec_or_die("GTF attr expression2", &expr_reg, attributes+offset, expected_expr_matches+1, matches, 0)) {
        expr2 = regex_dbl(matches+1, attributes+offset);
      } 
      // Average the (up to two) expression values.
      gtf_entry->expr = (expr1 + expr2) / 2.0;
    }
//FIXME
//fprintf(stderr, "expr: %g\n", gtf_entry->expr);
 
    // Save the GTF entry, allocating more space if necessary.
    if (n_entries == num_allocated) {
      num_allocated += NUM_ALLOC;
      *gtf_entries = (GTF_ENTRY_T**)mm_realloc(*gtf_entries, sizeof(GTF_ENTRY_T*) * num_allocated);
    }
    (*gtf_entries)[n_entries++] = gtf_entry;

    // free storage
    myfree(line);
    myfree(attributes);

  } // read GTF file

  // Return.
  if (error) { 
    myfree(line);
    // Free space used by GTF entries since there was an error;
    for (int i=0; i<n_entries; i++) free_gtf_entry((*gtf_entries)[i]);
    if (*gtf_entries) myfree(*gtf_entries);
    *gtf_entries = NULL; 
    return -1;			// error occurred
  } else {
    return n_entries;		// success
  }
} // read_gtf_file
