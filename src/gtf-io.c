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
#include "string-list.h"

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
// (POSSIBLY) QUOTED RE FRAGMENTS
#define ID "[\"]?([^\".;]+)([.][0-9]+)?"		// (possibly) quoted ID (ends at semi)
#define FIRST_ID "[\"]?([^\".,]+)([.][0-9]+)?"		// first ID in a (possibly) quoted list (ends at comma) 
#define GENE "[\"]?([^\";]+)"				// (possibly) quoted gene name is anything but a quote or semi
#define NUM "[\"]?([+-]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?)" // (possibly) quoted floating point number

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
// match[10] = attributes (list each entry ending in ";" and separated by one space)
static const char* GTF_RE = "^" SPACES WORD TAB WORD TAB WORD TAB INT TAB INT TAB SCORE TAB STRAND TAB FRAME TAB NON_TAB "$"; 

//
// Parse an ID attribute field.
// Strips off any quotation marks and any extension.
// Sets the value if successful.
// Returns true if successful, false otherwise.
// 
//	Field format:
// 	<name> ["]<ID>[.<extension>]["]
//
static inline bool parse_id_attribute(
  char *field, 
  char *name, 
  int name_len,
  char **value
) {
  char *start=NULL, *end=NULL;

  if ((start=strstr(field, name)) == NULL) return false;

//FIXME
fprintf(stderr, "%s= '%s'\n", name, start); 
  start += name_len;
  for ( ;*start != '\0' && (*start == ' ' || *start == '"'); start++);
  if (*start == '\0') return false;
  for (end=start; *end != '\0' && *end != '.' && *end != '"'; end++);
  int len = (int) (end - start);

  *value = strndup(start, len);
  return(true);
} // parse_id_attribute

//
// Parse a NAME attribute field.
// Strips off any quotation marks.
// Sets the value if successful.
// Returns true if successful, false otherwise.
// 
//	Field format:
// 	<name> ["]<NAME>]["]
//
static inline bool parse_name_attribute(
  char *field, 
  char *name, 
  int name_len,
  char **value
) {
  char *start=NULL, *end=NULL;

  if ((start=strstr(field, name)) == NULL) return false;

//FIXME
fprintf(stderr, "%s= '%s'\n", name, start); 
  start += name_len;
  for ( ;*start != '\0' && (*start == ' ' || *start == '"'); start++);
  if (*start == '\0') return false;
  for (end=start; *end != '\0' && *end != '"'; end++);
  int len = (int) (end - start);

  *value = strndup(start, len);
  return(true);
} // parse_name_attribute

//
// Read a GTF file into memory.  
// Returns the number of entries or -1 if there was a problem.
//
int read_gtf_file(
  FILE *gtf_file,
  GTF_TYPE type,		// type of GTF file
  GTF_ENTRY_T*** gtf_entries
) {
  int i;
  bool error = false;

  // Set the number of matches expected for different attributes;
  int expected_gtf_fields = 9;		// GTF records have 9 fields
  int expected_gid_matches = 1;		// gene_id must be present
  int expected_gnm_matches = 1;		// optional
  int expected_tty_matches = 1;		// optional
  switch (type) {
    case CAGE:
    case LONGPAP:
      expected_gnm_matches = 0;
      expected_tty_matches = 0;
      break;
    case GENCODE:
      break;
    default:
      die("Unknown GTF file type."); 
  }

  // Not used
  regmatch_t matches[100];
  int expected_gtf_matches = 10;
  int expected_expr_matches = 1;
  int expected_tid_matches = 1;
  regex_t gid_reg;
  regex_t tid_reg;
  regex_t expr_reg;
  regex_t gnm_reg;
  regex_t tty_reg;
  int len;
if (0) {

  // Create the regex for parsing lines for this type of GTF file.
  regex_t gtf_reg;
  int expected_gtf_matches = 10;
  regcomp_or_die("GTF", &gtf_reg, GTF_RE, REG_EXTENDED);

  // Create regular expression for gene_id attribute; must be present.
  regex_t gid_reg;
  int expected_gid_matches = 1;
  regcomp_or_die("gene id", &gid_reg, "gene_id " ID, REG_EXTENDED);

  // Create regular expression for transcript_id or trlist attribute; must be present.
  regex_t tid_reg;
  int expected_tid_matches = 1;
  switch (type) {
    case CAGE:
      // just get first transcript_id in list
      regcomp_or_die("transcript id", &tid_reg, "trlist " FIRST_ID, REG_EXTENDED);
      break;
    case LONGPAP:
    case GENCODE:
      regcomp_or_die("transcript id", &tid_reg, "transcript_id " ID, REG_EXTENDED);
      break;
    default:
      die("Unknown GTF file type."); 
  }

  // Create regular expressions for gene_name and transcript_type attributes.
  regex_t gnm_reg;
  regex_t tty_reg;
  int expected_gnm_matches = 1;
  int expected_tty_matches = 1;
  switch (type) {
    case CAGE:
    case LONGPAP:
      expected_gnm_matches = 0;
      expected_tty_matches = 0;
    case GENCODE:
      regcomp_or_die("gene name", &gnm_reg, "gene_name " GENE, REG_EXTENDED);
      regcomp_or_die("transcript type", &tty_reg, "transcript_type " ID, REG_EXTENDED);
      break;
  }

  // Create regular expression for expression attribute(s).
  regex_t expr_reg;
  int expected_expr_matches = 1;
  switch (type) {
    case LONGPAP:
      regcomp_or_die("expression", &expr_reg, "[RF]PKM[12]? " NUM, REG_EXTENDED);
      break;
    case CAGE:
      regcomp_or_die("expression", &expr_reg, "rpm[12] " NUM, REG_EXTENDED);
      break;
    case GENCODE:
      expected_expr_matches = 0;
      break;
  }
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

    // Split the GTF line fields on tab.
    STRING_LIST_T *fields = new_string_list_char_split('\t', line);
    int nfields = get_num_strings(fields);

//FIXME
//fprintf(stderr, "nfields %d expected %d\n", nfields, expected_gtf_fields);
//fprintf(stderr, "(1) %s (last) %s\n", get_nth_string(0, fields), get_nth_string(nfields-1, fields));
    if (nfields != expected_gtf_fields) {
      error = true;
      fprintf(stderr, "GTF file entry %d has %d fields rather than the required %d.\n", 
        n_entries+1, nfields, expected_gtf_fields);
      fprintf(stderr, "Entry: '%s'\n", line);
      break;
    }
    // Create the GTF entry and fill in from the non-attribute fields.
    GTF_ENTRY_T *gtf_entry = mm_malloc(sizeof(GTF_ENTRY_T));
    gtf_entry->seqname = strdup(get_nth_string(0, fields));
    gtf_entry->start = atol(get_nth_string(3, fields));
    gtf_entry->end = atol(get_nth_string(4, fields));
    gtf_entry->strand = get_nth_string(6, fields)[0];
    gtf_entry->gene_id = NULL;
    gtf_entry->gene_name = NULL;
    gtf_entry->transcript_id = NULL;
    gtf_entry->transcript_type = NULL;
    gtf_entry->expr = -1;

//FIXME
fprintf(stderr, "%s:%ld-%ld %c\n", gtf_entry->seqname, gtf_entry->start, gtf_entry->end, gtf_entry->strand);

    // Split the attributes on semicolon
    char *attributes = get_nth_string(8, fields);
    STRING_LIST_T *attribute_fields = new_string_list_char_split(';', attributes);
    int nattr = get_num_strings(attribute_fields);

    // Parse the attributes.
    for (i=0; i<nattr; i++) {
      char *field = get_nth_string(i, attribute_fields);
      // Get the gene ID.
      if (expected_gid_matches > 0 && gtf_entry->gene_id == NULL) {
	if (parse_id_attribute(field, "gene_id", 7, &(gtf_entry->gene_id))) {
	  fprintf(stderr, "gtf->gene_id= '%s'\n", gtf_entry->gene_id);
	  continue;
     	}
      }
      // Get the gene name.
      if (expected_gnm_matches > 0 && gtf_entry->gene_name == NULL) {
	if (parse_name_attribute(field, "gene_name", 9, &(gtf_entry->gene_name))) {
	  fprintf(stderr, "gtf->gene_name= '%s'\n", gtf_entry->gene_name);
	  continue;
        }
      }
    } // attributes

    if (expected_gid_matches > 0 && gtf_entry->gene_id == NULL) {
      error = true;
      fprintf(stderr, "Valid GTF gene_id attribute was not found in line %d.\n", n_entries+1);
      fprintf(stderr, "Attributes: '%s'\n", attributes);
      break;
    }

    if (expected_gnm_matches > 0 && gtf_entry->gene_name == NULL) {
      error = true;
      fprintf(stderr, "Valid GTF gene_name attribute was not found in line %d.\n", n_entries+1);
      fprintf(stderr, "Attributes: '%s'\n", attributes);
      break;
    }
//FIXME
fprintf(stderr, "nattr %d\n", nattr);
for (i=0;i<nattr;i++) fprintf(stderr, "%d: %s\n", i, get_nth_string(i, attribute_fields));
exit(1);
free_string_list(fields);
free_string_list(attribute_fields);
if (0) {
    char *attributes = regex_str(matches+10, line); 
    // Parse the attributes and add values to the GTF entry.

    // gene_name (optional)
    if (expected_gnm_matches > 0) {
      memset(matches, 0, sizeof(regmatch_t)*(expected_gnm_matches+1));
      if (regexec_or_die("GTF attr gene name", &gnm_reg, attributes, expected_gnm_matches+1, matches, 0)) {
        gtf_entry->gene_name = regex_str(matches+1, attributes);
      }
    } 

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
} //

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
