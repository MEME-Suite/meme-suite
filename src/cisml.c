/********************************************************************
 * FILE: cisml.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 9/25/2007
 * PROJECT: MEME suite
 * COPYRIGHT: 2007, UW
 ********************************************************************/

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include "cisml.h"

struct multi_pattern {
  double *score; // May be NULL
  double *pvalue; // May be NULL
  int num_patterns;
  PATTERN_T **patterns;
};

struct pattern {
  char *accession;
  char *name;
  double *pvalue; // May be NULL
  double *score; // May be NULL
  char *db; // May be NULL
  char *lsid; // May be NULL
};

struct scanned_sequence {
  char* accession;
  char* name;
  double *score; // May be NULL
  double *pvalue; // May be NULL
  int *length; // May be NULL
  char* db; // May be NULL
  char* lsid; // May be NULL
};

struct matched_element {
  MULTI_PATTERN_T *multi_pattern; // May be NULL
  PATTERN_T *pattern;
  SCANNED_SEQUENCE_T *scanned_sequence;
  int start;
  int stop;
  double *pvalue; // May be NULL
  char* clusterid; // May be NULL
  char* sequence; // May be NULL
};

struct cisml {
  char *program_name;
  char *pattern_file;
  char *sequence_file;
  char *background_file; // May be NULL
  double *pattern_pvalue_cutoff; // May be NULL
  double *sequence_pvalue_cutoff; // May be NULL
  double *site_pvalue_cutoff; // May be NULL
  char* sequence_filter; // May be NULL
  int num_multi_patterns;
  MULTI_PATTERN_T **multi_patterns;
  int num_patterns;
  PATTERN_T **patterns;
  int num_scanned_sequences;
  SCANNED_SEQUENCE_T **scanned_sequences;
  int num_matched_elements;
  MATCHED_ELEMENT_T **matched_elements;
};

/**********************************************************************
  allocate_cisml

  Constructor for the cisml data structure. 
  Sets required fields to point to copies of the provided arguments. 
  Other fields set to 0 or NULL.
**********************************************************************/
CISML_T *allocate_cisml(
  char *program_name, 
  char *pattern_file, 
  char *sequence_file
) {

  assert(program_name != NULL);
  assert(pattern_file != NULL);
  assert(sequence_file != NULL);

  // Allocate memory and initialze fields
  CISML_T* cisml = mm_malloc(sizeof(CISML_T));
  cisml->program_name = NULL;
  cisml->pattern_file = NULL;
  cisml->sequence_file = NULL;
  cisml->background_file = NULL;
  cisml->pattern_pvalue_cutoff = NULL;
  cisml->sequence_pvalue_cutoff = NULL;
  cisml->site_pvalue_cutoff = NULL;
  cisml->sequence_filter = NULL;
  cisml->num_multi_patterns = 0;
  cisml->multi_patterns = NULL;
  cisml->num_patterns = 0;
  cisml->patterns = NULL;
  cisml->num_scanned_sequences = 0;
  cisml->scanned_sequences = NULL;
  cisml->num_matched_elements = 0;
  cisml->matched_elements = NULL;

  set_cisml_program_name(cisml, program_name);
  set_cisml_pattern_file(cisml, pattern_file);
  set_cisml_sequence_file(cisml, sequence_file);

  return cisml;
}

/**********************************************************************
  free_cisml

  Destructor for the cisml data structure. 
**********************************************************************/
void free_cisml(CISML_T *cisml) {

  int i = 0;
  for(i = 0; i < cisml->num_matched_elements; i++) {
    myfree(cisml->matched_elements[i]);
  }
  myfree(cisml->matched_elements);
  
  for(i = 0; i < cisml->num_scanned_sequences; i++) {
    myfree(cisml->scanned_sequences[i]);
  }
  myfree(cisml->scanned_sequences);

  for(i = 0; i < cisml->num_patterns; i++) {
    myfree(cisml->patterns[i]);
  }
  for(i = 0; i < cisml->num_multi_patterns; i++) {
    myfree(cisml->multi_patterns[i]);
  }

  myfree(cisml->sequence_filter);
  myfree(cisml->site_pvalue_cutoff);
  myfree(cisml->sequence_pvalue_cutoff);
  myfree(cisml->pattern_pvalue_cutoff);
  myfree(cisml->background_file);
  myfree(cisml->sequence_file);
  myfree(cisml->pattern_file);
  myfree(cisml->program_name);

  myfree(cisml);

}

/**********************************************************************
  set_cisml_program_name

  Sets the program_name member in a cisml object.
**********************************************************************/
void set_cisml_program_name(CISML_T *cisml, char *program_name) {
  assert(cisml != NULL);
  assert(program_name != NULL);
  int new_length = strlen(program_name) + 1;
  int old_length = 0;
  if (cisml->program_name != NULL) {
    old_length = strlen(cisml->program_name) + 1;
  }
  if (old_length < new_length) {
    cisml->program_name = mm_realloc(cisml->program_name, new_length);
  }
  strncpy(cisml->program_name, program_name, new_length);
}

/**********************************************************************
  get_cisml_program_name

  Gets the program_name member from a cisml object.
**********************************************************************/
char *get_cisml_program_name(CISML_T *cisml) {
  assert(cisml != NULL);
  return cisml->program_name;
}

/**********************************************************************
  set_cisml_pattern_file

  Sets the pattern_file member in a cisml object.
**********************************************************************/
void set_cisml_pattern_file(CISML_T *cisml, char *pattern_file) {
  assert(cisml != NULL);
  assert(pattern_file != NULL);
  int new_length = strlen(pattern_file) + 1;
  int old_length = 0;
  if (cisml->pattern_file != NULL) {
    old_length = strlen(cisml->pattern_file) + 1;
  }
  if (old_length < new_length) {
    cisml->pattern_file = mm_realloc(cisml->pattern_file, new_length);
  }
  strncpy(cisml->pattern_file, pattern_file, new_length);
}

/**********************************************************************
  set_cisml_pattern_file

  Sets the pattern_file member in a cisml object.
**********************************************************************/
char *get_cisml_pattern_file(CISML_T *cisml) {
  assert(cisml != NULL);
  return cisml->pattern_file;
}

/**********************************************************************
  set_cisml_sequence_file

  Sets the sequence_file member in a cisml object.
**********************************************************************/
void set_cisml_sequence_file(CISML_T *cisml, char *sequence_file) {
  assert(cisml != NULL);
  assert(sequence_file != NULL);
  int new_length = strlen(sequence_file) + 1;
  int old_length = 0;
  if (cisml->sequence_file != NULL) {
    old_length = strlen(cisml->sequence_file) + 1;
  }
  if (old_length < new_length) {
    cisml->sequence_file = realloc(cisml->sequence_file, new_length);
  }
  strncpy(cisml->sequence_file, sequence_file, new_length);
}

/**********************************************************************
  get_cisml_sequence_file

  Gets the sequence_file member from a cisml object.
**********************************************************************/
char *get_cisml_sequence_file(CISML_T *cisml) {
  return cisml->sequence_file;
}

/**********************************************************************
  set_cisml_background_file

  Sets the background_file member in a cisml object.
**********************************************************************/
void set_cisml_background_file(CISML_T *cisml, char *background_file) {
  assert(cisml != NULL);
  assert(background_file != NULL);
  int new_length = strlen(background_file) + 1;
  int old_length = 0;
  if (cisml->background_file != NULL) {
    old_length = strlen(cisml->background_file) + 1;
  }
  if (old_length < new_length) {
    cisml->background_file = realloc(cisml->background_file, new_length);
  }
  strncpy(cisml->background_file, background_file, new_length);
}

/**********************************************************************
  get_cisml_background_file

  Gets the background_file member from a cisml object.
**********************************************************************/
char *get_cisml_background_file(CISML_T *cisml) {
  return cisml->background_file;
}

/**********************************************************************
  set_cisml_pattern_pvalue_cutoff

  Sets the pattern_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_pattern_pvalue_cutoff(
  CISML_T *cisml, 
  double pattern_pvalue_cutoff
) {
  assert(cisml != NULL);
  if (cisml->pattern_pvalue_cutoff == NULL) {
    cisml->pattern_pvalue_cutoff = mm_malloc(sizeof(double));
  }
  *(cisml->pattern_pvalue_cutoff) = pattern_pvalue_cutoff;
}

/**********************************************************************
  get_cisml_pattern_pvalue_cutoff

  Gets the pattern_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_pattern_pvalue_cutoff(CISML_T *cisml) {
  return cisml->pattern_pvalue_cutoff;
}

/**********************************************************************
  set_cisml_sequence_pvalue_cutoff

  Sets the sequence_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_sequence_pvalue_cutoff(
  CISML_T *cisml, 
  double sequence_pvalue_cutoff
) {
  assert(cisml != NULL);
  if (cisml->sequence_pvalue_cutoff == NULL) {
    cisml->sequence_pvalue_cutoff = mm_malloc(sizeof(double));
  }
  *(cisml->sequence_pvalue_cutoff) = sequence_pvalue_cutoff;
}

/**********************************************************************
  get_cisml_sequence_pvalue_cutoff

  Gets the sequence_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_sequence_pvalue_cutoff(CISML_T *cisml) {
  return cisml->sequence_pvalue_cutoff;
}

/**********************************************************************
  set_cisml_site_pvalue_cutoff

  Sets the site_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_site_pvalue_cutoff(CISML_T *cisml, double site_pvalue_cutoff) {
  assert(cisml != NULL);
  if (cisml->site_pvalue_cutoff == NULL) {
    cisml->site_pvalue_cutoff = mm_malloc(sizeof(double));
  }
  *(cisml->site_pvalue_cutoff) = site_pvalue_cutoff;
}

/**********************************************************************
  get_cisml_site_pvalue_cutoff

  Gets the site_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_site_pvalue_cutoff(CISML_T *cisml) {
  return cisml->site_pvalue_cutoff;
}

/**********************************************************************
  set_cisml_sequence_filter

  Sets the sequence_filter member in a cisml object.
**********************************************************************/
void set_cisml_sequence_filter(CISML_T *cisml, char *sequence_filter) {
  assert(cisml != NULL);
  assert(sequence_filter != NULL);
  int new_length = strlen(sequence_filter) + 1;
  int old_length = 0;
  if (cisml->sequence_filter != NULL) {
    old_length = strlen(cisml->sequence_filter) + 1;
  }
  if (old_length < new_length) {
    cisml->sequence_filter = realloc(cisml->sequence_filter, new_length);
  }
  strncpy(cisml->sequence_filter, sequence_filter, new_length);
}

/**********************************************************************
  get_cisml_sequence_filter

  Gets the sequence_filter member from a cisml object.
**********************************************************************/
char *get_cisml_sequence_filter(CISML_T *cisml) {
  return cisml->sequence_filter;
}

/**********************************************************************
  allocate_pattern

  Constructor for the cisml pattern data structure. 
  Sets required fields to point to copies of the provided arguments. 
  Other fields set to NULL.
**********************************************************************/
PATTERN_T *allocate_pattern(char *accession, char *name) {

  assert(accession != NULL);
  assert(name != NULL);

  // Allocate memory and initialze fields
  PATTERN_T *pattern = mm_malloc(sizeof(PATTERN_T));
  pattern->accession = NULL;
  pattern->name = NULL;
  pattern->pvalue = NULL;
  pattern->score = NULL;
  pattern->db = NULL;
  pattern->lsid = NULL;

  set_pattern_accession(pattern, accession);
  set_pattern_name(pattern, name);

  return pattern;
}

/**********************************************************************
  free_pattern

  Destructor for the cisml pattern data structure. 
**********************************************************************/
void free_pattern(PATTERN_T *pattern) {

  myfree(pattern->lsid);
  myfree(pattern->db);
  myfree(pattern->score);
  myfree(pattern->pvalue);
  myfree(pattern->name);
  myfree(pattern->accession);

  myfree(pattern);

}

/**********************************************************************
  set_pattern_name

  Sets the name member in a cisml pattern object.
**********************************************************************/
void set_pattern_name(PATTERN_T *pattern, char *name) {
  assert(pattern != NULL);
  assert(name != NULL);
  int old_length = 0;
  int new_length = strlen(name) + 1;
  if (pattern->name != NULL) {
    old_length = strlen(pattern->name) + 1;
  }
  if (old_length < new_length) {
    pattern->name = realloc(pattern->name, new_length);
  }
  strncpy(pattern->name, name, new_length);
}

/**********************************************************************
  get_pattern_name

  Gets the program_name member from a cisml pattern object.
**********************************************************************/
char *get_pattern_name(PATTERN_T *pattern) {
  assert(pattern != NULL);
  return pattern->name;
}

/**********************************************************************
  set_pattern_accession

  Sets the accession member in a cisml pattern object.
**********************************************************************/
void set_pattern_accession(PATTERN_T *pattern, char *accession) {
  assert(pattern != NULL);
  assert(accession != NULL);
  int old_length = 0;
  int new_length = strlen(accession) + 1;
  if (pattern->accession != NULL) {
    old_length = strlen(pattern->accession) + 1;
  }
  if (old_length < new_length) {
    pattern->accession = mm_realloc(pattern->accession, new_length);
  }
  strncpy(pattern->accession, accession, new_length);
}

/**********************************************************************
  get_pattern_accession

  Gets the accession member from a cisml pattern object.
**********************************************************************/
char *get_pattern_accession(PATTERN_T* pattern) {
  assert(pattern != NULL);
  return pattern->accession;
}

/**********************************************************************
  print_cisml_header

  Print the DTD and XML header for CisML
**********************************************************************/
void print_cisml_header(char* program_name) {
  fputs(cisml_dts, stdout);
  fputs("<!-- Begin document body -->\n", stdout);
  fputs("<cis-element-search>\n", stdout);
  fputs("<program-name>", stdout);
  fputs(program_name, stdout);
  fputs("</program-name>\n", stdout);
}

/**********************************************************************
  print_cisml_parmeters

  Print parameters element for CisML
**********************************************************************/
void print_cisml_parameters(
  char* pattern_file, 
  char* sequence_file, 
  char* bg_seq_file,
  double site_pvalue,
  int argc,
  char* argv[]
) {
  fputs("<parameters>\n", stdout);
  fputs("<pattern-file>", stdout);
  fputs(pattern_file, stdout);
  fputs("</pattern-file>\n", stdout);
  fputs("<sequence-file>", stdout);
  fputs(sequence_file, stdout);
  fputs("</sequence-file>\n", stdout);
  if (bg_seq_file != NULL) {
    fputs("<background-seq-file>", stdout);
    fputs(bg_seq_file, stdout);
    fputs("</background-seq-file>\n", stdout);
  }
  printf("<site-pvalue-cutoff>%g</site-pvalue-cutoff>\n", site_pvalue);
  fputs("<sequence-filtering on-off=\"off\"/>\n", stdout);
  fputs("</parameters>\n", stdout);
}

/**********************************************************************
  print_cisml_pattern_start()

  Print the XML for the start of a CisML pattern element.
**********************************************************************/
void print_cisml_pattern_start(char* accession, char* name) {
  fprintf(stdout, "<pattern accession=\"%s\" name=\"%s\">\n", accession, name);
}

/**********************************************************************
  print_cisml_scanned_sequence_start()

  Print the XML for the start of a CisML scanned sequence element.
**********************************************************************/
static void print_cisml_scanned_sequence_start(char* accession, char* name) {
  fprintf(stdout, "<scanned-sequence accession=\"%s\" name=\"%s\">\n", accession, name);
}

/**********************************************************************
  print_cisml_scanned_sequence_end()

  Print the XML for the end of a CisML scanned_sequence element.
**********************************************************************/
static void print_cisml_scanned_sequence_end() {
  fputs("</scanned-sequence>\n", stdout);
}

/*********************************************************************
  print_cisml_matched_element()

  Print the XML for a CisML matched element.
**********************************************************************/
#define MAX_ENTRY 100 // Also defined in scored-sites.c
void print_cisml_matched_element(
    int start, 
    int stop, 
    double* logodds, // QUESTION: Why are these pointers?  WSN 14 Dec 2007
    double* pvalue, 
    BOOLEAN_T has_qvalues,
    double* qvalue,
    char* clusterid,
    char* sequence
)
{
  static char previous_sequence[MAX_ENTRY] = "";

  if (strcmp(previous_sequence, sequence) == 0) {
    // If this is not the first sequence, finish the previous one.
    if (strcmp(previous_sequence, "") != 0) {
      print_cisml_scanned_sequence_end();
    }
    print_cisml_scanned_sequence_start("", sequence);
    strcpy(previous_sequence, sequence);
  }

  fprintf(stdout, "<matched-element start=\"%d\" stop=\"%d\"", start, stop);
  if (logodds != NULL) {
    fprintf(stdout, " logodds=\"%g\"" , *logodds);
  }
  if (pvalue != NULL) {
    fprintf(stdout, " pvalue=\"%g\"" , *pvalue);
  }
  if (has_qvalues) {
    fprintf(stdout, " qvalue=\"%g\"" , *qvalue);
  }
  if (clusterid != NULL) {
    fprintf(stdout, " clusterid=\"%s\"" , clusterid);
  }
  fprintf(stdout, ">\n");
  fprintf(stdout, "<sequence>%s</sequence>\n", sequence);
  fprintf(stdout, "</matched-element>\n");
}

/**********************************************************************
  print_cisml_pattern_end()

  Print the XML for the start of a CisML pattern element.
**********************************************************************/
void print_cisml_pattern_end() {
  print_cisml_scanned_sequence_end();
  fputs("</pattern>\n", stdout);
}

/**********************************************************************
  print_cisml_trailer

  Print the XML trailer for CisML
**********************************************************************/
void print_cisml_trailer() {
  fputs("</cis-element-search>\n", stdout);
}

