/**********************************************************************
 * FILE: cisml.h
 * AUTHOR: Charles Grant
 * PROJECT: MEME
 * COPYRIGHT: 2007, University of Washington
 * VERSION: $Revision: 1.1.1.1$
 * DESCRIPTION: Print routines for the cisml format.
 *
 * "CisML: an XML-based format for sequence motif detection software."
 * Haverty and Weng.  Bioinformatics.  20(11):1815-1817, 2004.
 *
 * http://bioinformatics.oxfordjournals.org/cgi/reprint/20/11/1815.pdf
 * http://zlab.bu.edu/~phaverty/SupplementalData/CisML/
 *
 * In CisML, the parent-child relationships go like this:
 *
 *  pattern -> scanned-sequence -> matched-element
 *
 * Thus, the calling pattern for these routines should be something
 * like this:
 *
 * print_cisml_header()
 * print_cisml_parameters()
 * foreach motif
 *   print_cisml_pattern_start()
 *   foreach sequence
 *     print_cisml_scanned_sequence_start()  IMPLICIT
 *     foreach occurrence
 *       print_cisml_matched_element()
 *     print_cisml_scanned_sequence_end()    IMPLICIT
 *   print_cisml_pattern_end()
 * print_cisml_trailer()
 *
 * However, the two calls marked "IMPLICIT" are not necessary -- they
 * occur within other subroutines, with calls controlled by a local
 * static variable.
 *
 **********************************************************************/
#include "utils.h"
#include "cisml-dtd.h"


typedef struct pattern PATTERN_T;
typedef struct multi_pattern MULTI_PATTERN_T;
typedef struct scanned_sequence SCANNED_SEQUENCE_T;
typedef struct matched_elment MATCHED_ELEMENT_T;
typedef struct cisml CISML_T;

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
);

/**********************************************************************
  free_cisml

  Destructor for the cisml data structure. 
**********************************************************************/
void free_cisml(CISML_T *cisml);

/**********************************************************************
  set_cisml_program_name

  Sets the program_name member in a cisml object.
**********************************************************************/
void set_cisml_program_name(CISML_T *cisml, char *program_name);

/**********************************************************************
  get_cisml_program_name

  Gets the program_name member from a cisml object.
**********************************************************************/
char *get_cisml_program_name(CISML_T *cisml);

/**********************************************************************
  set_cisml_pattern_file

  Sets the pattern_file member in a cisml object.
**********************************************************************/
void set_cisml_pattern_file(CISML_T *cisml, char *pattern_file);

/**********************************************************************
  get_cisml_pattern_file

  Gets the pattern_file member from a cisml object.
**********************************************************************/
char *get_cisml_pattern_file(CISML_T *cisml);

/**********************************************************************
  set_cisml_sequence_file

  Sets the sequence_file member in a cisml object.
**********************************************************************/
void set_cisml_sequence_file(CISML_T *cisml, char *sequence_file);

/**********************************************************************
  get_cisml_sequence_file

  Gets the sequence_file member from a cisml object.
**********************************************************************/
char *get_cisml_sequence_file(CISML_T *cisml);

/**********************************************************************
  set_cisml_background_file

  Sets the background_file member in a cisml object.
**********************************************************************/
void set_cisml_background_file(CISML_T *cisml, char *background_file);

/**********************************************************************
  get_cisml_background_file

  Gets the background_file member from a cisml object.
**********************************************************************/
char *get_cisml_background_file(CISML_T *cisml);

/**********************************************************************
  set_cisml_pattern_pvalue_cutoff

  Sets the pattern_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_pattern_pvalue_cutoff(
  CISML_T *cisml, 
  double pattern_pvalue_cutoff
);

/**********************************************************************
  get_cisml_pattern_pvalue_cutoff

  Gets the pattern_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_pattern_pvalue_cutoff(CISML_T *cisml);

/**********************************************************************
  set_cisml_sequence_pvalue_cutoff

  Sets the sequence_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_sequence_pvalue_cutoff(
  CISML_T *cisml, 
  double sequence_pvalue_cutoff
);

/**********************************************************************
  get_cisml_sequence_pvalue_cutoff

  Gets the sequence_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_sequence_pvalue_cutoff(CISML_T *cisml);

/**********************************************************************
  set_cisml_site_pvalue_cutoff

  Sets the site_pvalue_cutoff member in a cisml object.
**********************************************************************/
void set_cisml_site_pvalue_cutoff(CISML_T *cisml, double site_pvalue_cutoff);

/**********************************************************************
  get_cisml_site_pvalue_cutoff

  Gets the site_pvalue_cutoff member from a cisml object.
**********************************************************************/
double *get_cisml_site_pvalue_cutoff(CISML_T *cisml);

/**********************************************************************
  set_cisml_sequence_filter

  Sets the sequence_filter member in a cisml object.
**********************************************************************/
void set_cisml_sequence_filter(CISML_T *cisml, char *sequence_filter);

/**********************************************************************
  get_cisml_sequence_filter

  Gets the sequence_filter member from a cisml object.
**********************************************************************/
char *get_cisml_sequence_filter(CISML_T *cisml);

/**********************************************************************
  allocate_pattern

  Constructor for the cisml pattern data structure. 
  Sets required fields to point to copies of the provided arguments. 
  Other fields set to NULL.
**********************************************************************/
PATTERN_T *allocate_pattern(char *accession, char *name);

/**********************************************************************
  free_pattern

  Destructor for the cisml pattern data structure. 
**********************************************************************/
void free_pattern(PATTERN_T *pattern);

/**********************************************************************
  print_cisml_header

  Print the DTD and XML header for CisML
**********************************************************************/
void print_cisml_header(char* program_name);

/**********************************************************************
  set_pattern_name

  Sets the program_name member in a cisml pattern object.
**********************************************************************/
void set_pattern_name(PATTERN_T *pattern, char *name);

/**********************************************************************
  get_pattern_name

  Gets the name member from a cisml pattern object.
**********************************************************************/
char *get_pattern_name(PATTERN_T* cisml);

/**********************************************************************
  set_pattern_accession

  Sets the accession member in a cisml pattern object.
**********************************************************************/
void set_pattern_accession(PATTERN_T* pattern, char *accession);

/**********************************************************************
  get_pattern_accession

  Gets the accession member from a cisml pattern object.
**********************************************************************/
char *get_pattern_accession(PATTERN_T* pattern);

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
);

/**********************************************************************
  print_cisml_pattern_start()

  Print the XML for the start of a CisML pattern element.
**********************************************************************/
void print_cisml_pattern_start(char* accession, char* name);

/*********************************************************************
  print_cisml_matched_element()

  Print the XML for a CisML matched element.
**********************************************************************/
void print_cisml_matched_element(
    int start, 
    int stop, 
    double* logodds, // QUESTION: Why are these pointers?  WSN 14 Dec 2007
    double* pvalue, 
    BOOLEAN_T has_qvalues,
    double* qvalue,
    char* clusterid,
    char* sequence
);

/**********************************************************************
  print_cisml_pattern_end()

  Print the XML for the start of a CisML pattern element.
**********************************************************************/
void print_cisml_pattern_end();

/**********************************************************************
  print_cisml_trailer

  Print the XML trailer for CisML
**********************************************************************/
void print_cisml_trailer();
