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

/**********************************************************************
  print_cisml_header

  Print the DTD and XML header for CisML
**********************************************************************/
void print_cisml_header(char* program_name);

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
