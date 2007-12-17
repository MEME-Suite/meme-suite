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

