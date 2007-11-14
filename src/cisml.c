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
void print_cisml_scanned_sequence_start(char* accession, char* name) {
  fprintf(stdout, "<scanned-sequence accession=\"%s\" name=\"%s\">\n", accession, name);
}


/**********************************************************************
  print_cisml_scanned_sequence_end()

  Print the XML for the end of a CisML scanned_sequence element.
**********************************************************************/
void print_cisml_scanned_sequence_end() {
  fputs("</scanned-sequence>\n", stdout);
}

/**********************************************************************
  print_cisml_pattern_end()

  Print the XML for the start of a CisML pattern element.
**********************************************************************/
void print_cisml_pattern_end() {
  fputs("</pattern>\n", stdout);
}

/**********************************************************************
  print_cisml_trailer

  Print the XML trailer for CisML
**********************************************************************/
void print_cisml_trailer() {
  fputs("</cis-element-search>\n", stdout);
}

