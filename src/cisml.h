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

/**********************************************************************
  print_cisml_scanned_sequence_start()

  Print the XML for the start of a CisML scanned sequence element.
**********************************************************************/
void print_cisml_scanned_sequence_start(char* accession, char* name);

/**********************************************************************
  print_cisml_scanned_sequence_end()

  Print the XML for the end of a CisML scanned_sequence element.
**********************************************************************/
void print_cisml_scanned_sequence_end();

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
