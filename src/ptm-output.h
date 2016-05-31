#include "array-list.h"
#include "make-ptm-motifs.h"


/**********************************************************************
 * This function saves PTM results as a tab-delimited text file
 *********************************************************************/
void print_ptm_text_file(FILE *ptm_file, PTM_OPTIONS_T options);

/**********************************************************************
 * This function saves PTM results as a tab-delimited text file
 *********************************************************************/

void ptm_print_version(FILE *ptm_file);

void ptm_print_command_line(FILE *ptm_file, PTM_OPTIONS_T options);

void ptm_print_parameters(FILE *ptm_file, PTM_OPTIONS_T options);

void ptm_print_summary(FILE *ptm_file, PTM_OPTIONS_T options, SUMMARY_T summary);

/**********************************************************************
 * This function saves PTM results as an HTML file
 *********************************************************************/
void print_ptm_html_file(
                          FILE *ptm_file,
                          PTM_OPTIONS_T options,
                          SUMMARY_T summary
                          );

void create_directory(PTM_OPTIONS_T options);

/**********************************************************************
 * This function saves the PTM results as a set of files in a
 * directory:
 *
 *   html_filename will be the name of the HTML output
 *   text_filename will be the name of the plain text output
 *
 * allow_clobber will determine whether or not existing files will
 * be overwritten.
 *********************************************************************/
void print_ptm_results(PTM_OPTIONS_T options, SUMMARY_T);

