#ifndef IO_H
#define IO_H

#include "utils.h"

extern char *getline2(
  FILE *stream 						/* input stream */
);

int create_output_directory(
  char *output_dirname,	/* Name of the output directory to create */
  BOOLEAN_T clobber,	/* Whether or not to overwrite an existing dir */
  BOOLEAN_T warn	/* Print warning/informative messages to stderr? */
);

/*************************************************************************
 * Output a log value in scientific notation to the given
 * file pointer, or return a string (that must be freed by caller).
 *************************************************************************/
char *print_log_value(FILE *file, double loge_val, int prec);

#endif
