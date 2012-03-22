/********************************************************************
 * FILE: createprior.c
 * AUTHOR: Charles E. Grant, William Stafford Noble, Timothy Bailey
 * PROJECT: MEME suite
 * COPYRIGHT: 2011 UW
 ********************************************************************/

#include "simple-getopt.h"
#include "utils.h"

char* program_name = "createpriors";
VERBOSE_T verbosity = NORMAL_VERBOSE;

// Structure for tracking createprior command line parameters.
typedef struct options {
  double alpha;
  double beta;
  char *command_line;
  char *output_dirname;
  char *usage;
  char *wiggle_filename;
  BOOLEAN_T allow_clobber;


} CREATEPRIORS_OPTIONS_T;

/***********************************************************************
  Process command line options
 ***********************************************************************/
static void process_command_line(
  int argc,
  char* argv[],
  CREATEPRIORS_OPTIONS_T *options
) {

  // Define command line options.
  cmdoption const createpriors_options[] = {
    {"alpha", REQUIRED_VALUE},
    {"beta", REQUIRED_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  const int num_options = sizeof(createpriors_options) / sizeof(cmdoption);
  int option_index = 0;

  printf("Number of options: %d.\n", num_options);
  // Define the usage message.
  options->usage =
    "USAGE: createpriors [options] <wiggle file>\n"
    "\n"
    "   Options:\n"
    "     --alpha <double> (default 1.0)\n"
    "     --beta <double> (default 1.0)\n"
    "     --bigwig\n"
    "     --psp\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "\n";

  /* Make sure various options are set to NULL or defaults. */
  options->allow_clobber = TRUE;

  options->alpha = 1.0;
  options->beta = 1.0;
  verbosity = 2;

  simple_setopt(argc, argv, num_options, createpriors_options);

  // Parse the command line.
  while (TRUE) {
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    }
    else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    if (strcmp(option_name, "psp") == 0){
    }
    else if (strcmp(option_name, "alpha") == 0) {
      options->alpha = atof(option_value);
    }
    else if (strcmp(option_name, "beta") == 0) {
      options->beta = atof(option_value);
    }
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      options->output_dirname = option_value;
      options->allow_clobber = FALSE;
    }
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      options->output_dirname = option_value;
      options->allow_clobber = TRUE;
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
  }

  // Record the command line
  options->command_line = get_command_line(argc, argv);

  // Record the input file names
  options->wiggle_filename = argv[option_index];
  option_index++;
}


/*************************************************************************
 * Entry point for createpriors
 *************************************************************************/
int main(int argc, char *argv[]) {

  CREATEPRIORS_OPTIONS_T options;

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/
  process_command_line(argc, argv, &options);

  return 0;
}

