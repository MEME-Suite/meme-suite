/********************************************************************
 * FILE: createprior.c
 * AUTHOR: Charles E. Grant, William Stafford Noble, Timothy Bailey
 * PROJECT: MEME suite
 * COPYRIGHT: 2011 UW
 ********************************************************************/

#include "../config.h"
#include "io.h"
#include "simple-getopt.h"
#include "utils.h"
#include "wiggle/common.h"
#include "wiggle/bigWig.h"
#include "wiggle/bwgInternal.h"
#include "wiggle/localmem.h"
#include "wiggle/metaWig.h"

char* program_name = "createpriors";
VERBOSE_T verbosity = NORMAL_VERBOSE;

typedef enum { WIGGLE_FMT, BIGWIG_FMT, INVALID_FMT } INPUT_FMT;

// createprior command line parameters.
typedef struct options {

  BOOLEAN_T allow_clobber;
  double alpha;
  double beta;
  char *command_line;
  char *output_dirname;
  BOOLEAN_T output_bigwig;
  BOOLEAN_T output_psp;
  BOOLEAN_T output_version;
  char *usage;
  char *wiggle_filename;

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
    {"bigiwg", NO_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"psp", NO_VALUE},
    {"verbosity", REQUIRED_VALUE},
    {"version", NO_VALUE}
  };

  const int num_options = sizeof(createpriors_options) / sizeof(cmdoption);
  int option_index = 0;

  // Define the usage message.
  options->usage =
    "USAGE: createpriors [options] <wiggle file>\n"
    "\n"
    "   Options:\n"
    "     --alpha <double> (default 10000)\n"
    "     --beta <double> (default 1.0)\n"
    "     --bigwig\n"
    "     --o <output dir> (default=createpriors_out)\n"
    "     --oc <output dir> (default=createpriors_out)\n"
    "     --psp\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "     --version\n"
    "\n";

  /* Make sure various options are set to NULL or defaults. */
  options->allow_clobber = TRUE;
  options->alpha = 10000.0;
  options->beta = 1.0;
  options->output_bigwig = FALSE;
  options->output_dirname = "createpriors_out";
  options->output_psp = FALSE;
  options->output_version = FALSE;
  verbosity = NORMAL_VERBOSE;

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
    if (strcmp(option_name, "alpha") == 0) {
      options->alpha = atof(option_value);
    }
    else if (strcmp(option_name, "beta") == 0) {
      options->beta = atof(option_value);
    }
    else if (strcmp(option_name, "bigwig") == 0){
      options->output_bigwig = TRUE;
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
    else if (strcmp(option_name, "psp") == 0){
      options->output_psp = TRUE;
    }
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
    else if (strcmp(option_name, "version") == 0){
      options->output_version = TRUE;
    }
  }

  // Record the command line
  options->command_line = get_command_line(argc, argv);

  // Record the input file names
  options->wiggle_filename = argv[option_index];
  option_index++;

}

double linearTransformation(
  double y_i, 
  double y_max, 
  double y_min, 
  int n, 
  int beta, 
  double* sumgy
) {

	double g_max = 1;
	double g_min = (beta * g_max-g_max) / (n - 1);
	double gy_i;
	gy_i = g_min + (y_i - 0) * (g_max-g_min) / (y_max - 0); //Y_min is always 0	
	(*sumgy) += gy_i;
	return (gy_i);
}

void getFileInfo(char* filename, double* pmax, double* pmin, unsigned* stepsize, unsigned* seqsize) {

  // Open wiggle/bed/bigWig file
  struct metaWig *input = metaWigOpen(filename);
  struct slName *chrom, *chromList = metaWigChromList(input);
  *stepsize = (input->sectionList[0]).itemSpan;
  for (chrom = chromList; chrom != NULL; chrom = chrom->next) {
    struct lm *localmem = lmInit(0);
    struct bbiInterval *aList = metaIntervalsForChrom(input, chrom->name, localmem);
    while(aList) {
      if (aList->val >= *pmax) {
        *pmax = aList->val;
      }
      if (aList->val <= *pmin) {
        *pmin = aList->val;
      }
      aList = aList->next;
    }
  }
  slFreeList(&chromList);
  metaWigClose(&input);

}

 // This function will lack the sum of the positions with value=0 in the variableStep, 
 // also will be X times smalles where step=X or span=X
double getPriorSum(char* filename, double pmax, double pmin, int n, double beta) {

	double priorsum = 0;
	double score;

  // Open wiggle/bed/bigWig file
  struct metaWig *input = metaWigOpen(filename);
  struct slName *chrom, *chromList = metaWigChromList(input);
  for (chrom = chromList; chrom != NULL; chrom = chrom->next) {
    struct lm *localmem = lmInit(0);
    struct bbiInterval *aList = metaIntervalsForChrom(input, chrom->name, localmem);
    while(aList) {
			linearTransformation(aList->val, pmax, pmin, n, beta, &priorsum);
      aList = aList->next;
    }
  }
  slFreeList(&chromList);
  metaWigClose(&input);

	return priorsum;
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

  if (options.output_version) {
    fprintf(stderr, "createpriors %s\n", PACKAGE_VERSION);
    return 0;
  }

  // Must have wiggle file name
  if (!options.wiggle_filename) {
    fprintf(stderr, "%s", options.usage);
    return EXIT_FAILURE;
  }

	fprintf(stderr, "* Creating a prior with alpha=%f and beta=%f\n", options.alpha, options.beta);

  // Create output directory
  if (create_output_directory(
       options.output_dirname,
       options.allow_clobber,
       FALSE /* Don't print warning messages */
      )
    ) {
    // Failed to create output directory.
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }

  double pmax = 0.0;
  double pmin = 1.0;
  unsigned sequence_size = 0;
  unsigned step_size = 0;

	// Get the max/min values of the file.
	getFileInfo(options.wiggle_filename, &pmax, &pmin, &step_size, &sequence_size);

	printf("%f %f %d %d\n", pmax, pmin, step_size, sequence_size);

	double priorsum = getPriorSum(options.wiggle_filename, pmax, pmin, sequence_size, options.beta);

  return 0;
}

