/********************************************************************
 * FILE: create-prior.c
 * AUTHOR: Charles E. Grant, William Stafford Noble, Timothy Bailey
 * PROJECT: MEME suite
 * COPYRIGHT: 2011 UW
 ********************************************************************/

#include <errno.h>
#include <float.h>
#include <stdio.h>

#include "../config.h"
#include "io.h"
#include "simple-getopt.h"
#include "utils.h"
#include "wiggle-reader.h"

char* program_name = "createpriors";
VERBOSE_T verbosity = NORMAL_VERBOSE;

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
    "     --alpha <double> (default 1.0)\n"
    "     --beta <double> (default 10000.0)\n"
    "     --bigwig\n"
    "     --o <output dir> (default=createpriors_out)\n"
    "     --oc <output dir> (default=createpriors_out)\n"
    "     --psp\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "     --version\n"
    "\n";

  /* Make sure various options are set to NULL or defaults. */
  options->allow_clobber = TRUE;
  options->alpha = 1.0;
  options->beta = 10000.0;
  options->output_bigwig = FALSE;
  options->output_dirname = "create-priors_out";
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

static double linear_transformation(
  double y_i,
  double y_min,
  double y_max,
  unsigned int n,
  double beta
) {
  y_min = 0.0;
	double a = (beta - 1.0) / (n - 1);
	return a + (y_i - y_min) * (1.0 - a) / (y_max - y_min);
}

static void get_wiggle_info(
  WIGGLE_READER *reader,
  double* min_value,  // Smallest value in wiggle file
  double* max_value,  // Largest value in wiggile file
  unsigned* seqsize   // Sum of max postions in each chromosome
) {

  char *chrom = NULL;
  char *prev_chrom = NULL;
  size_t start = 0;
  size_t step = 0;
  size_t span = 0;
  size_t chrom_length = 0;
  double value = NaN();
  
  *min_value = DBL_MAX;
  *max_value = -DBL_MAX; 

  while(!get_wiggle_eof(reader)) {

    BOOLEAN_T read_value; 
    read_value = get_next_wiggle_record(
      reader,
      &chrom,
      &start,
      &step,
      &span,
      &value
    );
    if (read_value == FALSE) {
      die(
        "Faild to read value record from file %s.", 
        get_wiggle_filename(reader)
      );
    }

    if (value <= *min_value) {
      *min_value = value;
    }
    if (value >= *max_value) {
      *max_value = value;
    }

    // Look for changes in the chromosome
    if (prev_chrom ==NULL || strncmp(chrom, prev_chrom, WIGGLE_MAX_CHROM_NAME) == 0) {
      // Same chromosome as last time
      chrom_length += (start + step);
    }
    else {
      //  Chromosome has changed update sequence length
      *seqsize += chrom_length;
      chrom_length = (start + step);
    }
    prev_chrom = chrom;


  }

  // Last update for sequence length
  *seqsize += chrom_length;

}


 // This function will lack the sum of the positions with value=0 in the variableStep, 
 // also will be X times smalles where step=X or span=X
static double get_prior_sum(
  WIGGLE_READER *reader,
  double min_value, 
  double max_value, 
  size_t seq_length, 
  double beta
) {

  char *chrom = NULL;
  size_t start = 0;
  size_t step = 0;
  size_t span = 0;
  size_t num_records = 0;
  double value = NaN();
	double priorsum = 0;

  reset_wiggle_reader(reader);
  while(!get_wiggle_eof(reader)) {

    BOOLEAN_T read_value;
    read_value = get_next_wiggle_record(
      reader,
      &chrom,
      &start,
      &step,
      &span,
      &value
    );
    if (read_value == FALSE) {
      die(
        "Faild to read value record from file %s.", 
        get_wiggle_filename(reader)
      );
    }
    ++num_records;
    priorsum += 
        step * linear_transformation(
                      value,
                      min_value,
                      max_value,
                      seq_length,
                      beta
                    );
  }

  // Adjust for positions with no data
  double min_score = linear_transformation(0.0, min_value, max_value, seq_length, beta);
  priorsum += ((seq_length - (num_records * step)) * min_score);

	return priorsum;
}

static void create_priors(
  WIGGLE_READER *reader,
  char* output_dir, 
  int min_value, 
  int max_value, 
  size_t seq_length, 
  double alpha,
  double beta,
  double sum_priors
) {

	//Required for the loop below
	int pos; //position in the chromosome
	double raw_score = 0; //score per base
	double scaled_score = 0; //linear prior score
	double normalized_prior = 0; // raw prior value
	int result;

  // Open wiggle output file
  char* wiggle_path = make_path_to_file(output_dir, "priors.wig");
  errno = 0;
  FILE *output = fopen(wiggle_path, "wb");
  if (!output) {
    die("Can't open %s to write: %s\n", wiggle_path, strerror(errno));
  }

  // Print track line
  fprintf(
    output,
    "track type=wiggle_0 name=\"priors\" description=\"priors from %s\" "
    "windowingFunction=maximum alwaysZero=on\n",
    get_wiggle_filename(reader)
  );

  char *chrom = NULL;
  char *prev_chrom = NULL;
  size_t start = 0;
  size_t step = 0;
  size_t span = 0;
  double value = NaN();
  while(!get_wiggle_eof(reader)) {

    BOOLEAN_T read_value; 
    read_value = get_next_wiggle_record(
      reader,
      &chrom,
      &start,
      &step,
      &span,
      &value
    );
    if (read_value == FALSE) {
      die(
        "Faild to read value record from file %s.", 
        get_wiggle_filename(reader)
      );
    }

    scaled_score = linear_transformation(value, min_value, max_value, seq_length, beta);
    normalized_prior = (scaled_score * beta) / sum_priors;

    fprintf(output, "%ld\t%f\n", start, normalized_prior);

  }
  fclose(output);
	
}


/*************************************************************************
 * Entry point for create-priors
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

	fprintf(stderr, "Creating priors with alpha=%3.1f and beta=%.0f\n", options.alpha, options.beta);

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

  double min_value = NaN();
  double max_value = NaN();
  unsigned int sequence_size = 0;
  unsigned int step_size = 0;

  // Open the wiggle file as a wiggle file reader
  WIGGLE_READER *reader = create_wiggle_reader(options.wiggle_filename);

	// Get the max/min values from the wiggle file.
	get_wiggle_info(reader, &min_value, &max_value, &sequence_size);

	double priorsum = get_prior_sum(
    reader,
    min_value, 
    max_value, 
    sequence_size, 
    options.beta
  );

	create_priors(
    reader, 
    options.output_dirname, 
    min_value, 
    max_value, 
    sequence_size, 
    options.alpha, 
    options.beta, 
    priorsum 
  );

  free_wiggle_reader(reader);

  return 0;
}

