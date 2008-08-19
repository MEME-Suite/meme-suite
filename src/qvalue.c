/*************************************************************************
 * FILE: qvalue.c
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 13 November 2007
 * PROJECT: MEME
 * COPYRIGHT: 2007, UW
 * DESCRIPTION: q value calculation, a la Benjamini Hochberg
 *************************************************************************/
#include "utils.h"
#include "qvalue.h"
#include "array.h"
#include <time.h>
#include <assert.h>
#include <stdio.h>

/*****************************************************************************
 * Given a set of p-values, estimate the percentage of the empirical
 * distribution that is drawn according to the null hypothesis.
 *
 * This code implements the method described in John Storey, "A direct
 * approach to false discovery rates."  Journal of the Royal
 * Statistical Society B, 2002.
 *****************************************************************************/
#define NUM_LAMBDA 100
#define MAX_LAMBDA 0.99
#define MAX_BOOTSTRAP 1000
double estimate_pi_zero
  (int      num_bootstraps,
   ARRAY_T* p_values)
{
  int num_pvalues = get_array_length(p_values);

  // Sort the p-values in ascending order.
  sort_array(FALSE, p_values);
  int i;
  fprintf(stderr, "pvalues:");
  for (i = 0; i < 10; i++) {
    fprintf(stderr, " %g", get_array_item(i, p_values));
  }
  fprintf(stderr, "\n");


  // Allocate various arrays.
  ARRAY_T* pi_zeroes = allocate_array(NUM_LAMBDA);
  ARRAY_T* mean_squared_errors = allocate_array(NUM_LAMBDA);

  // Step through the requested lambdas.
  int i_lambda;
  for (i_lambda = 0; i_lambda < NUM_LAMBDA; i_lambda++) {
    double lambda = ((double)(i_lambda + 1) / (double)NUM_LAMBDA) * MAX_LAMBDA;

    // Find the index of the first p-value that is greater than lambda.
    int start;
    for (start = 0; start < num_pvalues; start++) {
      if (get_array_item(start, p_values) >= lambda) {
	break;
      }
    }

    // Compute and store pi_zero.
    double pi_zero = ((double)(num_pvalues - start) / (double)num_pvalues)
      / (1.0 - lambda);
    assert(pi_zero > 0.0);
    set_array_item(i_lambda, pi_zero, pi_zeroes);
  }

  // Find the minimal pi_zero.
  double min_pi_zero = get_array_minimum(pi_zeroes);
  if (verbosity > NORMAL_VERBOSE) {
    fprintf(stderr, "Minimal pi_zero = %g\n", min_pi_zero);
  }

  // Examine which lambda level is most stable under the bootstrap.
  if (verbosity >= DUMP_VERBOSE) {
    fprintf(stderr, "Performing %d bootstraps.\n", num_bootstraps);
  }
  int i_bootstrap;
  for (i_bootstrap = 0; i_bootstrap < num_bootstraps; i_bootstrap++) {
    if (verbosity >= DUMP_VERBOSE) {
      fprintf(stderr, "Bootstrap %d\n", i_bootstrap);
    }

    // Create an array of bootstrapped p-values.
    ARRAY_T* bootstrapped_pvalues = bootstrap_array(p_values, MAX_BOOTSTRAP);
    sort_array(FALSE, bootstrapped_pvalues);

    fprintf(stderr, "bootstrapped_pvalues:");
    for (i = 0; i < 10; i++) {
      fprintf(stderr, " %g", get_array_item(i, bootstrapped_pvalues));
    }
    fprintf(stderr, "\n");

    for (i_lambda = 0; i_lambda < NUM_LAMBDA; i_lambda++) {
      double lambda = ((double)(i_lambda + 1) / (double)NUM_LAMBDA) * MAX_LAMBDA;

      // Find the index of the first p-value that is greater than lambda.
      int start;
      for (start = 0; start < MIN(MAX_BOOTSTRAP, num_pvalues) ; start++) {
        if (get_array_item(start, bootstrapped_pvalues) >= lambda) {
          break;
        }
      }

      // Compute pi_zero.
      int num_bootstrap = get_array_length(bootstrapped_pvalues);
      double pi_zero = ((double)(num_bootstrap - start) / (double)num_bootstrap) 
	/ (1.0 - lambda);

      // Estimated mean-squared error.
      double error = pi_zero - min_pi_zero;
      double squared_error = error * error;
      //      fprintf(stderr, "Wl=%d lambda[%d]=%g pi_zero=%g min_pi_zero=%g squared_error=%g\n",
      //	      num_pvalues - start, i_lambda, lambda, pi_zero, min_pi_zero, squared_error);
      incr_array_item(i_lambda, squared_error, mean_squared_errors);
    }
    free_array(bootstrapped_pvalues);
  }

  fprintf(stderr, "MSE: ");
  print_array(mean_squared_errors, 8, 6, FALSE, stderr);
  fprintf(stderr, "\n");

  fprintf(stderr, "pi_zeroes: ");
  print_array(pi_zeroes, 8, 6, FALSE, stderr);
  fprintf(stderr, "\n");

  // Find the pi_zero with the minimal error.
  double minimal_error = get_array_item(0, mean_squared_errors);
  double pi_zero = MAX(MIN(get_array_item(0, pi_zeroes), 1.0), 0.0);
  for (i_lambda = 1; i_lambda < NUM_LAMBDA; i_lambda++) {
    double this_error = get_array_item(i_lambda, mean_squared_errors);
    if (this_error < minimal_error) {
      pi_zero = MAX(MIN(get_array_item(i_lambda, pi_zeroes), 1.0), 0.0);
      minimal_error = this_error;
    }
  }

  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "Estimated pi_0=%g\n", pi_zero);
  }

  free_array(pi_zeroes);
  free_array(mean_squared_errors);
  return(pi_zero);
}

/*************************************************************************
 * Convert a set of p-values to a set of q-values.  The p-values must
 * be in sorted (ascending) order.  This function replaces them with
 * the corresponding q-values.
 *
 * The total_values parameter may be larger than the number of values
 * stored in the array of p-values, but then pi_zero cannot be estimated.
 *************************************************************************/
#define NUM_BOOTSTRAPS 100
void compute_qvalues
  (BOOLEAN_T compute_fdr,      // If true, only compute FDR, not q-value.
   BOOLEAN_T use_pi_zero,      // Estimate pi_zero; else just use 1.0.
   int       total_values,     // Total number of values.
   ARRAY_T*  pvalues)
{
  // Make sure we got at least one p-value.
  int num_values = get_array_length(pvalues);
  if (num_values == 0) {
    return;
  }

  // Verify that the p-values are in the right range.
  int i_pvalue;
  for (i_pvalue = 0; i_pvalue < num_values; i_pvalue++) {
    ATYPE this_pvalue = get_array_item(i_pvalue, pvalues);
    myassert(1, this_pvalue >= 0.0, "Negative p-value (%g)\n", this_pvalue);
    myassert(1, this_pvalue <= 1.0, "p-value > 1 (%g)\n", this_pvalue);
  }

  // Verify that the p-values are in sorted order.
  ATYPE prev_pvalue = get_array_item(0, pvalues);
  for (i_pvalue = 1; i_pvalue < num_values; i_pvalue++) {
    ATYPE this_pvalue = get_array_item(i_pvalue, pvalues);
    myassert(1, this_pvalue >= prev_pvalue, "Unsorted p-values (%g < %g)\n",
	     this_pvalue, prev_pvalue);
    prev_pvalue = this_pvalue;
  }

  // Estimate pi_zero, if requested.
  double pi_zero = 1.0;
  if (use_pi_zero) {
    if (total_values != num_values) {
      fprintf(stderr, "Warning: Cannot estimate pi_zero without the complete range of p-values.\n");
      fprintf(stderr, "         Using pi_zero = 1.0.\n");
    } else if (total_values < MAX_BOOTSTRAP) {
      fprintf(stderr, "Warning: Cannot estimate pi_zero accurately from fewer than %d p-values.\n", MAX_BOOTSTRAP);
      fprintf(stderr, "         Using pi_zero = 1.0.\n");
    } else {
      pi_zero = estimate_pi_zero(NUM_BOOTSTRAPS, pvalues);
    }
  }

  // Compute FDRs.
  for (i_pvalue = 0; i_pvalue < num_values; i_pvalue++) {
    ATYPE this_pvalue = get_array_item(i_pvalue, pvalues);
    ATYPE this_fdr = (pi_zero * this_pvalue * (float)total_values) 
      / (float)(i_pvalue + 1);
    set_array_item(i_pvalue, MIN(1.0,this_fdr), pvalues);
  }

  // No conversion if we only got one value or if only computing FDR.
  if ((num_values == 1) || (compute_fdr)) {
    return;
  }

  // Convert to q-values.
  prev_pvalue = get_array_item(num_values - 1, pvalues);
  for (i_pvalue = num_values - 2; i_pvalue >= 0; i_pvalue--) {
    ATYPE this_pvalue = get_array_item(i_pvalue, pvalues);
    if (prev_pvalue < this_pvalue) {
      set_array_item(i_pvalue, prev_pvalue, pvalues);
    }
    prev_pvalue = get_array_item(i_pvalue, pvalues);
  }
}

/*****************************************************************************
 * MAIN
 *****************************************************************************/
#ifdef MAIN

#include "simple-getopt.h"
VERBOSE_T verbosity = INVALID_VERBOSE;

#define MAX_LINE 1000
#define MAX_PVALUES 100000

int main
  (int    argc,
   char * argv[])
{

  // Default parameter settings.
  BOOLEAN_T compute_fdr = FALSE;  // By default, compute p-value.
  BOOLEAN_T estimate_pi_zero = FALSE; // By default, compute q-value, not just FDR.
  long      seed = time(0);
  verbosity = NORMAL_VERBOSE;

  const int num_options = 4;
  cmdoption const options[] = {
    { "pi-zero", NO_VALUE },
    { "fdr", NO_VALUE},
    { "seed", REQUIRED_VALUE },
    { "verbosity", REQUIRED_VALUE }
  };

  // Define the usage message.
  char      usage[400] = "";
  strcat(usage, "USAGE: qvalue [options] <pvalues>\n");
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");
  strcat(usage, "     --pi-zero\n");
  strcat(usage, "     --fdr\n");
  strcat(usage, "     --seed <int>\n");
  strcat(usage, "     --verbosity 1|2|3|4 (default = 2)\n");
  strcat(usage, "\n");

  // Parse the command line.
  int option_index = 0;
  char* option_name = NULL;
  char* option_value = NULL;
  const char *  message = NULL;
  char line[MAX_LINE];    // Buffer for reading.
  simple_setopt(argc, argv, num_options, options);
  while(1) {
    // Read the next option, and break if we're done.
    int c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    } else if (c < 0) {
      simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }

    if (strcmp(option_name, "pi-zero") == 0) {
      estimate_pi_zero = TRUE;
    } else if (strcmp(option_name, "fdr") == 0) {
      compute_fdr = TRUE;
    } else if (strcmp(option_name, "seed") == 0) {
      seed = atoi(option_value);
    } else if (strcmp(option_name, "verbosity") == 0) {
      verbosity = atoi(option_value);
    }
  }

  // Read the single required argument.
  if (option_index + 1 != argc) {
    fprintf(stderr, usage);
    exit(1);
  }
  char* pvalue_filename = argv[option_index];

  // Initialize the random number generator.
  my_srand(seed);

  // Read the p-values into a very large array.
  FILE* pvalue_file = NULL;
  if (open_file(pvalue_filename, "r", TRUE, "p-values", "p-values",
		&pvalue_file) == 0) {
    exit(1);
  }
  ARRAY_T* initial_pvalues = allocate_array(MAX_PVALUES);
  int i_pvalue = 0;
  while (fgets(line, MAX_LINE, pvalue_file) != NULL) {
    ATYPE pvalue;
    if (sscanf(line, "%lf", &pvalue) != 1) {
      die("Can't parse line %d in %s (%s).\n", i_pvalue, pvalue_filename, 
	  line);
    }
    if (i_pvalue >= MAX_PVALUES) {
      die("Can't read more than %d p-values.\n", MAX_PVALUES);
    }
    set_array_item(i_pvalue, pvalue, initial_pvalues);
    i_pvalue++;
  }
  fclose(pvalue_file);
  int num_pvalues = i_pvalue;
  if (verbosity >= NORMAL_VERBOSE) {
    fprintf(stderr, "Read %d p-values from %s.\n", num_pvalues, 
	    pvalue_filename);
  }

  // Make a smaller array to contain just the pvalues.
  ARRAY_T* pvalues = allocate_array(num_pvalues);
  for (i_pvalue = 0; i_pvalue < num_pvalues; i_pvalue++) {
    set_array_item(i_pvalue,
		   get_array_item(i_pvalue, initial_pvalues),
		   pvalues);
  }

  // Sort it.
  sort_array(FALSE, pvalues);

  // Make a copy of it.
  ARRAY_T* qvalues = allocate_array(num_pvalues);
  copy_array(pvalues, qvalues);

  // Compute q-values.
  compute_qvalues(compute_fdr, estimate_pi_zero, get_array_length(qvalues), qvalues);

  // Print to stdout.
  for (i_pvalue = 0; i_pvalue < num_pvalues; i_pvalue++) {
    printf("%g\t%g\n", 
	   get_array_item(i_pvalue, pvalues),
	   get_array_item(i_pvalue, qvalues));
  }

  return(0);
}

#endif
