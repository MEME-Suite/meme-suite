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
 * Estimate pi_zero using a fixed lambda.
 *
 * This is step (b) in Algorithm 3.1 of Storey (2002).
 *
 * The estimated pi_zero is 
 *
 *          W(\lambda)
 *        ---------------
 *        (1 - \lambda) m
 *
 * where W(\lambda) is the number of p-values > lambda, and m is the
 * total number of p-values.
 *****************************************************************************/
double estimate_pi_zero_fixed_lambda
  (double   lambda,
   ARRAY_T* p_values)
{
  int num_pvalues = get_array_length(p_values);

  // Find the index of the first p-value that is greater than lambda.
  int start;
  for (start = 0; start < num_pvalues; start++) {
    if (get_array_item(start, p_values) >= lambda) {
      break;
    }
  }
  int num_greater = num_pvalues - start;

  // Compute pi_zero.
  double pi_zero = (double)num_greater / 
    ((1.0 - lambda) * (double)num_pvalues);

  // If no p-values exceeded the given lambda, we have no estimate for pi_zero.
  // In this case, substitute a dummy huge value.
  if (pi_zero == 0.0) {
    pi_zero = HUGE_VAL;
  }

  return(pi_zero);
}


/*****************************************************************************
 * Given a set of p-values, estimate the percentage of the empirical
 * distribution that is drawn according to the null hypothesis.
 *
 * This code implements the method described in John Storey, "A direct
 * approach to false discovery rates."  Journal of the Royal
 * Statistical Society B, 2002.
 *
 * Following is an illuminating excerpt from an email from Tim Bailey
 * regarding this estimation procedure.
 *
 * "The paper shows that the estimate of pi_0 will always be biased high.
 * 
 * "A careful reading also will convince one that E[pFDR] in the
 * algorithm is proportional to pi_0, for a fixed lambda.  (This
 * explains why your algorithm works only in terms of pi_0, whereas
 * the one in the paper works in terms of E[pFDR].)
 *
 * "So, the algorithm uses the minimum pi_0(lambda) observed for any
 * of the tested lambda as the "plug-in estimate" for pi_0.  It then
 * picks the lambda that gives the lowest MSE w/r to the plug-in
 * estimate under bootstrap sampling.  Since the plug-in estimate will
 * be biased high, so will the final, bootstrapped estimate of pi_0.
 *
 * "The last bit of explanation is a bit of hand-waving--I don't
 * really understand the rationale behind the plug-in estimate trick
 * in any depth."
 *****************************************************************************/
#define MIN_SAMPLES 100             // Minimum number of p-values required.
double estimate_pi_zero
  (int      num_bootstraps,  // How many bootstraps to perform.
   int      num_bootstrap_samples, // Number of p-values in each bootstrap.
   int      num_lambda,     // Number of lambda values to consider.
   float    max_lambda,      // Maximum lambda value to consider.
   ARRAY_T* p_values)
{
  int num_pvalues = get_array_length(p_values);

  // Sort the p-values in ascending order.
  sort_array(FALSE, p_values);

  // Allocate various arrays.
  ARRAY_T* pi_zeroes = allocate_array(num_lambda);
  ARRAY_T* mean_squared_errors = allocate_array(num_lambda);

  // Step through the requested lambdas.
  int i_lambda;
  for (i_lambda = 0; i_lambda < num_lambda; i_lambda++) {
    double lambda = ((double)(i_lambda + 1) / (double)num_lambda) * MAX_LAMBDA;

    // Get a simple estimate of pi_zero with a fixed lambda.
    double pi_zero = estimate_pi_zero_fixed_lambda(lambda, p_values);
    set_array_item(i_lambda, pi_zero, pi_zeroes);
  }

  // Find the minimal pi_zero.
  double min_pi_zero = get_array_minimum(pi_zeroes);
  if (verbosity > NORMAL_VERBOSE) {
    fprintf(stderr, "Minimal pi_zero = %g\n", min_pi_zero);
  }

  // Choose the lambda which minimizes the mean-squared error of our estimates.
  if (verbosity >= DUMP_VERBOSE) {
    fprintf(stderr, "Performing %d bootstraps.\n", num_bootstraps);
  }
  int i_bootstrap;
  for (i_bootstrap = 0; i_bootstrap < num_bootstraps; i_bootstrap++) {
    if (verbosity >= DUMP_VERBOSE) {
      fprintf(stderr, "Bootstrap %d\n", i_bootstrap);
    }

    // Create an array of bootstrapped p-values.
    ARRAY_T* bootstrapped_pvalues = bootstrap_array(p_values, 
						    num_bootstrap_samples);
    sort_array(FALSE, bootstrapped_pvalues);

    for (i_lambda = 0; i_lambda < num_lambda; i_lambda++) {
      double lambda = ((double)(i_lambda + 1) 
		       / (double)num_lambda) * MAX_LAMBDA;

      // Get a simple estimate of pi_zero with a fixed lambda.
      double pi_zero = estimate_pi_zero_fixed_lambda(lambda, 
						     bootstrapped_pvalues);

      // Estimated mean-squared error.
      // See Equation (28) in Storey (2002). 
      double error = pi_zero - min_pi_zero;
      double squared_error = error * error;
      incr_array_item(i_lambda, squared_error, mean_squared_errors);
    }
    free_array(bootstrapped_pvalues);
  }

  // Find the lambda with the minimal error.
  int best_lambda_index = 0;
  double minimal_error = get_array_item(0, mean_squared_errors);
  for (i_lambda = 1; i_lambda < num_lambda; i_lambda++) {
    double this_error = get_array_item(i_lambda, mean_squared_errors);
    if (this_error < minimal_error) {
      best_lambda_index = i_lambda;
      minimal_error = this_error;
    }
  }
  if (verbosity >= DUMP_VERBOSE) {
    fprintf(stderr, "Minimal error = %g\n", minimal_error);
    fprintf(stderr, "Index of best lambda = %d\n", best_lambda_index);
  }

  // Use the corresponding pi_zero.
  double pi_zero = get_array_item(best_lambda_index, pi_zeroes);
  
  // Ensure the pi_zero estimate is in the right range.
  pi_zero = MAX(MIN(pi_zero, 1.0), 0.0);

  if (verbosity >= NORMAL_VERBOSE) {
    //fprintf(stderr, "Estimated pi_0=%g\n", pi_zero);
  }

  // Free local dynamic memory.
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
 *
 * N.B. The max_lambda parameter is currently ignored.  The code uses
 * the MAX_LAMBDA macro instead.  It turns out that the results change
 * significantly if this is used as a variable rather than a macro.
 *************************************************************************/
void compute_qvalues
  (BOOLEAN_T compute_fdr,      // If true, only compute FDR, not q-value.
   BOOLEAN_T use_pi_zero,      // Estimate pi_zero; else just use 1.0.
   int       num_bootstraps,   // How many bootstraps to perform.
   int       num_bootstrap_samples, // Number of p-values in each bootstrap.
   int       num_lambda,      // Number of lambda values to consider.
   float     max_lambda,       // Maximum lambda value to consider.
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
  double pi_one = 1.0;
  if (use_pi_zero) {
    if (total_values != num_values) {
      fprintf(stderr, "Warning: Cannot estimate pi_zero without the complete range of p-values.\n");
      fprintf(stderr, "         Using pi_zero = 1.0.\n");
    } else if (total_values < MIN_SAMPLES) {
      fprintf(stderr, "Warning: Cannot estimate pi_zero accurately from fewer than %d p-values.\n", MIN_SAMPLES);
      fprintf(stderr, "         Using pi_zero = 1.0.\n");
    } else {
      // JCH : OK, I am just going to wack in some iteration here to generate the estimate multiple
      // times, then calculate the mean and std deviation.

      int est_num = 0;
      double total = 0.0;
      ARRAY_T* pi_one_ests = allocate_array(100);
      for (est_num = 0; est_num < 100; est_num++) {
	 double pi_zero_est = estimate_pi_zero(num_bootstraps,
				 num_bootstrap_samples,
				 num_lambda,
				 max_lambda,
				 pvalues);
         double pi_one_est = 1.0 - pi_zero_est;
	 total = total + pi_one_est;
         set_array_item(est_num,
		   pi_one_est,
		   pi_one_ests);
      }
      double final_pi_one = total / 100;

      double error = 0.0;
      double sum_squared_error = 0.0;
      for (est_num = 0; est_num < 100; est_num++) {
         error = get_array_item(est_num, pi_one_ests) - final_pi_one;
         //fprintf(stdout, "Error\t%g \n",error);
         sum_squared_error = sum_squared_error + (error * error);
      }

      double variance = sum_squared_error / 99;

      fprintf(stdout, "pi_1\t%g \tVar \t%g\n", final_pi_one, variance);

      pi_zero = 1.0 - final_pi_one;
	/*
      pi_zero = estimate_pi_zero(num_bootstraps,
				 num_bootstrap_samples,
				 num_lambda,
				 max_lambda,
				 pvalues); */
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

#define MAX_LINE 1000               // Longest allowed input line.
#define MAX_PVALUES 1000000         // Maximum allowed number of input lines.

int main
  (int    argc,
   char * argv[])
{

  // Default parameter settings.
  BOOLEAN_T compute_fdr = FALSE;  // By default, compute p-value.
  BOOLEAN_T use_pi_zero = FALSE; // By default, compute q-value, not just FDR.
  BOOLEAN_T out_pi_zero_only = FALSE; // By default pi_zero goes to stderr
  int       num_bootstraps = NUM_BOOTSTRAPS;
  long      seed = time(0);
  verbosity = NORMAL_VERBOSE;

  const int num_options = 5;
  cmdoption const options[] = {
    { "pi-zero", NO_VALUE },
    { "pi-zero-only", NO_VALUE },
    { "fdr", NO_VALUE},
    { "bootstraps", REQUIRED_VALUE },
    { "seed", REQUIRED_VALUE },
    { "verbosity", REQUIRED_VALUE }
  };

  // Define the usage message.
  char      usage[400] = "";
  strcat(usage, "USAGE: qvalue [options] <pvalues>\n");
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");
  strcat(usage, "     --pi-zero\n");
  strcat(usage, "     --pi-zero-only (no other ouput)\n");
  strcat(usage, "     --fdr\n");
  strcat(usage, "     --bootstraps <int> (default=1000)\n");
  strcat(usage, "     --seed <int> (default from clock)\n");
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
      use_pi_zero = TRUE;
    } else if (strcmp(option_name, "pi-zero-only") == 0) {
      use_pi_zero = TRUE;
      out_pi_zero_only = TRUE;
    } else if (strcmp(option_name, "fdr") == 0) {
      compute_fdr = TRUE;
    } else if (strcmp(option_name, "bootstraps") == 0) {
      num_bootstraps = atoi(option_value);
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
  compute_qvalues(compute_fdr, 
		  use_pi_zero,
		  NUM_BOOTSTRAPS, //num_bootstraps,
		  NUM_BOOTSTRAP_SAMPLES, //get_array_length(qvalues),
		  NUM_LAMBDA, //MIN(NUM_LAMBDA, get_array_length(qvalues) / 100),
		  MAX_LAMBDA,
		  get_array_length(qvalues),
		  qvalues);

  // Print to stdout.
  if(!out_pi_zero_only) {
     for (i_pvalue = 0; i_pvalue < num_pvalues; i_pvalue++) {
       printf("%g\t%g\n", 
	   get_array_item(i_pvalue, pvalues),
	   get_array_item(i_pvalue, qvalues));
     }
  }

  return(0);
}

#endif
