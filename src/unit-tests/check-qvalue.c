/****************************************************************************
 * FILE: check-qvalue.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 11/13/2007
 * PROJECT: MEME
 * DESCRIPTION: Test q-value calculation module
 * COPYRIGHT: 2007, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#define MYRAND 1 // Use a simple random number generator, for reproducibility.
#include "check-qvalue.h"
#include "../array.h"
#include "../qvalue.h"

/*******************************************************************
 * This functions tests the q-value calculation routine.
 ********************************************************************/
#define SLOP 1e-12
START_TEST(test_qvalue) {

  ARRAY_T* pvalues = allocate_array(3);

  // Test a simple case with three values.
  set_array_item(0, 0.01, pvalues);
  set_array_item(1, 0.10, pvalues);
  set_array_item(2, 0.50, pvalues);
  compute_qvalues(FALSE, // compute_fdr
		  FALSE, // use_pi_zero
		  FALSE, // don't store pi-zero in a file
		  NUM_BOOTSTRAPS,
		  NUM_BOOTSTRAP_SAMPLES,
		  NUM_LAMBDA,
		  MAX_LAMBDA,
		  3, // total_values
		  pvalues,
      NULL // No sampled pvalues
    );
  // 0.01 * 3 / 1 = 0.03
  fail_if(!(almost_equal(get_array_item(0, pvalues), 0.03, SLOP)));
  // 0.10 * 3 / 2 = 0.15
  fail_if(!(almost_equal(get_array_item(1, pvalues), 0.15, SLOP)));
  // 0.50 * 3 / 3 = 0.50
  fail_if(!(almost_equal(get_array_item(2, pvalues), 0.50, SLOP)));

  // Test the case where you get decreasing FDR with increasing score.
  set_array_item(0, 0.02, pvalues);
  set_array_item(1, 0.03, pvalues);
  set_array_item(2, 0.04, pvalues);
  compute_qvalues(FALSE, // Don't stop after FDR.
		FALSE, // use_pi_zero
		FALSE, // Don't store pi-zero in a file.
		NUM_BOOTSTRAPS,
		NUM_BOOTSTRAP_SAMPLES,
		NUM_LAMBDA,
		MAX_LAMBDA,
		3, // total_values
		pvalues,
    NULL // No sampled pvalues
  );
  fail_if(get_array_item(0, pvalues) != 0.04); // 0.02 * 3 / 1 = 0.06  -> 0.04
  fail_if(get_array_item(1, pvalues) != 0.04); // 0.03 * 3 / 2 = 0.045 -> 0.04
  fail_if(get_array_item(2, pvalues) != 0.04); // 0.04 * 3 / 3 = 0.04  -> 0.04
  free_array(pvalues);

  // Now test the pi_zero estimation routine.
  pvalues = allocate_array(100);
  set_array_item(0,  0.974, pvalues);
  set_array_item(1,  0.00452, pvalues);
  set_array_item(2,  0.691, pvalues);
  set_array_item(3,  0.0186, pvalues);
  set_array_item(4,  0.406, pvalues);
  set_array_item(5,  0.268, pvalues);
  set_array_item(6,  0.685, pvalues);
  set_array_item(7,  0.157, pvalues);
  set_array_item(8,  0.518, pvalues);
  set_array_item(9,  0.863, pvalues);
  set_array_item(10, 0.175, pvalues);
  set_array_item(11, 0.456, pvalues);
  set_array_item(12, 0.15, pvalues);
  set_array_item(13, 0.146, pvalues);
  set_array_item(14, 0.538, pvalues);
  set_array_item(15, 0.641, pvalues);
  set_array_item(16, 0.476, pvalues);
  set_array_item(17, 0.939, pvalues);
  set_array_item(18, 0.166, pvalues);
  set_array_item(19, 0.904, pvalues);
  set_array_item(20, 0.391, pvalues);
  set_array_item(21, 0.367, pvalues);
  set_array_item(22, 0.0189, pvalues);
  set_array_item(23, 0.993, pvalues);
  set_array_item(24, 0.988, pvalues);
  set_array_item(25, 0.0447, pvalues);
  set_array_item(26, 0.182, pvalues);
  set_array_item(27, 0.386, pvalues);
  set_array_item(28, 0.245, pvalues);
  set_array_item(29, 0.268, pvalues);
  set_array_item(30, 0.583, pvalues);
  set_array_item(31, 0.215, pvalues);
  set_array_item(32, 0.234, pvalues);
  set_array_item(33, 0.998, pvalues);
  set_array_item(34, 0.833, pvalues);
  set_array_item(35, 0.921, pvalues);
  set_array_item(36, 0.0227, pvalues);
  set_array_item(37, 0.31, pvalues);
  set_array_item(38, 0.789, pvalues);
  set_array_item(39, 0.877, pvalues);
  set_array_item(40, 0.0706, pvalues);
  set_array_item(41, 0.54, pvalues);
  set_array_item(42, 0.887, pvalues);
  set_array_item(43, 0.415, pvalues);
  set_array_item(44, 0.0801, pvalues);
  set_array_item(45, 0.249, pvalues);
  set_array_item(46, 0.905, pvalues);
  set_array_item(47, 0.743, pvalues);
  set_array_item(48, 0.212, pvalues);
  set_array_item(49, 0.718, pvalues);
  set_array_item(50, 0.946, pvalues);
  set_array_item(51, 0.166, pvalues);
  set_array_item(52, 0.52, pvalues);
  set_array_item(53, 0.245, pvalues);
  set_array_item(54, 0.995, pvalues);
  set_array_item(55, 0.0271, pvalues);
  set_array_item(56, 0.0591, pvalues);
  set_array_item(57, 0.99, pvalues);
  set_array_item(58, 0.792, pvalues);
  set_array_item(59, 0.42, pvalues);
  set_array_item(60, 0.506, pvalues);
  set_array_item(61, 0.402, pvalues);
  set_array_item(62, 0.343, pvalues);
  set_array_item(63, 0.0396, pvalues);
  set_array_item(64, 0.955, pvalues);
  set_array_item(65, 0.0099, pvalues);
  set_array_item(66, 0.0598, pvalues);
  set_array_item(67, 0.907, pvalues);
  set_array_item(68, 0.976, pvalues);
  set_array_item(69, 0.897, pvalues);
  set_array_item(70, 0.0535, pvalues);
  set_array_item(71, 0.995, pvalues);
  set_array_item(72, 0.375, pvalues);
  set_array_item(73, 0.681, pvalues);
  set_array_item(74, 0.65, pvalues);
  set_array_item(75, 0.308, pvalues);
  set_array_item(76, 0.766, pvalues);
  set_array_item(77, 0.256, pvalues);
  set_array_item(78, 0.203, pvalues);
  set_array_item(79, 0.0584, pvalues);
  set_array_item(80, 0.131, pvalues);
  set_array_item(81, 0.335, pvalues);
  set_array_item(82, 0.995, pvalues);
  set_array_item(83, 0.193, pvalues);
  set_array_item(84, 0.863, pvalues);
  set_array_item(85, 0.127, pvalues);
  set_array_item(86, 0.73, pvalues);
  set_array_item(87, 0.213, pvalues);
  set_array_item(88, 0.00874, pvalues);
  set_array_item(89, 0.792, pvalues);
  set_array_item(90, 0.658, pvalues);
  set_array_item(91, 0.774, pvalues);
  set_array_item(92, 0.0905, pvalues);
  set_array_item(93, 0.181, pvalues);
  set_array_item(94, 0.778, pvalues);
  set_array_item(95, 0.0296, pvalues);
  set_array_item(96, 0.308, pvalues);
  set_array_item(97, 0.876, pvalues);
  set_array_item(98, 0.0327, pvalues);
  set_array_item(99, 0.624, pvalues);

  double pi_zero = estimate_pi_zero(
            NULL,
            100,
				    NUM_BOOTSTRAP_SAMPLES,
				    NUM_LAMBDA,
				    MAX_LAMBDA,
				    pvalues);

  fprintf(stderr, "pi_zero=%g\n", pi_zero);
  fail_if(!almost_equal(pi_zero, 0.830105, 0.00001));
  free_array(pvalues);

  ARRAY_T* observed_scores = allocate_array(5);
  set_array_item(0,  0.01, observed_scores);
  set_array_item(1,  0.72, observed_scores);
  set_array_item(2,  0.45, observed_scores);
  set_array_item(3,  0.48, observed_scores);
  set_array_item(4,  1.09, observed_scores);

  ARRAY_T* null_scores = allocate_array(10);
  set_array_item(0,  0.0, null_scores);
  set_array_item(1,  0.1, null_scores);
  set_array_item(2,  0.2, null_scores);
  set_array_item(3,  0.3, null_scores);
  set_array_item(4,  0.4, null_scores);
  set_array_item(5,  0.5, null_scores);
  set_array_item(6,  0.6, null_scores);
  set_array_item(7,  0.7, null_scores);
  set_array_item(8,  0.8, null_scores);
  set_array_item(9,  0.9, null_scores);

  convert_scores_to_pvalues(FALSE /* good score is high */, 
			    observed_scores, null_scores);
  fprintf(stderr, "p-values: ");
  print_array(observed_scores, 6, 3, TRUE, stderr);

  fail_if(!almost_equal(get_array_item(0, observed_scores),
			10.0 / 11.0,
			0.000001));
  fail_if(!almost_equal(get_array_item(1, observed_scores),
			6.0 / 11.0,
			0.000001));
  fail_if(!almost_equal(get_array_item(2, observed_scores),
			6.0 / 11.0,
			0.000001));
  fail_if(!almost_equal(get_array_item(3, observed_scores),
			3.0 / 11.0,
			0.000001));
  fail_if(!almost_equal(get_array_item(4, observed_scores),
			1.0 / 11.0,
			0.000001));

  free_array(observed_scores);
  free_array(null_scores);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_qvalue_suite (void) {
  Suite *s = suite_create("\nUnit tests for qvalue\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_qvalue);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
