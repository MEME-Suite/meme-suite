/****************************************************************************
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 15 September 2009
 * PROJECT: MEME
 * DESCRIPTION: Test empirical q-value calculation module
 * COPYRIGHT: 2009, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#define MYRAND 1 // Use a simple random number generator, for reproducibility.
#include "check-empirical-qvalue.h"
#include "check-ext.h"
#include "../array.h"
#include "../qvalue.h"

/*******************************************************************
 * This functions tests the q-value calculation routine.
 ********************************************************************/
#define SLOP 1e-12
START_TEST(test_empirical_qvalue) {
  VERBOSE_T temp_verbosity = verbosity;
  // turn off annoying messages
  verbosity = QUIET_VERBOSE;

  ARRAY_T* observed_scores = allocate_array(5);
  ARRAY_T* null_scores = allocate_array(5);

  set_array_item(0, 25.0, observed_scores);
  set_array_item(1, 24.0, observed_scores);
  set_array_item(2, 23.0, observed_scores);
  set_array_item(3, 22.0, observed_scores);
  set_array_item(4, 21.0, observed_scores);

  set_array_item(0, 24.0, null_scores);
  set_array_item(1, 24.0, null_scores);
  set_array_item(2, 21.0, null_scores);
  set_array_item(3, 19.0, null_scores);
  set_array_item(4, 17.0, null_scores);

  // Compute FDRs.
  compute_qvalues_empirical(TRUE,  // Stop before computing q-values.
                            FALSE, // Good score is NOT low.
                            null_scores, observed_scores);

  ckext_assert_dbl_eq(get_array_item(0, observed_scores), 0.0/1.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(1, observed_scores), 2.0/2.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(2, observed_scores), 2.0/3.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(3, observed_scores), 2.0/4.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(4, observed_scores), 3.0/5.0, SLOP);

  // Re-set the observed scores.
  set_array_item(0, 25.0, observed_scores);
  set_array_item(1, 24.0, observed_scores);
  set_array_item(2, 23.0, observed_scores);
  set_array_item(3, 22.0, observed_scores);
  set_array_item(4, 21.0, observed_scores);

  // Compute q-values.
  compute_qvalues_empirical(FALSE, // Don't stop at FDR calculation.
                            FALSE, // Good score is NOT low.
                            null_scores, observed_scores);

  ckext_assert_dbl_eq(get_array_item(0, observed_scores), 0.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(1, observed_scores), 2.0/4.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(2, observed_scores), 2.0/4.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(3, observed_scores), 2.0/4.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(4, observed_scores), 3.0/5.0, SLOP);

  // Test again, but with ties in the observed scores.
  set_array_item(0, 25.0, observed_scores);
  set_array_item(1, 24.0, observed_scores);
  set_array_item(2, 23.0, observed_scores);
  set_array_item(3, 21.0, observed_scores);
  set_array_item(4, 21.0, observed_scores);

  // Compute FDRs.
  compute_qvalues_empirical(TRUE,  // Stop at FDR calculation.
                            FALSE, // Good score is NOT low.
                            null_scores, observed_scores);

  ckext_assert_dbl_eq(get_array_item(0, observed_scores), 0.0/1.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(1, observed_scores), 2.0/2.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(2, observed_scores), 2.0/3.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(3, observed_scores), 3.0/5.0, SLOP);
  ckext_assert_dbl_eq(get_array_item(4, observed_scores), 3.0/5.0, SLOP);

  free_array(observed_scores);
  free_array(null_scores);
  verbosity = temp_verbosity;
}
END_TEST

Suite *make_empirical_qvalue_suite (void) {
  Suite *s = suite_create("empirical-qvalue");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_empirical_qvalue);
  return s;
}
