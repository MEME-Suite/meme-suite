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
  compute_qvalues(FALSE, 1.0, 3, pvalues);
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
  compute_qvalues(FALSE, 1.0, 3, pvalues);
  fail_if(get_array_item(0, pvalues) != 0.04); // 0.02 * 3 / 1 = 0.06  -> 0.04
  fail_if(get_array_item(1, pvalues) != 0.04); // 0.03 * 3 / 2 = 0.045 -> 0.04
  fail_if(get_array_item(2, pvalues) != 0.04); // 0.04 * 3 / 3 = 0.04  -> 0.04

  free_array(pvalues);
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
