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
 * This functions tests reading an alignment into memory from a
 * clustalw file.
 ********************************************************************/
START_TEST(test_qvalue) {

  // Test a simple case with three values.
  pvalues = allocate_array(3);
  set_array_item(0, 0.01, pvalues);
  set_array_item(1, 0.10, pvalues);
  set_array_item(2, 0.50, pvalues);
  qvalues = compute_qvalues(pvalues);
  fail_if(get_array_item(0) != 0.01);  // 0.01 * 3 / 1 = 0.03
  fail_if(get_array_item(1) != 0.15);  // 0.10 * 3 / 2 = 0.15
  fail_if(get_array_item(2) != 0.50);  // 0.50 * 3 / 3 = 0.50
  free_array(qvalues);

  // Make sure it works with unsorted values as well.
  set_array_item(0, 0.01, pvalues);
  set_array_item(1, 0.50, pvalues);
  set_array_item(2, 0.10, pvalues);
  qvalues = compute_qvalues(pvalues);
  fail_if(get_array_item(0) != 0.01);
  fail_if(get_array_item(1) != 0.50);
  fail_if(get_array_item(2) != 0.15);
  free_array(qvalues);

  // Test the case where you get decreasing FDR with increasing score.
  set_array_item(0, 0.01, pvalues);
  set_array_item(1, 0.02, pvalues);
  set_array_item(2, 0.03, pvalues);
  qvalues = compute_qvalues(pvalues);
  fail_if(get_array_item(0) != 0.015);
  fail_if(get_array_item(1) != 0.015);
  fail_if(get_array_item(2) != 0.03);
  free_array(qvalues);

  free_array(pvalues);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_qvalue_suite (void) {
  Suite *s = suite_create("qvalue");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_qvalue);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
