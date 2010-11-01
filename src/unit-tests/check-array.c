/****************************************************************************
 * FILE: check-cisml.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 01/10/2008
 * PROJECT: MEME
 * DESCRIPTION: Test CisML related code.
 * COPYRIGHT: 2008, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "../array.h"
#include "check-array.h"

#define SLOP 1e-12

/*******************************************************************
 * Check invcomp_dna function for converting a sequence string
 * to its reverse complement in place.
 ********************************************************************/
START_TEST(test_read_array_from_file) {

  ARRAY_T *array = read_array_from_file("data/array.txt");
  fail_if(array == NULL);
  int array_length = get_array_length(array);
  fail_if(array_length != 10);
  int i;
  for(i = 1; i <= array_length; ++i) {
    double value = get_array_item(i - 1, array);
    fail_if(!(almost_equal(value, (((double) i)/ array_length), SLOP)));
  }
  free_array(array);


}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_array_suite (void) {
  Suite *s = suite_create("\nUnit tests for arrays\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_array_from_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
