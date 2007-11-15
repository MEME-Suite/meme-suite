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
  return 0;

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
