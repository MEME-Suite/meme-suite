/****************************************************************************
 * FILE: check-psp-prior-block-reader.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 09/21/2010
 * PROJECT: MEME Suite
 * DESCRIPTION: Test prior block reader for PSP files.
 * COPYRIGHT: 2010, UW
 ****************************************************************************/
#include <stdio.h>
#include "check-psp-prior-block-reader.h"
#include "../prior-reader-from-psp.h"

/*******************************************************************
 * This function tests reading of prior blocks from PSP files
 ********************************************************************/
START_TEST(test_psp_reader) {
    
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_prior_block_reader_from_psp_suite (void) {
  Suite *s = suite_create("\nUnit tests for prior-block-reader-from-psp\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_psp_reader);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
