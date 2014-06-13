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
#include "check-alph-in.h"
#include "../alph-in.c"

#define SLOP 1e-12

/*******************************************************************
 * Check invcomp_dna function for converting a sequence string
 * to its reverse complement in place.
 ********************************************************************/
START_TEST(test_read_alphabet_from_file) {

  ALPH_T* alphabet = alph_load("data/my_alph.txt");
  fail_if(alphabet == NULL);
  alph_print(alphabet, stdout);

}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_alph_in_suite (void) {
  Suite *s = suite_create("\nUnit tests for custom alphabet support\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_alphabet_from_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
