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
#include <string.h>
#include "check-alph-in.h"
#include "../alph-in.c"

#define SLOP 1e-12

const char *ALPHABET_DNA_SPEC = "data/my_alph.txt";
const char *ALPHABET_SPEC = "data/mod_spec.txt";

/*******************************************************************
 * Check that we correctly read a unusual custom alphabet from a file.
 ********************************************************************/
START_TEST(test_read_alphabet_from_file) {

  ALPH_T* alphabet = alph_load(ALPHABET_SPEC);
  fail_if(alphabet == NULL);
  alph_print(alphabet, stdout);
  alph_release(alphabet);

}
END_TEST

/*******************************************************************
 * Check that we can read the equivalent of the built in DNA_ALPH
 * from a file
 ********************************************************************/
START_TEST(test_read_dna_alphabet_from_file) {

  ALPH_T* alphabet = alph_load(ALPHABET_DNA_SPEC);
  fail_if(alphabet == NULL);
  ALPH_T* dna_alph = alph_dna();
  fail_if(!alph_equal(dna_alph, alphabet));
  alph_release(alphabet);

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
  tcase_add_test(standard, test_read_dna_alphabet_from_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
