/****************************************************************************
 * FILE: check-alphabet.c
 * AUTHOR: James Johnson
 * CREATE DATE: 16 July 2014
 * PROJECT: MEME
 * DESCRIPTION: Test Alphabet related code.
 * COPYRIGHT: 2014, UQ
 ****************************************************************************/
#include "check-alphabet.h"
#include "../alphabet.c"

ALPH_T *DNA_ALPH;
ALPH_T *PROTEIN_ALPH;
#define SLOP 1e-12

START_TEST(test_dna_uniform_1) {
  ARRAY_T *result;
  result = get_uniform_frequencies(DNA_ALPH, NULL);
  ck_assert_int_eq(get_array_length(result), alph_size_core(DNA_ALPH));
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'A'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'C'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'G'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'T'), result), 0.25, SLOP);

  calc_ambigs(DNA_ALPH, false, result);
  ck_assert_int_eq(get_array_length(result), alph_size_full(DNA_ALPH));
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'A'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'C'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'G'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'T'), result), 0.25, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'W'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'S'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'M'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'K'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'R'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'Y'), result), 0.5, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'B'), result), 0.75, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'D'), result), 0.75, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'H'), result), 0.75, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'V'), result), 0.75, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'N'), result), 1.0, SLOP);
  free_array(result);
}
END_TEST

START_TEST(test_protein_uniform_1) {
  ARRAY_T *result;
  result = get_uniform_frequencies(PROTEIN_ALPH, NULL);
  ck_assert_int_eq(get_array_length(result), alph_size_core(PROTEIN_ALPH));
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'A'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'R'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'N'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'D'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'C'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'E'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'Q'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'G'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'H'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'I'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'L'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'K'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'M'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'F'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'P'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'S'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'T'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'W'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'Y'), result), 0.05, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'V'), result), 0.05, SLOP);

  calc_ambigs(PROTEIN_ALPH, false, result);
  ck_assert_int_eq(get_array_length(result), alph_size_full(PROTEIN_ALPH));
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'B'), result), 0.1, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'Z'), result), 0.1, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'J'), result), 0.1, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(PROTEIN_ALPH, 'X'), result), 1.0, SLOP);
  free_array(result);
}
END_TEST

START_TEST(test_load_markov_model_1) {
  ARRAY_T *result;
  int order = 1;
  result = load_markov_model(DNA_ALPH, &order, "data/bg_ord1_dna.txt");
  ck_assert_int_eq(get_array_length(result), 20);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'A'), result), 2.548e-01, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'C'), result), 2.446e-01, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'G'), result), 2.433e-01, SLOP);
  ckext_assert_dbl_eq(get_array_item(alph_index(DNA_ALPH, 'T'), result), 2.572e-01, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'A') + 1) * 4) + alph_index(DNA_ALPH, 'A'), result), 6.871e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'A') + 1) * 4) + alph_index(DNA_ALPH, 'C'), result), 5.377e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'A') + 1) * 4) + alph_index(DNA_ALPH, 'G'), result), 8.067e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'A') + 1) * 4) + alph_index(DNA_ALPH, 'T'), result), 5.167e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'C') + 1) * 4) + alph_index(DNA_ALPH, 'A'), result), 7.538e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'C') + 1) * 4) + alph_index(DNA_ALPH, 'C'), result), 7.034e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'C') + 1) * 4) + alph_index(DNA_ALPH, 'G'), result), 1.667e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'C') + 1) * 4) + alph_index(DNA_ALPH, 'T'), result), 8.227e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'G') + 1) * 4) + alph_index(DNA_ALPH, 'A'), result), 6.285e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'G') + 1) * 4) + alph_index(DNA_ALPH, 'C'), result), 5.698e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'G') + 1) * 4) + alph_index(DNA_ALPH, 'G'), result), 6.961e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'G') + 1) * 4) + alph_index(DNA_ALPH, 'T'), result), 5.383e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'T') + 1) * 4) + alph_index(DNA_ALPH, 'A'), result), 4.786e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'T') + 1) * 4) + alph_index(DNA_ALPH, 'C'), result), 6.356e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'T') + 1) * 4) + alph_index(DNA_ALPH, 'G'), result), 7.636e-02, SLOP);
  ckext_assert_dbl_eq(get_array_item(((alph_index(DNA_ALPH, 'T') + 1) * 4) + alph_index(DNA_ALPH, 'T'), result), 6.946e-02, SLOP);
  free_array(result);
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
  PROTEIN_ALPH = alph_protein();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  alph_release(PROTEIN_ALPH);
}

Suite *make_alphabet_suite (void) {
  Suite *s;
  TCase *uniform_freqs, *load_markov;
  s = suite_create("alphabet");
  
  uniform_freqs = tcase_create("uniform_freqs");
  suite_add_tcase(s, uniform_freqs);
  tcase_add_test(uniform_freqs, test_dna_uniform_1);
  tcase_add_test(uniform_freqs, test_protein_uniform_1);
  tcase_add_checked_fixture(uniform_freqs, setup, teardown);

  load_markov = tcase_create("load_markov");
  suite_add_tcase(s, load_markov);
  tcase_add_test(load_markov, test_load_markov_model_1);
  tcase_add_checked_fixture(load_markov, setup, teardown);

  return s;
}

