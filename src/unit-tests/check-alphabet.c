/****************************************************************************
 * FILE: check-alphabet.c
 * AUTHOR: James Johnson
 * CREATE DATE: 16 July 2014
 * PROJECT: MEME
 * DESCRIPTION: Test Alphabet related code.
 * COPYRIGHT: 2014, UQ
 ****************************************************************************/
#include "check-alphabet.h"
#include "check-ext.h"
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

START_TEST(test_load_mm_1) {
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

START_TEST(test_load_mm_2) {
  ARRAY_T *result;
  int order = 1;
  char *syms = NULL;
  result = load_markov_model_without_alph("data/bg_ord1_dna.txt", &order, &syms);
  ck_assert_msg(strcmp("ACGT", syms) == 0, "Assertion 'strcmp(\"ACGT\", syms) == 0' failed: syms = \"%s\"", syms);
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
  free(syms);
}
END_TEST

START_TEST(test_resize_mm_1) {
  ARRAY_T *target;
  int order;
  target = allocate_array(20);
  set_array_item(0, 0.1, target); // A
  set_array_item(1, 0.2, target); // C
  set_array_item(2, 0.3, target); // G
  set_array_item(3, 0.4, target); // T
  set_array_item(4, 0.01, target); // AA
  set_array_item(5, 0.02, target); // AC
  set_array_item(6, 0.04, target); // AG
  set_array_item(7, 0.03, target); // AT
  set_array_item(8, 0.05, target); // CA
  set_array_item(9, 0.06, target); // CC
  set_array_item(10, 0.089, target); // CG
  set_array_item(11, 0.001, target); // CT
  set_array_item(12, 0.055, target); // GA
  set_array_item(13, 0.066, target); // GC
  set_array_item(14, 0.044, target); // GG
  set_array_item(15, 0.135, target); // GT
  set_array_item(16, 0.11, target); // TA
  set_array_item(17, 0.12, target); // TC
  set_array_item(18, 0.145, target); // TG
  set_array_item(19, 0.025, target); // TT
  // expand the array to add N's
  resize_markov_model(4, 5, target, &order);
  ck_assert_int_eq(get_array_length(target), 30);
  ck_assert_int_eq(order, 1);
  ckext_assert_dbl_eq(get_array_item(0, target), 0.1, SLOP); // A
  ckext_assert_dbl_eq(get_array_item(1, target), 0.2, SLOP); // C
  ckext_assert_dbl_eq(get_array_item(2, target), 0.3, SLOP); // G
  ckext_assert_dbl_eq(get_array_item(3, target), 0.4, SLOP); // T
  ckext_assert_dbl_eq(get_array_item(4, target), 0.0, SLOP); // N
  ckext_assert_dbl_eq(get_array_item(5, target), 0.01, SLOP); // AA
  ckext_assert_dbl_eq(get_array_item(6, target), 0.02, SLOP); // AC
  ckext_assert_dbl_eq(get_array_item(7, target), 0.04, SLOP); // AG
  ckext_assert_dbl_eq(get_array_item(8, target), 0.03, SLOP); // AT
  ckext_assert_dbl_eq(get_array_item(9, target), 0.0, SLOP); // AN
  ckext_assert_dbl_eq(get_array_item(10, target), 0.05, SLOP); // CA
  ckext_assert_dbl_eq(get_array_item(11, target), 0.06, SLOP); // CC
  ckext_assert_dbl_eq(get_array_item(12, target), 0.089, SLOP); // CG
  ckext_assert_dbl_eq(get_array_item(13, target), 0.001, SLOP); // CT
  ckext_assert_dbl_eq(get_array_item(14, target), 0.0, SLOP); // CN
  ckext_assert_dbl_eq(get_array_item(15, target), 0.055, SLOP); // GA
  ckext_assert_dbl_eq(get_array_item(16, target), 0.066, SLOP); // GC
  ckext_assert_dbl_eq(get_array_item(17, target), 0.044, SLOP); // GG
  ckext_assert_dbl_eq(get_array_item(18, target), 0.135, SLOP); // GT
  ckext_assert_dbl_eq(get_array_item(19, target), 0.0, SLOP); // GN
  ckext_assert_dbl_eq(get_array_item(20, target), 0.11, SLOP); // TA
  ckext_assert_dbl_eq(get_array_item(21, target), 0.12, SLOP); // TC
  ckext_assert_dbl_eq(get_array_item(22, target), 0.145, SLOP); // TG
  ckext_assert_dbl_eq(get_array_item(23, target), 0.025, SLOP); // TT
  ckext_assert_dbl_eq(get_array_item(24, target), 0.0, SLOP); // TN
  ckext_assert_dbl_eq(get_array_item(25, target), 0.0, SLOP); // NA
  ckext_assert_dbl_eq(get_array_item(26, target), 0.0, SLOP); // NC
  ckext_assert_dbl_eq(get_array_item(27, target), 0.0, SLOP); // NG
  ckext_assert_dbl_eq(get_array_item(28, target), 0.0, SLOP); // NT
  ckext_assert_dbl_eq(get_array_item(29, target), 0.0, SLOP); // NN
  free_array(target);
}
END_TEST

START_TEST(test_extend_mm_1) {
  ARRAY_T *target;
  int order;
  target = allocate_array(20);
  set_array_item(0, 0.1, target); // A
  set_array_item(1, 0.2, target); // C
  set_array_item(2, 0.3, target); // G
  set_array_item(3, 0.4, target); // T
  set_array_item(4, 0.01, target); // AA
  set_array_item(5, 0.02, target); // AC
  set_array_item(6, 0.04, target); // AG
  set_array_item(7, 0.03, target); // AT
  set_array_item(8, 0.05, target); // CA
  set_array_item(9, 0.06, target); // CC
  set_array_item(10, 0.089, target); // CG
  set_array_item(11, 0.001, target); // CT
  set_array_item(12, 0.055, target); // GA
  set_array_item(13, 0.066, target); // GC
  set_array_item(14, 0.044, target); // GG
  set_array_item(15, 0.135, target); // GT
  set_array_item(16, 0.11, target); // TA
  set_array_item(17, 0.12, target); // TC
  set_array_item(18, 0.145, target); // TG
  set_array_item(19, 0.025, target); // TT
  // expand the array to add N's
  extend_markov_model(DNA_ALPH, true, SUM_FREQS, target);
  ck_assert_int_eq(get_array_length(target), 30);
  ckext_assert_dbl_eq(get_array_item(0, target), 0.1, SLOP); // A
  ckext_assert_dbl_eq(get_array_item(1, target), 0.2, SLOP); // C
  ckext_assert_dbl_eq(get_array_item(2, target), 0.3, SLOP); // G
  ckext_assert_dbl_eq(get_array_item(3, target), 0.4, SLOP); // T
  ckext_assert_dbl_eq(get_array_item(4, target), 1.0, SLOP); // N
  ckext_assert_dbl_eq(get_array_item(5, target), 0.01, SLOP); // AA
  ckext_assert_dbl_eq(get_array_item(6, target), 0.02, SLOP); // AC
  ckext_assert_dbl_eq(get_array_item(7, target), 0.04, SLOP); // AG
  ckext_assert_dbl_eq(get_array_item(8, target), 0.03, SLOP); // AT
  ckext_assert_dbl_eq(get_array_item(9, target), 0.1, SLOP); // AN
  ckext_assert_dbl_eq(get_array_item(10, target), 0.05, SLOP); // CA
  ckext_assert_dbl_eq(get_array_item(11, target), 0.06, SLOP); // CC
  ckext_assert_dbl_eq(get_array_item(12, target), 0.089, SLOP); // CG
  ckext_assert_dbl_eq(get_array_item(13, target), 0.001, SLOP); // CT
  ckext_assert_dbl_eq(get_array_item(14, target), 0.2, SLOP); // CN
  ckext_assert_dbl_eq(get_array_item(15, target), 0.055, SLOP); // GA
  ckext_assert_dbl_eq(get_array_item(16, target), 0.066, SLOP); // GC
  ckext_assert_dbl_eq(get_array_item(17, target), 0.044, SLOP); // GG
  ckext_assert_dbl_eq(get_array_item(18, target), 0.135, SLOP); // GT
  ckext_assert_dbl_eq(get_array_item(19, target), 0.3, SLOP); // GN
  ckext_assert_dbl_eq(get_array_item(20, target), 0.11, SLOP); // TA
  ckext_assert_dbl_eq(get_array_item(21, target), 0.12, SLOP); // TC
  ckext_assert_dbl_eq(get_array_item(22, target), 0.145, SLOP); // TG
  ckext_assert_dbl_eq(get_array_item(23, target), 0.025, SLOP); // TT
  ckext_assert_dbl_eq(get_array_item(24, target), 0.4, SLOP); // TN
  ckext_assert_dbl_eq(get_array_item(25, target), 0.225, SLOP); // NA
  ckext_assert_dbl_eq(get_array_item(26, target), 0.266, SLOP); // NC
  ckext_assert_dbl_eq(get_array_item(27, target), 0.318, SLOP); // NG
  ckext_assert_dbl_eq(get_array_item(28, target), 0.191, SLOP); // NT
  ckext_assert_dbl_eq(get_array_item(29, target), 1.0, SLOP); // NN
  free_array(target);
}
END_TEST

START_TEST(test_extrapolate_mm_1) {
  ARRAY_T *target;
  int order;
  target = allocate_array(20);
  set_array_item(0, 2.548e-01, target); // A
  set_array_item(1, 2.446e-01, target); // C
  set_array_item(2, 2.433e-01, target); // G
  set_array_item(3, 2.572e-01, target); // T
  set_array_item(4, 6.871e-02, target); // AA
  set_array_item(5, 5.377e-02, target); // AC
  set_array_item(6, 8.067e-02, target); // AG
  set_array_item(7, 5.167e-02, target); // AT
  set_array_item(8, 7.538e-02, target); // CA
  set_array_item(9, 7.034e-02, target); // CC
  set_array_item(10, 1.667e-02, target); // CG
  set_array_item(11, 8.227e-02, target); // CT
  set_array_item(12, 6.285e-02, target); // GA
  set_array_item(13, 5.698e-02, target); // GC
  set_array_item(14, 6.961e-02, target); // GG
  set_array_item(15, 5.383e-02, target); // GT
  set_array_item(16, 4.786e-02, target); // TA
  set_array_item(17, 6.356e-02, target); // TC
  set_array_item(18, 7.636e-02, target); // TG
  set_array_item(19, 6.946e-02, target); // TT
  // extrapolate the array to add Ns
  extrapolate_markov_model(4, 5, 0.01, target);
  ck_assert_int_eq(get_array_length(target), 30);
  ckext_assert_dbl_eq(total_subarray(0, 5, target), 1.0, SLOP);
  ckext_assert_dbl_eq(total_subarray(5, 25, target), 1.0, SLOP);

  free_array(target);
}
END_TEST

START_TEST(test_extrapolate_mm_2) {
  ARRAY_T *target;
  int order, asize;
  target = allocate_array(20);
  set_array_item(0, 2.548e-01, target); // A
  set_array_item(1, 2.446e-01, target); // C
  set_array_item(2, 2.433e-01, target); // G
  set_array_item(3, 2.572e-01, target); // T
  set_array_item(4, 6.871e-02, target); // AA
  set_array_item(5, 5.377e-02, target); // AC
  set_array_item(6, 8.067e-02, target); // AG
  set_array_item(7, 5.167e-02, target); // AT
  set_array_item(8, 7.538e-02, target); // CA
  set_array_item(9, 7.034e-02, target); // CC
  set_array_item(10, 1.667e-02, target); // CG
  set_array_item(11, 8.227e-02, target); // CT
  set_array_item(12, 6.285e-02, target); // GA
  set_array_item(13, 5.698e-02, target); // GC
  set_array_item(14, 6.961e-02, target); // GG
  set_array_item(15, 5.383e-02, target); // GT
  set_array_item(16, 4.786e-02, target); // TA
  set_array_item(17, 6.356e-02, target); // TC
  set_array_item(18, 7.636e-02, target); // TG
  set_array_item(19, 6.946e-02, target); // TT
  // extrapolate the array to add all ambiguous symbols
  asize = alph_size_all(DNA_ALPH);
  extrapolate_markov_model(4, asize, 0.01, target);
  ck_assert_int_eq(get_array_length(target), asize + (asize * asize));
  ckext_assert_dbl_eq(total_subarray(0, asize, target), 1.0, SLOP);
  ckext_assert_dbl_eq(total_subarray(asize, asize * asize, target), 1.0, SLOP);

  free_array(target);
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
  TCase *uniform_freqs, *load_mm, *resize_mm, *extend_mm, *extrapolate_mm_1, *extrapolate_mm_2;
  s = suite_create("alphabet");
  
  uniform_freqs = tcase_create("uniform_freqs");
  suite_add_tcase(s, uniform_freqs);
  tcase_add_test(uniform_freqs, test_dna_uniform_1);
  tcase_add_test(uniform_freqs, test_protein_uniform_1);
  tcase_add_checked_fixture(uniform_freqs, setup, teardown);

  load_mm = tcase_create("load_mm");
  suite_add_tcase(s, load_mm);
  tcase_add_test(load_mm, test_load_mm_1);
  tcase_add_test(load_mm, test_load_mm_2);
  tcase_add_checked_fixture(load_mm, setup, teardown);

  resize_mm = tcase_create("resize_mm");
  suite_add_tcase(s, resize_mm);
  tcase_add_test(resize_mm, test_resize_mm_1);
  tcase_add_checked_fixture(resize_mm, setup, teardown);

  extend_mm = tcase_create("extend_mm");
  suite_add_tcase(s, extend_mm);
  tcase_add_test(extend_mm, test_extend_mm_1);
  tcase_add_checked_fixture(extend_mm, setup, teardown);

  extrapolate_mm_1 = tcase_create("extrapolate_mm_wild");
  suite_add_tcase(s, extrapolate_mm_1);
  tcase_add_test(extrapolate_mm_1, test_extrapolate_mm_1);
  tcase_add_checked_fixture(extrapolate_mm_1, setup, teardown);

  extrapolate_mm_2 = tcase_create("extrapolate_mm_all");
  suite_add_tcase(s, extrapolate_mm_2);
  tcase_add_test(extrapolate_mm_2, test_extrapolate_mm_2);
  tcase_add_checked_fixture(extrapolate_mm_2, setup, teardown);

  return s;
}

