/****************************************************************************
 * FILE: check-substmatrix.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/26/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test evolutionary models for nucleotide substitutions
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <stdio.h>
#include "check-substmatrix.h"
#include "../matrix.h"
#include "../alphabet.h"
#include "../evomodel.h"
#include "../substmatrix-table.h"
#include "../tree.h"


static ALPH_T* DNA_ALPH = NULL;

/****************************************************************************
 * This function peforms basic testinng the build_substmatrix_table
 ****************************************************************************/
START_TEST(test_build_substmatrix_table) {
  char* tree_filename = NULL;
  FILE* tree_file = NULL;
  TREE_T* tree = NULL;
  EVOMODEL_T* models[2] = { NULL, NULL };
  ARRAY_T* freqs = NULL;

  freqs = allocate_array(4);
  set_array_item(0, 0.25, freqs);
  set_array_item(1, 0.25, freqs);
  set_array_item(2, 0.25, freqs);
  set_array_item(3, 0.25, freqs);

  // Read the tree
  tree_filename = "yeast.tree";
  if (open_file(tree_filename, "r", 1, "tree", "tree", &tree_file) == 0) {
    exit(1);
  }
  read_tree(tree_file, &tree);
  fclose(tree_file);
  
  // Build the table of substitution matrices.
  models[0] = make_model(JC_MODEL, 2.0, 0.5, 0.0, freqs, FALSE);
  models[1] = make_model(JC_MODEL, 1.0, 0.5, 0.0, freqs, FALSE);
  SUBSTMATRIX_TABLE_T* table;
  table =  make_substmatrix_table(DNA_ALPH, tree, 2, models);
  int table_length = get_substmatrix_table_length(table);
  fail_unless(table_length == 2);

  // Test retreiving susbtition matrices from the table
  int i;
  for (i = 0; i < table_length; i++) {
    struct substmatrix_array* a = 
      get_substmatrix_array_from_table(table, i);
    int array_length = get_substmatrix_array_length(a);
    fail_unless(array_length == 6);
    int j;
    for (j = 0; j < array_length; j++) {
      double t = get_substmatrix_time(a, j);
      MATRIX_T* m = get_substmatrix_for_time(a, t);
      MATRIX_T* n = get_model_prob_matrix(DNA_ALPH, t, models[i]);
      fail_unless(equal_matrices(0.001, m, n));
      free_matrix(m);
      free_matrix(n);
    }
    free_substmatrix_array(a);
  }
  free_substmatrix_table(table);
  free_model(models[0]);
  free_model(models[1]);
  free_array(freqs);
  free_tree(TRUE, tree);
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_substmatrix_suite (void) {
  Suite *s = suite_create("\nUnit tests for substitution matrix\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_build_substmatrix_table);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
