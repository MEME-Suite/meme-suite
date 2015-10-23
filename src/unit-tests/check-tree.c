/****************************************************************************
 * FILE: check-clustalw-io.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/16/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test IO for clustalw files.
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "check-tree.h"
#include "../rdb-matrix.h"
#include "../tree.h"

/*******************************************************************
 * This functions tests reading an alignment into memory from a
 * clustalw file.
 * FIXME this doesn't appear to actually test anything?!
 ********************************************************************/
START_TEST(test_get_leaf_distances) {
  TREE_T *tree = read_tree_from_file("yeast.tree");
  RDB_MATRIX_T *matrix = get_leaf_distances(tree);
  //print_rdb_matrix(matrix, FALSE, 10, 2, stdout);
  free_tree(TRUE, tree);
  free_rdb_matrix(matrix);
  tree = read_tree_from_file("test.tree");
  matrix = get_leaf_distances(tree);
  //print_rdb_matrix(matrix, FALSE, 10, 2, stdout);
  free_tree(TRUE, tree);
  free_rdb_matrix(matrix);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_tree_suite (void) {
  Suite *s = suite_create("tree");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_get_leaf_distances);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
