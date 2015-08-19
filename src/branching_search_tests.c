/*
 * @file branching_search_tests.c
 *
 * A testing program for the branching_search module
 *
 * $Id$
 *
 * $Log$
 * Revision 1.1.2.2  2006/03/02 04:07:13  twhitington
 * Debugged branching_search.c, with use of program branching_search_tests.c.
 *
 * Revision 1.1.2.1  2006/02/23 23:18:23  twhitington
 * branching_search_tests.c added. Contains tests for branching_search.c.
 *
 *
 */

#include "calculate_p_y.h"
#include "meme.h"
#include "branching_search_tests.h"
#include "read_seq_file.h"
#include "hash_alph.h"

#define trace(Y)     fprintf(stderr,Y)


// Local functions:
static void next_pY_branching_tests();
static void npyb_tests_basic();
static void npyb_tests_realistic();
static void create_diff_cols_tests();
static void print_arr(
  int *arr,           ///< The array to print.
  int arr_len         ///< Length of array.
);
static void print_char_arr(
  char *arr,           ///< The array to print.
  int arr_len         ///< Length of array.
);
static void print_matrix2(
 int** matrix,       ///< The matrix
 int nrows,          ///< The number of rows
 int ncols           ///< The number of columns
);


/**
 * A program which does black box module testing on the SEED object.
 */
int main(
  int argc,     ///< Not used.
  char *argv[]  ///< Not used.
)
{
  // hashing is used => need to initialise hashalph:
  int alength = setup_hash_alph(DNA0);

  next_pY_branching_tests();
  create_diff_cols_tests();
  return (0);
}


static void next_pY_branching_tests() {
  trace("Started next_pY_branching_tests...\n");
  npyb_tests_basic();
  npyb_tests_realistic();
  trace("Completed next_pY_branching_tests.\n");
}


/* Basic tests (in which the correct output is known) for the case when the
 * dataset is DNA:
 */
static void npyb_tests_basic() {
  trace("Started basic tests...\n");

  // Objects required during tests...
  DATASET *test_ds = (DATASET *) mymalloc(sizeof(DATASET));
  test_ds->samples = NULL;
  test_ds->n_samples = 1;
  // Just one sequence, of length 5:
  int length = 5;
  Resize(test_ds->samples, 1, SAMPLE *);
  SAMPLE *test_s = (SAMPLE *) mymalloc(sizeof(SAMPLE));
  test_s->seq = "ACGTA";
  test_s->res = (char *) mymalloc(length * (int) sizeof(char));
  test_s->length = length;
  int i;
  for (i=0; i<length; i++) { 
    int c = (int) test_s->seq[i];
    int e = hash(c);
    test_s->res[i] = e;
  }
  create_2array(test_s->pY, int, 3, length);
  test_ds->samples[0] = test_s;

  int test_w = 3;
  int test_pYidx = 0;
  int test_col_a_idx;
  int test_col_b_idx;
  int test_col_a[4]; // 4 Letters in DNA alphabet
  int test_col_b[4]; // 4 Letters in DNA alphabet
  int *pY;

  // For first set of tests, col_b is dummy:
  test_col_b_idx = -1;

  // Tests 1 to 3: Boundary value tests on col_a:

  // TEST 1...
  trace("\nStarting TEST 1...\n");
  // Set pY:
  test_s = test_ds->samples[0];
  pY = test_s->pY[test_pYidx];
  pY[0] = 2;
  pY[1] = 2;
  pY[2] = 2;
  pY[3] = 0;
  pY[4] = 0;
  // Prepare the inputs to npyb:
  test_col_a[0] = -1;
  test_col_a[1] = 1;
  test_col_a[2] = 0;
  test_col_a[3] = 0;
  test_col_a_idx = 0;
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx,
                    test_col_a, test_col_b);
  trace("Observed pY array:\n");
  print_arr(pY, length);
  trace("Expected pY array:\n[1 3 2 0 0]\n");
  trace("Finished TEST 1.\n\n");

  // TEST 2...
  trace("\nStarting TEST 2...\n");
  // Set pY:
  pY[0] = 2;
  pY[1] = 2;
  pY[2] = 2;
  pY[3] = 0;
  pY[4] = 0;
  // Prepare the inputs to npyb:
  test_col_a_idx = 1;
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx,
                    test_col_a, test_col_b);
  trace("Observed pY array:\n");
  print_arr(pY, length);
  trace("Expected pY array:\n[3 2 2 0 0]\n");
  trace("Finished TEST 2.\n\n");

  // TEST 3...
  trace("\nStarting TEST 3...\n");
  // Set pY:
  pY[0] = 2;
  pY[1] = 2;
  pY[2] = 2;
  pY[3] = 0;
  pY[4] = 0;
  // Prepare the inputs to npyb:
  test_col_a_idx = 2;
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx,
                    test_col_a, test_col_b);
  trace("Observed pY array:\n");
  print_arr(pY, length);
  trace("Expected pY array:\n[2 2 1 0 0]\n");
  trace("Finished TEST 3.\n\n");

  // Set pY:
  pY[0] = 2;
  pY[1] = 2;
  pY[2] = 2;
  pY[3] = 0;
  pY[4] = 0;

  // Tests 4 & 5: Erroneous input:
  // Test 4:
/*   trace("\nStarting TEST 4...\n"); */
/*   // Prepare the inputs to npyb: */
/*   test_col_a_idx = -1; */
/*   trace("Expected output: ERROR.\n"); */
/*   next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx, */
/*                     test_col_a, test_col_b); */
/*   trace("Finished TEST 4.\n\n"); */
  
  // Tests 5:
/*   trace("\nStarting TEST 5...\n"); */
/*   // Set pY: */
/*   // Prepare the inputs to npyb: */
/*   test_col_a_idx = 3; */
/*   trace("Expected output: ERROR.\n"); */
/*   next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx, */
/*                     test_col_a, test_col_b); */
/*   trace("Finished TEST 5.\n\n"); */


  // Tests 6 & 7: Boundary value tests on col_b:
  test_col_a_idx = 0;
  test_col_b[0] = 0;
  test_col_b[1] = 0;
  test_col_b[2] = -3;
  test_col_b[3] = 3;

  // Test 6:
  trace("\nStarting TEST 6...\n");
  test_col_b_idx = 1;
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx,
                    test_col_a, test_col_b);
  trace("Observed pY array:\n");
  print_arr(pY, length);
  trace("Expected pY array:\n[1 0 5 0 0]\n");
  trace("Finished TEST 6.\n\n");

  // Test 7:
  trace("\nStarting TEST 7...\n");
  // Set pY:
  pY[0] = 2;
  pY[1] = 2;
  pY[2] = 2;
  pY[3] = 0;
  pY[4] = 0;
  test_col_b_idx = 2;
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx,
                    test_col_a, test_col_b);
  trace("Observed pY array:\n");
  print_arr(pY, length);
  trace("Expected pY array:\n[-2 6 2 0 0]\n");
  trace("Finished TEST 7.\n\n");

  // Tests 8, 9, & 10: Error col_b idxs:

  // Test 8:
/*   trace("\nStarting TEST 8...\n"); */
/*   // Set pY: */
/*   // Prepare the inputs to npyb: */
/*   test_col_b_idx = -2; */
/*   trace("Expected output: ERROR.\n"); */
/*   next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx, */
/*                     test_col_a, test_col_b); */
/*   trace("Finished TEST 8.\n\n"); */

/*   // Test 9: */
/*   trace("\nStarting TEST 9...\n"); */
/*   // Set pY: */
/*   // Prepare the inputs to npyb: */
/*   test_col_b_idx = 0; */
/*   trace("Expected output: ERROR.\n"); */
/*   next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx, */
/*                     test_col_a, test_col_b); */
/*   trace("Finished TEST 9.\n\n"); */

  // Test 10:
/*   trace("\nStarting TEST 10...\n"); */
/*   // Set pY: */
/*   // Prepare the inputs to npyb: */
/*   test_col_b_idx = 3; */
/*   trace("Expected output: ERROR.\n"); */
/*   next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx, test_col_b_idx, */
/*                     test_col_a, test_col_b); */
/*   trace("Finished TEST 10.\n\n"); */
  trace("Completed basic_tests.\n");
}


/* Realistic tests for npyb, in which the correct output is determined by
 * running get_pY:
 */
static void npyb_tests_realistic() {
  trace("Started realistic tests...\n");

  // Instantiate a realistic dataset from the file "../tests/crp0.s":
  DATASET *test_ds = read_seq_file("../tests/crp0.s", DNA0, FALSE, 0);
  set_seq_groups_to_skip(test_ds, FALSE, FALSE, FALSE);

  // Setup some other variables required by both get_pY and npyb:
  int test_w = 15;
  int test_pYidx = 0;

  // Generate two lmotifs, differing by a single column, for use in get_pY:
  int lmap[4][4] =
    {
      {-693147, -1791759, -1791759, -1791759},
      {-1791759, -693147, -1791759, -1791759},
      {-1791759, -1791759, -693147, -1791759},
      {-1791759, -1791759, -1791759, -693147},
    };
      
  int *lmotif1[MAXSITE] =
    {
      lmap[0],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2]
    };

  // TEST 1:
  trace("\n\nStarting TEST 1...\n");
  // First "column" differs:
  int *lmotif2[MAXSITE] =
    {
      lmap[1],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2],
      lmap[3],
      lmap[0],
      lmap[1],
      lmap[2]
    };

  // Generate a difference column correpsonding to the two lmotifs, for npyb:
  int test_col_a[4] = {-1098612, 1098612, 0, 0};
  int test_col_a_idx = 0;
  // No second difference column:
  int test_col_b[4] = {-1000000000, -1000000000, -1000000000, -1000000000};
  int test_col_b_idx = -1;

  /* Run get_pY with the SECOND lmotif, and then print the resulting EXPECTED
   * pY contents:
   */
  trace("Expected pY array:\n");
  get_pY(test_ds, lmotif2, test_w, test_pYidx);
  int sample_idx;
  for(sample_idx = 0; sample_idx < test_ds->n_samples; sample_idx++) {
    SAMPLE *curr_sample = test_ds->samples[sample_idx];
    int *curr_pY = curr_sample->pY[0];
    print_arr(curr_pY, curr_sample->length);
  }
    
  /* Run get_pY with the FIRST lmotif followed by npyb with the diff cols,
   * and print the OBSERVED pY contents:
   */
  trace("Observed pY array:\n");
  get_pY(test_ds, lmotif1, test_w, test_pYidx);
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx,
                    test_col_b_idx, test_col_a, test_col_b);
  for(sample_idx = 0; sample_idx < test_ds->n_samples; sample_idx++) {
    SAMPLE *curr_sample = test_ds->samples[sample_idx];
    int *curr_pY = curr_sample->pY[0];
    print_arr(curr_pY, curr_sample->length);
  }
  trace("Completed TEST 1.\n");


  // TEST 2:
  trace("\n\nStarting TEST 2...\n");
  // First "column" differs:
  lmotif2[1] = lmap[3];

  // Set the second difference column:
  test_col_b[0] = 0;
  test_col_b[1] = -1098612;
  test_col_b[2] = 0;
  test_col_b[3] = 1098612;
  test_col_b_idx = 1;

  // TTT: TRACE:
  trace("LMOTIF1:\n");
  print_matrix2(lmotif1, 4, 15);
  trace("LMOTIF2:\n");
  print_matrix2(lmotif2, 4, 15);
  trace("DIFF COL A:\n");
  print_arr(test_col_a, 4);
  trace("DIFF COL B:\n");
  print_arr(test_col_b, 4);
  fprintf(stderr, "Diff idxs: a = %i, b = %i\n", test_col_a_idx, test_col_b_idx);

  /* Run get_pY with the SECOND lmotif, and then print the resulting EXPECTED
   * pY contents:
   */
  trace("Expected pY array:\n");
  get_pY(test_ds, lmotif2, test_w, test_pYidx);
  for(sample_idx = 0; sample_idx < test_ds->n_samples; sample_idx++) {
    SAMPLE *curr_sample = test_ds->samples[sample_idx];
    int *curr_pY = curr_sample->pY[0];
    print_arr(curr_pY, curr_sample->length);
  }
    
  /* Run get_pY with the FIRST lmotif followed by npyb with the diff cols,
   * and print the OBSERVED pY contents:
   */
  trace("Observed pY array:\n");
  get_pY(test_ds, lmotif1, test_w, test_pYidx);
  next_pY_branching(test_ds, test_w, test_pYidx, test_col_a_idx,
                    test_col_b_idx, test_col_a, test_col_b);
  for(sample_idx = 0; sample_idx < test_ds->n_samples; sample_idx++) {
    SAMPLE *curr_sample = test_ds->samples[sample_idx];
    int *curr_pY = curr_sample->pY[0];
    print_arr(curr_pY, curr_sample->length);
  }
  trace("Completed TEST 2.\n");

    
  trace("Completed realistic tests.\n");
} // npyb realistic tests


static void create_diff_cols_tests() {
  trace("Starting create_diff_cols_tests...\n");

  // Variables used throughout tests:
  int alength = 4;
  int diff_col1[alength];
  int diff_col2[alength];
  int diff1_idx;
  int diff2_idx;
  // Input curr motif and cols from previous motif are dummy inputs:
  int *curr_lmotif[MAXSITE];
  int col1[4] = {3, 3, 3, 3};
  int col2[4] = {2, 2, 2, 2};
  int col3[4] = {1, 1, 1, 1};
  curr_lmotif[0] = col1;
  curr_lmotif[1] = col2;
  curr_lmotif[2] = col3;
  int prev_lmot_mut[4] = {4, 4, 4, 4};
  int orig_lmot_ci[4] = {5, 5, 5, 5};
  // The parameters over which we will test correctness of cdc:
  int n_changed_cols;
  int col_idx;


  // TEST 1:
  trace("\n\nTEST 1:\n");
  n_changed_cols = 0;
  col_idx = 0;
  // TTT/TRACE:
  fprintf(stderr, "curr_lmotif[0][0]: %i\n", curr_lmotif[0][0]);
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = -1, diff2_idx = -1\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 1.\n");


/*   // TEST 2: */
/*   trace("\n\nTEST 2.\n"); */
/*   n_changed_cols = 0; */
/*   col_idx = 1; */
/*   trace("Expected Results:\nERROR.\n"); */
/*   create_diff_cols( */
/*     n_changed_cols, */
/*     &diff1_idx, */
/*     &diff2_idx, */
/*     diff_col1, */
/*     diff_col2, */
/*     curr_lmotif, */
/*     prev_lmot_mut, */
/*     orig_lmot_ci, */
/*     col_idx, */
/*     alength */
/*   ); */
/*   fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n", */
/*           diff1_idx, diff2_idx); */
/*   print_arr(diff_col1, alength); */
/*   print_arr(diff_col2, alength); */
/*   trace("COMPLETED TEST 2.\n"); */


/*   // TEST 3: */
/*   trace("\n\nTEST 3.\n"); */
/*   n_changed_cols = 0; */
/*   col_idx = 2; */
/*   trace("Expected Results:\nERROR.\n"); */
/*   create_diff_cols( */
/*     n_changed_cols, */
/*     &diff1_idx, */
/*     &diff2_idx, */
/*     diff_col1, */
/*     diff_col2, */
/*     curr_lmotif, */
/*     prev_lmot_mut, */
/*     orig_lmot_ci, */
/*     col_idx, */
/*     alength */
/*   ); */
/*   fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n", */
/*           diff1_idx, diff2_idx); */
/*   print_arr(diff_col1, alength); */
/*   print_arr(diff_col2, alength); */
/*   trace("COMPLETED TEST 3.\n"); */


  // TEST 4:
  trace("\n\nTEST 4:\n");
  n_changed_cols = 1;
  col_idx = 0;
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = 0, diff2_idx = -1\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 4.\n");


  // TEST 5:
  trace("\n\nTEST 5:\n");
  n_changed_cols = 1;
  col_idx = 1;
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = 1, diff2_idx = -1\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 5.\n");


  // TEST 6:
  trace("\n\nTEST 6:\n");
  n_changed_cols = 1;
  col_idx = 2;
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = 2, diff2_idx = -1\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 6.\n");


/*   // TEST 7: */
/*   trace("\n\nTEST 7:\n"); */
/*   n_changed_cols = 2; */
/*   col_idx = 0; */
/*   trace("Expected Results:\nERROR\n"); */
/*   create_diff_cols( */
/*     n_changed_cols, */
/*     &diff1_idx, */
/*     &diff2_idx, */
/*     diff_col1, */
/*     diff_col2, */
/*     curr_lmotif, */
/*     prev_lmot_mut, */
/*     orig_lmot_ci, */
/*     col_idx, */
/*     alength */
/*   ); */
/*   fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n", */
/*           diff1_idx, diff2_idx); */
/*   print_arr(diff_col1, alength); */
/*   print_arr(diff_col2, alength); */
/*   trace("COMPLETED TEST 7.\n"); */


  // TEST 8:
  trace("\n\nTEST 8:\n");
  n_changed_cols = 2;
  col_idx = 1;
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = 0, diff2_idx = 1\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 8.\n");


  // TEST 9:
  trace("\n\nTEST 9:\n");
  n_changed_cols = 2;
  col_idx = 2;
  create_diff_cols(
    n_changed_cols,
    &diff1_idx,
    &diff2_idx,
    diff_col1,
    diff_col2,
    curr_lmotif,
    prev_lmot_mut,
    orig_lmot_ci,
    col_idx,
    alength
  );
  trace("Expected Results:\ndiff1_idx = 1, diff2_idx = 2\n");
  fprintf(stderr, "Observed Results:\ndiff1_idx = %i, diff2_idx = %i\n",
          diff1_idx, diff2_idx);
  print_arr(diff_col1, alength);
  print_arr(diff_col2, alength);
  trace("COMPLETED TEST 9.\n");
} // create_diff_cols_tests


// Trace-write fn for printing an int array:
static void print_arr(
  int *arr,           ///< The array to print.
  int arr_len         ///< Length of array.
)
{
  int arr_idx;
  fprintf(stderr, "[");
  for(arr_idx = 0; arr_idx < arr_len - 1; arr_idx++) {
    fprintf(stderr, "%i,", arr[arr_idx]);
  }
  fprintf(stderr, "%i]\n", arr[arr_len-1]);
}


// Trace-write fn for printing a char array:
static void print_char_arr(
  char *arr,           ///< The array to print.
  int arr_len         ///< Length of array.
)
{
  int arr_idx;
  fprintf(stderr, "[");
  for(arr_idx = 0; arr_idx < arr_len - 1; arr_idx++) {
    fprintf(stderr, "%i,", arr[arr_idx]);
  }
  fprintf(stderr, "%i]\n", arr[arr_len-1]);
}


/**
 * print_matrix
 *
 * Debugging function. Prints out a given 2D matrix of integers
 */
static void print_matrix2(
 int** matrix,       ///< The matrix
 int nrows,          ///< The number of rows
 int ncols           ///< The number of columns
)
{
  int row_idx;
  for (row_idx = 0; row_idx < nrows; row_idx++) {
    int col_idx;
    for (col_idx = 0; col_idx < ncols; col_idx++) {
      fprintf(stderr, "%i ", matrix[col_idx][row_idx]);
    }
    trace("\n");
    //fprintf(stderr, "%i\n", matrix[row_idx][ncols - 1]);
  }
}
