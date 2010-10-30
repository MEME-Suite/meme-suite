/********************************************************************
 * FILE: check-motif.c
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 21 April 2008
 * PROJECT: MEME
 * COPYRIGHT: 2008, University of Washington
 * VERSION: $Revision: 1.1.1.1 $
 * DESCRIPTION: Unit tests for motif.{c,h}
 ********************************************************************/
#include <check.h>
#include <math.h>
#include <stdio.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include "../utils.h"       // Generic utilities.
#include "../matrix.h"      // Routines for floating point matrices.
#include "../array.h"       // Routines for floating point arrays.
#include "../alphabet.h"
#include "../motif.h"

/*****************************************************************************
 * Allocate a new motif with the given contents.
 *****************************************************************************/
MOTIF_T* new_motif
  (MATRIX_T* frequencies)
{
  MOTIF_T* a_motif;
  a_motif = mymalloc(sizeof(MOTIF_T));

  // Free any existing freq. matrix.
  if (a_motif->freqs == NULL) {
    free_matrix(a_motif->freqs);
  }

  // Store the given matrix.
  a_motif->length = get_num_rows(frequencies);
  a_motif->alph_size = get_num_cols(frequencies);
  a_motif->freqs = duplicate_matrix(frequencies);
  a_motif->scores = NULL;
  a_motif->url = NULL;

  return(a_motif);
}

/****************************************************************************
 ****************************************************************************/
int test_get_info_content_position
  (BOOLEAN_T from_start,
   float     threshold,
   ARRAY_T*  background,
   MOTIF_T*  a_motif, 
   int       expected_value)
{
  int position = get_info_content_position(from_start,
					   threshold,
					   background,
					   a_motif);
  fprintf(
    stderr, 
    "calculated position = %d, expected position = %d\n", 
    position,
    expected_value
  );
  fail_unless(
    position == expected_value,
	  "Failure in information content threshold calculation"
  );
  return(0);
}


/****************************************************************************
 * Create a simple motif and test various known properties of that
 * motif.
 ****************************************************************************/
START_TEST(test_motif_functions) {

  set_alphabet(QUIET_VERBOSE, "ACGT");

  MATRIX_T* pssm = allocate_matrix(3, 4);
  set_matrix_cell(0, 0, 0.1, pssm);
  set_matrix_cell(0, 1, 0.7, pssm);
  set_matrix_cell(0, 2, 0.1, pssm);
  set_matrix_cell(0, 3, 0.1, pssm);
  set_matrix_cell(1, 0, 0.2, pssm);
  set_matrix_cell(1, 1, 0.2, pssm);
  set_matrix_cell(1, 2, 0.4, pssm);
  set_matrix_cell(1, 3, 0.2, pssm);
  set_matrix_cell(2, 0, 0.5, pssm);
  set_matrix_cell(2, 1, 0.3, pssm);
  set_matrix_cell(2, 2, 0.1, pssm);
  set_matrix_cell(2, 3, 0.1, pssm);

  ARRAY_T* background = allocate_array(4);
  set_array_item(0, 0.25, background);
  set_array_item(1, 0.25, background);
  set_array_item(2, 0.25, background);
  set_array_item(3, 0.25, background);
  
  // Define a new motif of width 3.
  MOTIF_T* my_motif = new_motif(pssm);

  // Test a variety of thresholds.
  test_get_info_content_position(TRUE, 10, background, my_motif, 0);
  test_get_info_content_position(TRUE, 60, background, my_motif, 0);
  test_get_info_content_position(TRUE, 69, background, my_motif, 1);
  test_get_info_content_position(TRUE, 70, background, my_motif, 2);
  test_get_info_content_position(TRUE, 100, background, my_motif, 2);
  test_get_info_content_position(FALSE, 10, background, my_motif, 2);
  test_get_info_content_position(FALSE, 30, background, my_motif, 2);
  test_get_info_content_position(FALSE, 35, background, my_motif, 1);
  test_get_info_content_position(FALSE, 38, background, my_motif, 0);
  test_get_info_content_position(FALSE, 99, background, my_motif, 0);

  // Free the motif.
  free_motif(my_motif);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_motif_suite (void) {
  Suite *s = suite_create("\nUnit tests for motif\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_motif_functions);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}

/*
 * Local Variables:
 * mode: c++
 * c-basic-offset: 2
 * End:
 */
