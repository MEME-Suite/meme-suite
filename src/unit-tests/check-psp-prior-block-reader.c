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
    
  char *filename = "../../tests/psp-gen/one-peak-dna-revcomp.psp";
  int status = 0;
  BOOLEAN_T result = FALSE;
  DATA_BLOCK_READER_T *reader = create_data_block_reader_from_psp(filename);
  DATA_BLOCK_T *data_block = create_priors_block(5);
  char *sequence = NULL;
  fail_if((result = go_to_next_sequence_in_data_block_reader(reader, &status)) != TRUE);
  fail_if(get_current_sequence_from_data_block_reader(reader, &sequence) != TRUE); 
  fail_if(strcmp(sequence, "nopeak 4 scaledmin = 0.1 scaledmax = 0.9") != 0);
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  int count = get_num_read_from_data_block(data_block);
  printf("count = %d\n", count);
  fail_if(count != 5);
  double *priors = get_priors_from_data_block(data_block);
  fail_if(priors == NULL);
  int data_index = 0;
  for (data_index = 0; data_index < count; ++data_index) {
    fail_if(!almost_equal(priors[data_index], 0.009433962, 0.001)); 
  }
  free(sequence);
  fail_if((result = go_to_next_sequence_in_data_block_reader(reader, &status)) != TRUE);
  fail_if(get_current_sequence_from_data_block_reader(reader, &sequence) != TRUE); 
  fail_if(strcmp(sequence, "peak 4 scaledmin = 0.1 scaledmax = 0.9") != 0);
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  count = get_num_read_from_data_block(data_block);
  fail_if(count != 5);
  priors = get_priors_from_data_block(data_block);
  fail_if(priors == NULL);
  data_index = 0;
  for (data_index = 0; data_index < count; ++data_index) {
    fail_if(!almost_equal(priors[data_index], 0.001458154, 0.001)); 
  }
  result = close_data_block_reader(reader, &status);
  free_data_block(data_block);
  free_data_block_reader(reader);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_data_block_reader_from_psp_suite (void) {
  Suite *s = suite_create("\nUnit tests for prior-block-reader-from-psp\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_psp_reader);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
