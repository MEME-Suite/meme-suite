/****************************************************************************
 * FILE: check-psp-prior-block-reader.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 09/21/2010
 * PROJECT: MEME Suite
 * DESCRIPTION: Test prior block reader for PSP files.
 * COPYRIGHT: 2010, UW
 ****************************************************************************/
#include <stdio.h>
#include "check-fasta-block-reader.h"
#include "../seq-reader-from-fasta.h"

/*******************************************************************
 * This function tests reading of prior blocks from PSP files
 ********************************************************************/
START_TEST(test_seq_reader) {
    
  char *filename = "../../tests/common/crp0.fasta";
  int status = 0;
  BOOLEAN_T result = FALSE;
  DATA_BLOCK_READER_T *reader = create_seq_block_reader_from_fasta(filename);
  DATA_BLOCK_T *data_block = create_sequence_block(5);
  char *seq_name = NULL;
  fail_if((result = go_to_next_sequence_in_data_block_reader(reader)) != TRUE);
  fail_if(get_seq_name_from_data_block_reader(reader, &seq_name) != TRUE); 
  fail_if(strcmp(seq_name, "ce1cg") != 0);
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  int count = get_num_read_from_data_block(data_block);
  fail_if(count != 5);
  char *seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'T');
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  count = get_num_read_from_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'A');
  free(seq);
  free(seq_name);
  free_data_block(data_block);
  fail_if((result = go_to_next_sequence_in_data_block_reader(reader)) != TRUE);
  fail_if(get_seq_name_from_data_block_reader(reader, &seq_name) != TRUE); 
  fail_if(strcmp(seq_name, "ara") != 0);
  data_block = create_sequence_block(5);
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  count = get_num_read_from_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'G');
  fail_if((result = get_next_block_from_data_block_reader(reader, data_block)) != TRUE);
  count = get_num_read_from_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'A');
  result = close_data_block_reader(reader);
  free(seq);
  free(seq_name);
  free_data_block(data_block);
  free_data_block_reader(reader);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_data_block_reader_from_fasta_suite (void) {
  Suite *s = suite_create("\nUnit tests for data-block-reader-from-fasta\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_seq_reader);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
