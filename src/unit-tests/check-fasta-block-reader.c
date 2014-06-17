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

static ALPH_T* DNA_ALPH = NULL;

/*******************************************************************
 * This function tests reading of prior blocks from PSP files
 ********************************************************************/
START_TEST(test_seq_reader) {
    
  char *filename = "../../tests/common/crp0.fasta";
  int status = 0;
  BOOLEAN_T result = FALSE;
  BOOLEAN_T parse_genomic_coord = FALSE;
  DATA_BLOCK_READER_T *reader = new_seq_reader_from_fasta(parse_genomic_coord, DNA_ALPH, filename);
  DATA_BLOCK_T *data_block = new_sequence_block(5);
  char *seq_name = NULL;
  fail_if((result = reader->go_to_next_sequence(reader)) != TRUE);
  fail_if(reader->get_seq_name(reader, &seq_name) != TRUE); 
  fail_if(strcmp(seq_name, "ce1cg") != 0);
  fail_if((result = reader->get_next_block(reader, data_block)) != TRUE);
  int count = get_num_read_into_data_block(data_block);
  fail_if(count != 5);
  char *seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'T');
  fail_if((result = reader->get_next_block(reader, data_block)) != TRUE);
  count = get_num_read_into_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'A');
  free(seq_name);
  free_data_block(data_block);
  fail_if((result = reader->go_to_next_sequence(reader)) != TRUE);
  fail_if(reader->get_seq_name(reader, &seq_name) != TRUE); 
  fail_if(strcmp(seq_name, "ara") != 0);
  data_block = new_sequence_block(5);
  fail_if((result = reader->get_next_block(reader, data_block)) != TRUE);
  count = get_num_read_into_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'G');
  fail_if((result = reader->get_next_block(reader, data_block)) != TRUE);
  count = get_num_read_into_data_block(data_block);
  fail_if(count != 5);
  seq = get_sequence_from_data_block(data_block);
  fail_if(seq == NULL);
  fail_if(seq[0] != 'A');
  result = reader->close(reader);
  free(seq_name);
  free_data_block(data_block);
  free_data_block_reader(reader);
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_data_block_reader_from_fasta_suite (void) {
  Suite *s = suite_create("\nUnit tests for data-block-reader-from-fasta\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_seq_reader);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
