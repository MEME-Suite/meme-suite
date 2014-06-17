/****************************************************************************
 * FILE: check-fasta-io.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 08/26/2010
 * PROJECT: MEME Suite
 * DESCRIPTION: Test IO for FASTA files
 * COPYRIGHT: 2010, UW
 ****************************************************************************/
#include <stdio.h>
#include "check-fasta-io.h"
#include "../alphabet.h"
#include "../fasta-io.h"
#include "../seq.h"

static ALPH_T* DNA_ALPH = NULL;

/*******************************************************************
 * This function tests reading of a MEME file using protein alphabet
 * in HTML format.
 ********************************************************************/
START_TEST(test_read_one_fasta) {
    
  BOOLEAN result = FALSE;
  char *fasta_filename = "test1.fasta";
  FILE *fasta_file = NULL;
  SEQ_T *seq = NULL;
  int max_seq = 2000;

  fasta_file = fopen(fasta_filename, "r");
  fail_if(fasta_file == NULL);
  // Read first sequence, valid name and description
  result = read_one_fasta(DNA_ALPH, fasta_file, max_seq, &seq);
  fail_if(result != TRUE);
  char *name = get_seq_name(seq);
  char *description = get_seq_description(seq);
  fail_if(strncmp(name, "name", 4) != 0);
  fail_if(strncmp(description, "this is the description", 23) != 0);
  free_seq(seq);
  seq = NULL;
  // Read second sequence - valid name and description, long description
  result = read_one_fasta(DNA_ALPH, fasta_file, max_seq, &seq);
  fail_if(result != TRUE);
  name = get_seq_name(seq);
  description = get_seq_description(seq);
  fail_if(strncmp(name, "Dummy", 5) != 0);
  fail_if(strlen(description) != 128);
  free_seq(seq);
  seq = NULL;
  // Read third sequence - no description
  result = read_one_fasta(DNA_ALPH, fasta_file, max_seq, &seq);
  fail_if(result != TRUE);
  name = get_seq_name(seq);
  description = get_seq_description(seq);
  fail_if(strncmp(name, "name", 4) != 0);
  fail_if(strncmp(description, "", 2) != 0);
  fclose(fasta_file);
  free_seq(seq);
  seq = NULL;

  // Validate a selection of the values read from the file
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_fasta_io_suite (void) {
  Suite *s = suite_create("\nUnit tests for fasta-io\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_one_fasta);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
