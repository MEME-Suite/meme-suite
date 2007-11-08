/****************************************************************************
 * FILE: check-meme-io.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/16/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test IO for MEME files
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "check-meme-io.h"
#include "../motif.h"
#include "../string-list.h"
#include "../meme-io.h"

/*******************************************************************
 * This function tests reading of a MEME file in HTML format.
 ********************************************************************/
START_TEST(test_read_html_meme_file) {
    
  char* meme_filename = "crp0.meme.html";
  int num_motifs = 0;
  MOTIF_T motifs[MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand = FALSE;
  ARRAY_T* background = NULL;

  read_meme_file(
    meme_filename,
    NULL,
    0.0, /* psedudo count */
    &num_motifs,
    motifs,
    &motif_occurrences,
    &has_reverse_strand,
    &background
  );
  // Validate a selection of the values read from the file
  fail_if(num_motifs != 3);
  fail_if(motifs[0].id[0] != '1');
  fail_if(motifs[1].id[0] != '2');
  fail_if(motifs[2].id[0] != '3');
  fail_if(motifs[0].length != 19);
  fail_if(motifs[1].length != 8);
  fail_if(motifs[2].length != 10);
  fail_if(motifs[0].alph_size != 4);
  fail_if(motifs[1].alph_size != 4);
  fail_if(motifs[2].alph_size != 4);
  fail_if(motifs[0].num_sites != 18);
  fail_if(motifs[1].num_sites != 2);
  fail_if(motifs[2].num_sites != 2);
  fail_if(motif_occurrences == NULL);
  fail_if(get_num_strings(motif_occurrences) != 18);
  fail_if(has_reverse_strand != TRUE);
  fail_if(get_array_item(0, background) != 0.281774);
  fail_if(get_array_item(1, background) != 0.222020);
  fail_if(get_array_item(2, background) != 0.228876);
  fail_if(get_array_item(3, background) != 0.267330);
  int i;
  for (i = 0; i < num_motifs; i++) {
    free_motif(&(motifs[i]));
  }
  free_array(background);
  free_string_list(motif_occurrences);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file in text format.
 ********************************************************************/
START_TEST(test_read_text_meme_file) {
    
  char* meme_filename = "MCM1.meme.txt";
  int num_motifs = 0;
  MOTIF_T motifs[MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand = FALSE;
  ARRAY_T* background = NULL;

  read_meme_file(
    meme_filename,
    NULL,
    0.0, /* psedudo count */
    &num_motifs,
    motifs,
    &motif_occurrences,
    &has_reverse_strand,
    &background
  );
  // Validate a selection of the values read from the file
  fail_if(num_motifs != 1);
  fail_if(motifs[0].id[0] != '1');
  fail_if(motifs[0].length != 13);
  fail_if(motifs[0].alph_size != 4);
  fail_if(motifs[0].num_sites != 14);
  fail_if(motif_occurrences != NULL);
  fail_if(has_reverse_strand != TRUE);
  fail_if(get_array_item(0, background) != 0.281774);
  fail_if(get_array_item(1, background) != 0.222020);
  fail_if(get_array_item(2, background) != 0.228876);
  fail_if(get_array_item(3, background) != 0.267330);
  int i;
  for (i = 0; i < num_motifs; i++) {
    free_motif(&(motifs[i]));
  }
  free_array(background);
  free_string_list(motif_occurrences);
}
END_TEST
static void setup (void) {
}

static void teardown (void) {
}

Suite *make_meme_io_suite (void) {
  Suite *s = suite_create("\nUnit tests for meme-io\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_html_meme_file);
  tcase_add_test(standard, test_read_text_meme_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
