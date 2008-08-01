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

static const float epsilon = 0.001; // Tolerence for float comparisons

/*******************************************************************
 * This function tests reading of a MEME file using protein alphabet
 * in HTML format.
 ********************************************************************/
START_TEST(test_read_protein_html_meme_file) {
    
  char* meme_filename = "lipo.meme.html";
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
  fail_if(motifs[1].length != 20);
  fail_if(motifs[2].length != 18);
  fail_if(motifs[0].alph_size != 20);
  fail_if(motifs[1].alph_size != 20);
  fail_if(motifs[2].alph_size != 20);
  fail_if(motifs[0].num_sites != 5);
  fail_if(motifs[1].num_sites != 5);
  fail_if(motifs[2].num_sites != 5);
  fail_if(motif_occurrences == NULL);
  fprintf(stderr, "num occurences %d\n", get_num_strings(motif_occurrences));
  fail_if(get_num_strings(motif_occurrences) != 5);
  fail_if(has_reverse_strand != FALSE);
  fail_if(fabs(get_array_item(0, background) - 0.073164) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.018163) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.051793) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.062340) > epsilon);
  int i;
  for (i = 0; i < num_motifs; i++) {
    free_motif(&(motifs[i]));
  }
  free_array(background);
  free_string_list(motif_occurrences);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file) {
    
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
  fail_if(fabs(get_array_item(0, background) - ((0.281774 + 0.267330) / 2.0)) > epsilon);
  fail_if(fabs(get_array_item(1, background) - (0.222020 + 0.228876) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(2, background) - (0.222020 + 0.228876) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(3, background) - ((0.281774 + 0.267330) / 2.0)) > epsilon);
  int i;
  for (i = 0; i < num_motifs; i++) {
    free_motif(&(motifs[i]));
  }
  free_array(background);
  free_string_list(motif_occurrences);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format using the background frequencies from the MEME file.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file_using_meme_bg) {
    
  char* meme_filename = "crp0.meme.html";
  char* bg_filename = "motif-file";
  int num_motifs = 0;
  MOTIF_T motifs[MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand = FALSE;
  ARRAY_T* background = NULL;

  read_meme_file(
    meme_filename,
    bg_filename,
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
  fail_if(fabs(get_array_item(0, background) - 0.304) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.196) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.196) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.304) > epsilon);
  int i;
  for (i = 0; i < num_motifs; i++) {
    free_motif(&(motifs[i]));
  }
  free_array(background);
  free_string_list(motif_occurrences);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format using the background frequencies from the MEME file.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file_using_external_bg) {
    
  char* meme_filename = "crp0.meme.html";
  char* bg_filename = "background.txt";
  int num_motifs = 0;
  MOTIF_T motifs[MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand = FALSE;
  ARRAY_T* background = NULL;

  read_meme_file(
    meme_filename,
    bg_filename,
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
  fail_if(fabs(get_array_item(0, background) - ((0.3235 + 0.3217) / 2.0)) > epsilon);
  fail_if(fabs(get_array_item(1, background) - (0.1778 + 0.1770) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(2, background) - (0.1778 + 0.1770) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(3, background) - ((0.3235 + 0.3217) / 2.0)) > epsilon);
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
  fail_if(fabs(get_array_item(0, background) - ((0.281774 + 0.267330) / 2.0)) > epsilon);
  fail_if(fabs(get_array_item(1, background) - (0.222020 + 0.228876) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(2, background) - (0.222020 + 0.228876) / 2.0) > epsilon);
  fail_if(fabs(get_array_item(3, background) - ((0.281774 + 0.267330) / 2.0)) > epsilon);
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
  tcase_add_test(standard, test_read_dna_html_meme_file);
  tcase_add_test(standard, test_read_dna_html_meme_file_using_meme_bg);
  tcase_add_test(standard, test_read_dna_html_meme_file_using_external_bg);
  tcase_add_test(standard, test_read_protein_html_meme_file);
  tcase_add_test(standard, test_read_text_meme_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
