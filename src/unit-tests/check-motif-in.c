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
#include "check-motif-in.h"
#include "../motif-in.h"
#include "../scanned-sequence.h"

static const float epsilon = 0.001; // Tolerence for float comparisons
static ALPH_T* DNA_ALPH = NULL;

/*******************************************************************
 * This function tests reading of a MEME file using protein alphabet
 * in HTML format.
 ********************************************************************/
START_TEST(test_read_protein_html_meme_file) {
    
  char* meme_filename = "lipo.meme.4.4.0.html";
  MOTIF_T *motif;
  ARRAYLST_T *motif_occurrences;
  ARRAY_T* background;
  MREAD_T *mread;

  mread = mread_create(meme_filename, OPEN_MFILE | SCANNED_SITES);
  mread_set_bg_source(mread, NULL); // NRDB

  // Validate a selection of the values read from the file
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "1") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), alph_protein()));
  fail_if(get_motif_alph_size(motif) != 20);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 19);
  fail_if(get_motif_nsites(motif) != 5);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "2") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), alph_protein()));
  fail_if(get_motif_alph_size(motif) != 20);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 20);
  fail_if(get_motif_nsites(motif) != 5);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "3") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), alph_protein()));
  fail_if(get_motif_alph_size(motif) != 20);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 18);
  fail_if(get_motif_nsites(motif) != 5);
  destroy_motif(motif);

  fail_if(mread_has_motif(mread));

  motif_occurrences = mread_get_motif_occurrences(mread);
  fail_if(motif_occurrences == NULL);
  fail_if(arraylst_size(motif_occurrences) != 5);
  destroy_motif_occurrences(motif_occurrences);

  fail_if(mread_get_strands(mread) != 0);

  background = mread_get_background(mread);
  fail_if(fabs(get_array_item(0, background) - 0.073164) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.018163) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.051793) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.062340) > epsilon);
  free_array(background);

  mread_destroy(mread);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file) {
    
  char* meme_filename = "crp0.meme.4.4.0.html";
  MOTIF_T *motif;
  ARRAYLST_T *motif_occurrences;
  ARRAY_T* background;
  MREAD_T *mread;

  mread = mread_create(meme_filename, OPEN_MFILE | SCANNED_SITES);
  mread_set_bg_source(mread, NULL); // NRDB

  // Validate a selection of the values read from the file
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "1") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 24);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);
  
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "2") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 11);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "3") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 8);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(mread_has_motif(mread));

  motif_occurrences = mread_get_motif_occurrences(mread);
  fail_if(motif_occurrences == NULL);
  fail_if(arraylst_size(motif_occurrences) != 16);
  destroy_motif_occurrences(motif_occurrences);

  fail_if(mread_get_strands(mread) != 2);

  background = mread_get_background(mread);
  fail_if(fabs(get_array_item(0, background) - 0.281774) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.222020) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.228876) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.267330) > epsilon);
  free_array(background);

  mread_destroy(mread);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format using the background frequencies from the MEME file.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file_using_meme_bg) {
  char* meme_filename = "crp0.meme.4.4.0.html";
  MOTIF_T *motif;
  ARRAYLST_T *motif_occurrences;
  ARRAY_T* background;
  MREAD_T *mread;

  mread = mread_create(meme_filename, OPEN_MFILE);

  // Validate a selection of the values read from the file
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "1") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 24);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);
  
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "2") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 11);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "3") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 8);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(mread_has_motif(mread));

  fail_if(mread_get_strands(mread) != 2);

  background = mread_get_background(mread);
  fail_if(fabs(get_array_item(0, background) - 0.300) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.200) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.200) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.300) > epsilon);
  free_array(background);

  mread_destroy(mread);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file using DNA alphabet
 * in HTML format using the background frequencies an external file.
 ********************************************************************/
START_TEST(test_read_dna_html_meme_file_using_external_bg) {
  char* meme_filename = "crp0.meme.4.4.0.html";
  char* bg_filename = "background.txt";
  MOTIF_T *motif;
  ARRAYLST_T *motif_occurrences;
  ARRAY_T* background;
  MREAD_T *mread;

  mread = mread_create(meme_filename, OPEN_MFILE);
  mread_set_bg_source(mread, bg_filename);

  // Validate a selection of the values read from the file
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "1") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 24);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);
  
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "2") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 11);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "3") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 8);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(mread_has_motif(mread));

  fail_if(mread_get_strands(mread) != 2);

  background = mread_get_background(mread);
  fail_if(fabs(get_array_item(0, background) - 0.3235) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.1778) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.1770) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.3217) > epsilon);
  free_array(background);

  mread_destroy(mread);
}
END_TEST

/*******************************************************************
 * This function tests reading of a MEME file in text format.
 ********************************************************************/
START_TEST(test_read_text_meme_file) {
    
  char* meme_filename = "crp0.meme.4.4.0.txt";
  MOTIF_T *motif;
  ARRAYLST_T *motif_occurrences;
  ARRAY_T* background;
  MREAD_T *mread;

  mread = mread_create(meme_filename, OPEN_MFILE | SCANNED_SITES);
  mread_set_bg_source(mread, NULL); // NRDB

  // Validate a selection of the values read from the file
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "1") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 24);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);
  
  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "2") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 11);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(!mread_has_motif(mread));
  motif = mread_next_motif(mread);
  fail_if(motif == NULL);
  fail_if(strcmp(get_motif_id(motif), "3") != 0);
  fail_if(!alph_equal(get_motif_alph(motif), DNA_ALPH));
  fail_if(get_motif_alph_size(motif) != 4);
  fail_if(get_motif_ambiguous_size(motif) != 0); 
  fail_if(get_motif_length(motif) != 8);
  fail_if(get_motif_nsites(motif) != 16);
  destroy_motif(motif);

  fail_if(mread_has_motif(mread));

  motif_occurrences = mread_get_motif_occurrences(mread);
  fail_if(motif_occurrences == NULL);
  fail_if(arraylst_size(motif_occurrences) != 16);
  destroy_motif_occurrences(motif_occurrences);

  fail_if(mread_get_strands(mread) != 2);

  background = mread_get_background(mread);
  fail_if(fabs(get_array_item(0, background) - 0.281774) > epsilon);
  fail_if(fabs(get_array_item(1, background) - 0.222020) > epsilon);
  fail_if(fabs(get_array_item(2, background) - 0.228876) > epsilon);
  fail_if(fabs(get_array_item(3, background) - 0.267330) > epsilon);
  free_array(background);

  mread_destroy(mread);

}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_meme_io_suite (void) {
  Suite *s = suite_create("\nUnit tests for meme-io\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_dna_html_meme_file);
  tcase_add_test(standard, test_read_dna_html_meme_file_using_meme_bg);
  tcase_add_test(standard, test_read_dna_html_meme_file_using_external_bg);
  tcase_add_test(standard, test_read_text_meme_file);
  //tcase_add_test(standard, test_read_protein_html_meme_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
