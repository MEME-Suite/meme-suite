/****************************************************************************
 * FILE: check-read-mhmm.c
 * AUTHOR: William Stafford Noble, Tim Bailey, Charles E. Grant
 * CREATE DATE: 8/7/2007
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test IO for mhmm files
 * COPYRIGHT: 2007, UW
 ****************************************************************************/
#include <stdio.h>
#include "check-read-mhmm.h"
#include "../read-mhmm.h"
#include "../write-mhmm.h"

#define MAX_CMD 255

/*******************************************************************
 * This function tests reading of a MHMM file in XML format.
 ********************************************************************/
START_TEST(test_read_write_mhmm_xml_file) {
    
  char* mhmm_in_filename = "meme-hmm.xml";
  char* mhmm_out_filename = "check-hmm.xml";
  MHMM_T* the_mhmm = NULL;

  read_mhmm_xml_file(mhmm_in_filename, &the_mhmm);
  write_mhmm_xml_to_file(the_mhmm, mhmm_out_filename);
  free_mhmm(the_mhmm);
  char cmd[MAX_CMD];
  snprintf(
    cmd, 
    MAX_CMD,
    "diff -b -I 'MEME_HMM version' %s %s",
    mhmm_out_filename,
    mhmm_in_filename 
  );
  int result = system(cmd);
  fail_if(result != 0);

}
END_TEST

/*******************************************************************
 * This function tests reading of a MHMM file in text format.
 ********************************************************************/
START_TEST(test_read_write_mhmm_text_file) {
    
  char* mhmm_in_filename = "meme-hmm.txt";
  char* mhmm_out_filename = "check-hmm.txt";
  MHMM_T* the_mhmm = NULL;

  read_mhmm(mhmm_in_filename, &the_mhmm);
  write_mhmm_to_file(the_mhmm, mhmm_out_filename);
  char cmd[MAX_CMD];
  snprintf(
    cmd, 
    MAX_CMD,
    "diff -b -I '^MHMM v' %s %s",
    mhmm_out_filename,
    mhmm_in_filename 
  );
  int result = system(cmd);
  fail_if(result != 0);
  free_mhmm(the_mhmm);

}
END_TEST

/*******************************************************************
 * This function tests converting an MHMM txt file to XML and back to txt
 ********************************************************************/
START_TEST(test_convert_mhmm_to_xml) {
    
  char* mhmm_in_txt_filename = "meme-hmm.txt";
  char* mhmm_out_xml_filename = "check-hmm.xml";
  char* mhmm_out_txt_filename = "check-hmm-convert.txt";
  MHMM_T* the_mhmm = NULL;

  read_mhmm(mhmm_in_txt_filename, &the_mhmm);
  write_mhmm_xml_to_file(the_mhmm, mhmm_out_xml_filename);
  free_mhmm(the_mhmm);
  the_mhmm = NULL;
  read_mhmm_xml_file(mhmm_out_xml_filename, &the_mhmm);
  write_mhmm_to_file(the_mhmm, mhmm_out_txt_filename);
  char cmd[MAX_CMD];
  snprintf(
    cmd, 
    MAX_CMD,
    "diff -b -I '^MHMM v' %s %s",
    mhmm_in_txt_filename,
    mhmm_out_txt_filename 
  );
  int result = system(cmd);
  fail_if(result != 0);
  free_mhmm(the_mhmm);
  the_mhmm = NULL;

}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_read_mhmm_suite (void) {
  Suite *s = suite_create("\nUnit tests for read-mhmm\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_write_mhmm_xml_file);
  tcase_add_test(standard, test_read_write_mhmm_text_file);
  tcase_add_test(standard, test_convert_mhmm_to_xml);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
