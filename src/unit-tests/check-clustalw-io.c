/****************************************************************************
 * FILE: check-clustalw-io.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/16/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test IO for clustalw files.
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "check-clustalw-io.h"
#include "../matrix.h"
#include "../alphabet.h"
#include "../clustalw-io.h"

/*******************************************************************
 * This functions tests reading an alignment into memory from a
 * clustalw file.
 ********************************************************************/
START_TEST(test_read_alignment_from_clustalw_file) {
    
  ALIGNMENT_T* alignment = NULL;
  alignment = read_alignment_from_clustalw_file("simple.aln");
  fail_if(alignment == NULL);
  STRING_LIST_T* species_names = NULL;
  species_names = get_species_names(alignment);
  fail_if(species_names == NULL);
  char* name = get_nth_string(0, species_names);
  fail_if(name[0] != 'A');
  free_string_list(species_names);
  free_alignment(alignment);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_clustalw_io_suite (void) {
  Suite *s = suite_create("\nUnit tests for clustalw-io\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_read_alignment_from_clustalw_file);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
