/****************************************************************************
 * FILE: check-object-list.c
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 5 September 2008
 * PROJECT: MEME
 * DESCRIPTION: Test generic object list module
 * COPYRIGHT: 2007, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "../utils.h"
#include "../object-list.h"
#include "check-object-list.h"

// Define helper functions for keys.
static BOOLEAN_T string_compare (char* a, char* b) 
  {
    if (strcmp(a, b) == 0)
	return(TRUE);
    return(FALSE);
  }

static char* string_copy(char* a)
  {
    char* b = mm_malloc(sizeof(char) * (strlen(a) + 1));
    strcpy(b, a);
    return(b);
  }

/*******************************************************************
 * This functions tests the object list routines.
 ********************************************************************/
START_TEST(test_object_list) {

  // Create a couple of objects.
  double* object1;
  double* object2;
  object1 = (double*)mm_malloc(sizeof(double) * 2);
  object2 = (double*)mm_malloc(sizeof(double) * 2);
  object1[0] = 0.7;
  object1[1] = 2.3;
  object2[0] = 4.7;
  object2[1] = 5.8;

  // Create a list of double arrays.
  OBJECT_LIST_T* my_list = new_object_list(string_compare,
					   (void*)string_copy,
					   free,
					   free);

  // Add each element to the list.
  store_object((void*)object1,
	       "a",
	       2.0,
	       my_list);
  store_object((void*)object2,
	       "b",
	       1.0,
	       my_list);

  // Get the first object.
  double* my_object = retrieve_object("a", my_list);
  fail_if(my_object[0] != 0.7);

  // Get both objects in order.
  my_object = (double*)retrieve_next_object(my_list);
  fail_if(my_object[0] != 0.7);
  my_object = (double*)retrieve_next_object(my_list);
  fail_if(my_object[0] != 4.7);

  // Sort the list.
  sort_objects(my_list);

  // Get both objects in order.
  my_object = (double*)retrieve_next_object(my_list);
  fail_if(my_object[0] != 4.7);
  my_object = (double*)retrieve_next_object(my_list);
  fail_if(my_object[0] != 0.7);

  // Free the object list.
  free_object_list(my_list);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_object_list_suite (void) {
  Suite *s = suite_create("\nUnit tests for object-list\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_object_list);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
