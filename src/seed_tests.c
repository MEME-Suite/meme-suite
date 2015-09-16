/*
 * @file seed_tests.c
 *
 * A testing program for the seed module
 *
 * $Id$
 *
 * $Log$
 * Revision 1.1.2.3  2006/03/02 04:28:49  twhitington
 * name of file updated to seed_tests.c at top of file.
 *
 * Revision 1.1.2.2  2006/02/22 07:37:29  twhitington
 * Debugged updated SEED objects, which now don't store an e_seed.
 *
 * Revision 1.1.2.1  2006/02/22 04:51:48  twhitington
 * Changed name of file to seed_tests.c, from seed-tests.c.
 *
 *
 */

#include "seed.h"
#include "hash_alph.h"

#define trace(Y)     fprintf(stderr,Y)

// Local functions (individual tests):
void new_seed_tests();
void compare_seed_tests();
void get_seed_score_tests();
void get_e_seed_tests();
void set_seed_tests();
void copy_seed_tests();
void free_seed_tests();
void get_str_seed_tests();
void get_width_tests();
void to_str_seed_tests();

/**
 * A program which does black box module testing on the SEED object.
 */
int main(
  int argc,     ///< Not used.
  char *argv[]  ///< Not used.
)
{
  // hashing is used => need to initialise hashalph:
  int alength = setup_hash_alph(DNA0);

  new_seed_tests();
  compare_seed_tests();
  get_seed_score_tests();
  get_e_seed_tests();
  set_seed_tests();
  copy_seed_tests();
  free_seed_tests();
  get_str_seed_tests();
  get_width_tests();
  to_str_seed_tests();
  return (0);
}


/**
 * Tests for the new_seed method.
 */
void new_seed_tests() {
  fprintf(stderr, "STARTING NEW_SEED TESTS...\n");
  /* Generate a SEED object with regular values for parameters, and print the
     resulting object. Passed if the SEED object prints as expected. */
  SEED *test_seed = NULL;
  print_seed(test_seed);
  test_seed = new_seed("ACGTACGT", 2.846);
  print_seed(test_seed);
  free_seed(test_seed);
  fprintf(stderr, "FINISHED NEW_SEED TESTS.\n");
} 


/**
 * Tests for compare_seed():
 */
void compare_seed_tests() {
  fprintf(stderr, "STARTING COMPARE_SEED TESTS...\n");
  char *seq = "A";

  // Case 1: seed1 > seed2 via score:
  fprintf(stderr, "TEST 1:\n"); 
  SEED *seed1 = new_seed(seq, 2);
  SEED *seed2 = new_seed(seq, 1.65);
  if(compare_seed(seed1, seed2) == 1) {
    fprintf(stderr, "PASSED.\n");
  }
  else {
    fprintf(stderr, "FAILED.\n");
  }
  free_seed(seed1);
  free_seed(seed2);

  // Case 2: seed1 < seed2 via score:
  fprintf(stderr, "TEST 2:\n");  
  seed1 = new_seed(seq, 4);
  seed2 = new_seed(seq, 8.8);
  if(compare_seed(seed1, seed2) == -1) {
    fprintf(stderr, "PASSED.\n");
  }
  else {
    fprintf(stderr, "FAILED.\n");
  }
  free_seed(seed1);
  free_seed(seed2);

  // Case 3: seed1 > seed2 via order of creation:
  fprintf(stderr, "TEST 3:\n");
  seed1 = new_seed(seq, 5);
  seed2 = new_seed(seq, 5);
  if(compare_seed(seed1, seed2) == 1) {
    fprintf(stderr, "PASSED.\n");
  }
  else {
    fprintf(stderr, "FAILED.\n");
  }
  free_seed(seed1);
  free_seed(seed2);

  // Case 4: seed1 < seed2 via order of creation:
  fprintf(stderr, "TEST 4:\n");
  seed2 = new_seed(seq, 5);
  seed1 = new_seed(seq, 5);
  if(compare_seed(seed1, seed2) == -1) {
    fprintf(stderr, "PASSED.\n");
  }
  else {
    fprintf(stderr, "FAILED.\n");
  }
  free_seed(seed1);
  free_seed(seed2);

  // Case 5: seed1 == seed2:
  fprintf(stderr, "TEST 5:\n");
  seed1 = new_seed(seq, 5);
  seed2 = copy_seed(seed1);
  if(compare_seed(seed1, seed2) == 0) {
    fprintf(stderr, "PASSED.\n");
  }
  else {
    fprintf(stderr, "FAILED.\n");
  }
  free_seed(seed1);
  free_seed(seed2);

  fprintf(stderr, "FINISHED COMPARE_SEED TESTS.\n");
}


/** 
 * Tests for get_seed_score(): 
 */ 
void get_seed_score_tests() { 
  fprintf(stderr, "STARTING GET_SEED_SCORE TESTS...\n"); 

  SEED *test_seed = new_seed("ACGTACGT", 2.846);
  fprintf(stderr, "Result of get_seed_score: %f\n", get_seed_score(test_seed));

  fprintf(stderr, "FINISHED GET_SEED_SCORE TESTS.\n");
}


/** 
 * Tests for get_e_seed(): 
 */
void get_e_seed_tests() {
  fprintf(stderr, "STARTING GET_E_SEED TESTS...\n");

  SEED *test_seed = new_seed("ACGTACGT", 2.846);
  char *e_seed_extra_ptr = get_e_seed(test_seed);
  int seed_idx;
  // Print out the e_seed array that was retrieved from the SEED object:
  for(seed_idx = 0; seed_idx < get_width(test_seed); seed_idx++) {
    fprintf(stderr, "%i ", *(e_seed_extra_ptr+seed_idx));
  }
  fprintf(stderr, "\n");
  free_seed(test_seed);

  fprintf(stderr, "FINISHED GET_E_SEED TESTS.\n");
}


/** 
 * Tests for set_seed(): 
 */
void set_seed_tests() {
  fprintf(stderr, "STARTING SET_SEED TESTS...\n");
  
  // Generate a new seed and print it out:
  SEED *test_seed = new_seed("ACGTACGT", 2.846, 1, 37);
  print_seed(test_seed);

  /* Set the new seed and print it out, TO CHECK THAT IT HAS BEEN RE-SET
     CORRECTLY: */
  set_seed(test_seed, "AAAAA", 0.293810, 4, 44);
  print_seed(test_seed);

  fprintf(stderr, "FINISHED SET_SEED TESTS.\n");
} 


/** 
 * Tests for copy_seed(): 
 */
void copy_seed_tests() {
  fprintf(stderr, "STARTING COPY_SEED TESTS...\n");
 
  SEED *test_seed1 = new_seed("ACGTACGT", 2.846);
  SEED *test_seed2 = NULL;

  // Print out original seed (should be filled) and new seed (should be null):
  fprintf(stderr, "Printing original and new seeds...\n");
  print_seed(test_seed1);
  print_seed(test_seed2);  

  // Copy the original seed into the new seed:
  fprintf(stderr, "Copying original seed into new seed...\n");
  test_seed2 = (SEED *)(copy_seed(test_seed1));

  // Print out both seeds again; they should now be the same:
  fprintf(stderr, "Printing both seeds again...\n");
  print_seed(test_seed1);
  print_seed(test_seed2); 

  fprintf(stderr, "FINISHED COPY_SEED TESTS.\n");
}


/** 
 * Tests for free_seed(): 
 */
void free_seed_tests() {
  fprintf(stderr, "STARTING FREE_SEED TESTS...\n");
  
  SEED *test_seed = new_seed("ACGTACGT", 2.846);
  fprintf(stderr, "printing a newly created seed...\n");
  print_seed(test_seed);

  fprintf(stderr, "Destroying it...\n");
  free_seed(test_seed);

  //fprintf(stderr, "Printing the seed object again...\n");
  //print_seed(test_seed);  

  fprintf(stderr, "FINISHED FREE_SEED TESTS.\n");
}


/**
 * Tests for get_seed_key():
 */
void get_str_seed_tests() {
  fprintf(stderr, "STARTING GET_STR_SEED TESTS...\n");

  SEED *test_seed = new_seed("ACGTACGT", 2.846);
  fprintf(stderr, "printing a newly created seed...\n");
  print_seed(test_seed);
  fprintf(stderr, "The key of the seed is: ");
  char *str_seed = (char *)(get_str_seed(test_seed));
  fprintf(stderr, "strlen of key: %i\n", (int)strlen(str_seed));
  fprintf(stderr, "%s\n", get_str_seed(test_seed));

  fprintf(stderr, "FINISHED GET_STR_SEED TESTS.\n");
}


/**
 * Tests for get_width():
 */
void get_width_tests() {
  fprintf(stderr, "STARTING GET_WIDTH TESTS...\n");

  SEED *test_seed = new_seed("ACGTACGT", 2.846);
  fprintf(stderr, "printing a newly created seed...\n");
  print_seed(test_seed);
  fprintf(stderr, "w of the seed is = %i\n", get_width(test_seed));
  fprintf(stderr, "FINISHED GET_WIDTH TESTS.\n");
}


void to_str_seed_tests() {
  fprintf(stderr, "STARTING TO_STR_SEED TESTS...\n");

  char e_seed[] = {0,1,2,3,3,2,1,0};
  char *str_seed = to_str_seed(e_seed, 8);
  fprintf(stderr, "%s\n", str_seed);
  myfree(str_seed);

  fprintf(stderr, "FINISHED TO_STR_SEED TESTS.\n");
}







