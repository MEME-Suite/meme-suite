/********************************************************************
 * FILE: select-star-species.c
 * AUTHOR: William Stafford Noble, Tim Bailey, Charles E. Grant
 * CREATE DATE: 11/09/2007
 * PROJECT: MEME Suite
 * COPYRIGHT: 2007, UW
 ********************************************************************/

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "rdb-matrix.h"
#include "simple-getopt.h"
#include "tree.h"

char* program_name = "select-star-speces";

/*************************************************************************
 * Calculate value of binomial coefficient.
 * Will abort if passed negative arguments.
 *************************************************************************/
static double binomial(double n, double m) {
  if (n < 0 || m < 0) {
    die(
      "Arguments to binomial were %f, and %f. "
      "They must be greater than or equal to 0.",
      n,
      m
    );
  }
  return exp(lgamma(n + 1) - lgamma(m + 1) - lgamma(n - m + 1));
}

/*************************************************************************
 * Calculate mean of distinct pairwise distances for a distance matrix.
 *************************************************************************/
static double matrix_mean_distance(RDB_MATRIX_T *distances) {
  int row = 0;
  int col = 0;
  int num_elements = 0;;
  double mean = 0.0;
  MATRIX_T* matrix = get_raw_matrix(distances);
  int num_rows = get_num_rows(matrix);
  for (row = 0; row < num_rows - 1; row++) {
    for (col = row + 1; col < num_rows; col++) {
      mean += get_matrix_cell(row, col, matrix);
      num_elements++;
    }
  }
  mean /= num_elements;

  return mean;
}

/*************************************************************************
 * Entry point for select-star-species
 *************************************************************************/
int main(int argc, char *argv[]) {


  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  int print_dist_matrix = false;

  const int num_options = 1;
  cmdoption const options[] = {
    {"dist-matrix", NO_VALUE}
  };

  int arg_index = 0;

  // Define the usage message.
  char usage[1000];
  strcpy(
    usage, 
    "Usage: select-star-species [options] <star-size> <tree filename>\n"
  );
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");
  strcat(usage, "     --dist-matrix\n");
  strcat(usage, "\n");

  // Parse the command line.
  if (simple_setopt(argc, argv, num_options, options) != NO_ERROR) {
    die("Error processing command line options: option name too long.\n");
  }

  while (true) { 
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &arg_index);
    if (c == 0) {
      break;
    } else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    
    if (strcmp(option_name, "dist-matrix") == 0) {
      print_dist_matrix = true;
    }  
  }

  // Require the star size and tree filename arguments.
  if (argc != arg_index + 2) {
    fprintf(stderr, usage);
    exit(EXIT_FAILURE);
  } 

  // Get the star size.
  int star_size = atoi(argv[arg_index]);
  arg_index++;
  if (star_size < 1) {
    die("The star size argument must be a positive integer.\n");
  }

  // Get the tree filename.
  char* tree_filename = argv[arg_index];
  arg_index++;

  TREE_T* tree = read_tree_from_file(tree_filename);
  int num_species = leaf_count(tree);
  if (star_size > num_species) {
    die(
      "The star size argument was %d, but the tree only contained %d species.\n",
      star_size,
      num_species
    );
  }

  // How many possible subsets of size star_size are there?
  double num_subsets = binomial(num_species, star_size);
  if (num_subsets > 1e5) {
    die(
      "There are %.0f possible subsets of size %d from %d species.\n "
      "This excedes the internal limit of 10,000.",
      num_subsets,
      star_size,
      num_species
    );
  }
  // Generate all subsets of size star_size from all species.

  // Generate pairwise distance matrix for tree.
  RDB_MATRIX_T* distances = get_leaf_distances(tree);
  print_rdb_matrix(distances, false, 5, 2, stdout);
  fprintf(
    stderr, 
    "Mean pairwise distance for complet tree: %f\n", 
    matrix_mean_distance(distances)
  );

  // Calculate score for each subset.
  // Choose best score.

  return(0);

}

