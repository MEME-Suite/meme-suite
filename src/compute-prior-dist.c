/********************************************************************
 * FILE: compute-prior-dist.c
 * AUTHOR: William Stafford Noble, Charles E. Grant, Timothy Bailey
 * CREATE DATE: 11/03/2010
 * PROJECT: MEME suite
 * COPYRIGHT: 2010 UW
 ********************************************************************/
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "prior-reader-from-psp.h"


/********************************************************************
 * This program reads a MEME PSP file and computes the distribution
 * of priors. The distribution is writen to stdout.
 ********************************************************************/
int main(int argc, char *argv[]) {

  char *usage = "compute-prior-dist <num-bins> <psp-file>";

  if (argc != 3) {
    fprintf(stderr, "Usage: %s\n", usage);
    return -1;
  }

  int num_bins = atoi(argv[1]);
  if (num_bins <= 0) {
    fprintf(stderr, "Usage: %s\n", usage);
    return -1;
  }

  const char *filename = argv[2];

  DATA_BLOCK_READER_T *psp_reader = NULL;
  psp_reader = create_data_block_reader_from_psp(filename);
  DATA_BLOCK_T *psp_block = create_priors_block();
  double *prior_dist = mm_malloc(num_bins * sizeof(double));

  int dist_index = 0;
  for (dist_index = 0; dist_index < num_bins; ++dist_index) {
    prior_dist[dist_index] = 0.0L;
  }

  int num_priors = 0;
  while (go_to_next_sequence_in_data_block_reader(psp_reader) != FALSE) {
    while (get_next_block_from_data_block_reader(psp_reader, psp_block) != FALSE) {
      double *prior = get_prior_from_data_block(psp_block);
      dist_index = floor(*prior * num_bins);
      ++prior_dist[dist_index];
      ++num_priors;
    }
  }

  for (dist_index = 0; dist_index < num_bins; ++dist_index) {
    prior_dist[dist_index] /= num_priors;
    printf("%6.5f\n", prior_dist[dist_index]);
  }

  return 0;
}
