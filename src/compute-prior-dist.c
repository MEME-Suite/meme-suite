#include <stdio.h>
#include <stdlib.h>
#include "prior-reader-from-psp.h"

int main(int argc, char *argv[]) {

  char *usage = "compute-prior-dist num-bins psp-file";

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

  while (go_to_next_sequence_in_data_block_reader(psp_reader) != FALSE) {
    while (get_next_block_from_data_block_reader(psp_reader, psp_block) != FALSE) {
      double *prior = get_prior_from_data_block(psp_block);
      printf("%6.5f\n", *prior);
    }
  }
}
