/******************************************************************************
 * FILE: prior-block.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-16
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation of data structures and functions used 
 * to store and access a block of prior probailities.
 *****************************************************************************/

#include <stdlib.h>
#include "prior-block.h"
#include "utils.h"

struct prior_block {
  char *seq_name;
  int start;
  int count;
  double *priors;
};

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given count of priors.
 *****************************************************************************/
PRIOR_BLOCK_T *create_prior_block(int count) {
  PRIOR_BLOCK_T *prior_block = NULL;
  prior_block = mm_malloc(sizeof(PRIOR_BLOCK_T *) * 1);
  prior_block->seq_name = NULL;
  prior_block->start = -1;
  prior_block->count = count;
  double *priors = mm_malloc(sizeof(double) * count);
  prior_block->priors = priors;
  return prior_block;
}

/******************************************************************************
 * This function frees a prior block structure
 *****************************************************************************/
void free_prior_block(PRIOR_BLOCK_T *prior_block) {
  myfree(prior_block->priors); 
  prior_block->priors = NULL;
  prior_block->count = 0;
  prior_block->start = -1;
  myfree(prior_block->seq_name);
  prior_block->seq_name;

}

/******************************************************************************
 * This function returns a pointer to the name of the sequence containing
 * this block of priors. The user should not free this string. It will be freed
 * when the prior block is freed.
 *****************************************************************************/
char *get_seq_name_for_prior_block(PRIOR_BLOCK_T *prior_block) {
  return prior_block->seq_name;
}

/******************************************************************************
 * This function sets the sequence name for a prior block.
 * A copy is made of the given string.
 *****************************************************************************/
void set_seq_name_for_prior_block(PRIOR_BLOCK_T *prior_block, char *name) {
  int len = strlen(name);
  char *seq_name = mm_malloc(sizeof(char) * len + 1);
  if (prior_block->seq_name != NULL) {
    // The seq_name is being replaced, free the old one.
    free(prior_block->seq_name);
  }
  strncpy(seq_name, name, len);
  prior_block->seq_name = seq_name;
}

/******************************************************************************
 * This function returns the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
int get_start_pos_for_prior_block(PRIOR_BLOCK_T *prior_block) {
  return prior_block->start;
}

/******************************************************************************
 * This function sets the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
void set_start_pos_for_prior_block(PRIOR_BLOCK_T *prior_block, int start) {
  prior_block->start = start;
}

/******************************************************************************
 * This function returns the number of priors this block of priors.
 *****************************************************************************/
int get_count_for_prior_block(PRIOR_BLOCK_T *prior_block) {
  return prior_block->count;
}

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
double *get_priors_for_prior_block(PRIOR_BLOCK_T *prior_block) {
  return prior_block->priors;
}
