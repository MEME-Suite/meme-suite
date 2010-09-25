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

struct data_block {
  int start;
  int count;
  void *data;
};

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given count of priors.
 *****************************************************************************/
DATA_BLOCK_T *create_priors_block(int count) {
  DATA_BLOCK_T *data_block = NULL;
  data_block = mm_malloc(sizeof(DATA_BLOCK_T) * 1);
  data_block->start = -1;
  data_block->count = count;
  double *priors = mm_malloc(sizeof(double) * count);
  data_block->data = priors;
  return data_block;
}

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given count of priors.
 *****************************************************************************/
DATA_BLOCK_T *create_sequence_block(int count) {
  DATA_BLOCK_T *data_block = NULL;
  data_block = mm_malloc(sizeof(DATA_BLOCK_T) * 1);
  data_block->start = -1;
  data_block->count = count;
  char *seq = mm_malloc(sizeof(char) * count);
  data_block->data = seq;
  return data_block;
}

/******************************************************************************
 * This function frees a prior block structure
 *****************************************************************************/
void free_data_block(DATA_BLOCK_T *data_block) {
  myfree(data_block->data); 
  data_block->data = NULL;
  data_block->count = 0;
  data_block->start = -1;
  myfree(data_block);
}

/******************************************************************************
 * This function returns the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
int get_start_pos_for_data_block(DATA_BLOCK_T *data_block) {
  return data_block->start;
}

/******************************************************************************
 * This function sets the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
void set_start_pos_for_data_block(DATA_BLOCK_T *data_block, int start) {
  data_block->start = start;
}

/******************************************************************************
 * This function returns the number of priors this block of priors.
 *****************************************************************************/
int get_count_from_data_block(DATA_BLOCK_T *data_block) {
  return data_block->count;
}

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
char *get_sequence_from_data_block(DATA_BLOCK_T *data_block) {
  return (char *) data_block->data;
}

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
double *get_priors_from_data_block(DATA_BLOCK_T *data_block) {
  return (double *) data_block->data;
}
