#ifndef PRIOR_BLOCK_H
#define PRIOR_BLOCK_H

/******************************************************************************
 * FILE: prior-block.h
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-16
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the declarations for data structures and functions used 
 * to store * and access a block of prior probailities.
 *****************************************************************************/

typedef struct prior_block PRIOR_BLOCK_T;

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given count of priors.
 *****************************************************************************/
PRIOR_BLOCK_T *create_prior_block(int count);

/******************************************************************************
 * This function frees a prior block structure
 *****************************************************************************/
void free_prior_block(PRIOR_BLOCK_T *prior_block);

/******************************************************************************
 * This function returns the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
int get_start_pos_for_prior_block(PRIOR_BLOCK_T *prior_block);

/******************************************************************************
 * This function sets the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
void set_start_pos_for_prior_block(PRIOR_BLOCK_T *prior_block, int start);

/******************************************************************************
 * This function returns the number of priors this block of priors.
 *****************************************************************************/
int get_count_from_prior_block(PRIOR_BLOCK_T *prior_block);

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
double *get_priors_from_prior_block(PRIOR_BLOCK_T *prior_block);

#endif
