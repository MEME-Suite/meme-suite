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

typedef struct data_block DATA_BLOCK_T;

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given number of priors.
 *****************************************************************************/
DATA_BLOCK_T *create_priors_block(int block_size);

/******************************************************************************
 * This function creates and intializes a prior block structure able 
 * to accomodate the given number of sequence characters.
 *****************************************************************************/
DATA_BLOCK_T *create_sequence_block(int block_size);

/******************************************************************************
 * This function frees a data block structure
 *****************************************************************************/
void free_data_block(DATA_BLOCK_T *data_block);

/******************************************************************************
 * This function returns the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
int get_start_pos_for_data_block(DATA_BLOCK_T *data_block);

/******************************************************************************
 * This function sets the coordinate of the first prior in 
 * this block of priors.
 *****************************************************************************/
void set_start_pos_for_data_block(DATA_BLOCK_T *data_block, int start);

/******************************************************************************
 * This function returns the number of data items allowed in this data block
 *****************************************************************************/
int get_block_size_from_data_block(DATA_BLOCK_T *data_block);

/******************************************************************************
 * This function returns the number of data items obtained in the last read
 *****************************************************************************/
int get_num_read_from_data_block(DATA_BLOCK_T *data_block);

/******************************************************************************
 * This function the number of data items read in the last read
 *****************************************************************************/
void set_num_read_for_data_block(DATA_BLOCK_T *data_block, int num_read);

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
double *get_priors_from_data_block(DATA_BLOCK_T *data_block);

/******************************************************************************
 * This function returns the array of priors for this block of priors.
 * The user should not free this array. It will be freed when the prior block
 * is freed.
 *****************************************************************************/
char *get_sequence_from_data_block(DATA_BLOCK_T *data_block);

#endif
