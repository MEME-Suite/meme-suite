/******************************************************************************
 * FILE: prior-reader-from-psp.h
 * AUTHOR: Charles Grant, Bill Noble, Tim Bailey
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the public declarations for a data block reader UDT for 
 * reading priors from plain text PSP files originally support by MEME.
 *****************************************************************************/

#ifndef PRIOR_READER_FROM_PSP_H
#define PRIOR_READER_FROM_PSP_H

#include "data-block-reader.h"

/******************************************************************************
 * This function creates an instance of a data block reader UDT for reading
 * priors from a MEME PSP file.
 *****************************************************************************/
DATA_BLOCK_READER_T *new_prior_reader_from_psp(
  BOOLEAN_T parse_genomic_coord, 
  const char *filename
);

/********************************************************
* Read priors from the priors file.
*
* If *prior_block is NULL, a prior block will be allocated,
* and the first block of priors will be read into it.
*
* If the seq. position is less than the current prior
* position we leave the prior block in the current position
* and set the prior to NaN.
*
* If the seq. position is within the extent of the current
* prior block we set the prior to the value from the block.
*
* If the seq. position is past the extent of the current
* prior block we read blocks until reach the seq. position
* or we reach the end of the sequence.
* 
********************************************************/
void get_prior_from_reader(
  DATA_BLOCK_READER_T *psp_reader,
  const char *seq_name,
  size_t seq_position,
  DATA_BLOCK_T **prior_block, // Out variable
  double *prior // Out variable
);

/****************************************************************************
 * Read up to max_priors priors from a DATA_BLOCK_T reader.
 * and append them to the priors in the SEQ_T object. 
 ****************************************************************************/
void read_one_priors_segment_from_reader(
  DATA_BLOCK_READER_T *priors_reader,
  unsigned int max_priors,
  SEQ_T *seq
);

#endif
