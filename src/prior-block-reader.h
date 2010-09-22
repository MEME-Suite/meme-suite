#ifndef PRIOR_BLOCK_READER_H
#define PRIOR_BLOCK_READER_H

/******************************************************************************
 * FILE: prior-block-reader.h
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-16
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the declarations for data structures and functions used 
 * for the prior-block-reader, the abstract interface for reading priors from
 * some input source.
 *****************************************************************************/

#include "prior-block.h"
#include "utils.h"

typedef struct prior_block_reader PRIOR_BLOCK_READER_T;

/******************************************************************************
 * This function creates an instanace of the abstract prior block reader ADT.
 * It is only intended to be called by the actual implemenations of the prior 
 * block reader interface.
 *
 * Returns a pointer to a instance of a prior block reader ADT.
 *****************************************************************************/
PRIOR_BLOCK_READER_T *create_prior_block_reader(
  void *data,
  void (*free_prior_block_reader)(PRIOR_BLOCK_READER_T *reader),
  BOOLEAN_T (*close_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    int *status
  ),
  BOOLEAN_T (*reset_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    int *status
  ),
  BOOLEAN_T (*get_next_block_from_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    PRIOR_BLOCK_T *prior_block 
  ),
  BOOLEAN_T (*go_to_next_sequence_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    int *status
  ),
  BOOLEAN_T (*get_current_sequence_from_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    char **sequence
  )
);

/******************************************************************************
 * This function frees an instanace of the abstract prior block reader ADT.
 *****************************************************************************/
void free_prior_block_reader(PRIOR_BLOCK_READER_T *reader);

/******************************************************************************
 * This function closes the prior block reader.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T close_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
);

/******************************************************************************
 * This function resets the reader to the start of the input by calling
 * the implemenation provided when this reader was created.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T reset_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
);

/******************************************************************************
 * This function directs the reader to advance to the first prior in the next
 * sequence in the input. As a side effect, sets the value of the seq_name for 
 * the reader.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T go_to_next_sequence_in_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
);

/******************************************************************************
 * This function gets the name of the current sequence from the prior block
 * reader. The name of the sequence is passed using the sequence parameter.
 * The caller is responsible for freeing the memory for the sequence name.
 *
 * Returns TRUE if successful, FALSE if there is no current sequence, as 
 * at the start of the file.
 *****************************************************************************/
BOOLEAN_T get_current_sequence_from_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  char **sequence // OUT
);

/******************************************************************************
 * This function directs the reader to read the next block of priors from the
 * input. The results are filled into the prior block structure passed in the
 * argument list.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T get_next_block_from_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  PRIOR_BLOCK_T *prior_block // OUT
);

/******************************************************************************
 * This function gets the data member for the prior block reader.
 * The data member contains implementation specific information about the 
 * reader. The data should not be freed by the caller. It will be freed
 * by when close_prior_block_reader() is called.
 *
 * Returns a void pointer to the data. The underlying implementation routines
 * will cast it to the appropriate type.
 *****************************************************************************/
void *get_prior_block_reader_data(PRIOR_BLOCK_READER_T *reader);

#endif
