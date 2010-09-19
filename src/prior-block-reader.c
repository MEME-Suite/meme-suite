/******************************************************************************
 * FILE: prior-block-reader.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-16
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation for data structures and functions used 
 * for the prior-block-reader, the abstraction of IO for reading priors from
 * a file handle.
 *****************************************************************************/

#include <stdlib.h>
#include "prior-block-reader.h"

/******************************************************************************
 * This structure contains basic data for a prior block reader
 * and pointers to the functions the do the actuall work of the
 * reader interface.
 *****************************************************************************/
struct prior_block_reader {
  vod *data;
  char *seq_name;
  BOOLEAN_T (*close_prior_block_reader_imp)(
    PRIOR_BLOCK_READER_T *reader,
    int *status;
  );
  BOOLEAN_T (*get_next_prior_block_imp)(
    PRIOR_BLOCK_READER_T *reader,
    PRIOR_BLOCK_T *prior_block,
    int *status;
  );
  BOOLEAN_T (*go_to_next_sequence_imp)(
    PRIOR_BLOCK_READER_T *reader,
    PRIOR_BLOCK_T *prior_block,
    int *status;
  );
  BOOLEAN_T (*reset_prior_block_reader_imp)(
    PRIOR_BLOCK_READER_T *reader,
    int *status;
  );
};

/******************************************************************************
 * This function directs the reader to read the next block of priors from the
 * file. The results are filled into the prior block structure passed in the
 * argument list.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T get_next_prior_block(
  PRIOR_BLOCK_READER_T *reader, 
  PRIOR_BLOCK_T *prior_block, // OUT
  int *status // OUT
) {
  if (reader->get_next_prior_block_imp == NULL) {
    die("Prior block reader doesn't support get_next_prior_block!\n");
  }
  return reader->go_to_next_sequence_imp(reader, prior_block, status);
}

/******************************************************************************
 * This function directs the reader to advance to the first prior in the next
 * sequence in the file by calling the implemenataion provided when the
 * reader was created. As a side effect, sets the value of the seq_name for 
 * the reader.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T go_to_next_sequence(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
) {
  if (reader->go_to_next_sequence_imp == NULL) {
    die("Prior block reader doesn't support go_to_next_sequence!\n");
  }
  return reader->go_to_next_sequence_imp(reader, status);
}

/******************************************************************************
 * This function resets the reader to the start of the file by calling
 * the implemenation provided when this reader was created.
 * As a side effect, sets the value of the seq_name for 
 * the reader to NULL.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T reset_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
) {
  if (reader->reset_prior_block_reader_imp == NULL) {
    die("Prior block reader doesn't support reset!\n");
  }
  return reader->reset_prior_block_reader_imp(reader, status);
}

/******************************************************************************
 * This function gets the data member for the prior block reader.
 * The data member contains implementation specific information about the 
 * reader. The data should not be freed by the caller. It will be freed
 * by when close_prior_block_reader() is called.
 *
 * Returns a void pointer to the data. The underlying implementation routines
 * will cast it to the appropriate type.
 *****************************************************************************/
void *get_prior_block_reader_data(PRIOR_BLOCK_READER_T *reader) {
  return reader->data;
}

/******************************************************************************
 * This function sets the data member for the prior block reader.
 * The data member contains implementation specific information about the 
 * reader. 
 *****************************************************************************/
void get_prior_block_reader_data(PRIOR_BLOCK_READER_T *reader, void *data) {
  reader->data = data;
}
