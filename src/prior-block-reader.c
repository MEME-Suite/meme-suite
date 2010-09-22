/******************************************************************************
 * FILE: prior-block-reader.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-16
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation for data structures and functions used 
 * for the prior-block-reader, the abstraction of IO for reading priors from
 * some input source.
 *****************************************************************************/

#include <stdlib.h>
#include "prior-block-reader.h"

/******************************************************************************
 * This structure the ADT for prior block reader interface.
 * It contains pointers to the actual data and the functions that do the 
 * actuall work of the reader interface.
 *****************************************************************************/
struct prior_block_reader {

  void *data; // Implementation specific data

  // Pointers to implementation specific functions
  void (*free_prior_block_reader)(PRIOR_BLOCK_READER_T *reader);

  BOOLEAN_T (*close_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader,
    int *status
  );

  BOOLEAN_T (*reset_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader,
    int *status;
  );

  BOOLEAN_T (*get_next_block_from_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader,
    PRIOR_BLOCK_T *prior_block
  );
  
  BOOLEAN_T (*go_to_next_sequence_in_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader,
    int *status;
  );

  BOOLEAN_T (*get_current_sequence_from_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader,
    char **sequence;
  );
};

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
  BOOLEAN_T (*go_to_next_sequence_in_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    int *status
  ),
  BOOLEAN_T (*get_current_sequence_from_prior_block_reader)(
    PRIOR_BLOCK_READER_T *reader, 
    char **sequence
  )
) {
  PRIOR_BLOCK_READER_T *reader = mm_malloc(sizeof(PRIOR_BLOCK_READER_T) * 1);
  reader->data = data;
  reader->free_prior_block_reader = free_prior_block_reader;
  reader->close_prior_block_reader = close_prior_block_reader;
  reader->reset_prior_block_reader = reset_prior_block_reader;
  reader->get_next_block_from_prior_block_reader 
    = get_next_block_from_prior_block_reader;
  reader->go_to_next_sequence_in_prior_block_reader 
    = go_to_next_sequence_in_prior_block_reader;
  reader->get_current_sequence_from_prior_block_reader 
    = get_current_sequence_from_prior_block_reader;
  return reader;
}

/******************************************************************************
 * This function frees an instanace of the abstract prior block reader ADT.
 *****************************************************************************/
void free_prior_block_reader(PRIOR_BLOCK_READER_T *reader) {
  reader->free_prior_block_reader(reader);
  myfree(reader);
}

/******************************************************************************
 * This function closes the prior block reader.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T close_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
) {
  if (reader->close_prior_block_reader == NULL) {
    die("Prior block reader doesn't support close!\n");
  }
  return reader->close_prior_block_reader(reader, status);
}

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
) {
  if (reader->reset_prior_block_reader == NULL) {
    die("Prior block reader doesn't support reset!\n");
  }
  return reader->reset_prior_block_reader(reader, status);
}

/******************************************************************************
 * This function directs the reader to advance to the first prior in the next
 * sequence in the input by calling the implemenataion provided when the
 * reader was created. As a side effect, sets the value of the seq_name for 
 * the reader.
 *
 * Returns TRUE if successful, FALSE otherwize. Further information about the
 * status of the request can be found in the status output variable.
 *****************************************************************************/
BOOLEAN_T go_to_next_sequence_in_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  int *status // OUT
) {
  if (reader->go_to_next_sequence_in_prior_block_reader == NULL) {
    die("Prior block reader doesn't support go_to_next_sequence!\n");
  }
  return reader->go_to_next_sequence_in_prior_block_reader(reader, status);
}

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
) {
  if (reader->get_current_sequence_from_prior_block_reader == NULL) {
    die(
      "Prior block reader doesn't support "
      "get_current_sequence_from_prior_block_reader!\n"
    );
  }
  return reader->get_current_sequence_from_prior_block_reader(reader, sequence);
}

/******************************************************************************
 * This function directs the reader to read the next block of priors from the
 * input. The results are filled into the prior block structure passed in the
 * argument list.
 *
 * Returns TRUE if successful, FALSE otherwize.
 *****************************************************************************/
BOOLEAN_T get_next_block_from_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  PRIOR_BLOCK_T *prior_block // OUT
) {
  if (reader->get_next_block_from_prior_block_reader == NULL) {
    die("Prior block reader doesn't support get_next_prior_block!\n");
  }
  return reader->get_next_block_from_prior_block_reader(reader, prior_block);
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
