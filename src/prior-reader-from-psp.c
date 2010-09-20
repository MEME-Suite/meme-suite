/******************************************************************************
 * FILE: prior-reader-from-psp.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation of a * prior-block-reader for 
 * plain text PSP files originally support by MEME.
 *****************************************************************************/

#include <stdio.h>
#include "prior-reader-from-psp.h"

typedef struct psp_prior_block_reader {
  BOOLEAN_T at_start_of_line;
} PSP_PRIOR_BLOCK_READER_T;

BOOLEAN_T close_prior_block_reader_imp(PRIOR_BLOCK_READER_T *reader, int *status) {
  return FALSE;
}

BOOLEAN_T reset_prior_block_reader_imp(PRIOR_BLOCK_READER_T *reader, int *status) {
  return FALSE;
}

BOOLEAN_T go_to_next_sequence_imp(PRIOR_BLOCK_READER_T *reader, int *status) {
  return FALSE;
}

BOOLEAN_T get_next_prior_block_imp(
  PRIOR_BLOCK_READER_T *reader, 
  PRIOR_BLOCK_T *prior_block,
  int *status
) {
  return FALSE;
}

PRIOR_BLOCK_READER_T *create_prior_block_reader_from_psp(char *filenae) {
  PRIOR_BLOCK_READER_T *reader = mm_malloc(sizeof(PRIOR_BLOCK_READER_T) * 1);
  PSP_PRIOR_BLOCK_READER_T *psp_reader = mm_malloc(sizeof(PSP_PRIOR_BLOCK_READER_T) * 1);
  set_prior_block_reader_data(reader, psp_reader);
  return reader;
}

