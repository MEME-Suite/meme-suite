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
#include "prior-block-reader.h"

PRIOR_BLOCK_READER_T *create_prior_block_reader_from_psp(char *filenae) {
  PRIOR_BLOCK_REAER_T *reader = mm_malloc(sizeof(PRIOR_BLOCK_READER_T) * 1);
  set_prior_block_reader_data(reader, NULL);
  return reader;
}

