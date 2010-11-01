#ifndef PRIOR_READER_FROM_PSP_H
#define PRIOR_READER_FROM_PSP_H

/******************************************************************************
 * FILE: prior-reader-from-psp.h
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the declarations for the implementation of a 
 * prior-block-reader for plain text PSP files originally support by MEME.
 *****************************************************************************/

#include "array.h"
#include "data-block.h"
#include "data-block-reader.h"

DATA_BLOCK_READER_T *create_data_block_reader_from_psp(const char *filenae);

#endif
