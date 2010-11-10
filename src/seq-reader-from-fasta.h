#ifndef SEQ_READER_FROM_FASTA_H
#define SEQ_READER_FROM_FASTA_H

/******************************************************************************
 * FILE: prior-reader-from-psp.h
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the declarations for the implementation of a 
 * prior-block-reader for plain text PSP files originally support by MEME.
 *****************************************************************************/

#include "data-block.h"
#include "data-block-reader.h"

DATA_BLOCK_READER_T *create_seq_block_reader_from_fasta(const char *filenae);

#endif
