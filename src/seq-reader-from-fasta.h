#ifndef SEQ_READER_FROM_FASTA_H
#define SEQ_READER_FROM_FASTA_H

/******************************************************************************
 * FILE: seq-reader-from-psp.h
 * AUTHOR: Charles Grant, Bill Noble, Tim Bailey
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the declarations for the implementation of a 
 * data-block-reader for reading sequence from a FASTA file.
 *****************************************************************************/

#include "data-block-reader.h"

DATA_BLOCK_READER_T *create_seq_block_reader_from_fasta(const char *filenae);

#endif
