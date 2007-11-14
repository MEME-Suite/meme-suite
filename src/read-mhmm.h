/*************************************************************************
 * FILE: read-mhmm.h
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 8-12-97
 * PROJECT: MHMM
 * COPYRIGHT: 1997-2001, Columbia University
 * DESCRIPTION: Functions for reading HMMs in MHMM format.
 *************************************************************************/
#ifndef READ_MHMM_H
#define READ_MHMM_H
#include "mhmm-state.h"

/*************************************************************************
 * void read_mhmm
 *
 * Read an HMM in MHMM format.
 *
 * IN: model_file - 
 * OUT: the_hmm - 
 *************************************************************************/
void read_mhmm(
  FILE*    model_file, /* The file to be read from. */
  MHMM_T** the_hmm     /* The HMM (not pre-allocated). */
);

/***********************************************************************
 * Read an HMM in MHMM format from the named file.
 *
 * IN: model file name
 * OUT: the_hmm - 
 ***********************************************************************/
void read_mhmm_file(
  char* filename, 
  MHMM_T** the_hmm
);

/*************************************************************************
 * Read HMM from an XML file.
 *
 * IN: model_file - 
 * OUT: the_hmm - 
 *************************************************************************/
BOOLEAN_T read_mhmm_xml_file(
  char*  model_filename, /* The file to be read from. */
  MHMM_T** the_hmm       /* The HMM (not pre-allocated). */
);

#endif
