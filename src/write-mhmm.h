/*************************************************************************
 * FILE: write-mhmm.h
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 8-12-97
 * PROJECT: MHMM
 * COPYRIGHT: 1997-2001, Columbia University
 * DESCRIPTION: Functions for writing HMMs in MHMM format.
 *************************************************************************/
#ifndef WRITE_MHMM_H
#define WRITE_MHMM_H
#include "utils.h"
#include "mhmm-state.h"

/*************************************************************************
 * void write_mhmm
 *
 * Write out a hidden markov model in MHMM format.
 *
 * IN: model_file - 
 *     the_hmm - the HMM
 * OUT: ---
 * SIDE EFFECT: An MHMM-style HMM is written to model_file.
 *************************************************************************/
void write_mhmm
  (VERBOSE_T local_verbosity,
   MHMM_T*   the_hmm,     /* The HMM. */
   FILE*     model_file);  /* The file to be written to. */

#endif
