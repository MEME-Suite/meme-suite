/*************************************************************************
 * FILE: qvalue.h
 * AUTHOR: William Stafford Noble
 * CREATE DATE: 13 November 2007
 * PROJECT: MEME
 * COPYRIGHT: 2007, UW
 * DESCRIPTION: q value calculation, a la Benjamini Hochberg
 *************************************************************************/
#ifndef QVALUE_H
#define QVALUE_H

#include "array.h"

/*************************************************************************
 * Convert a set of p-values to a set of q-values.
 * This function allocates memory which must be freed by the caller.
 *************************************************************************/
ARRAY_T* compute_qvalue
  (ARRAY_T* pvalues);

#endif
