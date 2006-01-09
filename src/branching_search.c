/**
 * @file branching_search.c
 *
 * This module implements the branching search algorithm.
 *
 * $Id$
 * $Log$
 * Revision 1.3  2006/01/09 08:36:24  tbailey
 * Add new files for branching search algorithm.
 *
 * Revision 1.1  2006/01/09 06:43:36  tbailey
 * Created boiler-plate C file for branching search functions.
 *
 *
 */

#include "macros.h"
#include "heap.h"

/**
 * branching_search
 *
 * The input is a fixed-size heap of "starting point" objects.
 * Each starting point object contains a seed string and an evaluation score. 
 *
 * Branching search consists of 1 or more passes.
 * Each pass of branching search evaluates all strings Hamming distance 1 from
 * each seed string, saving the best ones (including the current seed strings)
 * in a new fixed-size heap.
 *
 * \return fixed-size heap of containing the best seed objects
 */

HEAP *branching_search(
  HEAP *heap, 		/// the heap of potential seeds for local search
  MTYPE mtype,          /// type of sequence model
  int w,                /// width of motif
  BOOLEAN ic,           /// allow motifs on reverse complement strand of DNA too
  THETA map,            /// freq x letter map (for converting seed to theta)
  DATASET *dataset      /// the dataset of sequences
)
{
  HEAP *new_heap = NULL;
  return new_heap;
}

/*
 * Local Variables:
 * mode: c
 * c-basic-offset: 2
 * End:
 */
