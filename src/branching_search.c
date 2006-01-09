/*
 * $Id$
 * $Log$
 * Revision 1.2  2006/01/09 08:17:34  tbailey
 * *** empty log message ***
 *
 * Revision 1.1  2006/01/09 06:43:36  tbailey
 * Created boiler-plate C file for branching search functions.
 *
 *
 */

/**
 * \file branching_search.c
 * This module implements the branching search algorithm.
 * Each seed contained in a heap is evaluated as a potential
 * starting point for EM.  A fixed-size heap is returned 
 * containing the best seeds and their evaluation scores.
 */

#include <stdio.h>

/**
 * foo operates on its parameters.
 * This is a detailed description of foo.
 * It might go on for several lines.
 * \return The result of foo.
 */
int foo(
  char a, ///< The user's first initial - in
  int b, ///< The user's age  - in
  double c, ///< The distance to the nearest coffee stand - in
  char* d ///< The functions guess for the users middle initial - out
)
{
  return a + b + c + d;
}

/*
 * Local Variables:
 * mode: c
 * c-basic-offset: 2
 * End:
 */
