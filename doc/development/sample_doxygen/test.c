/**
 * \file $Name$
 * A test module 
 * This module demonstrates doxygen structured comments and tags.
 * \version $Revision$
 **/

/*
 * $Id$.
 * $Log$
 * Revision 1.4  2005/12/23 19:12:58  cegrant
 * Fixed cvs keywords.
 *
 * Revision 1.3  2005/12/23 19:12:10  cegrant
 * Fixed CVS keywords.
 *
 */

#include <stdio.h>

/**
  foo operates on its parameters.

  A long description of foo.

 \return The result of the operation
**/
int foo(
  char a, ///< the users first initial - in
  int b, ///< users age  - in
  double c, ///< the distance to the nearest coffe stand - in
  char* d ///< the functions guess for the users middle initial - out
)
{
  return a + b + c + d;
}

/**
  main is the entry point for the program test.

  A long description of main.

  \return 0 if successful, a positive integer indicating the
  type of error otherwise.
**/
int main(
  int argc,  ///< number of arguments
  char* argv[] ///< pointers to the arguments
) {
  char a = 'A';
  int b = 0;
  double c = 1e6;
  char d = NULL;
  foo(a, b, c, &d);
}
