/*
 * $Id$.
 * $Log$
 * Revision 1.5  2005/12/23 21:17:07  cegrant
 * Updated section on structured comments.
 *
 * Revision 1.4  2005/12/23 19:12:58  cegrant
 * Fixed cvs keywords.
 *
 * Revision 1.3  2005/12/23 19:12:10  cegrant
 * Fixed CVS keywords.
 *
 */

/**
 * \file test.c
 * A test module.
 * This module demonstrates doxygen structured comments and tags.
 * It might go on for several lines.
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
                                                
/**
 * main is the entry point for the program test.
 *
 * A long description of main.
 *
 * \return 0 if successful, otherwises a positive integer indicating the
 * type of error.
 */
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
