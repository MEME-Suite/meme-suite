/*
 * $Id$
 * 
 * $Log$
 * Revision 1.2  2005/10/25 19:06:39  nadya
 * rm old macro for Header, all info is taken care of by Id and Log.
 *
 * Revision 1.1.1.1  2005/07/29 00:19:25  nadya
 * Importing from meme-3.0.14, and adding configure/make
 *
 */

/***********************************************************************
*                                                                      *
*       MEME++                                                         *
*       Copyright 1994, The Regents of the University of California    *
*       Author: Timothy L. Bailey                                      *
*                                                                      *
***********************************************************************/

#include <meme.h>

/**********************************************************************/
/*
	Returns the logarithm of the gamma function 
*/
/**********************************************************************/
double loggamma(
  double x
) 
{ 
  int i; 
  double xx, s; 
  static double c[]={
    76.18009172947146,
    -86.50532032941677, 
    24.01409824083091,
    -1.231739572450155, 
    0.1208650973866179e-2,
    -0.5395239384953e-5
  }; 
 
  xx = x;
  s = 1.000000000190015;
  for (i=0; i<=5; i++) s += c[i]/++xx; 
  return ((x+0.5) * log(x+5.5)) - (x+5.5) + log(2.5066282746310005*s/x); 
}

