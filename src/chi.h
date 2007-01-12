/*
 * $Id: chi.h 1048 2006-07-06 20:07:44Z cegrant $
 * 
 * $Log$
 * Revision 1.1  2005/07/29 18:35:52  nadya
 * Initial revision
 *
 */

#ifndef CHI_H
#define CHI_H

extern double chiq(
  double chisq,			/* chi-square variable */
  double v 			/* degrees of freedom */
);

extern double chi(
  double nu,    /* degrees of freedom */
  double alpha
);

#endif
