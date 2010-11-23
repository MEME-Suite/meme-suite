#ifndef PSP_DIST_H
#define PSP_DIST_H
/********************************************************************
 * FILE: psp-dist.h
 * AUTHOR: Charles E. Grant, William Stafford Noble, Timothy Bailey
 * CREATION DATE: 2010-11-19
 * COPYRIGHT: 2010 UW
 ********************************************************************/

/***********************************************************************
 * Create a new PRIOR_DIST_T object by reading the distribution 
 * from a file.
 ***********************************************************************/
PRIOR_DIST_T *new_prior_dist(const char *filename);

/***********************************************************************
 * Free a PRIOR_DIST_T object.
 ***********************************************************************/
void free_prior_dist(PRIOR_DIST_T *prior_dist);

#endif
