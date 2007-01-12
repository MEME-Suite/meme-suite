/*
 * $Id: readwrite.h 1048 2006-07-06 20:07:44Z cegrant $
 * 
 * $Log$
 * Revision 1.1  2005/07/29 19:09:33  nadya
 * Initial revision
 *
 */

#ifndef READWRITE_H
 #define READWRITE_H

#include <unistd.h>

extern int readline(register int fd,
		    register char *ptr,
		    register int maxlen);

extern int readn (register int fd,
		  register char *ptr,
		  register int nbytes);

extern int writen(register int fd,
		  register char *ptr,
		  register int nbytes);

#endif

