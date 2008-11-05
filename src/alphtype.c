/*
 * $Id$
 * 
 * $Log$
 * Revision 1.1  2005/07/29 18:22:22  nadya
 * Initial revision
 *
 */

/***********************************************************************
*								       *
*	MEME++							       *
*	Copyright 1994, The Regents of the University of California    *
*	Author: Timothy L. Bailey				       *
*								       *
***********************************************************************/

/*	
	alphtype <alphabet>

	<alphabet>	MAST alphabet string

	Prints "DNA" or "PROTEIN" if the alphabet is one of the
	recognized ones.  Prints an error message to standard error
	otherwise.
*/
	
#define DEFINE_GLOBALS 
#include "macros.h"
#include "hash_alph.h"

extern int main(
  int argc,
  char **argv
)
{
  if (argc == 2) {

    char *oldalph = argv[1];			/* old alphabet */
    int *dummy[MAXASCII];
    char *newalph = get_blast_alphabet(oldalph, dummy);

    if (strcmp(newalph, DNAB) == 0) {
      printf("DNA\n");
    } else if (oldalph && strcmp(newalph, PROTEINB) == 0) {
      printf("PROTEIN\n");
    }
  }
  else {
    fprintf(stderr, "Usage: alphtype <alphabet>\n");
    return 1;
  }
  return 0;
}
  
