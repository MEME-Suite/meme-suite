#include <stdio.h>
static void rqsort();

/* FIXME: This file has no header, no author, no copyright.  I don't
   understand why it's even here.  I renamed the qsort function to
   tims_qsort so it wouldn't get used by my code.  Otherwise, it
   causes my code (scored-sites.c) to run forever.  With the system
   qsort, my code works fine.  WSN 14 Dec 2007. */

typedef int (*PFI)();	/* pointer to a function returning int */
static PFI Comp;		/* pointer to comparison routine */
static int Width;		/* width of an object in bytes */

//	qsort

void tims_qsort(base,nel,width,compare)
char *base;
int	nel,width;
int	(*compare)();
{
	Width=width;
	Comp=compare ;
	if(nel>1)
		rqsort(base,base+((nel-1)*width));
}

// rqsort
static void rqsort(register char *low, register char *high)
{
	char *pivot,*base;
	static char *a,*b;
	static int tmp,i;
	base=low;
	pivot=high;
	high -= Width;

	do
		{while( low<high && (*Comp)(low,pivot) <= 0)  low += Width;
		while( low<high && (*Comp)(high,pivot) >= 0 ) high -= Width;
		if( low < high )	/* exchange low & high */
			{
			for ( b=low,a=high,i=Width ; --i>=0 ; )
				{tmp = *b;
				*b++ = *a;
				*a++ = tmp;
				}
			}
		} while ( low<high );
		if( low < pivot && (*Comp)(low, pivot) > 0 )
			for ( b=low,a=pivot,i=Width ; --i >=0 ; )
				{tmp=*b ;
				*b++=*a;
				*a++=tmp;
				}
		low += Width;
		if( high-base < pivot-low )
			{if( low < pivot ) rqsort( low , pivot );
			if(base < high ) rqsort( base , high );
			}
		else
			{if( base < high ) rqsort( base , high );
			if( low < pivot ) rqsort( low , pivot );
			}
}
