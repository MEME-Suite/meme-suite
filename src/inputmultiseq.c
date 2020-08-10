#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <limits.h>
#include "st_multidef.h"

#define STORESTARTDESC\
  if (multiseq->numofsequences >= allocatedstartdesc) {\
    allocatedstartdesc += 128;\
    multiseq->startdesc = ALLOCSPACE(multiseq->startdesc,Uint,allocatedstartdesc);\
  }\
  multiseq->startdesc[multiseq->numofsequences] = multiseq->descspace.nextfreeUchar

#define KEEPSEQUENCE(seqno, keep_fraction, keep_most, keep_mod) \
  (((keep_fraction)==1) ? 1 : ((keep_most) ? ((seqno) % (keep_mod) != 0) : ((seqno) % (keep_mod) == 0)))

void initmultiseq(
  Multiseq *multiseq
) {
  multiseq->startdesc = NULL;
  INITARRAY(&multiseq->markpos,Uint);
  INITARRAY(&multiseq->descspace,Uchar);
  multiseq->sequence = NULL;
  multiseq->rcsequence = NULL;
  multiseq->numofsequences = 0;
  multiseq->totallength = 0;
} // initmultiseq

void freemultiseq(
  Multiseq *multiseq
) {
  if (DELETEMEMORYMAP(multiseq->startdesc) != 0) FREESPACE(multiseq->startdesc);
  if (DELETEMEMORYMAP(multiseq->markpos.spaceUint) != 0) FREEARRAY(&multiseq->markpos,Uint);
  if (DELETEMEMORYMAP(multiseq->descspace.spaceUchar) != 0) FREEARRAY(&multiseq->descspace,Uchar);
  if (multiseq->originalsequence != NULL &&
     multiseq->originalsequence != multiseq->sequence
  ) {
    if (DELETEMEMORYMAP(multiseq->originalsequence) != 0) FREESPACE(multiseq->originalsequence);
  }
  if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
  FREESPACE(multiseq->rcsequence);
  //if (multiseq->alph) alph_release(multiseq->alph);
  if (multiseq->background) free(multiseq->background);
  if (multiseq->lcbp) free(multiseq->lcbp);
  if (multiseq->seqstarts) free(multiseq->seqstarts);
  if (multiseq->seqlengths) free(multiseq->seqlengths);
  if (multiseq->exp_pr_bkg) free(multiseq->exp_pr_bkg);
} // freemultiseq

Sint getseqnum(
  Multiseq *multiseq,
  Uint position
) {
  Uint *recordseps = multiseq->markpos.spaceUint;
  Uint numofrecords = multiseq->numofsequences;
  Uint totalwidth = multiseq->totallength;
  Uint *leftptr, *midptr = NULL, *rightptr, len;
  if (numofrecords == UintConst(1) || position < recordseps[0]) return 0;
  if (position > recordseps[numofrecords-2]) {
    if (position < totalwidth) return numofrecords - 1;
    fprintf(stderr, "ERROR: cannot find position %lu",(Showuint) position);
    return -1;
  }
  leftptr = recordseps;
  rightptr = recordseps + numofrecords - 2;
  while (leftptr<=rightptr) {
    len = (Uint) (rightptr-leftptr);
    midptr = leftptr + DIV2(len);
    // TLB; There was a bug here if the position is actually between 2 records.
    if (position == *midptr) return -1;
    if (*midptr < position) {
      if (position < *(midptr+1)) {
        return (Sint) (midptr - recordseps + 1);
      }
      leftptr = midptr + 1;
    } else {
      if (*(midptr-1) < position) {
        return (Sint) (midptr - recordseps);
      }
      rightptr = midptr-1;
    }
  }
  fprintf(stderr, "ERROR: cannot find position %lu",(Showuint) position);
  return -1;
} // getseqnum

Sint pos2pospair(
  Multiseq *multiseq,
  PairUint *pos,Uint position
) {
  Sint retcode = getseqnum(multiseq,position);
  if (retcode < 0) return -1;
  pos->uint0 = (Uint) retcode;
  if (pos->uint0 == 0) {
    pos->uint1 = position;
  } else {
    pos->uint1 = position - multiseq->markpos.spaceUint[pos->uint0-1] - 1;
  }
  return 0;
} // pos2pospair

Sint scanmultiplefastafile (
  Multiseq *multiseq,
  char *filename,
  double keep_fraction,			// fraction of seqs to keep
					// calling with keep_fraction, then with
					// 1-keep_fraction returns DISTINCT sets
  int max_keep,				// maximum number of seqs to keep; 0=all
  Uchar *input,				// ptr to memory mapped file
  Uint inputlen,			// size of memory mapped file
  ALPH_T *alph				// MEME-style alphabet
) {
  Uchar *inputptr,      // points to a suffix of the input
        *newptr,        // points to the transform,ed
        tmpchar;        // temporary character
  Uint allocatedstartdesc = 0;  // num of characters allocated for startdesc
  BOOL indesc = False,          // inside description part of sequence
       copydescription = False; // currently copying the description 

  // Only a fraction approximately equal to keep_fraction 
  // of the sequences read will be placed in multiseq.
  // If keep_fraction >= 0.5, keep sequences with number % keep_mod != 0.
  // If keep_fraction < 0.5, keep sequences with number % keep_mod == 0.
  BOOL keep_most = keep_fraction >= 0.5;
  int keep_mod = keep_most ? 0.5 + 1/(1-keep_fraction) : 0.5 + 1/keep_fraction;

  initmultiseq(multiseq);
  multiseq->originalsequence = NULL;
  multiseq->alph = alph;	// MEME-style alphabet
  BOOL case_insensitive = alph_is_case_insensitive(alph);

  BOOL keep_seq = False;
  int num_sequences_read = 0;
  newptr = multiseq->sequence = input;
  for (inputptr = input; inputptr<input+inputlen; inputptr++) {
    // See if we've reached the start of a sequence.
    if (! indesc && *inputptr == FASTASEPARATOR) {
      keep_seq = KEEPSEQUENCE(num_sequences_read++, keep_fraction, keep_most, keep_mod);
      if (max_keep != 0 && multiseq->numofsequences >= max_keep) keep_seq = False;
    }
    // skip this sequence?
    if (! keep_seq) {
      continue;	
    }
    if (indesc) {
      if(copydescription) {
        if(isspace((Ctypeargumenttype) *inputptr)) {
          copydescription = False;
          STOREINARRAY (&multiseq->descspace, 
                        Uchar,
                        4096,
                        (Uchar) '\n');
        } else {
          STOREINARRAY (&multiseq->descspace, 
                        Uchar,
                        4096,
                        *inputptr);
        }
      }
      if (*inputptr == '\n') {
        indesc = False;
      }
    } else {
      if (*inputptr == FASTASEPARATOR) {
        STORESTARTDESC;
        if (multiseq->numofsequences > 0) {
          STOREINARRAY (&multiseq->markpos, 
                        Uint,
                        128,
                        (Uint) (newptr - multiseq->sequence));

          *newptr++ = SEPARATOR;
        }
        multiseq->numofsequences++;
        indesc = True;
        copydescription = True;
      } else {
        tmpchar = *inputptr;
        if (!isspace ((Ctypeargumenttype) tmpchar)) {
          // Check that letter is in the alphabet.
	  if (!alph_is_known(alph, tmpchar)) {
	    fprintf(stderr, "Error: unknown letter '%c' in sequence %d of FASTA file.\n",
              tmpchar, num_sequences_read);
	    return -2;
          }
          // Convert to uppercase if the alphabet is not case-sensitive.
          if (case_insensitive) tmpchar = (Uchar) toupper((Ctypeargumenttype) tmpchar);
          // Convert non-core letters to the SEPARATOR.
          if (! alph_is_core(alph, (Ctypeargumenttype) tmpchar)) tmpchar = SEPARATOR;
          *newptr++ = tmpchar;
        } // ! isspace
      } // ! FASTASEPARATOR
    } // ! indesc
  } // inptr
  STORESTARTDESC;
  if (multiseq->numofsequences == 0) {
    fprintf(stderr, "Error: no sequences in multiple FASTA file");
    return -2;
  }
  multiseq->totallength = (Uint) (newptr - multiseq->sequence);
  if (multiseq->totallength == 0) {
    fprintf(stderr, "Error: empty sequence in multiple FASTA file");
    return -3;
  }
  return 0;
} // scanmultiplefastafile

Sint read_fasta_to_multiseq(
  Multiseq *subjectmultiseq,
  double keep_fraction,			// fraction of seqs to keep
					// calling with keep_fraction, then with
					// 1-keep_fraction returns DISTINCT sets
  int max_keep,				// maximum number of seqs to keep; 0=all
  char *subjectfile,			// input file
  ALPH_T *alph				// MEME-style alphabet
) {
  Uint filelen;
  Uchar *filecontent;

  filecontent = CREATEMEMORYMAP (subjectfile, True, &filelen);
  if (filecontent == NULL || filelen == 0) {
    fprintf(stderr, "Error: cannot open file \"%s\" or file \"%s\" is empty\n",subjectfile, subjectfile);
    return -1;
  }
  if (scanmultiplefastafile(subjectmultiseq, subjectfile, keep_fraction, max_keep, filecontent, filelen, alph) != 0) {
    return -2;
  }
  return 0;
} // read_fasta_to_multiseq
