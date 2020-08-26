#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <limits.h>
#include "st_multidef.h"

#define STORESTARTDESC(multiseq)\
  if ((multiseq)->numofsequences >= allocatedstartdesc) {\
    allocatedstartdesc += 128;\
    (multiseq)->startdesc = ALLOCSPACE((multiseq)->startdesc,Uint,allocatedstartdesc);\
  }\
  (multiseq)->startdesc[(multiseq)->numofsequences] = (multiseq)->descspace.nextfreeUchar

#define KEEPSEQUENCE(seqno, keep_fraction, keep_most, keep_mod) \
  (((keep_fraction)==1) ? 1 : ((keep_most) ? ((seqno) % (keep_mod) != 0) : ((seqno) % (keep_mod) == 0)))

// Record for use in sorting sequences in alphabetical order.
typedef struct {
  Uchar *id;		// pointer to sequence ID
  Uint idlen; 		// length of sequence ID
  Uchar *seq;		// pointer to sequence data
  Uint seqlen;		// length of sequence data
} Seqptr;
DECLAREARRAYSTRUCT(Seqptr);

//
// Compare two Seqptr objects in increasing alphabetical order.
// Returns:
//   +1 if s1->seq > s2->seq 
//   -1 if s1->seq < s2->seq 
// Breaks ties by address.
//
int compare_seqptrs(
  void *v1,
  void *v2
) {
  const Seqptr *s1 = (const Seqptr *) v1;
  const Seqptr *s2 = (const Seqptr *) v2;
  int len = MIN(s1->seqlen, s2->seqlen);
  int cmp = strncmp((char *) s1->seq, (char *) s2->seq, len);
  if (cmp > 0) {
    return(+1);
  } else if (cmp < 0) {
    return(-1);
  } else if (s1->seqlen > s2->seqlen) {
    return(+1);
  } else if (s1->seqlen < s2->seqlen) {
    return(-1);
  } else {
    return(s1-s2);
  }
} // compare_seqptrs


void initmultiseq(
  Multiseq *multiseq
) {
  multiseq->startdesc = NULL;
  INITARRAY(&multiseq->markpos, Uint);
  INITARRAY(&multiseq->descspace, Uchar);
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
  //if (DELETEMEMORYMAP(multiseq->sequence) != 0) FREESPACE(multiseq->sequence);
  free(multiseq->sequence);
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

//
//  Read a FASTA file into one or two multiseq objects
//
Sint read_fasta_to_multiseqs(
  Multiseq **train_multiseq_ptr,// the training sequences	// OUT
  Multiseq **test_multiseq_ptr,	// the test sequences		// OUT
  double hofract,		// put this fraction of sequences in test_multiseq
  int min_ho_size,		// minimum allowed number of test sequences
  char *filename,		// the FASTA file name to read from
  ALPH_T *alph			// MEME-style alphabet
) {
  Uchar *input;			// ptr to memory mapped file
  Uint inputlen;		// size of memory mapped file
  Uchar *inputptr,		// points to a suffix of the input
        *newptr,		// points to the transformed
        tmpchar;		// temporary character
  Uint allocatedstartdesc;      // num of characters allocated for startdesc
  BOOL indesc = False,          // inside description part of sequence
       inid = False; 		// currently in the ID
  BOOL case_insensitive = alph_is_case_insensitive(alph);
  ArraySeqptr seqptrs;		// stack of pointers to sequences in the FASTA file
  INITARRAY(&seqptrs, Seqptr);	// initialize the sequence stack
  Seqptr sptr;			// current sequence pointer record
  Multiseq *train_multiseq=NULL, *test_multiseq=NULL;

  // Memory map the FASTA file.
  input = CREATEMEMORYMAP (filename, True, &inputlen);
  if (input == NULL || inputlen == 0) {
    fprintf(stderr, "Error: cannot open file \"%s\" or file \"%s\" is empty\n", filename, filename);
    return -1;
  }

  //
  // Create an index of the sequences.
  //
  int num_sequences_read = 0;
  for (inputptr = input; inputptr<input+inputlen; inputptr++) {
    if (indesc) {
      if (inid) {
        if (isspace((Ctypeargumenttype) *inputptr)) {
          inid = False;		// Done with the ID really
        } else {
          sptr.idlen++;		// Still reading the ID
        }
      }
      if (*inputptr == '\n') indesc = False;	// Done with description completely.
    } else {
      if (*inputptr == FASTASEPARATOR) {
	// Save the previous sequence record on the stack and start the new one.
	if (num_sequences_read > 0) {
          PUSHARRAY(&seqptrs, Seqptr, 4096, sptr); 
        }
        num_sequences_read++;
	sptr.id = inputptr+1;		// Don't include the ">" in the ID.
	sptr.idlen = 0;
	sptr.seq = NULL;
	sptr.seqlen = 0;
        indesc = True;
        inid = True;
      } else {
        tmpchar = *inputptr;
        if (!isspace ((Ctypeargumenttype) tmpchar)) {
          // Check that letter is in the alphabet.
	  if (!alph_is_known(alph, tmpchar)) {
	    fprintf(stderr, "Error: unknown letter '%c' in sequence %d of FASTA file.\n",
              tmpchar, num_sequences_read);
	    return -2;
          }
          if (sptr.seqlen == 0) sptr.seq = inputptr;
          sptr.seqlen++;
        } // ! isspace
      } // ! FASTASEPARATOR
    } // ! indesc
  } // inputptr

  // Check that there were sequences read.
  if (num_sequences_read == 0) {
    fprintf(stderr, "Error: no sequences in multiple FASTA file");
    return -2;
  }

  // Push the last sequence onto the sequence pointer array.
  PUSHARRAY(&seqptrs, Seqptr, 4096, sptr); 
  Uint nseqs = TOPINDEXARRAY(&seqptrs, Seqptr) + 1;

  // Sort the index alphabetically by content.
  SORTARRAY(&seqptrs, Seqptr, compare_seqptrs);

  // Create a permuted list of integers from 0 to nseqs-1.
  int *permuted_indices = (int *) malloc(nseqs * sizeof(int));
  int i, j;
  for (i=0; i<nseqs; i++) permuted_indices[i] = i;
  for (i=nseqs-1; i>0; i--) {
    j = drand_mt() * (i + 1);
    int tmp = permuted_indices[i]; permuted_indices[i] = permuted_indices[j]; permuted_indices[j] = tmp; // swap
  }

  // Determine the length of the training and test multiseq arrays.
  Uint train_len = 0;	// total length of training sequences
  Uint test_len = 0;	// total length of length sequences
  int ntest = (hofract * nseqs) + 0.5;
  if (hofract > 0 && ntest < min_ho_size) ntest = 0;	// prevent too small test set
  int ntrain = nseqs - ntest;

  // Get the total amount of storage required for the sequences in the multiseq object(s).
  for (i=0; i<nseqs; i++) {
    j = permuted_indices[i];
    sptr = *(PEEKARRAY(&seqptrs, j, Seqptr));
    if (i < ntrain) {
      train_len += sptr.seqlen;
    } else {
      test_len += sptr.seqlen;
    }
  }
  if (train_len == 0) {
    fprintf(stderr, "Error: all sequences in the test set are empty.");
    return -3;
  }
  if (ntest > 0 && test_len == 0) {
    fprintf(stderr, "Error: all sequences in the test set are empty.");
    return -3;
  }
  train_len += ntrain - 1;
  test_len += ntest ? ntest - 1 : 0;
//FIXME
fprintf(stderr, "ntrain = %d ntest = %d train_len %d test_len %d\n", ntrain, ntest, train_len, test_len);

  // Create and initialize the multiseq object(s).
  train_multiseq = (Multiseq *) calloc(1, sizeof(Multiseq));
  initmultiseq(train_multiseq);
  train_multiseq->originalsequence = NULL;
  train_multiseq->alph = alph;	// MEME-style alphabet
  train_multiseq->sequence = (Uchar *) malloc(train_len * sizeof(Uchar));
  train_multiseq->numofsequences = ntrain;
  if (ntest > 0) {
    test_multiseq = (Multiseq *) calloc(1, sizeof(Multiseq));
    initmultiseq(test_multiseq);
    test_multiseq->originalsequence = NULL;
    test_multiseq->alph = alph;	// MEME-style alphabet
    test_multiseq->sequence = (Uchar *) malloc(test_len * sizeof(Uchar));
    test_multiseq->numofsequences = ntest;
  } else {
    test_multiseq = NULL;
  }
  *train_multiseq_ptr = train_multiseq;
  *test_multiseq_ptr = test_multiseq;

  //
  // Concatenate the sequences into the multiseq object(s) in shuffled order,
  // putting the first ntrain into the training set..
  //
  for (i=0; i<nseqs; i++) {
    // The first ntrain (shuffled order) sequences are training; rest are test.
    Multiseq *multiseq = (i < ntrain) ? train_multiseq : test_multiseq;
    if (i==0 || i==ntrain) { 	// start train or test sequences?
      newptr = multiseq->sequence;
      allocatedstartdesc = 0;
    }
    j = permuted_indices[i];
    sptr = *(PEEKARRAY(&seqptrs, j, Seqptr));
    // Store the sequence ID.
    for (j=0; j<sptr.idlen; j++) {
      STOREINARRAY(&multiseq->descspace, Uchar, 4096, sptr.id[j]);
    }
    STOREINARRAY(&multiseq->descspace, Uchar, 4096, (Uchar) '\n');
    STORESTARTDESC(multiseq);
    // Place the separator and store the markpos (except for first sequence).
    if (i != 0 && i != ntrain) {
      STOREINARRAY(&multiseq->markpos, Uint, 128, (Uint) (newptr - multiseq->sequence));
      *newptr++ = SEPARATOR;
    }
    // Store the sequence, removing spaces, converting to uppercase if needed,
    // and converting non-core letters to the SEPARATOR.
    for (j=0; j<sptr.seqlen; j++) {
      tmpchar = sptr.seq[j];
      if (!isspace ((Ctypeargumenttype) tmpchar)) {
	// Convert to uppercase if the alphabet is not case-sensitive.
	if (case_insensitive) tmpchar = (Uchar) toupper((Ctypeargumenttype) tmpchar);
	// Convert non-core letters to the SEPARATOR.
	if (! alph_is_core(alph, (Ctypeargumenttype) tmpchar)) tmpchar = SEPARATOR;
	*newptr++ = tmpchar;
      } // ! isspace
    } // seqlen
    // Record the total length of the multiseq object.
    multiseq->totallength = (Uint) (newptr - multiseq->sequence);
  } // nseqs
//FIXME
fprintf(stderr, "train_len %d test_len %d\n", train_multiseq->totallength, test_multiseq ? test_multiseq->totallength : 0);

  // Free space.
  free(permuted_indices);
  FREEARRAY(&seqptrs, Seqptr);
  DELETEMEMORYMAP(input);

  return 0;
} // read_fasta_to_multiseqs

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
  Uchar *inputptr,		// points to a suffix of the input
        *newptr,		// points to the transformed
        tmpchar;		// temporary character
  Uint allocatedstartdesc = 0;  // num of characters allocated for startdesc
  BOOL indesc = False,          // inside description part of sequence
       inid = False; 		// currently in the sequence id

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
      if(inid) {
        if(isspace((Ctypeargumenttype) *inputptr)) {
          inid = False;
          STOREINARRAY(&multiseq->descspace, 
                        Uchar,
                        4096,
                        (Uchar) '\n');
        } else {
          STOREINARRAY(&multiseq->descspace, 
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
        STORESTARTDESC(multiseq);
        if (multiseq->numofsequences > 0) {
          STOREINARRAY (&multiseq->markpos, 
                        Uint,
                        128,
                        (Uint) (newptr - multiseq->sequence));

          *newptr++ = SEPARATOR;
        }
        multiseq->numofsequences++;
        indesc = True;
        inid = True;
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
  STORESTARTDESC(multiseq);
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
