#ifndef INPUTMULTISEQ_H
#define INPUTMULTISEQ_H
#include "st_multidef.h"

Sint read_fasta_to_multiseq(
  Multiseq *subjectmultiseq,
  double keep_fraction,			// fraction of seqs to keep
					// calling with keep_fraction, then with
					// 1-keep_fraction returns DISTINCT sets
  int max_keep,				// maximum number of seqs to keep; 0=all
  char *subjectfile,                    // input file
  ALPH_T *alph                          // MEME-style alphabet
);

Sint pos2pospair(
  Multiseq *multiseq,
  PairUint *pos,Uint position
);

void freemultiseq(
  Multiseq *multiseq
);

#endif
