#ifndef INPUTMULTISEQ_H
#define INPUTMULTISEQ_H
#include "st_multidef.h"

//
//  Read a FASTA file into one or two multiseq objects
//
Sint read_fasta_to_multiseqs(
  Multiseq **train_multiseq_ptr,// the training sequences       // OUT
  Multiseq **test_multiseq_ptr, // the test sequences           // OUT
  double hofract,               // put this fraction of sequences in test_multiseq
  int min_ho_size,              // minimum allowed number of test sequences
  char *filename,               // the FASTA file name to read from
  ALPH_T *alph                  // MEME-style alphabet
);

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
