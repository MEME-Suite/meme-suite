/***********************************************************************
* FILE: new_starts.c 
* AUTHOR: Timothy L. Bailey
* CREATE DATE: 04-June-2012
* PROJECT: MEME suite
* COPYRIGHT: 2012, UQ
*                                                                      *
***********************************************************************/

#define DEFINE_GLOBALS
#include "meme.h"
#include "general.h"
#include "dir.h"
#include <sys/types.h>
#include <unistd.h>
#include "io.h"
#include "assert.h"

typedef struct params {
  int obj_fun;			// type of enrichment function
  int minw;			// minimum motif width
  int maxw;			// maximum motif width
  BOOLEAN rc;			// allow matches on either strand of DNA
  FILE *outfile;		// where to write results
} PARAMS;

/* User input parameters */
static char *posfile = NULL; /* positive examples */
static char *negfile = NULL;  /* negative examples */
static char *alph = "DNA";  /* default alphabet IUPAC protein 1-letter */
static BOOLEAN revcomp = TRUE; /* use reverse complement strand of DNA */
static int w = 0;   /* width of motifs */
static int min_w = MIN_W; /* minimum W0 to try */
static BOOLEAN min_w_set; /* if set on command line don't override */
static int max_w = MAX_W; /* maximum W0 to try */
static int seed = 0;    /* random number seed */

/*
  subroutines
*/

/**********************************************************************/
/*
	count_sequences_with_words

	Return a hash table (word, count), where count is the
	number of sequences containing word for each word in the
	sequences.
*/
/**********************************************************************/
HASH_TABLE *count_sequences_with_words (
  DATASET *dataset,		// the sequences
  int minw,
  int maxw
) {
  //FIXME: remove 
  fprintf(stderr, "howdy from count_sequences_with_words %d %d\n", minw, maxw);


  return(NULL);
} // count_sequences_with_words


/**********************************************************************/
/*
	sequence_enrichment

	Measure the degree that the positive sequences are enriched
	in each possible word relative to the negative sequences.
*/
/**********************************************************************/
void sequence_enrichment (
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  PARAMS *params		// model parameters
) {
  assert(pos_dataset != NULL);
  assert(neg_dataset != NULL);

  int minw = params->minw;
  int maxw = params->maxw;

  HASH_TABLE *pos_counts = count_sequences_with_words(pos_dataset, minw, maxw);
  HASH_TABLE *neg_counts = count_sequences_with_words(neg_dataset, minw, maxw);
} // sequence enrichment

/**********************************************************************/
/*
        new_starts

        Linear-time algorithm for chosing starting points for EM.
*/
/**********************************************************************/
void new_starts(
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  PARAMS *params		// model parameters
)
{
  char *alphabet;		// alphabet for sequences
  int alength;			// length of alphabet

  fprintf(params->outfile, "howdy from new_starts\n");

  if (params->obj_fun == 1) {
    sequence_enrichment(pos_dataset,	// the (positive) sequences
      neg_dataset,  			// the negative sequences
      params				// model parameters
    );
  }
  
} // new_starts


/**********************************************************************/
/*
	Test program for linear-time algorithms for chosing starting 
	points for EM.
*/
/**********************************************************************/
int main(
  int argc,
  char *argv[]
)
{
  int i, imotif;
  DATASET *pos_dataset;		// the (positive) sequences
  DATASET *neg_dataset = NULL;	// the negative sequences
  char *bfile;			// name of backround model file
  char *alphabet;		// sequence alphabet
  int alength;			// length of alphabet
  PARAMS params;		// model parameters
  FILE *outfile = stdout;

  (void) myclock();             // record CPU time

  //get the command line arguments
  i = 1;
#ifndef lint
  /* print the command line */
  argv[0] = "";
  DO_STANDARD_COMMAND_LINE(1,
    USAGE(USAGE:\n\tnew_starts\t<dataset> [optional arguments]\n);
    NON_SWITCH(1, <dataset> \t\tfile containing sequences in FASTA format\n,
      switch (i++) {
        case 1: posfile = _OPTION_; break;
        default: COMMAND_LINE_ERROR;
      });
     FLAG_OPTN(1, h, \t\t\tprint this message, USAGE_MESSAGE);
     DATA_OPTN(1, neg, <negdataset>,
       \tfile containing negative example sequences, negfile = _OPTION_);
     FLAG_OPTN(1, dna, \t\t\tsequences use DNA alphabet, alph = "DNA");
     FLAG_OPTN(1, protein, \t\tsequences use protein alphabet,
       alph = "PROTEIN");
     FLAG_OPTN(1, norc, \t\tonly allow sites given DNA strand,
       revcomp = FALSE);
     DATA_OPTN(1, w, <w>, \t\tmotif width, w = atoi(_OPTION_));
     DATA_OPTN(1, minw, <minw>, \t\tminimum motif width,
	       min_w = atoi(_OPTION_); min_w_set=TRUE);
     DATA_OPTN(1, maxw, <maxw>, \t\tmaximum motif width,
       max_w = atoi(_OPTION_));
     DATA_OPTN(1, bfile, <bfile>, \tname of background Markov model file,
       bfile = _OPTION_);
     DATA_OPTN(1, seed, <seed>, \t\tseed for random numbers in sampling,
       seed = atoi(_OPTION_));
     FLAG_OPTN(1, V, \t\t\tverbose mode, VERBOSE = TRUE);
  )
#endif

  /* set random number generator */
  srand48(seed);

  /* check the alphabet and set up default mappings and priors */
  if (!strcmp(alph, "DNA")) {	/* DNA */
    alphabet = DNA0;
  } else {			/* PROTEIN */
    alphabet = PROTEIN0;
  }

  /* setup hashing function for encoding strings as integers */
  alength = setup_hash_alph(alphabet);

  /* read the samples and set up globals */
  pos_dataset = read_seq_file(posfile, alphabet, revcomp, 1);
  if (!pos_dataset) exit(1);

  /* set dataset alphabet flag */
  pos_dataset->dna = !strcmp(alph, "DNA");

  /* create the negative dataset if negative file given */
  if (negfile) {
    neg_dataset = read_seq_file(negfile, alphabet, revcomp, 1);
    neg_dataset->dna = !strcmp(alph, "DNA");
  }

  // Search for most "enriched" starting points.
  params.obj_fun = 1;
  params.minw = min_w;
  params.maxw = max_w;
  params.rc = revcomp;
  params.outfile = outfile;
  new_starts(pos_dataset, neg_dataset, &params);

  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  return(0);
} // main
