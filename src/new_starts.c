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
#include "utils.h"
#include "fisher_exact.h"

#define HT_SIZE1 1000000

VERBOSE_T verbosity = NORMAL_VERBOSE;


typedef struct params {
  int obj_fun;			// type of enrichment function
  int minw;			// minimum motif width
  int maxw;			// maximum motif width
  BOOLEAN rc;			// allow matches on either strand of DNA
  FILE *outfile;		// where to write results
} PARAMS;

// struct for enrichment
typedef struct enrichment_stats {
  int count;			// number of sequences with word
  int last;			// index of last sequence with word
  double log_pvalue;		// p-value of word
} ENRICHMENT_STATS;

/* User input parameters */
static char *posfile = NULL; /* positive examples */
static char *negfile = NULL;  /* negative examples */
static char *alph = "DNA";  /* default alphabet IUPAC protein 1-letter */
static BOOLEAN revcomp = TRUE; /* use reverse complement strand of DNA */
static int w = 0;   /* width of motifs */
static int min_w = MIN_W; /* minimum W0 to try */
static int max_w = MAX_W; /* maximum W0 to try */
static int seed = 0;    /* random number seed */

/*
  subroutines
*/

/**********************************************************************/
/*
	count_sequences_with_words

	Return a hash table (key, (count, seq_no)), where count 
	is the number of sequences containing (masked) word (the key)
	for each (masked) word in the sequences, and seq_no is the 
	index of the last sequence with the masked_word.
*/
/**********************************************************************/
HASH_TABLE count_sequences_with_words (
  DATASET *dataset,		// the sequences
  char *mask 			// mask specifying key positions in words: 
				// 'X' - key position
				// '.' - don't care position
) {
  int i, ii;

  // create a hash table to contain the (word, (count, seq_no)) entries
  HASH_TABLE ht = hash_create(HT_SIZE1);

  // convert the mask into a list of key position indices
  int w = strlen(mask);		// length of word
  int *key_indices = NULL;	// list of indices
  Resize(key_indices, w, int); 
  for (i=ii=0; i<w; i++) if (mask[i] == 'X') key_indices[ii++] = i;

  // create space for a masked word key
  int w_key = ii;		// width of key (# key positions in mask)
  char *key = NULL;		// (masked) word
  if (w_key < w) Resize(key, w_key+1, char);

  //
  // count number of sequences containing each word
  //
  int n = dataset->n_samples;
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int seq_no;
  for (seq_no=0; seq_no<n; seq_no++) {	// loop over sequences
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int m = s->length - w + 1;	// # positions for word
    char *r;			// pointer to current word for speed
    char *end = NULL;		// pointer to character past end of word
    char save = '\0';		// character past end of word
    for (ii=0,r=seq; ii<m; ii++,r++) {	// loop over words in sequence
      if (w_key < w) {		// use masked word as key
        int j;
        for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
      } else {			// use whole word as key
        // For speed, don't copy word to key since using whole word as key
        end = r+w;		// pointer to character past end of word
        save = *end; 		// character past end of word
        *end = '\0';		// temporarily terminate string after word
        key = r;		// key is sequence position
      }

      //
      // update entry for word in hash table
      //
      HASH_TABLE_ENTRY *hte = hash_lookup_str(r, ht);
      if (! hte) {		// first time key seen;
				// create a new entry in hash table
	ENRICHMENT_STATS *value = NULL;
	Resize(value, 1, ENRICHMENT_STATS);
	value->count = 1;	// count of sequences with word
	value->last = seq_no;	// index of last sequence with word
	hash_insert_str_value(r, value, ht);
      } else {			// key seen before
	// increment count of sequences with match if we are seeing the
	// first match in this sequence
	ENRICHMENT_STATS *value = hash_get_entry_value(hte);
	if (value->last != seq_no) {	// first match in this sequence
	  value->count++;		// increment count of matching sequences
	  value->last = seq_no;		// set last sequence with match
	  hash_set_entry_value(value, hte);	// update entry in hash table
	}
      } // update entry for word in hash table
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

    } // loop over words in sequence

  } // loop over sequences


  // free
  myfree(key_indices);	
  if (w_key < w) free(key);

  return(ht);
} // count_sequences_with_words


/**********************************************************************/
/*
	sequence_enrichment

	Measure the degree that the positive sequences are enriched
	in each possible word relative to the negative sequences.
	Counts the number of positive and negative sequences that
	contain each word in the positive sequences.
	Computes the Fisher exact test for positive enrichment.
*/
/**********************************************************************/
void sequence_enrichment (
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  PARAMS *params		// model parameters
) {
  assert(pos_dataset != NULL);
  assert(neg_dataset != NULL);

    //int a = 17;
    //int b = 1;
    //int c = 18;
    //int d = 0;
    //double log_p = log_hypergeometric(a, b, c, d);
    // FIXME debug print
    //fprintf(params->outfile, "a %d b %d c %d d %d %g %.2e\n",  
//	a, b, c, d, log_p, exp(log_p));
 // return(NULL);
  

  int w = params->minw;
  char *mask = NULL;
  Resize(mask, w+1, char);
  int i;
  for (i=0; i<w; i++) mask[i]='X';
  mask[i] = '\0';

  // Count the number of times each word occurs in the positive and
  // negative sequences.
  HASH_TABLE pos_counts = count_sequences_with_words(pos_dataset, mask);
  HASH_TABLE neg_counts = count_sequences_with_words(neg_dataset, mask);

  // Compute the Fisher p-value of each positive word and store
  // the log(p-value) in the hash table entry for the word.
  // Save the best word and its log(p-value).
  char *best_word;
  double best_log_pvalue = 0;
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
  for (i=0; i<n_keys; i++) {
    char *key = get_nth_string(i, keys);
    HASH_TABLE_ENTRY *hte1 = hash_lookup_str(key, pos_counts);
    ENRICHMENT_STATS *pos_value = hash_get_entry_value(hte1);
    int pos_count = pos_value->count;
    HASH_TABLE_ENTRY *hte2 = hash_lookup_str(key, neg_counts);
    int neg_count = 0;
    if (hte2) {
      ENRICHMENT_STATS *neg_value = hash_get_entry_value(hte2);
      neg_count = neg_value->count;
    }
    double log_p = getLogFETPvalue(pos_count, pos_dataset->n_samples,
      neg_count, neg_dataset->n_samples, 0.5);
    // FIXME debug print
    fprintf(params->outfile, "%d key %s pos %d neg %d pv %g %.2e\n", i, key, 
      pos_count, neg_count, exp(log_p), log_p);
    pos_value->log_pvalue = log_p;
    // update the best word and its log(p-value)
    if (log_p < best_log_pvalue) {
      best_word = key;
      best_log_pvalue = log_p;
    }
  }
  fprintf(params->outfile, "best word %s pvalue %.2e \n", best_word, exp(best_log_pvalue));

  // free space
  myfree(mask);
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
    sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      neg_dataset,  		// the negative sequences
      params			// parameters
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
	       min_w = atoi(_OPTION_));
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

  /* read the sequences and set up globals */
  pos_dataset = read_seq_file(posfile, alphabet, revcomp, 1);
  if (!pos_dataset) exit(1);

  /* set dataset alphabet flag */
  pos_dataset->dna = !strcmp(alph, "DNA");

  /* get the negative sequences if file given */
  if (negfile) {
    neg_dataset = read_seq_file(negfile, alphabet, revcomp, 1);
    neg_dataset->dna = !strcmp(alph, "DNA");
  }

  // Search for most "enriched" starting points.
  params.obj_fun = 1;
  params.minw = w ? w : min_w;
  params.maxw = w ? w : max_w;
  params.rc = revcomp;
  params.outfile = outfile;
  new_starts(pos_dataset, neg_dataset, &params);

  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  return(0);
} // main
