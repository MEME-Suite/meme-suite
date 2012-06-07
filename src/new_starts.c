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
  int neg_count;		// number of negative sequences with word
  int last;			// index of last sequence with word
  double log_pvalue;		// p-value of word
} ENRICHMENT_STATS;

/*
  subroutines
*/

/**********************************************************************/
/*
	count_sequences_with_words_strand

	Counts all masked words appearing in the given sequences
	(or on the reverse complement DNA strands if requested).

	Updates a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the counts of the
	masked words.
*/
/**********************************************************************/
static void count_sequences_with_words_strand (
  DATASET *dataset,		// the sequences
  BOOLEAN revcomp,		// count on reverse complement DNA strand if TRUE
  int w,			// width of word
  int w_key,			// width of masked word (# "care" positions in mask)
  int *key_indices, 		// list of "care" positions in mask
  HASH_TABLE ht			// hash table to update
) {
  int i, ii;

  // create space for a masked word key
  char *key = NULL;		// (masked) word
  if (w_key < w) Resize(key, w_key+1, char);

  //
  // count number of sequences containing each word
  //
  int n = dataset->n_samples;
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int seq_no;
  // loop over sequences
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int m = s->length - w + 1;	// # positions for word
    char *r;			// pointer to current word for speed
    char *end = NULL;		// pointer to character past end of word
    char save = '\0';		// character past end of word

    // convert in place to reverse complement strand if requested
    if (revcomp) invcomp_dna(seq, s->length);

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

    // convert in place back to original sequence if necessary
    if (revcomp) invcomp_dna(seq, s->length);
  } // loop over sequences

  // free
  if (w_key < w) free(key);

} // count_sequences_with_words_strand


/**********************************************************************/
/*
	combine_sequence_counts_from_strands
*/
/**********************************************************************/
static void combine_sequence_counts_from_strands (
  HASH_TABLE ht, 				// hash table to update
  int w_key					// width of keys
) {

  // Get keys from hash table
  char *rc_key = NULL;
  Resize(rc_key, w_key, char);
  STRING_LIST_T *keys = hash_get_keys(ht);
  int n_keys = get_num_strings(keys);

  // combine counts for each entry in hash table
  int i;
  for (i=0; i<n_keys; i++) {
    char *key = get_nth_string(i, keys);

    // get entry for key
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);

    // check in case entry for this key already got removed earlier in the loop
    if (!hte) continue;

    // get reverse complement of key
    strcpy(rc_key, key);
    invcomp_dna(rc_key, w_key);

    // get entry for reverse complement key
    HASH_TABLE_ENTRY *rc_hte = hash_lookup_str(rc_key, ht);

    // combine the counts if the reverse complement entry exists
    if (rc_hte) {
      ENRICHMENT_STATS *value = hash_get_entry_value(hte);
      ENRICHMENT_STATS *rc_value = hash_get_entry_value(rc_hte);
      value->count += rc_value->count;
    }

    // change the key of the entry if the reverse complement key is "smaller"
    if (strcmp(rc_key, key) < 0) {  
      ENRICHMENT_STATS *value = hash_get_entry_value(hte);
      if (rc_hte) {
	// update value of existing rc_hte
	ENRICHMENT_STATS *rc_value = hash_get_entry_value(rc_hte);
	memcpy(rc_value, value, sizeof(value));
      } else {
	// create new rc_hte with the value of the hte
	ENRICHMENT_STATS *rc_value = NULL;
	Resize(rc_value, 1, ENRICHMENT_STATS);
	memcpy(rc_value, value, sizeof(value));
	hash_insert_str_value(rc_key, value, ht);
      }
      // Remove the existing hte with the larger key
      // FIXME: need to free value
      hash_remove_str(key, ht);
    }

  } // loop over entries in hash table

  // free
  myfree(rc_key); 
  free_string_list(keys);

} // combine_sequence_counts_from_strands


/**********************************************************************/
/*
	count_sequences_with_words

	Counts all masked words appearing in the given sequences
	(and in the reverse complement DNA strands if requested
	in dataset object).

	Returns a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the counts of the
	masked words.
*/
/**********************************************************************/
static HASH_TABLE count_sequences_with_words (
  DATASET *dataset,		// the sequences
  char *mask 			// mask specifying key positions in words: 
				// 'X' - key position
				// '.' - don't care position
) {

  // create a hash table to contain the (word, value) entries
  // FIXME: need to add parameter for "destroy_entry" function.
  HASH_TABLE ht = hash_create(HT_SIZE1);

  // convert the mask into a list of key position indices
  int i;
  int w = strlen(mask);		// length of word
  int *key_indices = NULL;	// list of indices
  Resize(key_indices, w, int); 
  int w_key;			// number of "care" positions in mask
  for (i=w_key=0; i<w; i++) if (mask[i] == 'X') key_indices[w_key++] = i;

  // Determine if mask is symmetrical.
  BOOLEAN sym_mask = TRUE;
  for (i=0; sym_mask && i<w/2; i++) {
    if (mask[i] != mask[w-i-1]) sym_mask = FALSE;
  }

  // Count all the number of sequences containing each (masked) word in.
  // the given sequences
  count_sequences_with_words_strand(dataset, FALSE, w, w_key, key_indices, ht);

  // Include matches on opposite strand if requested and mask is not symmetrical.
  if (dataset->invcomp && !sym_mask) {
    count_sequences_with_words_strand(dataset, TRUE, w, w_key, key_indices, ht);
  }

  // Combine counts for reverse complements if requested and the mask is symmetrical.  
  // Store entry only for the alphabetically smaller word.
  if (dataset->invcomp && sym_mask) {
    combine_sequence_counts_from_strands(ht, w_key);
  }

  // free
  myfree(key_indices);	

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

	Returns hash table containin p-values of all positive words.
	FIXME: Updates PSP in positive dataset.
*/
/**********************************************************************/
static HASH_TABLE sequence_enrichment (
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word specifying width and position
				// of don't cares
) {
  assert(pos_dataset != NULL);
  assert(neg_dataset != NULL);

  // Count the number of times each word occurs in the positive and
  // negative sequences.
  HASH_TABLE pos_counts = count_sequences_with_words(pos_dataset, mask);
  HASH_TABLE neg_counts = count_sequences_with_words(neg_dataset, mask);

  // Compute the Fisher p-value of each positive word and store
  // the log(p-value) in the hash table entry for the word.
  // Save the best entry and its log(p-value).
  HASH_TABLE_ENTRY *best_entry = NULL;
  double best_log_pvalue = 0;
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
  int i;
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
    // save negative count in positive hash table entry for debug
    pos_value->neg_count = neg_count;
    // compute p-value using Fisher Exact Test
    double log_p = getLogFETPvalue(pos_count, pos_dataset->n_samples,
      neg_count, neg_dataset->n_samples, 0.5);
    pos_value->log_pvalue = log_p;		// save result in positive hash table entry
    // record the best entry and its log(p-value)
    if (log_p < best_log_pvalue) {
      best_entry = hte1;
      best_log_pvalue = log_p;
    }
  }
  char *best_key = hash_get_entry_key(best_entry);
  ENRICHMENT_STATS *best_value = hash_get_entry_value(best_entry);
  fprintf(stderr, "best word %s pvalue %.2e (log %.2f) pos %d neg %d\n", best_key, exp(best_log_pvalue), 
    best_log_pvalue, best_value->count,      best_value->neg_count);

  // free space
  free_string_list(keys);
  //FIXME free neg_counts

  return(pos_counts);
} // sequence_enrichment


/**********************************************************************/
/*
        new_starts

        Linear-time algorithm for chosing starting points for EM.
*/
/**********************************************************************/
void new_starts(
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask,			// word mask
  EN_OBJ_FN obj_fun		// objective function
)
{
  char *alphabet;		// alphabet for sequences
  int alength;			// length of alphabet
  HASH_TABLE pos_words;		// hash table with p-values of all positive words

  //
  // create mask specifying width of words to search for and don't care positions
  //
  //int w = params->minw;
  //char *mask = NULL;
  //Resize(mask, w+1, char);
  //int i;
  //for (i=0; i<w; i++) mask[i]='X';
  //mask[i] = '\0';

  //
  // get enrichment p-values of all words in the positive sequences 
  //
  if (obj_fun == DE) {		// discriminative enrichment
    pos_words = sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      neg_dataset,  		// the negative sequences
      mask			// width and position of don't cares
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

/* User input parameters */
  char *posfile = NULL;	/* positive examples */
  char *negfile = NULL;	/* negative examples */
  char *alph = "DNA";	/* default alphabet IUPAC protein 1-letter */
  int w = 0;		/* width of motifs */
  int min_w = MIN_W;	/* minimum W0 to try */
  int max_w = MAX_W;	/* maximum W0 to try */
  int seed = 0;		/* random number seed */
  BOOLEAN revcomp = TRUE;	/* use reverse complement strand of DNA */
  char *mask = "XXXXXX";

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
     FLAG_OPTN(1, norc, \t\t\tonly allow sites given DNA strand,
       revcomp = FALSE);
     DATA_OPTN(1, mask, <mask>, \t\tword mask, mask = _OPTION_);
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

  params.obj_fun = 1;
  params.minw = w ? w : min_w;
  params.maxw = w ? w : max_w;
  params.rc = revcomp;
  params.outfile = outfile;


  // Search for most "enriched" starting points.
  new_starts(pos_dataset, neg_dataset, mask, DE);
  //myfree(mask);

  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  return(0);
} // main
