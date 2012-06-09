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
#include "background.h"
#include "init_meme_background.h"

#define HT_SIZE1 1000000

//FIXME
static BOOLEAN new = FALSE;
static double fisher_max_p = 1;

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

// struct for sequence length histogram
typedef struct len_hist_itm {
  int len;			// length of sequence
  int count;			// number of sequences of this length
} LEN_HIST_ITM;
typedef struct len_hist {
  int n;			// number of items in histogram
  LEN_HIST_ITM *entries;	// entries in the histogram
} LEN_HIST;

/*
  subroutines
*/

/**********************************************************************/
/*
	print_enrichment_hte

	Print the word, counts and p-value associated with an
	enrichment hash table key.
*/
/**********************************************************************/
void print_enrichment_hte(
  FILE *outfile,			// stream
  HASH_TABLE ht,			// enrichment hash table
  char *key,				// key of entry to print
  char *mask, 				// mask for expanding key
  int npos,				// # of positive samples
  int nneg 				// # of negative samples
) {

  HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
  if (!hte) die("Cannot find hash table entry with key: %s\n", key);
  ENRICHMENT_STATS *value = hash_get_entry_value(hte);
  double log_pvalue = value->log_pvalue;
  int w = strlen(mask);

  // Expand key using mask.
  int i, ii;
  char *word = NULL;
  Resize(word, w+1, char);
  for (i=ii=0; i<=w; i++) word[i] = (mask[i] == 'X') ? key[ii++] : mask[i];

  int n_indep_tests = get_num_entries(ht);
  double log_n_indep_tests = log(n_indep_tests);
  double log_evalue = log_n_indep_tests + log_pvalue;
  double log_adj_pvalue = LOGEV(log_n_indep_tests, log_pvalue);

  double m1, e1;
  exp10_logx(log_adj_pvalue/log(10.0), m1, e1, 1);
  double m2, e2;
  exp10_logx(log_evalue/log(10.0), m2, e2, 1);
  fprintf(outfile, "word %s (%s) pvalue %.2e (log %.2f) pos %d neg %d pos_seq %d neg_seq %d words_tested %d E-value %6.3fe%+04.0f ADJ_PVALUE %6.3fe%+04.0f\n", 
    word, key, exp(log_pvalue), log_pvalue, value->count, value->neg_count,
    npos, nneg, n_indep_tests, m2, e2, m1, e1);

  // free
  myfree(word);
} // print_enrichment_hte


/**********************************************************************/
/*
	update_differential_enrichment_entry
*/
/**********************************************************************/
void update_differential_enrichment_entry (
  HASH_TABLE ht,			// hash table to update
  char *key, 				// key of entry to update
  int seq_no 				// index of current sequence
) {
  HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
  if (! hte) {				// first time key seen;
    // create a new entry in hash table
    ENRICHMENT_STATS *value = NULL;
    Resize(value, 1, ENRICHMENT_STATS);
    value->count = 1;			// count of sequences with word
    value->last = seq_no;		// index of last sequence with word
    hash_insert_str_value(key, value, ht);
  } else {				// key seen before
    // increment count of sequences with match if we are seeing the
    // first match in this sequence
    ENRICHMENT_STATS *value = hash_get_entry_value(hte);
    if (value->last != seq_no) {	// first match in this sequence
      value->count++;			// increment count of matching sequences
      value->last = seq_no;		// set last sequence with match
      hash_set_entry_value(value, hte);	// update entry in hash table
    }
  } 
} // update_differential_enrichment_entry


/**********************************************************************/
/*
  	create_seq_length_hist

	Create a histogram of sequence lengths.
*/
/**********************************************************************/

LEN_HIST *create_seq_length_hist (
  DATASET *dataset 			// sequence dataset
) {

  // create a sequence length histogram in a hash table
  HASH_TABLE seq_len_ht = hash_create(HT_SIZE1, free);
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int n = dataset->n_samples;
  int seq_no;
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];	// the sequence object
    int len = s->length;		// sequence length
    // convert integer to string
    char key[100];			// big enough for large ints
    sprintf(key, "%d", len);
    // update the count of sequences of this length in the hash table
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, seq_len_ht);
    if (hte) {				// length seen before
      LEN_HIST_ITM *value = hash_get_entry_value(hte);
      value->count++;			// increase count
      hash_set_entry_value(value, hte);	// update entry in hash table
    } else {				// new length
      LEN_HIST_ITM *value = NULL;
      Resize(value, 1, LEN_HIST_ITM);
      value->len = len;			// length of sequence
      value->count = 1;			// first of this length
      hash_insert_str_value(key, value, seq_len_ht);
    }
  } // loop over sequences

  // Copy histogram from hash table to an array
  STRING_LIST_T *hist_keys = hash_get_keys(seq_len_ht);
  int n_hist_keys = get_num_strings(hist_keys);
  LEN_HIST *seq_len_hist = NULL;
  Resize(seq_len_hist, 1, LEN_HIST);
  seq_len_hist->n = n_hist_keys;
  seq_len_hist->entries = NULL;
  Resize(seq_len_hist->entries, n_hist_keys, LEN_HIST_ITM);
  int i;
  for (i=0; i<n_hist_keys; i++) {
    char *hist_key = get_nth_string(i, hist_keys);
    HASH_TABLE_ENTRY *histogram_hte = hash_lookup_str(hist_key, seq_len_ht);
    LEN_HIST_ITM *hist_value = hash_get_entry_value(histogram_hte);
    seq_len_hist->entries[i].len = hist_value->len;
    seq_len_hist->entries[i].count = hist_value->count;
  }

  // free space
  hash_destroy(seq_len_ht);

  return(seq_len_hist);

} // create_seq_length_hist


/**********************************************************************/
/*
	count_sequences_with_words_both_strands

	Counts all masked words appearing in the given sequences
	(or both DNA strands if requested).

	Updates a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the counts of the
	masked words.
*/
/**********************************************************************/
static void count_sequences_with_words_both_strands (
  DATASET *dataset,		// the sequences
  int w,			// width of word
  int w_key,			// width of masked word (# "care" positions in mask)
  int *key_indices, 		// list of "care" positions in mask
  BOOLEAN sym_mask,		// TRUE if mask symmetrical
  HASH_TABLE ht			// hash table to update
) {
  int i, ii, j, k;
  BOOLEAN revcomp = (dataset->dna && dataset->invcomp);		// use both DNA strands

  // create space for a masked word key
  char *key = NULL;		// (masked) word
  if (w_key < w) Resize(key, w_key+1, char);
  char *save_key = key;

  // create space for reverse complement of key
  char *rc_key = NULL;
  if (revcomp) {
    Resize(rc_key, w_key, char);
    rc_key[w_key-1] = '\0';
  }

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

    // loop over words in sequence
    for (ii=0,r=seq; ii<m; ii++,r++) {		// position in sequence
      if (w_key < w) {				// use masked word as key
        if (revcomp && !sym_mask) {		// special treatment of both strands with unsymmetrical mask
          char *rc = r+w-1;			// pointer to first character in rc sequence
          for (j=0; j<w_key; j++) {
            key[j] = *(r+key_indices[j]);
            if (new) rc_key[j] = comp_dna(*(rc-key_indices[j]));
          }
	  key[j] = rc_key[j] = '\0';
        } else {				// symmetrical mask or one strand only
	  for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
	  key[j] = '\0';
        }
      } else {			// use whole word as key
        // For speed, don't copy word to key since using whole word as key
        end = r+w;		// pointer to character past end of word
        save = *end; 		// character past end of word
        *end = '\0';		// temporarily terminate string after word
        key = r;		// key is sequence position
      }

      // If scanning both DNA strands with symmetrical mask, use alphabetically smaller
      // of key and its reverse complement.
      if (revcomp && sym_mask) {
	// get reverse complement of key
	strcpy(rc_key, key);
	invcomp_dna(rc_key, w_key);
        if (strcmp(rc_key, key) < 0) key = rc_key;
      }

      //
      // update entry for key in hash table
      //
      update_differential_enrichment_entry(ht, key, seq_no);

      // both strands with unsymmetrical mask
      if (new && revcomp && !sym_mask) {
        update_differential_enrichment_entry(ht, rc_key, seq_no);
      }
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

      // restore the key
      key = save_key;

    } // loop over words in sequence

    //
    // Special code for handling unsymmetrical mask when scanning both
    // DNA strands.
    //
    if (!new && revcomp && !sym_mask) {
      // convert sequence in place to reverse complement
      invcomp_dna(seq, s->length);
      // loop over words in sequence
      for (ii=0,r=seq; ii<m; ii++,r++) {		// position in rc sequence
	for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
	key[j] = '\0';
	// update entry for key in hash table
	update_differential_enrichment_entry(ht, key, seq_no);
      } // loop over words in sequence
      // convert sequence in place to original strand
      invcomp_dna(seq, s->length);
    } // special code for unsymmetrical mask on both strands

  } // loop over sequences

  // free
  if (w_key < w) myfree(save_key);
  if (revcomp) myfree(rc_key);

} // count_sequences_with_words_both_strands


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

	Counts the number of sequences containing each masked word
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
				// 'X' : key position
				// any other character : don't care position
) {

  // create a hash table to contain the (word, value) entries
  HASH_TABLE ht = hash_create(HT_SIZE1, free);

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

  // Count the number of sequences containing each (masked) word in the given sequences
  count_sequences_with_words_both_strands(dataset, w, w_key, key_indices, sym_mask, ht);

  // free
  myfree(key_indices);	

  return(ht);
} // count_sequences_with_words


/**********************************************************************/
/*
	estimate_sequences_with_given_word

	Estimate the number of sequences that would contain the
	given masked word, given the lengths of the sequences 
	and a background model.

	Updates the hash table containing the estimated counts.
*/
/**********************************************************************/
void estimate_sequences_with_given_word(
  LEN_HIST *seq_len_histogram,	// histogram of sequence lengths
  DATASET *dataset,		// sequence dataset
  char *key,			// masked word 
  char *mask,			// word mask
  HASH_TABLE ht			// hash table to insert new entry into
) {
  int i, ii;
  int w = strlen(mask);		// width of word

  // expand key using mask
  char *word = NULL;
  Resize(word, w+1, char);
  for (i=ii=0; i<w; i++) word[i] = (mask[i] == 'X') ? key[ii++] : 'X';
  word[i] = '\0';

  // compute the null probability of the masked word
  // FIXME: write a fast function
  double *lcb = NULL;
  Resize(lcb, w+1, double);
  double p = exp(log_cum_back(word, dataset->back, dataset->back_order, lcb));
  myfree(lcb);
  
  // double the count increment if scanning both DNA strands and the word
  // is not a palindrome
  double count_incr_factor = (dataset->dna && dataset->invcomp && !is_palindrome(word)) ? 2 : 1;

  //
  // estimate number of sequences containing each word
  //
  // Loop over each length in the sequence length histogram
  double count = 0;
  int n_lens = seq_len_histogram->n;
  for (i=0; i<n_lens; i++) {
    // estimate the count of words in sequences of this length
    int slen = seq_len_histogram->entries[i].len;
    int n = seq_len_histogram->entries[i].count;
    int m = slen - w + 1;		// # positions for word in sequence
    double p_adj = m * p;		// prob of match in seq of this length
    count += n * (count_incr_factor * p_adj);	// E[# seqs with match]
  } // loop over sequence lengths
  
  // create new entry for key in hash table with estimated count
  ENRICHMENT_STATS *value = NULL;
  Resize(value, 1, ENRICHMENT_STATS);
  value->count = (int)(count+0.5);	// (rounded-up) estimated count of sequences with word
  value->last = 0;			// not used
  hash_insert_str_value(key, value, ht);

  // free

} // estimate_sequences_with_given_word


/**********************************************************************/
/*
	estimate_sequences_with_words

	Estimate the number of sequences that would contain each
	masked word in a hash table, given the lengths of the sequences 
	and a background model.

	Returns a hash table containing the estimated counts.
*/
/**********************************************************************/
static HASH_TABLE estimate_sequences_with_words (
  DATASET *dataset,		// the sequences
  HASH_TABLE pos_counts,	// hash table whose keys are masked words
  char *mask			// word specifying width and position
				// of don't cares
) {
  assert(dataset != NULL);
  assert(pos_counts != NULL);

  // create a hash table to contain the (word, value) entries
  HASH_TABLE neg_counts = hash_create(HT_SIZE1, free);

  // create a sequence length histogram for speed
  LEN_HIST *seq_len_hist = create_seq_length_hist(dataset);

  // Loop over each masked word and estimate its count
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
  int i;
  for (i=0; i<n_keys; i++) {
    char *key = get_nth_string(i, keys);
    estimate_sequences_with_given_word(seq_len_hist, dataset, key, mask, neg_counts);
  }

  // free space
  free_string_list(keys);
  myfree(seq_len_hist->entries);
  myfree(seq_len_hist);

  return(neg_counts);

} // estimate_sequences_with_words


/**********************************************************************/
/*
	differential_sequence_enrichment

	Measure the degree that the positive sequences are enriched
	in each possible masked word relative to the negative sequences.

	1) Counts the number of positive and negative sequences that
	contain each masked word.
	2) Computes the Fisher exact test for positive enrichment.

	Returns hash table containin p-values of all positive words.
	FIXME: Updates PSP in positive dataset.
*/
/**********************************************************************/
static HASH_TABLE differential_sequence_enrichment (
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word specifying width and position
				// of don't cares
) {
  assert(pos_dataset != NULL);

  // Get the numbers of sequences
  int npos = pos_dataset->n_samples;
  int nneg = neg_dataset ? neg_dataset->n_samples : npos;

  // Count the number of times each word occurs in the positive sequences.
  HASH_TABLE pos_counts = count_sequences_with_words(pos_dataset, mask);
  // Count in negative sequences or estimate using background model if none given.
  HASH_TABLE neg_counts = neg_dataset ? count_sequences_with_words(neg_dataset, mask) : \
    estimate_sequences_with_words(pos_dataset, pos_counts, mask);

  // Compute the Fisher p-value of each positive word and store
  // the log(p-value) in the hash table entry for the word.
  // Save the best entry and its log(p-value).
  char *best_key = "";
  double best_log_pvalue = 0;
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
  char *alphabet = pos_dataset->alphabet;
  int w_key = strlen(get_nth_string(0, keys));
  int i;
  for (i=0; i<n_keys; i++) {
    // get the next key
    char *key = get_nth_string(i, keys);

    // remove keys with ambigous characters
    if (strspn(key, alphabet) != w_key) {
      hash_remove_str(key, pos_counts);
      continue;
    }

    // get the entries for the key in positive counts hash table
    HASH_TABLE_ENTRY *hte1 = hash_lookup_str(key, pos_counts);
    ENRICHMENT_STATS *pos_value = hash_get_entry_value(hte1);
    int pos_count = pos_value->count;

    // get the entries for the key in negative counts hash table
    HASH_TABLE_ENTRY *hte2 = hash_lookup_str(key, neg_counts);
    int neg_count = 0;
    if (hte2) {
      ENRICHMENT_STATS *neg_value = hash_get_entry_value(hte2);
      if (neg_value) neg_count = neg_value->count;
    }

    // save negative count in positive hash table entry for debug
    pos_value->neg_count = neg_count;

    // compute p-value using Fisher Exact Test
    double log_p = getLogFETPvalue(pos_count, npos, neg_count, nneg, fisher_max_p);
    pos_value->log_pvalue = log_p;		// save result in positive hash table entry

    // record the best entry and its log(p-value)
    if (best_log_pvalue == 0 || log_p < best_log_pvalue) {
      best_key = key;
      best_log_pvalue = log_p;
    }
    //FIXME
    fprintf(stdout, "key %s pos %d neg %d pos_seq %d neg_seq %d pvalue %.2e log_pvalue %.2e\n", 
      key, pos_count, neg_count, npos, nneg, exp(log_p), log_p);
  }
  
  // print the best word
  printf("best ");
  print_enrichment_hte(stdout, pos_counts, best_key, mask, npos, nneg);

  // free space
  free_string_list(keys);
  hash_destroy(neg_counts);

  return(pos_counts);
} // differential_sequence_enrichment


/**********************************************************************/
/*
        new_starts

        Linear-time algorithm for chosing starting points for EM.
*/
/**********************************************************************/
void new_starts(
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  EN_OBJ_FN obj_fun,		// objective function
  char *mask			// word mask
)
{
  char *alphabet;		// alphabet for sequences
  int alength;			// length of alphabet
  HASH_TABLE pos_words;		// hash table with p-values of all positive words

  // FIXME: check that sequence lengths are compatible (all same?)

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
  if (obj_fun == SE) {		// sequence enrichment (vs background model)
    pos_words = differential_sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      NULL,			// no negative sequences 
      mask			// width and position of don't cares
    );
  } else if (obj_fun == DSE) {		// differential enrichment
    pos_words = differential_sequence_enrichment(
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
  char *bfile = NULL;		// name of backround model file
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
     FLAG_OPTN(1, new, \t\t\tuse fast method, new = TRUE);
     DATA_OPTN(1, maxp, <maxp>, \t\tshort-circuit threshold for FET,
       fisher_max_p = atof(_OPTION_));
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

  /* initialize the background model */
  init_meme_background(bfile, revcomp, pos_dataset);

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

  // FIXME: Print changeset.
  system("csh -c 'set dir = ~/meme_hg/new-stats/src; hg log -l 1 $dir/new_starts.c | grep changeset: ; ls -l $dir/new_starts.c | colex 6 7 8 9'");

  // Search for most "enriched" starting points.
  if (neg_dataset) {
    new_starts(pos_dataset, neg_dataset, DSE, mask);
  } else {
    new_starts(pos_dataset, neg_dataset, SE, mask);
  }
  //myfree(mask);

  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  return(0);
} // main
