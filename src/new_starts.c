/***********************************************************************
* FILE: new_starts.c 
* AUTHOR: Timothy L. Bailey
* CREATE DATE: 04-June-2012
* PROJECT: MEME suite
* COPYRIGHT: 2012, UQ
*                                                                      *
***********************************************************************/

#ifdef NEW_STARTS
#define DEFINE_GLOBALS
#endif
#include "meme.h"
#include "general.h"
#include "dir.h"
#include <sys/types.h>
#include <unistd.h>
#include "io.h"
#include "assert.h"
#include "utils.h"
#include "fisher_exact.h"
#include "binomial.h"
#include "background.h"
#include "linked-list.h"

#define HT_SIZE1 1000000

/* priors */
#define PROTEIN_PLIB "prior30.plib"
#define DNA_PLIB "dna.plib"

//FIXME
static int _word_nsites = 100;		// sets the prior number of sites
static markov_order = 2;		// order of background model

//Global private variable
//FIXME: need to combine these across processors
static double n_mult_tests = 0;

/*
  subroutines
*/

void set_n_mult_tests(int n){ n_mult_tests=n; }
double get_n_mult_tests(){ return(n_mult_tests); }
void increment_n_mult_tests(){ n_mult_tests++; }


/*************************************************************************/
/*
	window_enrichment

  	Compute the enrichment of a window.
*/
/*************************************************************************/
static double window_enrichment(
  int window_sites, 		// (weighted) sites in window
  int outside_sites, 		// (weighted sites outside of window
  double p_success		// probability of a site in the window
) {
  
  // Keep track of multiple tests.
  increment_n_mult_tests();

//FIXME: add Poisson test for speed like in ISCREME?
  double log_p_value; 		// p-value vars
  // calculate the log p-value
  if (window_sites == 0 || p_success == 1.0) {
    log_p_value = 0; 		// pvalue of 1
  } else {
    double n_failures, n_successes;
    n_successes = window_sites;
    n_failures = outside_sites;
    log_p_value = log_betai(n_successes, n_failures + 1.0, p_success);
  }
  return log_p_value;
}


/*************************************************************************/
/*
	get_most_enriched_region_from_histogram

	Compute the binomial p-values of all local regions from
	a site count histogram.  Return a struct describing the best
	region.
*/
/*************************************************************************/
ENRICHMENT_STATS *get_most_enriched_region_from_histogram(
  double *hist,			// site count histogram
  int w,			// width of motif
  int len, 			// (maximum) sequence length
  BOOLEAN central		// just consider central regions if TRUE
) {

  int i, rw;

  // Convert histogram to cumulative for speed.
  int total_pos = len - w + 1;			// total positions for a site
  double *cum_hist = NULL;
  Resize(cum_hist, total_pos, double);
  cum_hist[0] = hist[0];
  for (i=1; i<total_pos; i++) cum_hist[i] = cum_hist[i-1] + hist[i];
  double total_counts = cum_hist[total_pos-1];	// total of site counts

  // Create a struct to hold the results.
  ENRICHMENT_STATS *value = NULL;
  Resize(value, 1, ENRICHMENT_STATS);
  value->count = 0;
  value->neg_count = 0;
  value->last = 0;
  value->first = 0;
  value->p_success = 0;
  value->log_pvalue = 0;

  // Consider each region width.
  int max_rw = total_pos - 1;			// leave some room for negative sites
  for (rw=1; rw<=max_rw; rw++) {
    // Consider each possible region left boundary.
    int ctr = len/2; 			// center of region
    int min_left, max_left;
    if (central) {
      min_left = max_left = ctr - rw/2;
    } else {
      min_left = 0;
      max_left = total_pos - rw;
    }
    int left;				// leftmost position where a site can start
    for (left=min_left; left<=max_left; left++) {
      // Consider each possible region left boundary.
      int right = left + rw - 1;
      if (right >= total_pos) break;	// Quit if region won't fit.
      // Get the cumulative region count and apply binomial test.
      // Round the number of sites in the window down.
      int window_sites = (int) (left==0 ? cum_hist[right] : cum_hist[right] - cum_hist[left-1]);
      // Round the number of sites outside the window up.
      int outside_sites = (int) (total_counts - window_sites + 0.5);	
      int n_pos = rw;			// number of positions for sites in window
      double p_success = (double) n_pos / (double) total_pos;
      double log_p = window_enrichment(window_sites, outside_sites, p_success);
      // Record best window for this key.
      if (value->log_pvalue == 0 || log_p < value->log_pvalue) {
	value->count = window_sites;
	value->neg_count = outside_sites;
	value->last = right;
	value->first = left;
	value->p_success = p_success;
	value->log_pvalue = log_p;
      }
    } // loop over leftmost start position for sites
  } // loop over widths

  // Free.
  myfree(cum_hist);

  return(value);
} // get_most_enriched region_from_histogram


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
  fprintf(stderr, "word %s (%s) pvalue %.2e (log %.2f) pos %d neg %d pos_seq %d neg_seq %d words_tested %d E-value %6.3fe%+04.0f ADJ_PVALUE %6.3fe%+04.0f\n", 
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
  double not_o,				// probability site not erased
  int seq_no 				// index of current sequence
) {

  HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
  if (! hte) {				// first time key seen;
    // create a new entry in hash table
    ENRICHMENT_STATS *value = NULL;
    Resize(value, 1, ENRICHMENT_STATS);
    //value->count = 1;			// count of sequences with word
    value->count = not_o;		// count of sequences with word
    value->last = seq_no;		// index of last sequence with word
    hash_insert_str_value(key, value, ht);
  } else {				// key seen before
    // increment count of sequences with match if we are seeing the
    // first match in this sequence
    ENRICHMENT_STATS *value = hash_get_entry_value(hte);
    if (value->last != seq_no) {	// first match in this sequence
      //value->count++;			// increment count of matching sequences
      value->count += not_o;		// increment count of matching sequences
      value->last = seq_no;		// set last sequence with match
      hash_set_entry_value(value, hte);	// update entry in hash table
    }
  } 
} // update_differential_enrichment_entry


/**********************************************************************/
/*
	update_position_list
*/
/**********************************************************************/
void update_position_list (
  HASH_TABLE ht,			// hash table to update
  char *key, 				// key of entry to update
  int *seq_no,				// pointer to sequence number
  int *position				// pointer to integer equal
					// to position in current sequence
) {

  HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
  if (! hte) {				// first time key seen;
    // Create a new entry in hash table with the list of positions of the word.
    LINKLST_T *value = linklst_create();
    linklst_push(seq_no, value);	// push pointer to sequence number
    linklst_push(position, value);	// push pointer to position
    hash_insert_str_value(key, value, ht);
  } else {				// key seen before
    // Add position to list for word.
    LINKLST_T *value = hash_get_entry_value(hte);
    linklst_push(seq_no, value);	// push pointer to sequence number
    linklst_push(position, value);	// push pointer to position
    hash_set_entry_value(value, hte);	// update entry in hash table
  } 

} // update_position_list


/**********************************************************************/
/*
	create_psp_log_p

	Create a position-specific ZOOPS prior from the log(p-values) of the
	words in the sequences.  The log(p-values) are stored under the
	masked-word keys in a hash table. The normalization method is the
	same as in Gordan2008:
		1) s_ij : scale -log(p-value) linearly to range [min,max]
		2) z_ij = s_ij / (1 - s_ij)
		3) z_ij : renormalize to sum to 1 for each sequence X_i.
	If called multiple times, the PSP is based on the sum of 
	-log(p-values) for the given word.  Calling with first_time==TRUE
	resets the PSP to zero before updating it.  Normalization
	is one only if normalize==TRUE.

	Returns the word with the best psp.
*/
/**********************************************************************/
char *create_psp_log_p(
  BOOLEAN first_time,			// initialize TRUE to zero if TRUE
  BOOLEAN normalize,			// normalize the PSP if TRUE
  HASH_TABLE ht,			// hash table of words
  DATASET *dataset, 			// sequence dataset to update
  char *mask,				// word mask
  double min,				// minimum value to scale PSP to
  double max 	 			// maximum value to scale PSP to
) {
  double best_logp = 0;
  int best_seq_no = 0;
  int best_index = 0;

//FIXME:
fprintf(stderr, "entering create_psp first_time %d normalize %d\n", first_time, normalize);

  BOOLEAN revcomp = dataset->invcomp;		// use both DNA strands
  // Create an index from the mask.
  int w = strlen(mask);
  int *key_indices = NULL;	// list of indices
  Resize(key_indices, w, int); 
  int w_key;			// number of "care" positions in mask
  int i, ii;
  for (i=w_key=0; i<w; i++) if (mask[i] == 'X') key_indices[w_key++] = i;

  // Create space for key and reverse-complement of key.
  char *key = NULL;
  char *rc_key = NULL;
  Resize(key, w_key+1, char);
  key[w_key] = '\0';
  if (revcomp) {
    Resize(rc_key, w_key+1, char);
    rc_key[w_key] = '\0';
  }

  // Initialize the dataset to know there is a PSP.
  dataset->psp_w = w;			// So PSP gets used.
  dataset->log_psp_w = 0;		// So log_psp gets initialized.

  // Add PSP to each sequence in dataset and initialize it.
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int n = dataset->n_samples;
  int seq_no;
//FIXME
if (first_time) fprintf(stderr, "initializing PSP to 0...\n");
  for (seq_no=0; seq_no<n; seq_no++) {	// for each sequence
    SAMPLE *s = samples[seq_no];	// the sequence object
    int len = s->length;		// sequence length
    if (first_time) {
      if (revcomp) {
	if (s->psp_original) {		// free previous psp_original
	  s->psp_original -= len;
	  myfree(s->psp_original); 
	}
	s->psp_original = len + (double *) mm_malloc((2*len+1) * (int) sizeof(double));
      } else {
	if (s->psp_original) myfree(s->psp_original); 
	s->psp_original = (double *) mm_malloc((len+1) * (int) sizeof(double));
      }
      // Initialize PSP to zero if first time.
      for (i=0; i<len; i++) s->psp_original[i] = 0;	// set PSP to zero
    }

    double *psp = s->psp_original;
    double min_psp = BIG;
    double max_psp = 0;

    // Get log(p-value) of each word in sequence.
    int ii;
    char *r;
    int m = s->length - w + 1;				// # positions for word
    char *seq = s->seq;					// ASCII sequence
    for (ii=0,r=seq; ii<m; ii++,r++) {			// position in sequence
 
      // Convert word and its reverse complement into keys.
      int j;
      for (j=0; j<w_key; j++) {
        key[j] = *(r+key_indices[j]);
        if (rc_key) {
          char *rc=r+w-1;
          rc_key[j] = comp_sym(dataset->alph, *(rc-key_indices[j]));
        }
      }

      // Get the hash table entries for the keys and set psp[ii] to the maximum -log_pvalue.
      HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
      HASH_TABLE_ENTRY *rc_hte = rc_key ? hash_lookup_str(rc_key, ht) : NULL;
      ENRICHMENT_STATS *value = hte ? hash_get_entry_value(hte) : NULL;
      ENRICHMENT_STATS *rc_value = rc_hte ? hash_get_entry_value(rc_hte) : NULL;

      // Get the mininum logp on both strands.
      double logp = BIG;
      double count = 0;
      if (value) {
        logp = value->log_pvalue;
        count = value->count;
      }
      if (rc_value && rc_value->log_pvalue < logp) {
        logp = rc_value->log_pvalue;
        count = rc_value->count;
      }

      // Update the PSP with -logp if it is larger.
//FIXME: using min
      //if (-logp > psp[ii]) psp[ii] = -logp;
//FIXME: using sum 
      if (logp != BIG) psp[ii] += -logp;
      logp = -psp[ii];

      // Keep track of number of positives for best overall lowest p-value position
      if (logp < best_logp) {
        best_logp = logp;
        best_seq_no = seq_no;
        best_index = ii;
      }

      // record min and max psp for normalization.
      if (psp[ii] < min_psp) min_psp = psp[ii];
      if (psp[ii] > max_psp) max_psp = psp[ii];
    } // for each position in sequence

    // Normalize the PSP to lie between min_psp and max_psp then convert to s_ij/(1-s_ij).
    if (normalize) {
      double range = max_psp - min_psp;
      double scale = range ? (max-min)/range : 1;	// [0, max-min]
      double sum_psp = 0;
      for (ii=0; ii<m; ii++) {			// position in sequence
	psp[ii] = scale*(psp[ii]-min_psp) + min;	// [min, max]
	psp[ii] = psp[ii]/(1-psp[ii]);		// s_ij/(1-s_ij)
	sum_psp += psp[ii];			// sum of z_ij
      } // for each position in sequence

      // Shift the PSP 1 position to the right. 
      // Normalize the PSP to sum to 1.
      for (ii=m; sum_psp && ii>0; ii--) {		// position in sequence
	psp[ii] = psp[ii-1]/sum_psp;
	if (revcomp) psp[-ii] = psp[ii];
      } // for each position in sequence
      psp[0] = 0;					// unused 
    } // normalize
      
  } // for each sequence
//FIXME
if (normalize) fprintf(stderr, "normalizing PSP...\n");

  // Free space.
  myfree(key_indices);
  myfree(key);
  if (rc_key) myfree(rc_key);

  // Return the best word.
//FIXME: should choose best word at random from among ties
  SAMPLE *s = dataset->samples[best_seq_no];
  char *seq = s->seq;
  char *word = NULL; Resize(word, w+1, char);
  strncpy(word, seq+best_index, w); word[w] = '\0';
  double psp = s->psp_original[best_index];
//FIXME
  fprintf(stderr, "Best PSP word %s PSP %g\n", word, psp);
  return(word);

} // create_psp_log_p

/**********************************************************************/
/*
  	create_seq_length_hist

	Create a histogram of sequence lengths.
*/
/**********************************************************************/
HIST *create_seq_length_hist (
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
      HIST_ITM *value = hash_get_entry_value(hte);
      value->count++;			// increase count
      hash_set_entry_value(value, hte);	// update entry in hash table
    } else {				// new length
      HIST_ITM *value = NULL;
      Resize(value, 1, HIST_ITM);
      value->x = len;			// length of sequence
      value->count = 1;			// first of this length
      hash_insert_str_value(key, value, seq_len_ht);
    }
  } // loop over sequences

  // Copy histogram from hash table to an array
  STRING_LIST_T *hist_keys = hash_get_keys(seq_len_ht);
  int n_hist_keys = get_num_strings(hist_keys);
  HIST *seq_len_hist = NULL;
  Resize(seq_len_hist, 1, HIST);
  seq_len_hist->n = n_hist_keys;
  seq_len_hist->entries = NULL;
  Resize(seq_len_hist->entries, n_hist_keys, HIST_ITM);
  int i;
  for (i=0; i<n_hist_keys; i++) {
    char *hist_key = get_nth_string(i, hist_keys);
    HASH_TABLE_ENTRY *histogram_hte = hash_lookup_str(hist_key, seq_len_ht);
    HIST_ITM *hist_value = hash_get_entry_value(histogram_hte);
    seq_len_hist->entries[i].x = hist_value->x;
    seq_len_hist->entries[i].count = hist_value->count;
  }

  // Free space.
  free_string_list(hist_keys);
  hash_destroy(seq_len_ht);

  return(seq_len_hist);

} // create_seq_length_hist

/**********************************************************************/
/*
	check_sequence_length_distribution

	Check that sequence length distributions are OK for 
	objective function (in pos_dataset).
*/
/**********************************************************************/
BOOLEAN check_sequence_length_distribution(
  DATASET *pos_dataset,
  DATASET *neg_dataset
) {

  OBJTYPE objfun = pos_dataset->objfun;

  // Check. 
  //if (objfun == CE || objfun == LE) {
  if (objfun == CE) {
    SAMPLE **samples = pos_dataset->samples;	// the sequence objects
    // loop over sequences
    int len = -1;				// length not known
    int seq_no;
    int n = pos_dataset->n_samples;
    for (seq_no=0; seq_no<n; seq_no++) {
      SAMPLE *s = samples[seq_no];		// the sequence object
      if (len == -1) len = s->length;		// sequence length
      if (len != s->length) {
        die("Objective function %s requires that all sequences have the same length.", 
          "ce");
      }
    }
  //} else if (objfun == DSE) {
    //FIXME
  }

  // Free.

  return(TRUE);
} // check_sequence_length_distribution

/**********************************************************************/
/*
	count_sequences_with_words_both_strands

	Counts all masked words appearing in the given sequences
	(or both DNA strands if requested).

	Updates a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the count of the
	masked word in the dataset.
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
  BOOLEAN revcomp = dataset->invcomp;		// use both DNA strands

  // create space for a masked word key
  char *key = NULL;		// (masked) word
  char *save_key = NULL;	// saved pointer to key
  if (w_key < w) {
    Resize(key, w_key+1, char);
    key[w_key] = '\0';
    save_key = key;
  }

  // create space for reverse complement of key
  char *rc_key = NULL;
  if (revcomp) {
    Resize(rc_key, w_key+1, char);
    rc_key[w_key] = '\0';
  }

  //
  // count number of sequences containing each word
  //
  int n = dataset->n_samples;
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int seq_no;

  // Get the probability that a site starting at position x_ij would
  // NOT overlap a previously found motif.
  get_not_o(dataset, w);

  // loop over sequences
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int len = s->length;	// sequence length
    int m = len - w + 1;	// # positions for word
    char *r;			// pointer to current word for speed
    char *end = NULL;		// pointer to character past end of word
    char save = '\0';		// character past end of word

    // loop over words in sequence
    for (ii=0,r=seq; ii<m; ii++,r++) {	// position in sequence
      if (w_key < w) {			// use masked word as key
        if (revcomp && !sym_mask) {	// special treatment of both strands with unsymmetrical mask
          for (j=0; j<w_key; j++) {
            key[j] = *(r+key_indices[j]);	// make key
	    char *rc = r+w-1;		// pointer to first character in rc sequence
	    rc_key[j] = comp_sym(dataset->alph, *(rc-key_indices[j]));
          }
        } else {			// symmetrical mask or one strand only
	  for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
        }
      } else {				// use whole word as key
        // For speed, don't copy word to key since using whole word as key
        end = r+w;			// pointer to character past end of word
        save = *end; 			// character past end of word
        *end = '\0';			// temporarily terminate string after word
        key = r;			// key is sequence position
      }

      // If scanning both DNA strands with symmetrical mask, use alphabetically smaller
      // of key and its reverse complement.
      if (revcomp && sym_mask) {
	// get reverse complement of key
	strcpy(rc_key, key);
	invcomp_seq(dataset->alph, rc_key, w_key);
        if (strcmp(rc_key, key) < 0) key = rc_key;
      }

      //
      // update entry for key in hash table
      //
      update_differential_enrichment_entry(ht, key, s->not_o[ii], seq_no);

      // both strands with unsymmetrical mask
      if (revcomp && !sym_mask) {
        update_differential_enrichment_entry(ht, rc_key, s->not_o[ii], seq_no);
      }
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

      // restore the key
      if (save_key) key = save_key;

    } // loop over words in sequence

  } // loop over sequences

  // free
  if (save_key) myfree(save_key);
  if (revcomp) myfree(rc_key);

} // count_sequences_with_words_both_strands


/**********************************************************************/
/*
	count_sequences_with_words

	Counts the number of sequences containing each masked word
	(and in the reverse complement DNA strands if requested
	in dataset object). 

	Returns a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the count of the
	masked word.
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
	create_word_count_histogram

	Create a histogram of (weighted counts) for a given word.

*/
/**********************************************************************/
double *create_word_count_histogram(
  LINKLST_T *positions,		// the linked list of positions of a word
  DATASET *dataset  		// the dataset
) {

  int i;
  SAMPLE **samples = dataset->samples;
  int seqlen = dataset->max_slength;

  // Initialize the histogram the size of the longest sequence.
  double *hist = NULL;
  Resize(hist, seqlen, double);
  for (i=0; i<seqlen; i++) hist[i] = 0;

  // Get the weighted sum of occurrences in each sequence.
  double *sum = NULL;
  Resize(sum, dataset->n_samples, double);
  for (i=0; i<dataset->n_samples; i++) sum[i] = 0;
  LINK_T *node = linklst_first(positions);
  while (node) {
    int pos = *((int *)linklst_get(node));
    node = linklst_next(node);
    int seq_no = *((int *)linklst_get(node));
    node = linklst_next(node);
    double weight = samples[seq_no]->not_o[pos];	// (erased) weight of occurrence
    sum[seq_no] += weight;
  }

  // Update word count histogram for this word with weighted counts at its positions.
  node = linklst_first(positions);
  while (node) {
    int pos = *((int *)linklst_get(node));
    node = linklst_next(node);
    int seq_no = *((int *)linklst_get(node));
    node = linklst_next(node);
    double weight = samples[seq_no]->not_o[pos];	// (erased) weight of occurrence
    hist[pos] += (sum[seq_no] == 0) ? 0 : weight/sum[seq_no];
  }

  // Free.
  myfree(sum);

  // Return.
  return(hist);

} // create_word_count_histogram


/**********************************************************************/
/*
	get_word_positions_both_strands

	Get a list of the positions of where each word occurs
	(on both DNA strands if requested in dataset object). 

	Returns a hash table (key, value), where "value" is an
	a linked list where successive positions are seq_no
	and position of an occurrence of the (masked) word.

*/
/**********************************************************************/
HASH_TABLE get_word_positions_both_strands (
  DATASET *dataset,		// the sequences
  int w,			// width of word
  int w_key,			// width of masked word (# "care" positions in mask)
  int *key_indices, 		// list of "care" positions in mask
  BOOLEAN sym_mask, 		// TRUE if mask symmetrical
  int *index			// array where index[i] = i FIXME: use a stack!
) {
  int i, ii, j, k;
  BOOLEAN revcomp = dataset->invcomp;		// use both DNA strands
  int alength = alph_size_core(dataset->alph);

  // Create a hash table for the words positions.
  int ht_size = MIN(pow(alength, w_key), dataset->total_res);
  HASH_TABLE swp_ht = hash_create(ht_size, (void (*)(void*))linklst_destroy);

  // create space for a masked word key
  char *key = NULL;		// (masked) word
  char *save_key = NULL;	// saved pointer to key
  if (w_key < w) {
    Resize(key, w_key+1, char);
    key[w_key] = '\0';
    save_key = key;
  }

  // create space for reverse complement of key
  char *rc_key = NULL;
  if (revcomp) {
    Resize(rc_key, w_key+1, char);
    rc_key[w_key] = '\0';
  }

  //
  // count number of sequences containing each word
  //
  int n = dataset->n_samples;
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int seq_no;

  // Get the probability that a site starting at position x_ij would
  // NOT overlap a previously found motif.
  get_not_o(dataset, w);

  // loop over sequences
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int len = s->length;	// sequence length
    int m = len - w + 1;	// # positions for word
    char *r;			// pointer to current word for speed
    char *end = NULL;		// pointer to character past end of word
    char save = '\0';		// character past end of word

    // loop over words in sequence
    for (ii=0,r=seq; ii<m; ii++,r++) {	// position in sequence
      if (w_key < w) {			// use masked word as key
        if (revcomp && !sym_mask) {	// special treatment of both strands with unsymmetrical mask
          for (j=0; j<w_key; j++) {
            key[j] = *(r+key_indices[j]);	// make key
	    char *rc = r+w-1;		// pointer to first character in rc sequence
	    rc_key[j] = comp_sym(dataset->alph, *(rc-key_indices[j]));
          }
        } else {			// symmetrical mask or one strand only
	  for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
        }
      } else {				// use whole word as key
        // For speed, don't copy word to key since using whole word as key
        end = r+w;			// pointer to character past end of word
        save = *end; 			// character past end of word
        *end = '\0';			// temporarily terminate string after word
        key = r;			// key is sequence position
      }

      // If scanning both DNA strands with symmetrical mask, use alphabetically smaller
      // of key and its reverse complement.
      if (revcomp && sym_mask) {
	// get reverse complement of key
	strcpy(rc_key, key);
	invcomp_seq(dataset->alph, rc_key, w_key);
        if (strcmp(rc_key, key) < 0) key = rc_key;
      }

      //
      // Update entry for key in the sequence word position hash table.
      //
      // Update the entry for the key.
      update_position_list(swp_ht, key, index+seq_no, index+ii);
      // Update the entry for the rc_key too if scanning both strands with unsymmetrical mask.
      if (revcomp && !sym_mask) {
	update_position_list(swp_ht, rc_key, index+seq_no, index+ii);
      }
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

      // restore the key
      if (save_key) key = save_key;

    } // loop over words in sequence

  } // loop over sequences

  // Free stuff.
  if (save_key) myfree(save_key);
  if (revcomp) myfree(rc_key);

  // Return.
  return(swp_ht);

} // get_word_positions_both_strands


/**********************************************************************/
/*
	get_word_positions

*/
/**********************************************************************/
static HASH_TABLE get_word_positions (
  DATASET *dataset,		// the sequences
  char *mask, 			// mask specifying key positions in words:
				// 'X' : key position
				// any other character : don't care position
  int *index			// array where index[i] = i FIXME: use a stack!
) {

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

  // Count the times each (masked) word occurs at each position in the given sequences
  HASH_TABLE ht = get_word_positions_both_strands(dataset, w, w_key, key_indices, sym_mask, index);

  // free
  myfree(key_indices);	

  return(ht);
} // get_word_positions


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
  double *lcb = NULL;
  Resize(lcb, w+1, double);
  //double p = exp(log_cum_back(word, raw_array(dataset->back), dataset->back_order, lcb));
fprintf(stderr, "lcb\n");
  double p = exp(calculate_log_cumulative_background(dataset->alph, true, dataset->back_order, dataset->back, word, lcb));
fprintf(stderr, "post lcb\n");
  myfree(lcb);
  
  // double the count increment if scanning both DNA strands and the word
  // is not a palindrome
  double count_incr_factor = (dataset->invcomp && !is_palindrome(dataset->alph, word)) ? 2 : 1;

  //
  // estimate number of sequences containing each word
  //
  // Loop over each length in the sequence length histogram
  double count = 0;
  HIST *seq_len_histogram = dataset->seq_len_hist;	// histogram of sequence lengths
  int n_lens = seq_len_histogram->n;
  for (i=0; i<n_lens; i++) {
    // estimate the count of words in sequences of this length
    int slen = seq_len_histogram->entries[i].x;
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

  // Loop over each masked word and estimate its count
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
  int i;
  for (i=0; i<n_keys; i++) {
    char *key = get_nth_string(i, keys);
    estimate_sequences_with_given_word(dataset, key, mask, neg_counts);
  }

  // free space
  free_string_list(keys);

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
*/
/**********************************************************************/
static HASH_TABLE differential_sequence_enrichment (
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word specifying width and position
				// of don't cares
) {
  assert(pos_dataset != NULL);

  int i;
  BOOLEAN fast_fisher = TRUE;	// Use shortcut for high p-values.

  // Get the numbers of sequences
  int npos = pos_dataset->n_samples;
  int nneg = neg_dataset ? neg_dataset->n_samples : npos;

  // Count the number of times each word occurs in the positive sequences.
  HASH_TABLE pos_counts = count_sequences_with_words(pos_dataset, mask);
  // Count in negative sequences or estimate using background model if none given.
  HASH_TABLE neg_counts = neg_dataset ? count_sequences_with_words(neg_dataset, mask) : 
    estimate_sequences_with_words(pos_dataset, pos_counts, mask);

  // Compute the Fisher p-value of each positive word and store
  // the log(p-value) in the hash table entry for the word.
  // Save the best entry and its log(p-value).
  STRING_LIST_T *keys = hash_get_keys(pos_counts);
  int n_keys = get_num_strings(keys);
//FIXME
  fprintf(stdout, "Getting Fisher p-values for %d positive words...\n", n_keys);
  STR_T *buffer = str_create(20);
  char *alphabet = (char *) alph_string(pos_dataset->alph, buffer);
  int w_key = strlen(get_nth_string(0, keys));

  for (i=0; i<n_keys; i++) {		// loop over keys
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
    increment_n_mult_tests();
    double log_p = getLogFETPvalue(pos_count, npos, neg_count, nneg, fast_fisher);
    pos_value->log_pvalue = log_p;		// save result in positive hash table entry

  } // loop over keys
  
  // free space
  str_destroy(buffer, false);
  free_string_list(keys);
  hash_destroy(neg_counts);

  return(pos_counts);

} // differential_sequence_enrichment


/**********************************************************************/
/*
	local_enrichment

	Measure the degree that masked words are enriched locally
	in the positive sequences.

	1) Counts the number of positive and negative sequences that
	contain each masked word.
	2) Computes the Fisher exact test for positive enrichment.

	Returns hash table containin p-values of all positive words.
*/
/**********************************************************************/
static HASH_TABLE local_enrichment (
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word specifying width and position
				// of don't cares
) {
  assert(pos_dataset != NULL);

  int i, j;

  BOOLEAN central = (pos_dataset->objfun == CE);

  // Create an array containing integers.  FIXME: use stack!!!
  int *index = NULL;
  int index_size = MAX(pos_dataset->n_samples, pos_dataset->max_slength) + 1;
  Resize(index, index_size, int);
  for (i=0; i<index_size; i++) index[i] = i;

  // create a hash table to contain the (word, value) entries
  HASH_TABLE ht = hash_create(HT_SIZE1, free);

  // Get a list of the positions of each (masked) word occurs
  // in the positive sequences.
  HASH_TABLE swp_ht = get_word_positions(pos_dataset, mask, index);

  //
  // Find the most significantly enriched region for each word
  // and store the log(p-value) in the hash table entry for the word.
  // Save the best entry and its log(p-value).
  //
  STRING_LIST_T *keys = hash_get_keys(swp_ht);	// the word keys
  int n_keys = get_num_strings(keys);		// number of keys
  int w_key = strlen(get_nth_string(0, keys));	// width of the word's key
  int w = strlen(mask);				// width of the word
  int len = pos_dataset->max_slength;		// length of the longest sequence
  STR_T *buffer = str_create(20);
  char *alphabet = (char *) alph_string(pos_dataset->alph, buffer); // the sequence alphabet
  char *best_key = "";
  double best_log_pvalue = 0;

  for (i=0; i<n_keys; i++) {			// loop over masked words

    // get the next key
    char *key = get_nth_string(i, keys);

    // remove keys with ambigous characters
    if (strspn(key, alphabet) != w_key) {
      hash_remove_str(key, swp_ht);
      continue;
    }

    HASH_TABLE_ENTRY *hte1 = hash_lookup_str(key, swp_ht);
    LINKLST_T *wp = hash_get_entry_value(hte1);

    // Create the histogram of (weighted) occurrences of the (masked) word.
    double *hist = create_word_count_histogram(wp, pos_dataset);

    // Get the most enriched region.
    ENRICHMENT_STATS *value = get_most_enriched_region_from_histogram(hist, w, len, central);

    // Put result in (word, value) hash table entry for current key.
    hash_insert_str_value(key, value, ht);

    // Free the histogram space.
    myfree(hist);   

  } // loop over masked words
  
  // free space
  str_destroy(buffer, false);
  myfree(index);
  free_string_list(keys);
  hash_destroy(swp_ht);

  // Return.
  return(ht);

} // local_enrichment


/**********************************************************************/
/*
	get_best_word_from_hash_table
*/
/**********************************************************************/
char *get_best_word_from_hash_table(
  HASH_TABLE ht,			// the hash table
  char *mask,				// the word mask
  char **key,				// key of best word
  int *count,				// number of positive sequences with best word
  int *neg_count,			// number of negative sequences with best word
  double *logp				// log(p-value) of best word
) {
  int i, ii;

  // Get the keys from the table.
  STRING_LIST_T *keys = hash_get_keys(ht);
  int n_keys = get_num_strings(keys);
  int w_key = strlen(get_nth_string(0, keys));

  // Get the best key.
  char *best_key = "";
  double best_log_pvalue = 0;
  int best_count = 0;
  int best_neg_count = 0;
  for (i=0; i<n_keys; i++) {		// loop over keys
    // get the next key
    char *key = get_nth_string(i, keys);
    // get the entry
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
    // get the value
    ENRICHMENT_STATS *value = hash_get_entry_value(hte);
    // record the best entry and its log(p-value)
    if (best_log_pvalue == 0 || value->log_pvalue < best_log_pvalue) {
      best_key = key;
      best_log_pvalue = value->log_pvalue;
      best_count = value->count;
      best_neg_count = value->neg_count;
    }
  }					// loop over keys

  // Expand best key using mask.
  int w = strlen(mask);
  char *word = NULL;
  Resize(word, w+1, char);
  for (i=ii=0; i<w; i++) word[i] = (mask[i] == 'X') ? best_key[ii++] : 'X';
  word[i] = '\0';

  // Free space.
  free_string_list(keys);

  // Return.
  *key = best_key;
  *count = best_count;
  *neg_count = best_neg_count;
  *logp = best_log_pvalue;
  return(word);

} // get_best_word_from_hash_table


/**********************************************************************/
/*
        score_masked_words

        Linear-time algorithm for chosing starting points for EM.

	Returns the hash table of scored words.
*/
/**********************************************************************/
HASH_TABLE score_masked_words(
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word mask
)
{
  HASH_TABLE pos_words = NULL;	// hash table with p-values of all positive words

  OBJTYPE obj_fun = pos_dataset->objfun;

  //
  // get enrichment p-values of all words in the positive sequences 
  //
#ifdef FIXME
  if (obj_fun == SE) {		// sequence enrichment (vs background model)
    pos_words = differential_sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      NULL,			// no negative sequences 
      mask			// width and position of don't cares
    );
#endif
  //} else if (obj_fun == DSE) {	// differential enrichment
  if (obj_fun == DE) {	// differential enrichment
    pos_words = differential_sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      neg_dataset,  		// the negative sequences
      mask			// width and position of don't cares
    );
  //FIXME
  //} else if (obj_fun == CE || obj_fun == LE) {	// central or local enrichment
  } else if (obj_fun == CE) {	// central or local enrichment
    pos_words = local_enrichment(
      pos_dataset,		// the (positive) sequences
      NULL, 	 		// no negative sequences
      mask			// width and position of don't cares
    );
  }

  // Return.
  return(pos_words);
} // score_masked_words

/**********************************************************************/
/*
	create_mask_list

	Create a list of word masks of a given width.

*/
/**********************************************************************/
STRING_LIST_T *create_mask_list(
  char *mask,			// use just this mask if not NULL
  MASK_TYPE mtype,		// type of mask:
				//   Sym - symmetrical
				//   Tri - spaced triples
  int min_w,			// minimum word length
  int max_w,			// maximum word length
  int min_key,			// mininum key length
  int max_key,			// maximum key length
  BOOLEAN revcomp 		// TRUE if scoring both DNA strands
) {
  int i, w, w_key;

  // Create list of masks.
  STRING_LIST_T *masks = new_string_list();

  if (mask) {					// use given mask
    add_string(mask, masks);
  } else {					// create list of masks

    // Loop over word width.
      for (w=min_w; w<=max_w; w++) {

      // Loop over key width.
      for (w_key=MIN(w,min_key); w_key<=max_key; w_key++) {

	if (w_key > w) break;			// key too big

	// create space for mask
	mask = NULL;
	Resize(mask, w+1, char); 
	mask[w] = '\0';

	if (mtype == Sym) {			// symmetrical mask

//FIXME: new idea: pad n's at each end
	  // Create a mask: nXXnnXXn or nXXnXnnXXn
          int pad;
          int max_pad = 2;
          for (pad=0; pad<=max_pad; pad++) {
	    if (w_key > w - 2*pad) break;	// (padded) key too big 
	    for (i=0; i<w; i++) mask[i] = 'n';
	    // put key positions at ends of mask 
	    for (i=0; i<w_key/2; i++) mask[i+pad] = mask[w-i-pad-1] = 'X';
	    // put remaining key position in center of mask
	    if (w_key % 2) mask[w/2] = 'X'; 
	    // put mask in list
	    add_string(mask, masks);
          } // pad

	} else if (mtype == Tri) {		// spaced triples

	  // Create masks with 1/3 of key positions at each end, 1/3
	  // together at each possible intermediate position: 
	  // eg: XXXXnnnXX, XXnXXnnXX, XXnnXXnXX, XXnnnXXXX
	  // Note: If scoring both DNA strands, best_score(mask) = best_score(reverse(mask))
	  // so only make 1/2 as many masks.
	  int end_size = w_key/3;		// number of X's at ends
	  int int_size = w_key - 2*end_size;	// number of X's in middle
	  int left_end = end_size-1;		// last position of left X's
	  int right_start = w-end_size;		// first position of right X's
	  int nmp = w-w_key+1;			// number of spots for middle X's
	  int i_mp;				// start of middle X's
	  // Reduce number of masks by 1/2 if scoring both DNA strands
	  if (revcomp) nmp = (nmp+1)/2;
	  // Create a mask for each possible position for intermediate X's.
	  for (i_mp=end_size; i_mp<end_size+nmp; i_mp++) {
	    // Initialize the end X's and the middle n's.
	    for (i=0; i<w; i++) mask[i] = (i<=left_end || i>=right_start) ? 'X' : 'n';
	    // Insert the middle X's.
	    for (i=i_mp; i<i_mp+int_size; i++) mask[i] = 'X';
	    // put mask in list
	    add_string(mask, masks);
	  }
	} else {
	  die("Unknown mask type: %d\n", mtype);
	}
        // Free space.
        myfree(mask);
      } // key width
    } // word width 
  }

  // Return.
  return(masks);

} // create_mask_list


/**********************************************************************/
/*
	run_em_from_word

	Returns the final model.
*/
/**********************************************************************/
static void run_em_from_word(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,		// the negative sequences
  char *word,			// starting word
  int nsites0,			// initial nsites
  double score			// score of word
) {

//FIXME
#ifdef FIXME
  // Create a starting point object from the best word.
  S_POINT sp;
  char *cons = NULL;
  uint8_t *e_cons = NULL; 
  int w = strlen(word);
  Resize(cons, w+1, char); 
  strcpy(cons, word);
  sp.cons0 = cons;
  Resize(e_cons, w, uint8_t); 
  seq2r(pos_dataset->alph, e_cons, word, w);
  sp.e_cons0 = e_cons;
  sp.w0 = w;
  sp.nsites0 = sp.wgt_nsites = nsites0; 
  sp.score = score;

  if (!NO_STATUS) fprintf(stderr, "Initializing model (%s %d)...\n", word, nsites0);
  BOOLEAN ok = init_model(&sp, model, pos_dataset, 1);
  myfree(sp.cons0);
  myfree(sp.e_cons0);

  // Run EM (calls discretize()).
  em(model, pos_dataset, neg_dataset, &sp);
  double wN = 0;
  double col_scores[MAXSITE];
  model->llr =
    -compute_llr_from_sites(model->maxima, model->nsites_dis, model->w, pos_dataset, TRUE, TRUE, TRUE, &wN, col_scores);
 model->llr = 0;
 model->logev = model->logpv;		// needs final adjustment

  if (!NO_STATUS) {
    //fprintf(stderr, "\nMOTIF %s nsites %d LLR %.0f log(p-value) %.1f p-value %.2e n_pos %d  n_neg %d\n\n", 
    //  model->cons, model->nsites_dis, model->llr, model->logpv, exp(model->logpv), model->nsites_dis, model->neg_nsites_dis
    //FIXME
    fprintf(stderr, "\nMOTIF %s nsites %d LLR %.0f log(p-value) %.1f p-value %.2e n_pos %d \n\n", 
      model->cons, model->nsites_dis, model->llr, model->logpv, exp(model->logpv), model->nsites_dis
    );
  }
#endif

} // run_em_from_word 


/**********************************************************************/
/*
        sum_neg_logp_of_masked_words

	Compute the score of each word in the positive dataset by 
	computing the sum of its -logp over all masks of the same width.

	Returns word in the positive dataset with best \sum -logp.
*/
/**********************************************************************/
char *sum_neg_logp_of_masked_words(
  BOOLEAN first_time,		// first time for current width
  DATASET *dataset,		// the (positive) sequences
  HASH_TABLE ht,		// enrichment hash table
  char *mask			// word mask
) {

  BOOLEAN revcomp = dataset->invcomp;		// use both DNA strands

  // Create an index from the mask.
  int w = strlen(mask);
  int *key_indices = NULL;	// list of indices
  Resize(key_indices, w, int); 
  int w_key;			// number of "care" positions in mask
  int i;
  for (i=w_key=0; i<w; i++) if (mask[i] == 'X') key_indices[w_key++] = i;

  // create space for a masked word key
  char *key = NULL;		// (masked) word
  Resize(key, w_key+1, char);
  key[w_key] = '\0';

  // create space for reverse complement of key
  char *rc_key = NULL;
  if (revcomp) {
    Resize(rc_key, w_key, char);
    rc_key[w_key] = '\0';
  }

  // Prepare to scan all sequences.
  int n = dataset->n_samples;
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int seq_no;
  int best_seq_no = 0;
  int best_pos = 0;
  double best_sum_logp = 0;

  // loop over sequences
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int len = s->length;
    int m = len - w + 1;	// # positions for word
    int ii, j;

    // Store the cumulative -logp in psp_original for the sequence.
    if (first_time) {					// allocate space
      if (s->psp_original) myfree(s->psp_original);  	// FIXME: should free this in calling routine!!
      s->psp_original = (double *) mm_malloc((len) * (int) sizeof(double));
      for (ii=0; ii<len; ii++) s->psp_original[ii] = 0;	// set sum to zero
    }

    // Get log(p-value) of each word in sequence and add to words current sum.
    char *r;						// pointer to current word for speed
    for (ii=0,r=seq; ii<m; ii++,r++) {			// position in sequence

      // Convert word and its reverse complement into keys.
      for (j=0; j<w_key; j++) {
        key[j] = *(r+key_indices[j]);
        if (rc_key) {
           char *rc = r+w-1;		// pointer to first character in rc sequence
           rc_key[j] = comp_sym(dataset->alph, *(rc-key_indices[j]));
        }
      }

      // Get the hash table entries for the keys and add their -log_pvalues to sum[ii].
      HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
      HASH_TABLE_ENTRY *rc_hte = rc_key ? hash_lookup_str(rc_key, ht) : NULL;
      ENRICHMENT_STATS *value = hte ? hash_get_entry_value(hte) : NULL;
      ENRICHMENT_STATS *rc_value = rc_hte ? hash_get_entry_value(rc_hte) : NULL;
      double *sum = s->psp_original;			// For speed.

      if (value) sum[ii] += -(value->log_pvalue);
      if (rc_value) sum[ii] += -(rc_value->log_pvalue);

      // Record max sum and its position.
      if (sum[ii] > best_sum_logp) {
        best_sum_logp = sum[ii];
        best_seq_no = seq_no;
        best_pos = ii;
      }

    } // loop over position of word

  } // loop over sequences

  // Copy best word from sequence.
  char *best_word = NULL;
  Resize(best_word, w+1, char);
  strncpy(best_word, &(samples[best_seq_no]->seq[best_pos]), w);
  best_word[w] = '\0';

  // Free space.
  myfree(key_indices);
  myfree(key);
  if (revcomp) myfree(rc_key);

  // Return.
  return(best_word);

} // sum_neg_logp_of_masked_words
  

/**********************************************************************/
/*
	new_starts

*/
/**********************************************************************/
void new_starts(
  MODEL *model, 		// a model object
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *mask			// word mask
)
{

  BOOLEAN revcomp = pos_dataset->invcomp;
  double best_logev = BIG;
  MODEL *best_model = create_model(Zoops, pos_dataset->invcomp, model->max_w, pos_dataset->alph, pos_dataset->objfun);
  copy_model(model, best_model, pos_dataset->alph);

  // Just run EM from given mask if not NULL.
  if (mask) {
    get_start_from_mask_and_run_em(model, pos_dataset, neg_dataset, NULL, mask);
    return;
  }

  // Find the best starting point for each width and run EM from it.
  int w;
  int min_w = pos_dataset->min_w;
  int max_w = pos_dataset->max_w;
  int min_key = pos_dataset->min_key;
  int max_key = pos_dataset->max_key;
  MASK_TYPE mtype = pos_dataset->mask_type;

  //FIXME
  BOOLEAN combine_masks = TRUE;

  for (w=min_w; w<=max_w; w++) {	// for each width

    // Create a list of word masks of current length.
    STRING_LIST_T *masks = create_mask_list(NULL, mtype, w, w, min_key, max_key, revcomp);
    if (1) write_string_list(" ", masks, stdout);

    if (combine_masks) {		// combine PSP of all masks of this width before EM

      get_start_from_masks_and_run_em(model, pos_dataset, neg_dataset, NULL, masks);
//FIXME
exit(1);
      // Save best model.
      if (model->logev < best_logev) {
	best_logev = model->logev;
	SWAP(MODEL*, model, best_model);
      }

    } else {				// run EM from each mask of this width

      //
      // Count all masked words in positive (and negative) dataset(s) and compute
      // get their enrichment according to the current objective function.
      //
      int i;
      int n_masks = get_num_strings(masks);
      for (i=0; i < n_masks; i++) {	// for each mask

	// Score words in positive dataset.
	mask = get_nth_string(i, masks);

	get_start_from_mask_and_run_em(model, pos_dataset, neg_dataset, NULL, mask);
//FIXME
exit(1);

	// Save best model.
	if (model->logev < best_logev) {
	  best_logev = model->logev;
	  SWAP(MODEL*, model, best_model);
	}

      } // for each mask
    }

    // free space
    free_string_list(masks);

  } // loop over width

  // Return the best model.
  copy_model(best_model, model, pos_dataset->alph);

} // new_starts

#ifdef FIXME
/**********************************************************************/
/*
	new_erase

	Erase for new MEME.

	Note: this destroys the previous values of model->nsites_dis
	and model->maxima.
*/
/**********************************************************************/
void new_erase(
  DATASET *dataset, 
  MODEL *model
) {

  // Get all positions that match the model over the threshold and store
  // them in model->maxima for use by erase().
  get_pY_over_thresh(TRUE, model, dataset);

  // Erase the sites.
  erase(dataset, model);

} // new_erase
#endif

/**********************************************************************/
/*
	get_start_from_masks_and_run_em
*/
/**********************************************************************/
void get_start_from_masks_and_run_em(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *start_word,		// use this word instead if not NULL
  STRING_LIST_T *masks		// starting point masks
) {
  char *word = "";
  char *key;
  int pos_count = 0;
  int neg_count = 0;
  double logp = 0;
  int best_pos_count = 0;
  int best_neg_count = 0;
  int tot_pos_count = 0;
  double best_logp = 0;
  char *best_word = NULL;
  HASH_TABLE pos_words = NULL;

  //FIXME
  fprintf(stderr, "Entering get_start...\n");

  // Just use start word if given, otherwise find best word.
  if (start_word) {
    word = start_word;
    pos_count = _word_nsites;
  } else {
    int n_masks = get_num_strings(masks);
    best_pos_count = 0;
    best_neg_count = 0;
    tot_pos_count = 0;
    best_logp = 1;
    int i;
    for (i=0; i<n_masks; i++) {
      char *mask = get_nth_string(i, masks);
      int w = strlen(mask);
      //FIXME
      fprintf(stderr, "mask %d %s\n", i, mask);
      // Score words in positive dataset using the mask; update PSP.
      pos_words = score_masked_words(pos_dataset, neg_dataset, mask);
      word = get_best_word_from_hash_table(pos_words, mask, &key, &pos_count, &neg_count, &logp);
      if (logp < best_logp) {
        best_logp = logp;
        best_pos_count = pos_count;
        best_neg_count = neg_count;
        Resize(best_word, w+1, char);
        strcpy(best_word, word);
      }
      tot_pos_count += pos_count;
      //FIXME
      if (!NO_STATUS) fprintf(stderr, "w = %d mask = %s best_word = %s pos_count %d neg_count %d pvalue %g\n", (int) strlen(mask), mask, word, pos_count, neg_count, exp(logp));
      myfree(word);
#ifdef FIXME
      // Create PSP from the hash table.
      double min_psp = pos_dataset->psp_slack/2.0;
      double max_psp = 1 - min_psp;
      if (pos_dataset->use_psp) word = 
        create_psp_log_p(i==0, i==n_masks-1, pos_words, pos_dataset, mask, min_psp, max_psp);
      //FIXME
      if (!NO_STATUS) fprintf(stderr, "best psp word %s\n", word);
#endif
      // Free pos_words.
      hash_destroy(pos_words);
    } // mask
    pos_count = tot_pos_count/n_masks;	// FIXME: This is weird!!!
  }

  // Run EM starting from the best word found.
  if (!NO_STATUS) fprintf(stderr, "best word %s pos_count %d neg_count %d pvalue %g\n", 
    best_word, best_pos_count, best_neg_count, exp(best_logp));
//FIXME
  run_em_from_word(model, pos_dataset, neg_dataset, best_word, best_pos_count, best_logp);

  // Free space;
  if (! start_word) myfree(word);

} // get_start_from_masks_and_run_em


/**********************************************************************/
/*
	get_start_from_mask_and_run_em
*/
/**********************************************************************/
void get_start_from_mask_and_run_em(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,  	// the negative sequences
  char *start_word,		// use this word instead if not NULL
  char *mask			// word mask to use in start search
) {
  char *word;
  char *key;
  int pos_count = 0;
  int neg_count = 0;
  double logp = 0;
  HASH_TABLE pos_words = NULL;

  //FIXME
  fprintf(stderr, "Entering get_start...\n");

  // Just use start word if given, otherwise find best word.
  if (start_word) {
    word = start_word;
    pos_count = _word_nsites;
  } else {
    // Score words in positive dataset using the mask; update PSP.
    pos_words = score_masked_words(pos_dataset, neg_dataset, mask);
    word = get_best_word_from_hash_table(pos_words, mask, &key, &pos_count, &neg_count, &logp);
    //FIXME
    if (!NO_STATUS) fprintf(stderr, "w = %d mask = %s best_word = %s pos_count %d neg_count %d pvalue %g\n", (int) strlen(mask), mask, word, pos_count, neg_count, exp(logp));
    // Create PSP from the hash table.
#ifdef FIXME
    double min_psp = pos_dataset->psp_slack/2.0;
    double max_psp = 1 - min_psp;
    if (pos_dataset->use_psp) create_psp_log_p(TRUE, TRUE, pos_words, pos_dataset, mask, min_psp, max_psp);
    // Free pos_words.
    hash_destroy(pos_words);
#endif
  }

  // Run EM starting from the best word found.
  run_em_from_word(model, pos_dataset, neg_dataset, word, pos_count, logp);

  // Free space;
  if (! start_word) myfree(word);

} // get_start_from_mask_and_run_em


#ifdef NEW_STARTS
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
  PTYPE ptype;			/* type of prior */ 
  double beta = -1;		/* scale factor for prior; defaults differ */
  MAP_TYPE map_type;		/* type of sequence to theta mapping */
  double map_scale=-1;		/* scale of sequence to theta mapping */
  char *plib_name = NULL;	/* use default library */
  double wnsites = 0.8;  	/* weight on prior on nsites */

  FILE *outfile = stdout;

/* User input parameters */
  char *posfile = NULL;	/* positive examples */
  char *negfile = NULL;	/* negative examples */
  char *alph_str = "DNA";	/* default alphabet IUPAC protein 1-letter */
  ALPH_T *alph;		// sequence alphabet
  MASK_TYPE mtype = Tri;// Default: spaced triples
  char *cmtype = NULL;	// input string for mtype
  int mctype = Minp;	// Default: masked word of given width with min. p-value
  char *cmctype = NULL;	// input string for mctype
  int w = 0;		/* width of motifs */
  int min_w = MIN_W;	/* minimum W0 to try */
  int max_w = MAX_W;	/* maximum W0 to try */
  int k = 0;		// width of keys
  int min_key = 6;	// minimum key width to try 
  int max_key = 7;	// maximum key width to try 
  int seed = 0;		/* random number seed */
  BOOLEAN revcomp = TRUE;	/* use reverse complement strand of DNA */
  static double distance = 1e-5;  /* squared euclidean distance for convergence */
  char *mask = NULL;
  static int kmer = 2;		// kmer size to conserve when shuffling
  static int nmotifs = 1;   /* number of motifs to find */
  static int maxiter = 50;        /* max number iterations of EM on best start */
  static char *obj = NULL;
  static BOOLEAN use_psp = TRUE;
  static double psp_slack = 0.2;	// scale PSP to range [0.1,0.9]
  static char *start_word = NULL;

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
     DATA_OPTN(1, f, de|ce, \tmotif objective function, obj = _OPTION_);
     FLAG_OPTN(1, no_psp, \t\tdo not create PSP from word logp, use_psp = FALSE);
     DATA_OPTN(1, slack, <slack>, \t\tscale PSP to range [slack/2 1-slack/2], psp_slack=atof(_OPTION_));
     FLAG_OPTN(1, dna, \t\t\tsequences use DNA alphabet, alph_str = "DNA");
     FLAG_OPTN(1, protein, \t\tsequences use protein alphabet,
       alph_str = "PROTEIN");
     FLAG_OPTN(1, norc, \t\t\tonly allow sites given DNA strand,
       revcomp = FALSE);
     DATA_OPTN(1, nmotifs, <nmotifs>, \tmaximum number of motifs to find,
       nmotifs = atoi(_OPTION_));
     DATA_OPTN(1, mask, <mask>, \t\tword mask, mask = _OPTION_);
     DATA_OPTN(1, cons, <cons>, \t\tconsensus, start_word = _OPTION_);
     DATA_OPTN(1, mtype, <mtype>, \ttype of mask: sym|tri, cmtype = _OPTION_);
     DATA_OPTN(1, mctype, <mctype>, \tway to combine masks, cmctype = _OPTION_);
     DATA_OPTN(1, kmer, <kmer>, \t\tpreserve <kmer> frequencies when shuffling\n\t\t\t\t(default: 2), kmer = atoi(_OPTION_));
     DATA_OPTN(1, w, <w>, \t\tmotif width, w = atoi(_OPTION_));
     DATA_OPTN(1, minw, <minw>, \t\tminimum motif width,
	       min_w = atoi(_OPTION_));
     DATA_OPTN(1, maxw, <maxw>, \t\tmaximum motif width,
       max_w = atoi(_OPTION_));
     DATA_OPTN(1, k, <k>, \t\tkey width, k = atoi(_OPTION_));
     DATA_OPTN(1, mink, <mink>, \t\tminimum key width,
	       min_key = atoi(_OPTION_));
     DATA_OPTN(1, maxk, <maxk>, \t\tmaximum key width,
       max_key = atoi(_OPTION_));
     DATA_OPTN(1, nsites, <sites>, \tnumber of sites for each motif,
       _word_nsites=atof(_OPTION_));
     DATA_OPTN(1, wnsites, <wnsites>, \tweight on expected number of sites,
       wnsites=atof(_OPTION_));
     DATA_OPTN(1, bfile, <bfile>, \tname of background Markov model file,
       bfile = _OPTION_);
     DATA_OPTN(1, maxiter, <maxiter>, \tmaximum EM iterations to run,
  maxiter = atoi(_OPTION_));
     DATA_OPTN(1, distance, <distance>, \tEM convergence criterion,
       distance = atof(_OPTION_));
     DATA_OPTN(1, seed, <seed>, \t\tseed for random numbers in sampling,
       seed = atoi(_OPTION_));
     FLAG_OPTN(1, V, \t\t\tverbose mode, VERBOSE = TRUE);
     FLAG_OPTN(1, print_ll, \t\tprint log-likelihood during EM, PRINT_LL = TRUE);
     FLAG_OPTN(1, print_all, \t\tprint model stuff, PRINTALL = TRUE);
  )
#endif

  if (w != 0) {       /* w specified; set min_w and max_w */
    max_w = min_w = w;
  }
  if (k != 0) {       // k specified
    max_key = min_key = k;
  }

  if (cmtype) {
    if (strcmp(cmtype, "sym") == 0) {
      mtype = Sym;
    } else if (strcmp(cmtype, "tri") == 0) {
      mtype = Tri; 
    } else {
      die("Unknown mask type: %s\n", cmtype);
    }
  }
  if (cmctype) {
    if (strcmp(cmctype, "minp") == 0) {
      mctype = Minp;
    } else if (strcmp(cmctype, "minpop") == 0) {
      mctype = Minpop; 
    } else {
      die("Unknown mask combination type: %s\n", cmctype);
    }
  }

  // Set the objective function
  //OBJTYPE objfun = DSE;		/* type of objective function */
  //if (!obj) obj = "dse";
  if (!obj) obj = "de";		// Default objective funtion.
  OBJTYPE objfun;
  char *objfun_str = NULL;      // descriptive string

  /* get the objective function type */
  //if (!strcmp(obj, "se")) {
  //  objfun = SE;
  //  objfun_str = "Sequence Enrichment vs. background (se)";
  //} else if (!strcmp(obj, "dse")) {
  //  objfun = DSE;
  //  objfun_str = "Discriminative Sequence Enrichment (dse)";
  //} else if (!strcmp(obj, "ce")) {
  if (!strcmp(obj, "de")) {
    objfun = DE;
    objfun_str = "Differential Enrichment (de)";
  } else if (!strcmp(obj, "ce")) {
    objfun = CE;
    objfun_str = "Central Enrichment (ce)";
  //} else if (!strcmp(obj, "le")) {
  //  objfun = LE;
  //  objfun_str = "Local Enrichment (le)";
  // } else if (!strcmp(obj, "dle")) {
  //  objfun = DLE;
  //  objfun_str = "Discriminative Local Enrichment (dle)";
  } else {
    die("Unknown objective function type: %s. \n", obj);
  }
    
  /* set random number generator */
  srand48(seed);

  /* check the alphabet and set up default mappings and priors */
  if (!strcmp(alph_str, "DNA") || !strcmp(alph_str, "RNA")) {	/* DNA or RNA */
    alph = !strcmp(alph_str, "DNA") ? alph_dna() : alph_rna(); // builtin DNA or RNA alphabet
    ptype = Dirichlet;
    beta = 0.01;      	/* default b = 0.01 */
    map_type = Uni;
    map_scale = .5;    	/* default add .5 */
  } else {		/* PROTEIN */
    alph = alph_protein(); // builtin protein alphabet
    ptype = Dmix;
    beta = 0;
    map_type = Pam;
    map_scale = 120;   /* default PAM 120 */
  }

  /* read the sequences and set up globals */
  pos_dataset = read_seq_file(posfile, alph, revcomp, FALSE);
  if (!pos_dataset) exit(1);

  /* initialize the background model */
  init_meme_background(bfile, revcomp, pos_dataset, NULL, alph_str, markov_order, posfile);

  /* set up the sequence to theta mapping matrix for starts */
  pos_dataset->map = init_map(map_type, map_scale, alph, pos_dataset->back, FALSE);
  pos_dataset->lomap = init_map(map_type, map_scale, alph, pos_dataset->back, TRUE);

  /* get the name of the directory where MEME is installed */
  char *meme_directory = MEME_DIR;

  /* create the priors */
  if (ptype == Dmix || ptype == Mega || ptype == MegaP) {
    // make the name of the prior library
    if (!plib_name) {
      if (alph_is_builtin_protein(alph)) { // default mixture prior for proteins
        plib_name = make_path_to_file(get_meme_etc_dir(), PROTEIN_PLIB);
      } else {
        fprintf(
          stderr,
          "WARNING: When using DNA or a custom alphabet, "
          "and specifiying a prior type of\n"
          "'dmix', 'mega' or 'megap', a prior library must be provided.\n"
          "No prior library was provided, so a simple Dirichlet prior will be used.\n"
        );
        ptype = Dirichlet;
        if (beta <= 0) beta = 0.01; // default b = 0.01 for simple Dirichlet
      }
    }
  }
  if ((ptype == Mega || ptype == MegaP) && beta == -1) {
    beta = 5.0 * pos_dataset->wgt_total_res; // size of mega prior
  }
  PRIORS *priors = create_priors(ptype, beta, pos_dataset, plib_name);

  /* check weight on prior on nsites */
  if (wnsites >= 1 || wnsites < 0) {
    die("<wnsites> must be in range [0..1).\n");
  }

  /* initialize log and exp lookup tables */
  init_log();
  init_exp();

  // Set things in positive dataset.
  pos_dataset->maxiter = maxiter;
  pos_dataset->priors = priors;
  pos_dataset->wnsites = wnsites;
  pos_dataset->distance = distance;
  pos_dataset->objfun = objfun;
  pos_dataset->min_w = min_w;
  pos_dataset->max_w = max_w;
  pos_dataset->mask_type = mtype;
  pos_dataset->mctype = mctype;
  pos_dataset->min_key = min_key;
  pos_dataset->max_key = max_key;
  //pos_dataset->use_psp = use_psp;
  //pos_dataset->psp_slack = psp_slack;
  pos_dataset->meme_classic = FALSE;
  pos_dataset->seed = seed;
  pos_dataset->shuffle = kmer;
  pos_dataset->n_group[0] = pos_dataset->n_samples;
  pos_dataset->n_group[1] = 0;
  pos_dataset->n_group[2] = 0;
  set_seq_groups_to_include(pos_dataset, TRUE, FALSE, FALSE);

  // Get the negative sequences if file given and set up negative dataset.
  if (negfile) {
    neg_dataset = read_seq_file(negfile, alph, revcomp, FALSE);
  //} else if (objfun == DSE) {
  } else if (objfun == DE) {
    // Create negative dataset by shuffling positive dataset.
    // FIXME: input n_copies
    int n_copies = 1;
    fprintf(stderr, "Creating negative dataset...\n");
    neg_dataset = read_seq_file(posfile, alph, revcomp, TRUE);
    fprintf(stderr, "Done creating negative dataset...\n");
    // Note: don't allow kmer<2 or runs of Ns will be broken up in repeatmasked
    // sequences, messing up the statistics.
    if (kmer < 2 || kmer > 6) {
      fprintf(stderr, "-shuf <kmer> : <kmer> must be in the range [2,..,6].\n");
      exit(1);
    }
    shuffle_dataset_letters(neg_dataset, kmer, revcomp);
  }
  if (neg_dataset) {
    //init_meme_background(bfile, revcomp, neg_dataset);
    neg_dataset->alph = pos_dataset->alph;
    neg_dataset->map = pos_dataset->map;
    neg_dataset->lomap = pos_dataset->lomap;
    neg_dataset->priors = priors;
    dataset->min_nsites = 2;
    dataset->max_nsites = pos_dataset->n_samples;
    neg_dataset->wnsites = wnsites;
    neg_dataset->distance = distance;
    neg_dataset->objfun = objfun;
    neg_dataset->meme_classic = FALSE;
    neg_dataset->n_group[0] = neg_dataset->n_samples;
    neg_dataset->n_group[1] = 0;
    neg_dataset->n_group[2] = 0;
    set_seq_groups_to_include(neg_dataset, TRUE, FALSE, FALSE);
  }

  // Check that sequence lengths are OK.
  check_sequence_length_distribution(pos_dataset, neg_dataset);

  // FIXME: Print changeset.
  //system("csh -c 'set dir = ~/meme_hg/new-stats/src; hg log -l 1 $dir/new_starts.c | grep changeset: ; ls -l $dir/new_starts.c | colex 6 7 8 9'");

  // Create a model.
  MODEL *model = create_model(Zoops, pos_dataset->invcomp, max_w, pos_dataset->alph, pos_dataset->objfun);
  model->min_w = min_w;
  model->max_w = max_w;

  // Just run from consensus if requested.
  if (start_word) {
    fprintf(stderr, "Start word %s\n", start_word);
    //pos_dataset->use_psp = FALSE;
    run_em_from_word(model, pos_dataset, neg_dataset, start_word, _word_nsites, 0);
    fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);
    return(0); 
  }

  //
  // Find motif and erase loop.
  //
  for (imotif=0; imotif<nmotifs; imotif++) {

    // Search for most "enriched" starting points and run EM from best one.
    new_starts(model, pos_dataset, neg_dataset, mask);
    fprintf(stdout, "\nMOTIF %s\n", model->cons);
    print_theta(imotif+1, 1, model->nsites_dis, model->theta, model->w, model->logev, "", pos_dataset, stdout);
    fflush(stdout);

    // Erase the motif.
    if (imotif < nmotifs-1) {
      fprintf(stderr, "\nErasing motif from positive dataset (nsites %d)...\n\n", model->nsites_dis);
      //new_erase(pos_dataset, model);
      erase(pos_dataset, model);
//FIXME: erase negative or not; DREME does?  May be OK to do so when we pick threshold and nsites!
#ifdef FIXME
      if (1 && negfile) {
        neg_dataset->maxiter = 1;
	em(model, neg_dataset, pos_dataset, NULL);		// run for 1 iteration
	fprintf(stderr, "\nErasing motif from negative dataset (nsites %d)...\n", model->nsites_dis);
	new_erase(neg_dataset, model);
      }
      fprintf(stderr, "\n");
#endif
    }

  } // imotif


  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  // Free space.

  return(0);
} // main
#endif
