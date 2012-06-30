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
#include "display_globals.h"
#include "linked-list.h"

#define HT_SIZE1 1000000

/* priors */
#define PROTEIN_PLIB "prior30.plib"
#define DNA_PLIB "dna.plib"

//FIXME
static BOOLEAN _new = TRUE;
static BOOLEAN _fast_fisher = FALSE;
static int _word_nsites = 100;

/*
  subroutines
*/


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
  int len			// (maximum) sequence length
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
  int max_rw = total_pos - w/2 - 1;	// only total_pos - w/2 possible sites
  for (rw=1; rw<=max_rw; rw++) {
    // Consider each possible region left boundary.
    int ctr = len/2; 
    int min_left = ctr - rw/2;		// FIXME: just do centered for now 
    int max_left = min_left;		// FIXME: just do centered for now
    int left;				// leftmost position where a site can start
    for (left=min_left; left<=max_left; left++) {
      // Consider each possible region left boundary.
      int min_right = left + rw - 1;	// FIXME: just do centered for now
      int max_right = min_right;	// FIXME: just do centered for now	
      int right;
      for (right=min_right; right<=max_right; right++) {
	// Get the cumulative region count and apply binomial test.
        // round the number of sites in the window down
	//int window_sites = (int) (left==right ? hist[left] : cum_hist[right] - cum_hist[left-1]);
	int window_sites = (int) (left==0 ? cum_hist[right] : cum_hist[right] - cum_hist[left-1]);
        // round the number of sites outside the window up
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
      } // loop over rightmost start position for sites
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
  int *position				// pointer to integer equal
					// to position in current sequence
) {

  HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
  if (! hte) {				// first time key seen;
    // Create a new entry in hash table with the list of positions of the word.
    LINKLST_T *value = linklst_create();
    linklst_push(position, value);	// push pointer to integer position
    hash_insert_str_value(key, value, ht);
  } else {				// key seen before
    // Add position to list for word.
    LINKLST_T *value = hash_get_entry_value(hte);
    linklst_push(position, value);	// push pointer to integer position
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
		1) s_ij : scale -log(p-value) linearly between 0.1 and 0.9
		2) z_ij = s_ij / (1 - s_ij)
		3) z_ij : renormalize to sum to 1 for each sequence X_i.
*/
/**********************************************************************/
void create_psp_log_p(
  HASH_TABLE ht,			// hash table of words
  DATASET *dataset, 			// sequence dataset to update
  char *mask				// word mask
) {

  BOOLEAN revcomp = (dataset->dna && dataset->invcomp);		// use both DNA strands
  // Create an index from the mask.
  int w = strlen(mask);
  int *key_indices = NULL;	// list of indices
  Resize(key_indices, w, int); 
  int w_key;			// number of "care" positions in mask
  int i;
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
  dataset->psp_w = w;

  // Add PSP to each sequence in dataset.
  SAMPLE **samples = dataset->samples;	// the sequence objects
  int n = dataset->n_samples;
  int seq_no;
  for (seq_no=0; seq_no<n; seq_no++) {	// for each sequence
    SAMPLE *s = samples[seq_no];	// the sequence object
    int len = s->length;		// sequence length
    if (dataset->invcomp) {
      if (s->psp_original) {		// free previous psp_original
        s->psp_original -= len;
        myfree(s->psp_original); 
      }
      s->psp_original = len + (double *) mymalloc((2*len+1) * (int) sizeof(double));
    } else {
      if (s->psp_original) myfree(s->psp_original); 
      s->psp_original = (double *) mymalloc((len+1) * (int) sizeof(double));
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
          rc_key[j] = comp_dna(*(rc-key_indices[j]));
        }
      }

      // Get the hash table entries for the keys and set psp[ii] to the maximum -log_pvalue.
      HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
      HASH_TABLE_ENTRY *rc_hte = rc_key ? hash_lookup_str(rc_key, ht) : NULL;
      ENRICHMENT_STATS *value = hte ? hash_get_entry_value(hte) : NULL;
      ENRICHMENT_STATS *rc_value = rc_hte ? hash_get_entry_value(rc_hte) : NULL;
      psp[ii] = value ? -(value->log_pvalue) : 0;
      if (rc_value && -(rc_value->log_pvalue) > psp[ii]) psp[ii] = -(rc_value->log_pvalue);

      // record min and max psp for normalization.
      if (psp[ii] < min_psp) min_psp = psp[ii];
      if (psp[ii] > max_psp) max_psp = psp[ii];
    } // for each position in sequence

    // Normalize the PSP to lie between 0.1 and 0.9 then convert to s_ij/(1-s_ij).
    double min = 0.1;
    double max = 0.9;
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
    psp[0] = 0;					// unused 
    for (ii=m; sum_psp && ii>0; ii--) {		// position in sequence
      psp[ii] = psp[ii-1]/sum_psp;
      if (dataset->invcomp) psp[-ii] = psp[ii];
    } // for each position in sequence
      
  } // for each sequence

  // Free space.
  myfree(key_indices);
  myfree(key);
  if (rc_key) myfree(rc_key);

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
  BOOLEAN revcomp = (dataset->dna && dataset->invcomp);		// use both DNA strands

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
            if (_new) {				// make rc_key
              char *rc = r+w-1;		// pointer to first character in rc sequence
              rc_key[j] = comp_dna(*(rc-key_indices[j]));
            }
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
	invcomp_dna(rc_key, w_key);
        if (strcmp(rc_key, key) < 0) key = rc_key;
      }

      //
      // update entry for key in hash table
      //
      update_differential_enrichment_entry(ht, key, s->not_o[ii], seq_no);

      // both strands with unsymmetrical mask
      if (_new && revcomp && !sym_mask) {
        update_differential_enrichment_entry(ht, rc_key, s->not_o[ii], seq_no);
      }
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

      // restore the key
      if (save_key) key = save_key;

    } // loop over words in sequence

    //
    // Special code for handling unsymmetrical mask when scanning both
    // DNA strands.
    //
    if (!_new && revcomp && !sym_mask) {
      // convert sequence in place to reverse complement
      invcomp_dna(seq, s->length);
      // loop over words in sequence
      int jj;
      for (ii=0,r=seq,jj=len-w; ii<m; ii++,r++,jj--) {	// position in rc sequence
	for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
	key[j] = '\0';
	// update entry for key in hash table
	update_differential_enrichment_entry(ht, key, s->not_o[jj], seq_no);
      } // loop over words in sequence
      // convert sequence in place to original strand
      invcomp_dna(seq, s->length);
    } // special code for unsymmetrical mask on both strands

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
	update_word_count_histograms

	For each word in a sequence, update that word's weighted
	positional occurrence histogram.

	The histogram is stored as a hash table indexed on position.
*/
/**********************************************************************/
void update_word_count_histograms(
  HASH_TABLE swp_ht,		// the hash table of word position lists (for current sequence)
  HASH_TABLE wch_ht, 		// the hash table of word count histograms (for all sequences)
  double *not_o, 		// probability positions not erased in current sequence
  char *alphabet,		// sequence alphabet
  int seqlen			// length of sequences
) {

  // Get the words in the current sequence.
  STRING_LIST_T *words = hash_get_keys(swp_ht);
  int n_words = get_num_strings(words);
  int w = strlen(get_nth_string(0, words));
  int i;
  for (i=0; i<n_words; i++) {
    // Get the next word.
    char *word = get_nth_string(i, words);

    // Skip words with ambigous characters.
    if (strspn(word, alphabet) != w) continue;

    // Get the entry for the word in sequence word position hash table.
    HASH_TABLE_ENTRY *hte1 = hash_lookup_str(word, swp_ht);

    // Get the positions of the word's occurrences in the sequence.
    LINKLST_T *positions = hash_get_entry_value(hte1);

    // Get the weighted sum of the occurrences.
    double sum = 0;
    LINK_T *node = linklst_first(positions);
    while (node) {
      int pos = *((int *)linklst_get(node));
      sum += not_o[pos];
      node = linklst_next(node);
    }

    //
    // Update word count histogram for this word with weighted counts at its positions.
    //

    // Get the entry for the word in the word count histogram hash table.
    HASH_TABLE_ENTRY *hte2 = hash_lookup_str(word, wch_ht);

    // Create the histogram if it doesn't exist.
    double *hist = NULL;
    if (hte2) {
      hist = hash_get_entry_value(hte2);
    } else {
      // Create histogram this word and add to word count histogram hash table.
      int j;
      Resize(hist, seqlen, double);
      for (j=0; j<seqlen; j++) hist[j] = 0;
      hash_insert_str_value(word, hist, wch_ht);
    }

    // Update the histogram.
    node = linklst_first(positions);
    while (node) {
      // Get position of next occurence occurrence of word.
      int pos = *((int *)linklst_get(node));	// position of occurrence of word
      double weight = not_o[pos];		// (erased) weight of occurrence
      hist[pos] += weight/sum;
      node = linklst_next(node);
    }

  } // loop over words in sequence

} // update_word_count_histograms


/**********************************************************************/
/*
	count_words_at_positions_both_strands

	Counts the number of times each masked word
	(and in the reverse complement DNA strands if requested
	in dataset object) occurs at each position in the sequences. 
	When a word occurs N times in a sequence, 1/N is added
	to each position where it occurs.  (Erasing is taken into
	account so the actual increment is: wgt_j/(sum_i wgt_i).)

	Returns a hash table (key, value), where "value" is an
	a histogram of weighted word counts stored as a HASH_TABLE
	object indexed by integer (position) key.
*/
/**********************************************************************/
static void count_words_at_positions_both_strands (
  DATASET *dataset,		// the sequences
  int w,			// width of word
  int w_key,			// width of masked word (# "care" positions in mask)
  int *key_indices, 		// list of "care" positions in mask
  BOOLEAN sym_mask,		// TRUE if mask symmetrical
  HASH_TABLE wch_ht		// the word count histogram hash table
) {
  int i, ii, j, k;
  BOOLEAN revcomp = (dataset->dna && dataset->invcomp);		// use both DNA strands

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

  // Create an array containing the integers from 0 to dataset>max_slength.
  int *range_list = NULL;
  Resize(range_list, dataset->max_slength+1, int);
  for (i=0; i<=dataset->max_slength; i++) range_list[i] = i;

  // loop over sequences
  for (seq_no=0; seq_no<n; seq_no++) {
    SAMPLE *s = samples[seq_no];// the sequence object
    char *seq = s->seq;		// ASCII sequence
    int len = s->length;	// sequence length
    int m = len - w + 1;	// # positions for word
    char *r;			// pointer to current word for speed
    char *end = NULL;		// pointer to character past end of word
    char save = '\0';		// character past end of word

    // Create a hash table for the current sequence's words.
    HASH_TABLE swp_ht = hash_create(len, linklst_destroy);

    // loop over words in sequence
    for (ii=0,r=seq; ii<m; ii++,r++) {	// position in sequence
      if (w_key < w) {			// use masked word as key
        if (revcomp && !sym_mask) {	// special treatment of both strands with unsymmetrical mask
          for (j=0; j<w_key; j++) {
            key[j] = *(r+key_indices[j]);	// make key
            if (_new) {				// make rc_key
              char *rc = r+w-1;		// pointer to first character in rc sequence
              rc_key[j] = comp_dna(*(rc-key_indices[j]));
            }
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
	invcomp_dna(rc_key, w_key);
        if (strcmp(rc_key, key) < 0) key = rc_key;
      }

      //
      // Update entry for key in the sequence hash table.
      //
      update_position_list(swp_ht, key, range_list+ii);

      // both strands with unsymmetrical mask
      if (_new && revcomp && !sym_mask) {
        update_position_list(swp_ht, rc_key, range_list+ii);
      }
        
      // restore character after word if whole word used as key
      if (end) *end = save;		// restore character

      // restore the key
      if (save_key) key = save_key;

    } // loop over words in sequence

    //
    // Special code for handling unsymmetrical mask when scanning both
    // DNA strands.
    //
    if (!_new && revcomp && !sym_mask) {
      // convert sequence in place to reverse complement
      invcomp_dna(seq, s->length);
      // loop over words in sequence
      int jj;
      for (ii=0,r=seq,jj=len-w; ii<m; ii++,r++,jj--) {	// position in rc sequence
	for (j=0; j<w_key; j++) key[j] = *(r+key_indices[j]);
	key[j] = '\0';
	// update entry for key in hash table
        update_position_list(swp_ht, key, range_list+jj);
      } // loop over words in sequence
      // convert sequence in place to original strand
      invcomp_dna(seq, s->length);
    } // special code for unsymmetrical mask on both strands

    // Add the normalized increments for each word to the count array (histogram)
    // in the hash table entry for that word.
    update_word_count_histograms(swp_ht, wch_ht, s->not_o, dataset->alphabet, dataset->max_slength);

    // Free the sequence word position hash table.
    hash_destroy(swp_ht);
  } // loop over sequences

  // Free stuff.
  myfree(range_list);
  if (save_key) myfree(save_key);
  if (revcomp) myfree(rc_key);

} // count_words_at_positions_both_strands


/**********************************************************************/
/*
	count_words_at_positions

	Counts the number of times each masked word
	(and in the reverse complement DNA strands if requested
	in dataset object) occurs at each position in the sequences. 
	When a word occurs N times in a sequence, 1/N is added
	to each position where it occurs.  (Erasing is taken into
	account so the actual increment is: wgt_j/(sum_i wgt_i).)

	Returns a hash table (key, value), where "value" is an
	ENRICHMENT_STATS object and contains the count of the
	masked word at each position in the sequences.
*/
/**********************************************************************/
static HASH_TABLE count_words_at_positions (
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

  // Count the times each (masked) word occurs at each position in the given sequences
  count_words_at_positions_both_strands(dataset, w, w_key, key_indices, sym_mask, ht);

  // free
  myfree(key_indices);	

  return(ht);
} // count_words_at_positions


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
  char *alphabet = pos_dataset->alphabet;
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
    double log_p = getLogFETPvalue(pos_count, npos, neg_count, nneg, _fast_fisher);
    pos_value->log_pvalue = log_p;		// save result in positive hash table entry

  } // loop over keys
  
  // free space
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

  // create a hash table to contain the (word, value) entries
  HASH_TABLE ht = hash_create(HT_SIZE1, free);

  // Count the number of times each (masked) word occurs at each position
  // in the positive sequences and create a histogram of the
  // (weighted) occurrences for each (masked) word.
  HASH_TABLE wch_ht = count_words_at_positions(pos_dataset, mask);

  //
  // Find the most significantly enriched region for each word
  // and store the log(p-value) in the hash table entry for the word.
  // Save the best entry and its log(p-value).
  //
  STRING_LIST_T *keys = hash_get_keys(wch_ht);	// the word keys
  int n_keys = get_num_strings(keys);		// number of keys
  int w_key = strlen(get_nth_string(0, keys));	// width of the word's key
  int w = strlen(mask);				// width of the word
  int len = pos_dataset->max_slength;		// length of the longest sequence
  char *alphabet = pos_dataset->alphabet;	// the sequence alphabet
  char *best_key = "";
  double best_log_pvalue = 0;

  for (i=0; i<n_keys; i++) {			// loop over masked words

    // get the next key
    char *key = get_nth_string(i, keys);

    // Get the word count histogram for this key.
    HASH_TABLE_ENTRY *hte1 = hash_lookup_str(key, wch_ht);
    double *hist = hash_get_entry_value(hte1);

    // Get the most enriched region.
    ENRICHMENT_STATS *value = get_most_enriched_region_from_histogram(hist, w, len);

    // Put result in (word, value) hash table entry for current key.
    hash_insert_str_value(key, value, ht);

//FIXME
//fprintf(stderr, "KEY %s first %d last %d inside %d outside %d p_succ %.5f log_p %.2e\n", 
 // key, value->first, value->last, value->count, value->neg_count, value->p_success, value->log_pvalue);
  } // loop over masked words
  
  // free space
  free_string_list(keys);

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
  int *count,				// number of sequences with best word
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
  for (i=0; i<n_keys; i++) {		// loop over keys
    // get the next key
    char *key = get_nth_string(i, keys);
    // get the entry
    HASH_TABLE_ENTRY *hte = hash_lookup_str(key, ht);
    // get the value
    ENRICHMENT_STATS *value = hash_get_entry_value(hte);
    // record the best entry and its log(p-value)
//FIXME
//printf("KEY %s first %d last %d p %.4f pos %d neg %d logp %.2e\n", key, value->first, value->last, value->p_success, value->count, value->neg_count, value->log_pvalue);
    if (best_log_pvalue == 0 || value->log_pvalue < best_log_pvalue) {
      best_key = key;
      best_log_pvalue = value->log_pvalue;
      best_count = value->count;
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
  *logp = best_log_pvalue;
  return(word);

} // get_best_word_from_hash_table


/**********************************************************************/
/*
        new_starts_one_mask

        Linear-time algorithm for chosing starting points for EM.

	Returns the hash table of scored words.
*/
/**********************************************************************/
HASH_TABLE new_starts_one_mask(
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
  if (obj_fun == SE) {		// sequence enrichment (vs background model)
    pos_words = differential_sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      NULL,			// no negative sequences 
      mask			// width and position of don't cares
    );
  } else if (obj_fun == DSE) {	// differential enrichment
    pos_words = differential_sequence_enrichment(
      pos_dataset,		// the (positive) sequences
      neg_dataset,  		// the negative sequences
      mask			// width and position of don't cares
    );
  } else if (obj_fun == LE) {	// local enrichment
    pos_words = local_enrichment(
      pos_dataset,		// the (positive) sequences
      NULL, 	 		// no negative sequences
      mask			// width and position of don't cares
    );
  }

  // Return.
  return(pos_words);
} // new_starts_one_mask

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
      for (w_key=min_key; w_key<=max_key; w_key++) {

	if (w<w_key) break;			// key too big

	// create space for mask
	mask = NULL;
	Resize(mask, w+1, char); 
	mask[w] = '\0';

	if (mtype == Sym) {			// symmetrical mask

	  // Create a mask: XXnnXX or XXnXnnXX
	  for (i=0; i<w; i++) mask[i] = 'n';
	  // put key positions at ends of mask 
	  for (i=0; i<w_key/2; i++) mask[i] = mask[w-i-1] = 'X';
	  // put remaining key position in center of mask
	  if (w_key % 2) mask[w/2] = 'X'; 
	  // put mask in list
	  add_string(mask, masks);

	} else if (mtype == Tri) {		// spaced triples

	  // Create masks with 1/3 of key positions at each end, 1/3
	  // together at each possible intermediate position: 
	  // eg: XXXXnnnXX, XXnXXnnXX, XXnnXXnXX, XXnnnXXXX
	  // Note: If scoring both DNA strands, best_score(mask) = best_score(reverse(mask))
	  // so only make 1/2 as many masks.
	  int end_size = w_key/3;			// number of X's at ends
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
      } // key width
    } // word width 
  }

  // Return.
  return(masks);

} // create_mask_list


/**********************************************************************/
/*
	run_em_from_masked_word

	Returns the final model.
*/
/**********************************************************************/
static void run_em_from_masked_word(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the positive sequences
  DATASET *neg_dataset,		// the negative sequences
  HASH_TABLE pos_words,		// hash table of (masked) word counts
  char *start_word,		// use this word instead if not NULL
  char *mask			// word mask
) {

  // Get information from best hash table.
  char *key;
  int pos_count;
  double logp = 0;
  char *word;

  // Just use start word if given, otherwise find best word.
  if (start_word) {
    word = start_word;
    pos_count = _word_nsites;
  } else {
    word = get_best_word_from_hash_table(pos_words, mask, &key, &pos_count, &logp);
  }

  // Create PSP from the hash table.
  if (pos_dataset->use_psp) create_psp_log_p(pos_words, pos_dataset, mask);

  // Create a starting point object from the best word.
  int w = strlen(mask); 
  char *e_cons = NULL;
  Resize(e_cons, w, char);
  seq2r(e_cons, word, w);
  S_POINT sp;
  sp.score = sp.sig = logp;
  sp.iseq = sp.ioff = 0;
  sp.w0 = w;
  sp.nsites0 = sp.wgt_nsites = pos_count; 
  sp.e_cons0 = e_cons;
  sp.cons0 = word;
  sp.seed_heap = NULL;
  sp.evaluate = FALSE;

  if (!NO_STATUS) {
    fprintf(stderr, "Initializing model (%s %d)...\n", word, pos_count);
  }
  BOOLEAN ok = init_model(&sp, model, pos_dataset, 1);

  // run EM
  em(model, pos_dataset, neg_dataset);
  if (!NO_STATUS) {
    fprintf(stderr, "\nMOTIF %s nsites %d E-value %.2e\n\n", model->cons, model->nsites_dis, exp(model->logev));
  }

} // run_em_from_masked_word 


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

  BOOLEAN revcomp = (dataset->dna && dataset->invcomp);		// use both DNA strands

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
      s->psp_original = (double *) mymalloc((len) * (int) sizeof(double));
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
           rc_key[j] = comp_dna(*(rc-key_indices[j]));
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

  BOOLEAN revcomp = (pos_dataset->dna && pos_dataset->invcomp);
  double best_logev = BIG;
  MODEL *best_model = create_model(Zoops, model->invcomp, model->max_w, pos_dataset->alength);
  copy_model(model, best_model, pos_dataset->alength);

  // Just run EM from given mask if not NULL.
  if (mask) get_start_from_mask_and_run_em(model, pos_dataset, neg_dataset, NULL, mask);

  // Find the best starting point for each width and run EM from it.
  int w;
  int min_w = pos_dataset->min_w;
  int max_w = pos_dataset->max_w;
  int min_key = pos_dataset->min_key;
  int max_key = pos_dataset->max_key;
  MASK_TYPE mtype = pos_dataset->mask_type;
  for (w=min_w; w<=max_w; w++) {

    // Create a list of word masks of current length.
    STRING_LIST_T *masks = create_mask_list(NULL, mtype, w, w, min_key, max_key, revcomp);
    int n_masks = get_num_strings(masks);

    //
    // Count all masked words in positive (and negative) dataset(s) and compute
    // get their enrichment according to the current objective function.
    //
    int i;
    for (i=0; i < n_masks; i++) {	// for each mask

      // Score words in positive dataset.
      mask = get_nth_string(i, masks);

      get_start_from_mask_and_run_em(model, pos_dataset, neg_dataset, NULL, mask);

      // Save best model.
      if (model->logev < best_logev) {
	best_logev = model->logev;
        SWAP(MODEL*, model, best_model);
      }

    } // for each mask

    // free space
    free_string_list(masks);

  } // loop over width

  // Return the best model.
  copy_model(best_model, model, pos_dataset->alength);
} // new_starts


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
  char *key; 
  int pos_count; 
  double logp;
  HASH_TABLE pos_words = NULL;

  // Score words in positive dataset using the mask.
  if (! start_word) {
    //FIXME
    fprintf(stderr, "w = %d mask = %s\n", (int) strlen(mask), mask);
    pos_words = new_starts_one_mask(pos_dataset, neg_dataset, mask);
  }

  // Minpop: add new logp to evolving position-specific prior.
  if (pos_dataset->mctype == Minpop) {	// sum -logp for each position in dataset to combine scores
    die("Mask combination type Minpop not yet supported.");
  } else if (pos_dataset->mctype == Minp) {	// save hash table with best masked word
    // Nothing to do.
  } else {
    die("Unknown mctype: %d\n", pos_dataset->mctype);
  }

  // Run EM starting from the best word found.
  run_em_from_masked_word(model, pos_dataset, neg_dataset, pos_words, start_word, mask);

  // Free space;
  if (pos_words) hash_destroy(pos_words);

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
  char *alphabet;		// sequence alphabet
  int alength;			// length of alphabet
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
  char *alph = "DNA";	/* default alphabet IUPAC protein 1-letter */
  MASK_TYPE mtype = Tri;// Default: spaced triples
  char *cmtype = NULL;	// input string for mtype
  int mctype = Minp;	// Default: masked word of given width with min. p-value
  char *cmctype = NULL;	// input string for mctype
  int w = 0;		/* width of motifs */
  int min_w = MIN_W;	/* minimum W0 to try */
  int max_w = MAX_W;	/* maximum W0 to try */
  int k = 0;		// width of keys
  int min_key = 5;	// minimum key width to try 
  int max_key = 7;	// maximum key width to try 
  int seed = 0;		/* random number seed */
  BOOLEAN revcomp = TRUE;	/* use reverse complement strand of DNA */
  static double distance = 1e-5;  /* squared euclidean distance for convergence */
  char *mask = NULL;
  static int nmotifs = 1;   /* number of motifs to find */
  static int maxiter = 50;        /* max number iterations of EM on best start */
  static char *obj = NULL;
  static BOOLEAN use_psp = TRUE;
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
     DATA_OPTN(1, f, ev|se|dse|le|dle, \tmotif objective function, obj = _OPTION_);
     FLAG_OPTN(1, no_psp, \t\tdo not create PSP from word logp, use_psp = FALSE);
     FLAG_OPTN(1, new, \t\t\tuse fast method, _new = TRUE);
     FLAG_OPTN(1, fast_fisher, \t\tuse fast method, _fast_fisher = TRUE);
     FLAG_OPTN(1, dna, \t\t\tsequences use DNA alphabet, alph = "DNA");
     FLAG_OPTN(1, protein, \t\tsequences use protein alphabet,
       alph = "PROTEIN");
     FLAG_OPTN(1, norc, \t\t\tonly allow sites given DNA strand,
       revcomp = FALSE);
     DATA_OPTN(1, nmotifs, <nmotifs>, \tmaximum number of motifs to find,
       nmotifs = atoi(_OPTION_));
     DATA_OPTN(1, mask, <mask>, \t\tword mask, mask = _OPTION_);
     DATA_OPTN(1, cons, <cons>, \t\tconsensus, start_word = _OPTION_);
     DATA_OPTN(1, mtype, <mtype>, \ttype of mask, cmtype = _OPTION_);
     DATA_OPTN(1, mctype, <mctype>, \tway to combine masks, cmctype = _OPTION_);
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
     FLAG_OPTN(1, print_ll, \t\tprint log-likelihood during EM,
       PRINT_LL = TRUE);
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
  OBJTYPE objfun;               /* type of objective function */
  if (!obj) {
    if (negfile) {
      objfun = DSE;
    } else {
      objfun = SE;
    }
  }

  /* get the objective function type */
  char *objfun_str = NULL;      // descriptive string
  if (!strcmp(obj, "se")) {
    objfun = SE;
    objfun_str = "Sequence Enrichment vs. background (se)";
  } else if (!strcmp(obj, "dse")) {
    objfun = DSE;
    objfun_str = "Discriminative Sequence Enrichment (dse)";
  } else if (!strcmp(obj, "le")) {
    objfun = LE;
    objfun_str = "Local Enrichment (le)";
  } else if (!strcmp(obj, "dle")) {
    objfun = DLE;
    objfun_str = "Discriminative Local Enrichment (dle)";
  } else {
    printf("Unknown objective function type: %s. \n", obj); exit(1);
  }
    
  /* set random number generator */
  srand48(seed);

  /* check the alphabet and set up default mappings and priors */
  if (!strcmp(alph, "DNA")) {	/* DNA */
    alphabet = DNA0;
    ptype = Dirichlet;
    beta = 0.01;      /* default b = 0.01 */
    map_type = Uni;
    map_scale = .5;    /* default add .5 */
  } else {			/* PROTEIN */
    alphabet = PROTEIN0;
    ptype = Dmix;
    beta = 0;
    map_type = Pam;
    map_scale = 120;   /* default PAM 120 */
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

  /* set up the sequence to theta mapping matrix for starts */
  pos_dataset->map = init_map(map_type, map_scale, alength, pos_dataset->back, FALSE);
  pos_dataset->lomap = init_map(map_type, map_scale, alength, pos_dataset->back, TRUE);

  /* get the name of the directory where MEME is installed */
  char *meme_directory = MEME_DIR;

  /* create the priors */
  if (ptype == Dmix || ptype == Mega || ptype == MegaP) {
    /* make the name of the prior library */
    if (!plib_name) {
      char *tmp1, *tmp2;
      if (!strcmp(alphabet, PROTEIN0)) {
        plib_name = PROTEIN_PLIB; /* default mixture prior for proteins */
      } else {
        plib_name = DNA_PLIB;   /* default mixture prior for DNA */
      }
      /* prepend meme_directory to file name */
      Strcat(tmp1, meme_directory, "/etc/");
      Strcat(tmp2, tmp1, plib_name);
      plib_name = tmp2;
    }
  }
  PRIORS *priors = create_priors(ptype, beta, pos_dataset, plib_name);

  /* check weight on prior on nsites */
  if (wnsites >= 1 || wnsites < 0) {
    fprintf(stderr, "<wnsites> must be in range [0..1).\n"); exit(1);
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
  pos_dataset->use_psp = use_psp;
  pos_dataset->meme_classic = FALSE;
  // Create a sequence length histogram for speed.
  pos_dataset->seq_len_hist = create_seq_length_hist(pos_dataset);

  // Get the negative sequences if file given and set up negative dataset.
  if (negfile) {
    neg_dataset = read_seq_file(negfile, alphabet, revcomp, 1);
  } else if (objfun == DSE) {
    // Create negative dataset by shuffling positive dataset.
    // FIXME: input n_copies
    int n_copies = 1;
    // FIXME: k-mer size to preserve
    int kmer = 2;
    fprintf(stderr, "Creating negative dataset...\n");
    neg_dataset = create_shuffled_dataset(pos_dataset, kmer, n_copies, seed);
    fprintf(stderr, "Done creating negative dataset...\n");
  }
  if (neg_dataset) {
    //init_meme_background(bfile, revcomp, neg_dataset);
    neg_dataset->dna = pos_dataset->dna;
    neg_dataset->map = pos_dataset->map;
    neg_dataset->lomap = pos_dataset->lomap;
    neg_dataset->priors = priors;
    neg_dataset->wnsites = wnsites;
    neg_dataset->distance = distance;
    neg_dataset->objfun = objfun;
    neg_dataset->meme_classic = FALSE;
  }

  // FIXME: check that sequence lengths are compatible (all same?)

  // FIXME: Print changeset.
  system("csh -c 'set dir = ~/meme_hg/new-stats/src; hg log -l 1 $dir/new_starts.c | grep changeset: ; ls -l $dir/new_starts.c | colex 6 7 8 9'");

  // Create a model.
  MODEL *model = create_model(Zoops, pos_dataset->invcomp, max_w, pos_dataset->alength);
  model->min_w = min_w;
  model->max_w = max_w;
  model->min_nsites = 2;
  model->max_nsites = pos_dataset->n_samples;

  // FIXME: for testing -- run EM from single word input by user
  // Just run from consensus if requested.
  if (start_word) {
    run_em_from_masked_word(model, pos_dataset, neg_dataset, NULL, start_word, NULL);
    fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);
    return(0); 
  }

  // FIXME
  for (imotif=0; imotif<nmotifs; imotif++) {

    // Search for most "enriched" starting points and run EM from best one.
    new_starts(model, pos_dataset, neg_dataset, mask);
    fprintf(stdout, "\nMOTIF %s\n", model->cons);
    print_theta(imotif+1, 1, model->nsites_dis, model->theta, model->w, model->logev, "", pos_dataset, stdout);
    fflush(stdout);

    // Erase the motif.
    if (imotif < nmotifs-1) {
      fprintf(stderr, "\nErasing motif from positive dataset (nsites %d)...\n\n", model->nsites_dis);
      new_erase(pos_dataset, model);
//FIXME: erase negative or not; DREME does?  May be OK to do so when we pick threshold and nsites!
      if (1 && negfile) {
        neg_dataset->maxiter = 1;
	em(model, neg_dataset, pos_dataset);		// run for 1 iteration
	fprintf(stderr, "\nErasing motif from negative dataset (nsites %d)...\n", model->nsites_dis);
	new_erase(neg_dataset, model);
      }
      fprintf(stderr, "\n");
    }

  } // imotif


  /* display elapsed time */
  fprintf(outfile, "\n\n\nTime %5.2f secs.\n\n", myclock()/1E6);

  // Free space.
  myfree(pos_dataset->seq_len_hist->entries);
  myfree(pos_dataset->seq_len_hist);

  return(0);
} // main
#endif
