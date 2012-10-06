#ifndef NEW_STARTS_H
#define NEW_STARTS_H

//
// struct for enrichment statistics
//
typedef struct enrichment_stats {
  int count;                    // DSE: number of sequences with word/motif
				// LE:  number of sites in window
  int neg_count;                // DSE: number of negative sequences with word/motif
				// LE:  number of sites outside window
  int last;                     // DSE: index of last sequence with word/motif
				// LE:  last position in window
  int first;			// LE:  first position in window
  double p_success;		// LE:  prior on success (site in window)
  double log_pvalue;            // p-value of word/motif
} ENRICHMENT_STATS;

//
// Functions
//

void set_n_mult_tests(int n);
double get_n_mult_tests();
void increment_n_mult_tests();

STRING_LIST_T *create_mask_list(
  char *mask,                   // use just this mask if not NULL
  MASK_TYPE mtype,              // type of mask:
  int min_w,                    // minimum word length
  int max_w,                    // maximum word length
  int min_key,                  // mininum key length
  int max_key,                  // maximum key length
  BOOLEAN revcomp               // TRUE if scoring both DNA strands
);

HIST *create_seq_length_hist (
  DATASET *dataset                      // sequence dataset
);

void get_start_from_masks_and_run_em(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,		// the negative sequences
  char *start_word,		// use this word instead if not NULL
  STRING_LIST_T *masks		// word mask to use in start search
);

void get_start_from_mask_and_run_em(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,		// the negative sequences
  char *start_word,		// use this word instead if not NULL
  char *mask			// word mask to use in start search
);

ENRICHMENT_STATS *get_most_enriched_region_from_histogram(
  double *hist,			// site count histogram
  int w,			// width of motif
  int len,  			// (maximum) sequence length
  BOOLEAN central		// just consider central regions if TRUE
);

BOOLEAN check_sequence_length_distribution(
  DATASET *pos_dataset,
  DATASET *neg_dataset
);

#endif
