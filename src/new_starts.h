#ifndef NEW_STARTS_H
#define NEW_STARTS_H

// struct for enrichment
typedef struct enrichment_stats {
  int count;                    // number of sequences with word
  int neg_count;                // number of negative sequences with word
  int last;                     // index of last sequence with word
  double log_pvalue;            // p-value of word
} ENRICHMENT_STATS;

//
// Functions
//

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

void get_start_from_mask_and_run_em(
  MODEL *model,			// the model to initialize and refine
  DATASET *pos_dataset,		// the (positive) sequences
  DATASET *neg_dataset,		// the negative sequences
  BOOLEAN use_psp,		// use word logp to initialize PSP
  char *start_word,		// use this word instead if not NULL
  char *mask			// word mask to use in start search
);

#endif
