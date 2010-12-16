#ifndef SPAMO_MATCHES_H
#define SPAMO_MATCHES_H

#include "red-black-tree.h"
#include "linked-list.h"
#include "motif.h"

typedef struct SEQUENCE SEQUENCE_T;
typedef struct SPACING SPACING_T;
typedef struct SIGSPACE SIGSPACE_T;
typedef struct SECONDARY_MOTIF SECONDARY_MOTIF_T;
typedef struct GROUPED_MOTIF GROUPED_MOTIF_T;

#define SAME 0
#define OPPO 1
#define LEFT 0
#define RIGHT 2

#define STRAND(quad) ((quad) & OPPO)
#define SIDE(quad) ((quad) & RIGHT)

/*
 * To conserve space the different values have the following meanings:
 * 0            : there is no match
 * value > 0    : there is a match on the positive strand at value
 * value < 0    : there is a match on the negative strand at abs(value)
 */

struct SEQUENCE {
  int index;
  int length;
  char *data;
  char *name;
  int primary_match;
};

struct SPACING {
  int *bins;
  double *pvalues;
};

struct SIGSPACE {
  double pvalue;
  int bin;
  int quad;
};

struct SECONDARY_MOTIF {
  MOTIF_T *motif;
  BOOLEAN_T loaded;
  SPACING_T spacings[4];
  int total_spacings;
  int max_in_one_bin;
  SIGSPACE_T *sigs; //significant spacings
  int sig_count;
  int *seqs;       // the ids of the best sequences
  int seq_count;
};

struct GROUPED_MOTIF {
  SECONDARY_MOTIF_T *best;
  LINKLST_T *others;
};

SECONDARY_MOTIF_T* create_secondary_motif(int margin, int bin, MOTIF_T *motif);
void destroy_secondary_motif(void *);
GROUPED_MOTIF_T* create_grouped_motif(SECONDARY_MOTIF_T* best);
void destroy_grouped_motif(void *p);

void process_matches(
  int margin, 
  int bin, 
  double significance_threshold, 
  MOTIF_T *primary_motif, 
  RBTREE_T *secondary_motifs,
  RBTREE_T *sequences,
  SECONDARY_MOTIF_T *secondary_motif,
  int *secondary_matches
);

#endif
