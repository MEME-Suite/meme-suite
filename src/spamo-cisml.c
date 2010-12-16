
#include <string.h>

#include "cisml-sax.h"
#include "motif.h"
#include "red-black-tree.h"
#include "spamo-cisml.h"
#include "spamo-output.h"
#include "utils.h"

typedef struct PRIMARY_LOADER PRIMARY_LOADER_T;
struct PRIMARY_LOADER {
  MOTIF_T *motif;
  int margin;
  RBTREE_T *sequences;
  SEQUENCE_T *current_sequence;
  double current_score;
  BOOLEAN_T in_motif;
  int *hits;
  int hits_size;
  int hit_count;
  double score_threshold;
};

typedef struct SECONDARY_LOADER SECONDARY_LOADER_T;
struct SECONDARY_LOADER {
  BOOLEAN_T output_sequences;
  char *output_directory;
  int margin;
  int bin;
  double significant_pvalue;
  RBTREE_T *sequences;
  SEQUENCE_T *current_sequence;
  MOTIF_T *primary_motif;
  int primary_lpos;
  int primary_rpos;
  int primary_rc;
  RBTREE_T *secondary_motifs;
  SECONDARY_MOTIF_T *secondary_motif;
  int *secondary_matches;
  int *secondary_pos;
  double secondary_score;
  int *hits;
  int hits_size;
  int hit_count;
  double score_threshold;
};

//parsing functions for reading the CISML file

void motif_primary(void *ctx, char *accession, char *name, char *db, char *lsId, double *pvalue, double *score) {
  PRIMARY_LOADER_T *loader = (PRIMARY_LOADER_T*)ctx;
  loader->in_motif = (strcmp(get_motif_id(loader->motif), accession) == 0);
}

void sequence_primary(void *ctx, char *accession, char *name, char *db, char *lsId, double *score, double *pvalue, long *length) {
  PRIMARY_LOADER_T *loader = (PRIMARY_LOADER_T*)ctx;
  if (!(loader->in_motif)) {
    loader->current_sequence = NULL;
  } else {
    RBNODE_T *node = rbtree_lookup(loader->sequences, name, FALSE, NULL);
    if (node) {
      loader->current_sequence = rbtree_value(node);
      if (loader->current_sequence->primary_match) die("Already seen this sequence! We can't process this information "
          "because the scoring information from the previous sighting has already been discarded.\n");
      loader->current_score = 0; // reset the current score
      loader->hit_count = 0; //reset the hit count
    } else {
      loader->current_sequence = NULL;
    }
  }
}

void match_primary(void *ctx, long start, long stop, double *score, double *pvalue, char *clusterId) {
  PRIMARY_LOADER_T *loader = (PRIMARY_LOADER_T*)ctx;
  int lpos, rpos, rc;
  //check we're actually loading data
  if (loader->current_sequence == NULL) return;
  //check that this match is worth investigating further
  if (score == NULL) return;
  if (start <= 0 || stop <= 0) {
    die("Expected start and stop fields in cisml to be 1 or larger.\n");
  }
  if (start < stop) {
    lpos = start;
    rpos = stop;
    rc = FALSE;
  } else {
    lpos = stop;
    rpos = start;
    rc = TRUE;
  }
  //check that gap makes sense
  if ((rpos - lpos + 1) != get_motif_length(loader->motif)) {
    die("Motif %s has length %d but a match in a CISML file had a start of %ld and stop of %ld which evaluates to a length of %d\n", 
        get_motif_id(loader->motif), get_motif_length(loader->motif), start, stop, (rpos - lpos + 1) );
  }
  //check left margin
  // For example if we had a margin of 1 then the primary motif must start at 
  // 2 or larger which would allow a secondary motif of length 1 to fit at 
  // position 1
  if (lpos <= loader->margin) return;
  //check right margin
  // For example if we had a sequence of length 5 and a margin of 1 then the 
  // primary motif must finish at 4 or smaller which would allow a secondary 
  // motif of length 1 to fit at position 5
  if (rpos > (loader->current_sequence->length - loader->margin)) return;
  //now see if our existing best match is worse than this one
  if (loader->hit_count == 0 || *score > loader->current_score) {
    loader->current_score = *score;
    loader->hit_count = 1;
    loader->hits[0] = (rc ? -lpos : lpos);
  } else if (*score == loader->current_score) {
    if (loader->hit_count >= loader->hits_size) {
      loader->hits_size = loader->hit_count + 10;
      loader->hits = mm_realloc(loader->hits, sizeof(int) * loader->hits_size);
    }
    loader->hits[loader->hit_count++] = (rc ? -lpos : lpos);
  }
}

void sequence_end_primary(void *ctx) {
  PRIMARY_LOADER_T *loader = (PRIMARY_LOADER_T*)ctx;
  int match;
  //check we're actually loading data
  if (loader->current_sequence == NULL) return;
  if (loader->hit_count == 0 || loader->current_score < loader->score_threshold) {
    match = 0;
  } else if (loader->hit_count == 1) {
    match = loader->hits[0];
  } else {
    //we had multiple matches at the best score so pick one at random
    match = loader->hits[(int)(loader->hit_count * ((double)rand()/RAND_MAX))];
  }
  loader->current_sequence->primary_match = match;
}

void load_spamo_primary(const char *file, int margin, double score_threshold, RBTREE_T *sequences, MOTIF_T *motif) {
  CISML_CALLBACKS_T callbacks;
  PRIMARY_LOADER_T data;
  memset(&callbacks, 0, sizeof(CISML_CALLBACKS_T));
  callbacks.start_pattern = motif_primary;
  callbacks.start_scanned_sequence = sequence_primary;
  callbacks.start_matched_element = match_primary;
  callbacks.end_scanned_sequence = sequence_end_primary;
  data.motif = motif;
  data.margin = margin;
  data.sequences = sequences;
  data.current_sequence = NULL;
  data.in_motif = FALSE;
  data.hits_size = 10;
  data.hits = mm_malloc(sizeof(int) * data.hits_size);
  data.hit_count = 0;
  data.score_threshold = score_threshold;
  parse_cisml(&callbacks, &data, file);
  free(data.hits);
}



void motif_secondary(void *ctx, char *accession, char *name, char *db, char *lsId, double *pvalue, double *score) {
  SECONDARY_LOADER_T *loader = (SECONDARY_LOADER_T*)ctx;
  RBNODE_T *node;
  int i, seq_count;
  node = rbtree_lookup(loader->secondary_motifs, accession, FALSE, NULL);
  if (node != NULL) {
    loader->secondary_motif = (SECONDARY_MOTIF_T*)rbtree_value(node);
    if (!(loader->secondary_motif->loaded)) {
      seq_count = rbtree_size(loader->sequences);
      for (i = 0; i < seq_count; ++i) loader->secondary_matches[i] = 0;
    } else {
      die("Already seen CISML data for this motif!");
    }
  } else {
    loader->secondary_motif = NULL;
  }
}

void sequence_secondary(void *ctx, char *accession, char *name, char *db, char *lsId, double *score, double *pvalue, long *length) {
  SECONDARY_LOADER_T *loader = (SECONDARY_LOADER_T*)ctx;
  RBNODE_T *node;
  if (loader->secondary_motif == NULL) return;
  node = rbtree_lookup(loader->sequences, accession, FALSE, NULL);
  if (node != NULL) {
    loader->current_sequence = (SEQUENCE_T*)rbtree_value(node);
    loader->primary_rc = (loader->current_sequence->primary_match < 0);
    loader->primary_lpos = (loader->primary_rc ? -(loader->current_sequence->primary_match) : loader->current_sequence->primary_match);
    loader->primary_rpos = loader->primary_lpos + get_motif_length(loader->primary_motif) - 1;
    loader->secondary_pos = (loader->secondary_matches)+(loader->current_sequence->index);
    if (*(loader->secondary_pos) != 0) {
      die("Already seen this sequence!");
    }
    loader->secondary_score = 0;
    loader->hit_count = 0;
  } else {
    loader->secondary_pos = NULL;
  }
}

void match_secondary(void *ctx, long start, long stop, double *score, double *pvalue, char *clusterId) {
  SECONDARY_LOADER_T *loader = (SECONDARY_LOADER_T*)ctx;
  int lpos, rpos, rc, relative_position, match;
  //check if we're loading this match
  if (loader->secondary_pos == NULL) return;
  //check if this match has enough information to be considered
  if (score == NULL) return;
  //check to see if the existing match is better
  if (loader->hit_count > 0 && loader->secondary_score > *score) return;
  //convert the coordinates of the match into easier to use ones
  if (start <= 0 || stop <= 0) {
    die("Expected start and stop fields in cisml to be 1 or larger.\n");
  }
  if (start < stop) {
    lpos = start;
    rpos = stop;
    rc = FALSE;
  } else {
    lpos = stop;
    rpos = start;
    rc = TRUE;
  }
  //check that gap makes sense
  if ((rpos - lpos + 1) != get_motif_length(loader->secondary_motif->motif)) {
    die("Motif %s has length %d but a match in a CISML file had a start of %ld and stop of %ld which evaluates to a length of %d\n", 
        get_motif_id(loader->secondary_motif->motif), get_motif_length(loader->secondary_motif->motif), start, stop, (rpos - lpos + 1) );
  }
  //check for overlap with the primary match
  //and that the secondary motif fits within the margin
  if (rpos < loader->primary_lpos) { // left side (upstream)
    if ((loader->primary_lpos - lpos) > loader->margin) return;//outside margin    
  } else if (lpos > loader->primary_rpos) { // right side (downstream)
    if ((rpos - loader->primary_rpos) > loader->margin) return;//outside margin
  } else {
    return;//overlap
  }
  //match seems valid and better than anything we've seen previous so update
  //note that stored position is relative to the start of the margin, as if
  //this was scored on a trimmed sequence indexing from 1 
  //this has the advantage that we only need the width of the primary
  //motif and the size of the margin to calculate the offset
  relative_position = lpos - (loader->primary_lpos - loader->margin) + 1;
  //now make the scale pos/neg dependent on if the match is with a
  //reverse complement
  match = (rc ? -relative_position : relative_position);
  if (loader->hit_count == 0 || loader->secondary_score > *score) {
    loader->secondary_score = *score;
    loader->hit_count = 1;
    loader->hits[0] = match;
  } else if (loader->secondary_score == *score) {
    if (loader->hit_count >= loader->hits_size) {
      loader->hits_size = loader->hit_count + 10;
      loader->hits = mm_realloc(loader->hits, sizeof(int) * loader->hits_size);
    }
    loader->hits[loader->hit_count++] = match;
  }
}

void sequence_end_secondary(void *ctx) {
  SECONDARY_LOADER_T *loader = (SECONDARY_LOADER_T*)ctx;
  int match;
  //check we're actually loading data
  if (loader->secondary_pos == NULL) return;
  if (loader->hit_count == 0 || loader->secondary_score < loader->score_threshold) {
    match = 0;
  } else if (loader->hit_count == 1) {
    match = loader->hits[0];
  } else {
    //we had multiple matches at the best score so pick one at random
    match = loader->hits[(int)(loader->hit_count * ((double)rand()/RAND_MAX))];
  }
  *(loader->secondary_pos) = match;
}

void motif_end_secondary(void *ctx) {
  SECONDARY_LOADER_T *loader = (SECONDARY_LOADER_T*)ctx;
  if (loader->secondary_motif == NULL) return;
  // process matches
  process_matches(loader->margin, loader->bin, loader->significant_pvalue, 
      loader->primary_motif, loader->secondary_motifs, loader->sequences, loader->secondary_motif, loader->secondary_matches);
  // dump sequences (if requested)
  if (loader->output_sequences && loader->secondary_motif->sig_count > 0) {
    output_sequence_matches(loader->output_directory, loader->margin, loader->sequences, 
        loader->primary_motif, loader->secondary_motif, loader->secondary_matches);
  }
}

void load_spamo_secondary(
    const char *file, int margin, double score_threshold, int bin, double sigthresh, 
    BOOLEAN_T output_sequences, char *output_directory, RBTREE_T *sequences, 
    MOTIF_T *primary_motif, RBTREE_T *secondary_motifs
  ) {
  CISML_CALLBACKS_T callbacks;
  SECONDARY_LOADER_T data;
  memset(&callbacks, 0, sizeof(CISML_CALLBACKS_T));
  callbacks.start_pattern = motif_secondary;
  callbacks.start_scanned_sequence = sequence_secondary;
  callbacks.start_matched_element = match_secondary;
  callbacks.end_scanned_sequence = sequence_end_secondary;
  callbacks.end_pattern = motif_end_secondary;
  data.output_sequences = output_sequences;
  data.output_directory = output_directory;
  data.margin = margin;
  data.bin = bin;
  data.significant_pvalue = sigthresh;
  data.sequences = sequences;
  data.primary_motif = primary_motif;
  data.primary_lpos = 0;
  data.primary_rpos = 0;
  data.primary_rc = FALSE;
  data.secondary_motifs = secondary_motifs;
  data.secondary_motif = NULL;
  data.secondary_matches = mm_malloc(sizeof(int) * rbtree_size(sequences));
  data.secondary_pos = NULL;
  data.hits_size = 10;
  data.hits = mm_malloc(sizeof(int) * data.hits_size);
  data.hit_count = 0;
  data.score_threshold = score_threshold;
  parse_cisml(&callbacks, &data, file);
  free(data.secondary_matches);
}
