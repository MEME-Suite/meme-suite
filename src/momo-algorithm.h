#include "array-list.h"
#include "momo.h"

void create_motifs(MOMO_OPTIONS_T* options,
                   SUMMARY_T* summary,
                   SEQ_T** all_sequences,
                   int num_sequences);

// Structure for tracking momo command line algorithm.
typedef enum motifx_status {
  ACTIVE,
  INACTIVE,
  DELETED
} MOTIFX_STATUS_T;

typedef struct regexmotif {
  BOOLEAN_T* conserved;
  BOOLEAN_T* representation;
  ARRAYLST_T* residues;
}  REGEX_MOTIF_T;