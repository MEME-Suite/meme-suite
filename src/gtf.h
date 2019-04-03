#ifndef GTF_H
#define GTF_H
#include "macros.h"

typedef enum {LONGPAP, LONGPAP_BED, LONGPAPMOUSE, LONGPAM, SHORT, CAGE, GENCODE, REFSEQ} GTF_TYPE;

typedef struct Gtf_entry_t {
  char *seqname;
  long start;
  long end;
  char *gene_id;
  char *gene_name;
  char *transcript_id;
  char *transcript_type;
  double expr;
} GTF_ENTRY_T;

// Free one GTF entry.
void free_gtf_entry(
  GTF_ENTRY_T *entry
);

#endif
