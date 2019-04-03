/****************************************************************************
 * FILE: gtf.c
 * AUTHOR: Timothy L. Bailey
 * CREATE DATE: 3/28/19
 * COPYRIGHT: 2019 UNR
 ****************************************************************************/
#include "gtf.h"

// Free one GTF entry.
void free_gtf_entry(
  GTF_ENTRY_T *entry
) {
  if (entry) {
    myfree(entry->seqname);
    myfree(entry->gene_id);
    myfree(entry->gene_name);
    myfree(entry->transcript_id);
    myfree(entry->transcript_type);
    myfree(entry);
  }
} // free_gtf_entry
