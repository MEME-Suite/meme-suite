/****************************************************************************
 * FILE: bed.c
 * AUTHOR: Timothy L. Bailey
 * CREATE DATE: 3/28/19
 * COPYRIGHT: 2019 UNR
 ****************************************************************************/
#include "bed.h"

// Free one BED entry.
void free_bed_entry(
  BED_ENTRY_T *entry
) {
  if (entry) {
    myfree(entry->chrom);
    myfree(entry);
  }
} // free_bed_entry
