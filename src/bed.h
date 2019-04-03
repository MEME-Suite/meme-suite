#ifndef BED_H
#define BED_H
#include "macros.h"

typedef enum {BED3, BROADPEAK, NARROWPEAK} BED_TYPE;

typedef struct Bed_entry_t {
  char *chrom;
  long chrom_start;
  long chrom_end;
  double signal_value;
} BED_ENTRY_T;

void free_bed_entry(
  BED_ENTRY_T *entry
);

#endif
