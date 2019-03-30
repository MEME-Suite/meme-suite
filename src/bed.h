#ifndef BED_H
#define BED_H

#define MAX_CHROM 20            // Longest chromosome name

typedef enum {BED3, BROADPEAK, NARROWPEAK} BED_TYPE;

typedef struct Bed_entry_t {
  char *chrom;
  long chrom_start;
  long chrom_end;
  double signal_value;
} BED_ENTRY_T;

#endif
