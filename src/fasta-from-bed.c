#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/mman.h>
#include <stdbool.h>
#include "array-list.h"
#include "io.h"
#include "string-list.h"
#include "utils.h"

typedef struct {
  char *name;
  long start_offset;
  long length;
  long line_length;
  long line_length_bytes;
} INDEX_ENTRY;

char* program_name = "fasta-from-bed";
VERBOSE_T verbosity = NORMAL_VERBOSE;

INDEX_ENTRY *find_index_entry(ARRAYLST_T *index_entries, char *name) {
  long list_size = arraylst_size(index_entries);
  int i = 0;
  INDEX_ENTRY *entry = NULL;
  for (i = 0; i < list_size; i++) {
    entry = (INDEX_ENTRY *) arraylst_get(i, index_entries);
    int match = strcmp(entry->name, name);
    if (match == 0) {
      break;
    }
    else {
      entry = NULL;
    }
  }

  return entry;
}

char *get_sequence_data(char *data, long start_offset, long start, long end) {
  return NULL;
}

int main(int argc, char *argv[]) {

  const char *bed_file_name = argv[1];
  const char *genome_file_name = argv[2];
  const char *index_file_name = argv[3];
  const char *fasta_file_name = argv[4];

  const char* usage = "Usage: fasta_from_bed <BED file> <Genome filename> <index filename> <FASTA output filename>\n";

  if (argc != 5) {
    fprintf(stderr, "%s", usage);
    exit(EXIT_SUCCESS);
  }

  // Open genome file as memory mapped 
  errno = 0; 
  FILE *genome_file  = fopen(genome_file_name, "r"); 
  if (genome_file == NULL) { 
    perror("Error:");
    die("Unable to open the genome FASTA file %s\n", genome_file_name);
  }
  // Get length of file by fseeking to the EOF
  errno = 0;
  int status = fseek(genome_file,  0L, SEEK_END);
  if (status < 0) {
    perror("Error:");
    die("Unable to determine size of the genome FASTA file %s\n", genome_file_name);
  }
  long file_size = ftell(genome_file);
  int genome_fd = fileno(genome_file);
  char *genome_data = mmap((caddr_t) 0, file_size, PROT_READ, MAP_PRIVATE, genome_fd, 0);

  // Open bed file for reading

  errno = 0;
  FILE *bed_file = fopen(bed_file_name, "r");
  if (bed_file == NULL) {
    perror("Error:");
    die("Unable to open the BED file %s\n", bed_file_name);
  }

  // Open index file for reading
  errno = 0;
  FILE *index_file = fopen(index_file_name, "r");
  if (index_file == NULL) {
    perror("Error:");
    die("Unable to open the index file %s\n", index_file_name);
  }

  // Open FASTA file for writing
  errno = 0;
  FILE *fasta_file = fopen(fasta_file_name, "w");
  if (fasta_file == NULL) {
    perror("Error:");
    die("Unable to open the FASTA file %s\n", fasta_file_name);
  }

  // Read the index into memory
  char* line = NULL;
  ARRAYLST_T *index_entries = arraylst_create();
  while ((line = getline2(index_file)) != NULL) {
    STRING_LIST_T* entry_values  = new_string_list_char_split('\t', line);
    INDEX_ENTRY *entry = calloc(1, sizeof(INDEX_ENTRY));
    entry->name = strdup(get_nth_string(0, entry_values));
    entry->length = strtol(get_nth_string(1, entry_values), NULL, 10);
    entry->start_offset = strtol(get_nth_string(2, entry_values), NULL, 10);
    entry->line_length = strtol(get_nth_string(3, entry_values), NULL, 10);
    entry->line_length_bytes = strtol(get_nth_string(4, entry_values), NULL, 10);
    arraylst_add(entry, index_entries);
    myfree(line);
    myfree(entry_values);
  }

  /*
  long list_size = arraylst_size(index_entries);
  int i = 0;
  for (i = 0; i < list_size; i++) {
    INDEX_ENTRY *entry = (INDEX_ENTRY *) arraylst_get(i, index_entries);
    fprintf(
      stderr, 
      "%s\t%ld\t%ld\t%ld\t%ld\n", 
      entry->name,
      entry->length, 
      entry->start_offset, 
      entry->line_length, 
      entry->line_length_bytes 
    );
  }
  */

  // Iterate through the BED file
  while ((line = getline2(bed_file)) != NULL) {
    STRING_LIST_T* bed_values  = new_string_list_char_split('\t', line);
    char *chrom = get_nth_string(0, bed_values);
    long chrom_start = strtol(get_nth_string(1, bed_values), NULL, 10);
    long chrom_end = strtol(get_nth_string(2, bed_values), NULL, 10);
    INDEX_ENTRY *entry = find_index_entry(index_entries, chrom);
    if (entry) {
      printf(">%s\n", chrom);
      char *sequence = get_sequence_data(genome_data, entry->start_offset, chrom_start, chrom_end);
      if (sequence) {
        printf("%s", sequence);
      }
      else {
        die(
          "Sequence for Chromosome %s from %ld to %ld not found in index %s.", 
          chrom, 
          chrom_start, 
          chrom_end, 
          index_file_name
        );
      }
    }
    else {
      die("Chromosome %s not found in index %s.", chrom, index_file_name);
    }
    myfree(line);
    myfree(bed_values);
  }


  arraylst_free(index_entries);

  return 0;
}
