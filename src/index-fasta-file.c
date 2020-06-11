#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/mman.h>
#include <stdbool.h>
#include "utils.h"

typedef enum { LF = 0, CR, CRLF } eol_type;
char eol_char[] = { '\n', '\r', '\r' };

eol_type find_eol_type(char* data) {
  long i = 0;
  while(true) {
    switch(data[i]) {
      case '\n': 
        return LF;
      case '\r': 
        if (data[i+1] == '\n') {
          return CRLF;
        }
        else {
          return CR;
        }
    }
    i++;
  }
}

long find_next_eol(char *data, long current_pos, eol_type eol) {
  long i = current_pos + 1;
  while (true) {
    if (data[i] == eol_char[eol]) {
      return i;
    }
    i++;
  }
}

void create_fasta_index_file(const char* fasta_file_name, const char* index_file_name) { 
  // Open fasta file as memory mapped 
  errno = 0; 
  FILE *fasta_file  = fopen(fasta_file_name, "r"); 
  if (fasta_file == NULL) { 
    perror("Error:");
    die("Unable to open the FASTA file %s\n", fasta_file_name);
  }
  // Get length of file by fseeking to the EOF
  errno = 0;
  int status = fseek(fasta_file,  0L, SEEK_END);
  if (status < 0) {
    perror("Error:");
    die("Unable to determine size of the FASTA file %s\n", fasta_file_name);
  }
  long file_size = ftell(fasta_file);
  printf("size of %s is %ld\n", fasta_file_name, file_size);
  int fasta_fd = fileno(fasta_file);
  char *fasta_data = mmap((caddr_t) 0, file_size, PROT_READ, MAP_PRIVATE, fasta_fd, 0);

  // Open index file for writing

  errno = 0;
  FILE *index_file = fopen(index_file_name, "w");
  if (index_file == NULL) {
    perror("Error:");
    die("Unable to open the index file %s\n", index_file_name);
  }

  /*
  // Open index file for output
  // for each char in array
  //   if char = '>'
  //      if index entry exists
  //        write it out
  //      create new index entry
  //      read name of sequence from array
  //      advance to first base character
  //      set offset in index entry
  //      while nextchar is not eol
  //        increment length
  //        increment linebases
  //        increment linewidth
  //      set linebases and linewidth in index entry
  //
  */
  
  eol_type eol = find_eol_type(fasta_data);
  long i = 0;
  while (i < file_size) {
    if (fasta_data[i] == '>') {
      long j = find_next_eol(fasta_data, i, eol);
      long name_size = j - i - 1;
      char *name = malloc(name_size + 1);
      strncpy(name, fasta_data + i + 1, name_size);
      printf("%s\n", name);
      free(name);
    }
    i++;
  }

  fclose(fasta_file);
  fclose(index_file);
}

int main(int argc, char *argv[]) {

  const char *fasta_filename = argv[1];
  const char *index_filename = argv[2];

  create_fasta_index_file(fasta_filename, index_filename);
  return 0;
}
