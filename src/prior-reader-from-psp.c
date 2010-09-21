/******************************************************************************
 * FILE: prior-reader-from-psp.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation of a prior block reader ADT for 
 * plain text PSP files originally support by MEME.
 *****************************************************************************/

#include <errno.h>
#include <stdio.h>
#include <string.h>
#include "prior-reader-from-psp.h"

typedef struct psp_prior_block_reader {
  BOOLEAN_T at_start_of_line;
  char* filename;
  char* sequence;
  FILE *psp_file;
} PSP_PRIOR_BLOCK_READER_T;

/******************************************************************************
 * This function frees an instanace of the PSP prior block reader ADT.
 *****************************************************************************/
void free_psp_prior_block_reader(PRIOR_BLOCK_READER_T *reader) {
  PSP_PRIOR_BLOCK_READER_T *psp_reader 
    = (PSP_PRIOR_BLOCK_READER_T *) get_prior_block_reader_data(reader);
  myfree(psp_reader);
}

BOOLEAN_T close_psp_prior_block_reader(PRIOR_BLOCK_READER_T *reader, int *status) {
  return FALSE;
}

BOOLEAN_T reset_psp_prior_block_reader(PRIOR_BLOCK_READER_T *reader, int *status) {
  return FALSE;
}

/******************************************************************************
 * Read from the current position to the end of the current line.
 * Current position is assumed to be start of a new sequence.
 *
 * Returns TRUE if it was able to read the sequence text, FALSE if 
 * EOF reached before the terminal newline was found. Dies if other errors
 * are encountered.
 *****************************************************************************/
BOOLEAN_T get_sequence_from_psp_prior_block_reader(
  PSP_PRIOR_BLOCK_READER_T *psp_reader,
  char **sequence,
  int *status
) {
  int result = FALSE;
  char *seq_buffer = mm_malloc(sizeof(char) * 500);
  int c = 0;
  int i = 0;
  // Look for EOL
  while((c = fgetc(psp_reader->psp_file)) != EOF) {
    if (c == '\n') {
      seq_buffer[i] = '\0';
      psp_reader->sequence = seq_buffer;
      psp_reader->at_start_of_line = TRUE;
      result = TRUE;
      break;
    }
    else {
      seq_buffer[i++] = c;
    }
  }
  // At this point c is EOL or EOF
  if (c == EOF) {
    *status = 0;
    result = TRUE;
  }
  else {
    if (ferror(psp_reader->psp_file)) {
      die(
        "Error reading file:%s.\nError message: %s\n", 
        psp_reader->filename,
        strerror(ferror(psp_reader->psp_file))
      );
    }
    else if (feof(psp_reader->psp_file)) {
        // Reached EOF before reaching EOL for the sequence.
        *status = EOF;
        result = FALSE;
    }
  }
  return result;
}

/******************************************************************************
 * Read from the current position in the file to the first prior after the
 * start of the next sequence. Set the value of the current sequence.
 *
 * Returns TRUE if it was able to advance to the next sequence, FALSE if 
 * EOF reached before the next sequence was found. Dies if other errors
 * encountered.
 *****************************************************************************/
BOOLEAN_T go_to_next_sequence_psp_prior_block_reader(PRIOR_BLOCK_READER_T *reader, int *status) {
  BOOLEAN_T result = FALSE;
  PSP_PRIOR_BLOCK_READER_T *psp_reader 
    = (PSP_PRIOR_BLOCK_READER_T *) get_prior_block_reader_data(reader);
  int c = 0;
  while((c = fgetc(psp_reader->psp_file)) != EOF) {
    if (psp_reader->at_start_of_line == TRUE && c == '>') {
      break;
    }
    else if (c == '\n') {
      psp_reader->at_start_of_line = TRUE;
    }
    else {
      psp_reader->at_start_of_line = FALSE;
    }
  }
  // At this point c is '>' or EOF
  if (c == '>') {
    result = get_sequence_from_psp_prior_block_reader(
      psp_reader, 
      &(psp_reader->sequence), 
      status
    );
  }
  else {
    if (ferror(psp_reader->psp_file)) {
      die(
        "Error reading file:%s.\nError message: %s\n", 
        psp_reader->filename,
        strerror(ferror(psp_reader->psp_file))
      );
    }
    else if (feof(psp_reader->psp_file)) {
        // Reached EOF before reaching the start of the sequence
        *status = EOF;
        result = FALSE;
    }
  }
  return result;
}

BOOLEAN_T get_next_prior_block_from_psp_prior_block_reader(
  PRIOR_BLOCK_READER_T *reader, 
  PRIOR_BLOCK_T *prior_block,
  int *status
) {
  return FALSE;
}

PRIOR_BLOCK_READER_T *create_prior_block_reader_from_psp(char *filename) {
  PSP_PRIOR_BLOCK_READER_T *psp_reader = mm_malloc(sizeof(PSP_PRIOR_BLOCK_READER_T) * 1);
  psp_reader->at_start_of_line = TRUE;
  int filename_len = strlen(filename) + 1;
  psp_reader->filename = mm_malloc(sizeof(char)* filename_len);
  strncpy(psp_reader->filename, filename, filename_len);
  psp_reader->sequence = NULL;
  psp_reader->psp_file = fopen(psp_reader->filename, "r");
  if (psp_reader->psp_file == NULL) {
    die(
      "Unable to open file: %s.\nError message: %s.\n", 
      psp_reader->filename, 
      strerror(errno)
    );
  }

  PRIOR_BLOCK_READER_T *reader = create_prior_block_reader(
    (void *) psp_reader,
    free_psp_prior_block_reader,
    close_psp_prior_block_reader,
    reset_psp_prior_block_reader,
    get_next_prior_block_from_psp_prior_block_reader,
    go_to_next_sequence_psp_prior_block_reader
  );
  return reader;
}

