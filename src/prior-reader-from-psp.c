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
#include <stdlib.h>
#include <string.h>
#include "prior-reader-from-psp.h"

typedef struct psp_data_block_reader {
  BOOLEAN_T at_start_of_line;
  int current_position;
  char* filename;
  size_t filename_len; // Includes trailing '\0'
  size_t filename_buffer_len;
  char* sequence_header;
  size_t sequence_header_len; // Includes trailing '\0'
  size_t sequence_buffer_len;
  FILE *psp_file;
} PSP_DATA_BLOCK_READER_T;

/******************************************************************************
 * This function frees an instanace of the PSP prior block reader ADT.
 *****************************************************************************/
void free_psp_data_block_reader(DATA_BLOCK_READER_T *reader) {
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  free(psp_reader->filename);
  psp_reader->filename_len = 0;
  psp_reader->filename_buffer_len = 0;
  free(psp_reader->sequence_header);
  psp_reader->sequence_header_len = 0;
  psp_reader->sequence_buffer_len = 0;
  myfree(psp_reader);
}

BOOLEAN_T close_psp_data_block_reader(DATA_BLOCK_READER_T *reader) {
  BOOLEAN_T result = FALSE;
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  if (psp_reader->psp_file != NULL) {
    if (fclose(psp_reader->psp_file) == EOF) {
      die(
        "Error closing file: %s.\nError message: %s\n", 
        psp_reader->filename, 
        strerror(errno)
      );
    }
    else {
      result = TRUE;
    }
  }
  return result;
}

BOOLEAN_T reset_psp_data_block_reader(DATA_BLOCK_READER_T *reader) {
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  rewind(psp_reader->psp_file);
  psp_reader->current_position = -1;
  return TRUE;
}

/******************************************************************************
 * Read from the current position to the end of the current line.
 * Current position is assumed to be start of a new sequence.
 *
 * Returns TRUE if it was able to read the sequence text, FALSE if 
 * EOF reached before the terminal newline was found. Dies if other errors
 * are encountered.
 *****************************************************************************/
BOOLEAN_T read_sequence_from_psp_data_block_reader(
  PSP_DATA_BLOCK_READER_T *psp_reader
) {

  int result = FALSE;

  // Initial allocation of sequence buffer
  const size_t initial_buffer_len = 100;
  if (psp_reader->sequence_header == NULL) {
     psp_reader->sequence_header = mm_malloc(sizeof(char) * initial_buffer_len);
     psp_reader->sequence_buffer_len = initial_buffer_len;
  }

  // Look for EOL
  int c = 0;
  int seq_index = 0;
  while((c = fgetc(psp_reader->psp_file)) != EOF) {
    if (c == '\n') {
      if (seq_index >= psp_reader->sequence_buffer_len) {
        // Need to grow buffer
        psp_reader->sequence_header 
          = mm_realloc(
            psp_reader->sequence_header, 
            2 * psp_reader->sequence_buffer_len
          );
        psp_reader->sequence_buffer_len = 2 * psp_reader->sequence_buffer_len;
      }
      psp_reader->sequence_header[seq_index] = '\0';
      psp_reader->sequence_header_len = seq_index + 1;
      psp_reader->at_start_of_line = TRUE;
      result = TRUE;
      break;
    }
    else {
      if (seq_index >= psp_reader->sequence_buffer_len) {
        // Need to grow buffer
        psp_reader->sequence_header 
          = mm_realloc(
              psp_reader->sequence_header, 
              2 * psp_reader->sequence_buffer_len
            );
        psp_reader->sequence_buffer_len = 2 * psp_reader->sequence_buffer_len;
      }
      psp_reader->sequence_header[seq_index] = c;
      ++seq_index;
    }
  }

  // At this point c is EOL or EOF
  if (c == '\n') {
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
        psp_reader->sequence_header[0] = '\0';
        psp_reader->sequence_header_len = 0;
        result = FALSE;
    }
  }

  return result;

}

/******************************************************************************
 * This function gets the name of the current sequence from the prior block
 * reader. The name of the sequence is passed using the sequence parameter.
 * The caller is responsible for freeing the memory for the sequence name.
 *
 * Returns TRUE if successful, FALSE if there is no current sequence, as 
 * at the start of the file.
 *****************************************************************************/
BOOLEAN_T get_current_sequence_from_psp_data_block_reader(
  DATA_BLOCK_READER_T *reader, 
  char **sequence // OUT
) {
  BOOLEAN_T result = FALSE;
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  if (psp_reader->sequence_header == NULL) {
    result = FALSE;
  }
  else {
    char *buffer = mm_malloc(sizeof(char) * psp_reader->sequence_header_len);
    strncpy(buffer, psp_reader->sequence_header, psp_reader->sequence_header_len);
    *sequence = buffer;
    result = TRUE;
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
BOOLEAN_T go_to_next_sequence_psp_data_block_reader(
  DATA_BLOCK_READER_T *reader
) {
  BOOLEAN_T result = FALSE;
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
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
    result = read_sequence_from_psp_data_block_reader(psp_reader);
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
        result = FALSE;
    }
  }
  return result;
}

BOOLEAN_T get_next_data_from_psp_data_block_reader(
  PSP_DATA_BLOCK_READER_T *psp_reader, 
  double *prior
) {

  BOOLEAN_T result = FALSE;
  int buffer_index = 0;
  char buffer[100];

  // Skip over leading white space
  int c = 0;
  while((c = fgetc(psp_reader->psp_file)) != EOF) {
    if (isspace(c)) {
      if (c == '\n') {
        psp_reader->at_start_of_line = TRUE;
      }
      else {
        psp_reader->at_start_of_line = FALSE;
      }
      continue;
    }
    else {
      break;
    }
  }

  // c is now non-space, or EOF
  
  // EOF could mean a real EOF or that an error occurred.
  if (c == EOF) {
    if (feof(psp_reader->psp_file)) {
      // Reached real EOF before reaching the start of a prior
      result = FALSE;
    }
    else {
      // An error occurred
      myassert(
        TRUE, 
        ferror(psp_reader->psp_file) != 0, 
        "Expected file error not found!\n"
      );
      die(
        "Error reading file:%s.\nError message: %s\n", 
        psp_reader->filename,
        strerror(ferror(psp_reader->psp_file))
      );
    }
  }
  else if (psp_reader->at_start_of_line == TRUE && c == '>') {
    // c is non-space.
    // We found the start of a new sequence.
    c = ungetc(c, psp_reader->psp_file);
    if (ferror(psp_reader->psp_file)) {
      die(
        "Error reading file:%s.\nError message: %s\n", 
        psp_reader->filename,
        strerror(ferror(psp_reader->psp_file))
      );
    }
  }
  else {
    // c is non-space
    // We are at start of a prior.
    // Read prior string until next space or EOF.
    while(c != EOF && !isspace(c)) {
      buffer[buffer_index] = c;
      c = fgetc(psp_reader->psp_file);
      ++buffer_index;
    }
    // c is now space or EOF
    if (isspace(c) || feof(psp_reader->psp_file)) {
      buffer[buffer_index] = '\0';
    }
    else {
      // An error occurred
      myassert(
        TRUE, 
        ferror(psp_reader->psp_file) != 0,
        "Expected file error not found!\n"
      );
      die(
        "Error reading file:%s.\nError message: %s\n", 
        psp_reader->filename,
        strerror(ferror(psp_reader->psp_file))
      );
    }

    // The buffer contains a string represnting the prior.
    // Convert it to a double.
    myassert(
      TRUE, 
      buffer_index > 0,
      "Prior buffer unexpectedly empty!\n"
    );
    char *end_ptr = NULL;
    *prior = strtod(buffer, &end_ptr);
    if (end_ptr == buffer || *end_ptr != '\0') {
      die("FIle %s contains invalid prior value: %s\n", psp_reader->filename, buffer);
    }
    if (*prior < 0.0L || *prior > 1.0L) {
      die(
        "FIle %s contains invalid prior value: %s\n"
        "Prior must be between 0.0 and 1.0.\n", 
        psp_reader->filename, buffer
      );
    }
    result = TRUE;
  }

  return result;
}

BOOLEAN_T get_next_data_block_from_psp_data_block_reader(
  DATA_BLOCK_READER_T *reader, 
  DATA_BLOCK_T *data_block
) {

  BOOLEAN_T result = FALSE;
  PSP_DATA_BLOCK_READER_T *psp_reader 
    = (PSP_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);

  // Fill up the block with priors
  int block_index = 0;
  int block_size = get_block_size_from_data_block(data_block);
  double *priors = get_priors_from_data_block(data_block);
  for (block_index = 0; block_index < block_size; ++block_index) {
    result = get_next_data_from_psp_data_block_reader(psp_reader, priors + block_index);
    if (result == FALSE) {
      break;
    }
  }
  set_num_read_for_data_block(data_block, block_index);

  return result;

}

DATA_BLOCK_READER_T *create_data_block_reader_from_psp(char *filename) {
  PSP_DATA_BLOCK_READER_T *psp_reader = mm_malloc(sizeof(PSP_DATA_BLOCK_READER_T) * 1);
  psp_reader->at_start_of_line = TRUE;
  int filename_len = strlen(filename) + 1;
  psp_reader->filename = mm_malloc(sizeof(char)* filename_len);
  psp_reader->filename_len = filename_len;
  strncpy(psp_reader->filename, filename, filename_len);
  psp_reader->sequence_header = NULL;
  psp_reader->sequence_header_len = 0;
  psp_reader->psp_file = fopen(psp_reader->filename, "r");
  if (psp_reader->psp_file == NULL) {
    die(
      "Unable to open file: %s.\nError message: %s.\n", 
      psp_reader->filename, 
      strerror(errno)
    );
  }

  DATA_BLOCK_READER_T *reader = create_data_block_reader(
    (void *) psp_reader,
    free_psp_data_block_reader,
    close_psp_data_block_reader,
    reset_psp_data_block_reader,
    get_next_data_block_from_psp_data_block_reader,
    go_to_next_sequence_psp_data_block_reader,
    get_current_sequence_from_psp_data_block_reader
  );
  return reader;
}

