/******************************************************************************
 * FILE: data-block-reader-from-fasta.c
 * AUTHOR: Charles Grant and Bill Noble
 * CREATION DATE: 2010-09-17
 * COPYRIGHT: 2010 UW
 * 
 * This file contains the implementation of a data block reader ADT for 
 * FASTA files.
 *****************************************************************************/

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "seq-reader-from-fasta.h"

typedef struct fasta_data_block_reader {
  BOOLEAN_T at_start_of_line;
  int current_position;
  char* filename;
  size_t filename_len; // Includes trailing '\0'
  size_t filename_buffer_len;
  char* sequence_header;
  size_t sequence_header_len; // Includes trailing '\0'
  size_t sequence_buffer_len;
  FILE *fasta_file;
} FASTA_DATA_BLOCK_READER_T;

/******************************************************************************
 * This function frees an instanace of the FASTA data block reader ADT.
 *****************************************************************************/
void free_fasta_data_block_reader(DATA_BLOCK_READER_T *reader) {
  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  free(fasta_reader->filename);
  fasta_reader->filename_len = 0;
  fasta_reader->filename_buffer_len = 0;
  free(fasta_reader->sequence_header);
  fasta_reader->sequence_header_len = 0;
  fasta_reader->sequence_buffer_len = 0;
  myfree(fasta_reader);
}

BOOLEAN_T close_fasta_data_block_reader(DATA_BLOCK_READER_T *reader) {
  BOOLEAN_T result = FALSE;
  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  fasta_reader->current_position = 0;
  if (fasta_reader->fasta_file != NULL) {
    if (fclose(fasta_reader->fasta_file) == EOF) {
      die(
        "Error closing file: %s.\nError message: %s\n", 
        fasta_reader->filename, 
        strerror(errno)
      );
    }
    else {
      result = TRUE;
    }
  }
  return result;
}

BOOLEAN_T reset_fasta_data_block_reader(DATA_BLOCK_READER_T *reader) {
  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  rewind(fasta_reader->fasta_file);
  fasta_reader->current_position = -1;
  return TRUE;
}

/******************************************************************************
 * Obtain sequence name.
 * The current position is assumed to be start of a new sequence.
 * Read from the current position to the end of the current line.
 *
 * Returns TRUE if it was able to read the sequence text, FALSE if 
 * EOF reached before the terminal newline was found. Dies if other errors
 * are encountered.
 *****************************************************************************/
BOOLEAN_T read_seq_header_from_fasta_data_block_reader(
  FASTA_DATA_BLOCK_READER_T *fasta_reader
) {

  int result = FALSE;

  // Initial allocation of sequence buffer
  const size_t initial_buffer_len = 100;
  if (fasta_reader->sequence_header == NULL) {
     fasta_reader->sequence_header = mm_malloc(sizeof(char) * initial_buffer_len);
     fasta_reader->sequence_buffer_len = initial_buffer_len;
  }

  // Look for EOL
  int c = 0;
  int seq_index = 0;
  while((c = fgetc(fasta_reader->fasta_file)) != EOF) {
    if (c == '\n') {
      if (seq_index >= fasta_reader->sequence_buffer_len) {
        // Need to grow buffer
        fasta_reader->sequence_header
          = mm_realloc(
            fasta_reader->sequence_header,
            2 * fasta_reader->sequence_buffer_len
          );
        fasta_reader->sequence_buffer_len = 2 * fasta_reader->sequence_buffer_len;
      }
      fasta_reader->sequence_header[seq_index] = '\0';
      fasta_reader->sequence_header_len = seq_index + 1;
      fasta_reader->at_start_of_line = TRUE;
      result = TRUE;
      break;
    }
    else {
      if (seq_index >= fasta_reader->sequence_buffer_len) {
        // Need to grow buffer
        fasta_reader->sequence_header
          = mm_realloc(
              fasta_reader->sequence_header, 
              2 * fasta_reader->sequence_buffer_len
            );
        fasta_reader->sequence_buffer_len = 2 * fasta_reader->sequence_buffer_len;
      }
      fasta_reader->sequence_header[seq_index] = c;
      ++seq_index;
    }
  }

  // At this point c is EOL or EOF
  if (c == '\n') {
    result = TRUE;
  }
  else {
    if (ferror(fasta_reader->fasta_file)) {
      die(
        "Error reading file:%s.\nError message: %s\n", 
        fasta_reader->filename,
        strerror(ferror(fasta_reader->fasta_file))
      );
    }
    else if (feof(fasta_reader->fasta_file)) {
        // Reached EOF before reaching EOL for the sequence.
        fasta_reader->sequence_header[0] = '\0';
        fasta_reader->sequence_header_len = 0;
        result = FALSE;
    }
  }

  return result;

}

/******************************************************************************
 * This function gets the name of the current sequence from the data block
 * reader. The name of the sequence is passed using the sequence parameter.
 * The caller is responsible for freeing the memory for the sequence name.
 *
 * Returns TRUE if successful, FALSE if there is no current sequence, as 
 * at the start of the file.
 *****************************************************************************/
BOOLEAN_T get_seq_name_from_fasta_data_block_reader(
  DATA_BLOCK_READER_T *reader, 
  char **name // OUT
) {
  BOOLEAN_T result = FALSE;
  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  if (fasta_reader->sequence_header == NULL) {
    result = FALSE;
  }
  else {
    int name_len = 0;
    for (name_len = 0; name_len < fasta_reader->sequence_header_len; ++name_len) {
      if (isspace(fasta_reader->sequence_header[name_len])) {
          break;
      }
    }
    myassert(
      TRUE, 
      name_len < fasta_reader->sequence_header_len, 
      "Error parsing seq.  name\n"
    );
    char *buffer = mm_malloc(sizeof(char) * (name_len + 1));
    strncpy(buffer, fasta_reader->sequence_header, name_len);
    buffer[name_len] = 0;
    *name = buffer;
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
BOOLEAN_T go_to_next_sequence_fasta_data_block_reader(DATA_BLOCK_READER_T *reader) {
  BOOLEAN_T result = FALSE;
  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);
  fasta_reader->current_position = 0;
  int c = 0;
  while((c = fgetc(fasta_reader->fasta_file)) != EOF) {
    if (fasta_reader->at_start_of_line == TRUE && c == '>') {
      break;
    }
    else if (c == '\n') {
      fasta_reader->at_start_of_line = TRUE;
    }
    else {
      fasta_reader->at_start_of_line = FALSE;
    }
  }
  // At this point c is '>' or EOF
  if (c == '>') {
    result = read_seq_header_from_fasta_data_block_reader(fasta_reader);
  }
  else {
    if (ferror(fasta_reader->fasta_file)) {
      die(
        "Error reading file:%s.\nError message: %s\n", 
        fasta_reader->filename,
        strerror(ferror(fasta_reader->fasta_file))
      );
    }
    else if (feof(fasta_reader->fasta_file)) {
        // Reached EOF before reaching the start of the sequence
        result = FALSE;
    }
  }
  return result;
}

/******************************************************************************
 * Fills in the next data block for the sequence. 
 * During the first call for the sequence it fills in the full data block.
 * On successive calls, shifts the sequence in the block down one position
 * and reads one more character.
 * 
 * Returns TRUE if it was able to completely fill the block, FALSE if 
 * the next sequence or EOF was reached before the block was filled.
 * Dies if other errors encountered.
 *****************************************************************************/
BOOLEAN_T get_next_data_block_from_fasta_data_block_reader(
  DATA_BLOCK_READER_T *reader, 
  DATA_BLOCK_T *data_block
) {

  BOOLEAN_T result = FALSE;
  char *raw_seq = get_sequence_from_data_block(data_block);
  int block_size = get_block_size_from_data_block(data_block);
  int num_read = get_num_read_from_data_block(data_block);

  FASTA_DATA_BLOCK_READER_T *fasta_reader 
    = (FASTA_DATA_BLOCK_READER_T *) get_data_block_reader_data(reader);

  if (num_read == block_size) {
    // Block is alread full, shift all elements in the block down by one position
    // FIXME CEG: Inefficient, replace with circular buffer.
    memmove(raw_seq, raw_seq + 1, block_size - 1);
    raw_seq[block_size - 1] = 0;
    num_read = block_size - 1;
  }

  int c = 0;
  while((c = fgetc(fasta_reader->fasta_file)) != EOF) {
    if (isspace(c)) {
      // Skip over white space
      if (c == '\n') {
        fasta_reader->at_start_of_line = TRUE;
      }
      else {
        fasta_reader->at_start_of_line = FALSE;
      }
      continue;
    }
    else if (c == '>' && fasta_reader->at_start_of_line == TRUE) {
      // We found the start of a new sequence while trying
      // to fill the block. Leave the block incomplete.
      c = ungetc(c, fasta_reader->fasta_file);
      raw_seq[num_read] = 0;
      if (ferror(fasta_reader->fasta_file)) {
        die(
          "Error while reading file:%s.\nError message: %s\n", 
          fasta_reader->filename,
          strerror(ferror(fasta_reader->fasta_file))
        );
      }
      break;
    }
    else {
      // Fill in another a character in the block
      raw_seq[num_read] = c;
      ++num_read;
      if (num_read == block_size) {
        // block is full
        result = TRUE;
        break;
      }
    }
  }

  if (c == EOF) {
    if (feof(fasta_reader->fasta_file)) {
      // Real EOF
      raw_seq[num_read] = 0;
      result = FALSE;
    }
    else {
      // An error occurred
      myassert(
        TRUE, 
        ferror(fasta_reader->fasta_file) != 0, 
        "Expected file error not found!\n"
      );
      die(
        "Error while reading file:%s.\nError message: %s\n", 
        fasta_reader->filename,
        strerror(ferror(fasta_reader->fasta_file))
      );
    }
  }
  ++fasta_reader->current_position;
  set_start_pos_for_data_block(data_block, fasta_reader->current_position);
  set_num_read_for_data_block(data_block, num_read);
  return result;

}

DATA_BLOCK_READER_T *create_seq_block_reader_from_fasta(char *filename) {
  FASTA_DATA_BLOCK_READER_T *fasta_reader = mm_malloc(sizeof(FASTA_DATA_BLOCK_READER_T) * 1);
  fasta_reader->at_start_of_line = TRUE;
  int filename_len = strlen(filename) + 1;
  fasta_reader->filename = mm_malloc(sizeof(char)* filename_len);
  fasta_reader->filename_len = filename_len;
  strncpy(fasta_reader->filename, filename, filename_len);
  fasta_reader->sequence_header = NULL;
  fasta_reader->sequence_header_len = 0;
  fasta_reader->fasta_file = fopen(fasta_reader->filename, "r");
  if (fasta_reader->fasta_file == NULL) {
    die(
      "Unable to open file: %s.\nError message: %s.\n", 
      fasta_reader->filename, 
      strerror(errno)
    );
  }
  fasta_reader->current_position = 0;

  DATA_BLOCK_READER_T *reader = create_data_block_reader(
    (void *) fasta_reader,
    free_fasta_data_block_reader,
    close_fasta_data_block_reader,
    reset_fasta_data_block_reader,
    get_next_data_block_from_fasta_data_block_reader,
    go_to_next_sequence_fasta_data_block_reader,
    get_seq_name_from_fasta_data_block_reader
  );
  return reader;
}

