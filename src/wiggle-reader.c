#include <errno.h>
#include <regex.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "io.h"
#include "wiggle-reader.h"

const size_t WIGGLE_MAX_CHROM_NAME = 255;

/******************************************************************************
 * This structure is the UDT for reading data wiggle from wiggle files.
 *****************************************************************************/
struct wiggle_reader {
  INPUT_FMT format;
  FILE *wiggle_file;
  char* filename;
  char *chrom;
  size_t start;
  size_t step;
  size_t span;
  double value;
  regex_t fixed_regex;
  regex_t variable_regex;
};

static void setup_wiggle_regexp(WIGGLE_READER *reader) {

  const size_t ERROR_MESSAGE_SIZE = 100;
  char error_message[ERROR_MESSAGE_SIZE];

  // Initialize regular express for parsing fixed step record
  // Expected format is:
  //   fixedStep chrom=<str> start=<integer number> [span=<integer number>]
  int status = 0;
  status = regcomp(
    &(reader->fixed_regex), 
    "fixedStep[[:space:]]+"
    "chrom=([^[:space:]:]+)[[:space:]]+"
    "start=([[:digit:]]+)[[:space:]]+"
    "span=([[:digit:]]+)",
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->fixed_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing fixed step wiggle file: %s\n", 
      error_message
    );
  }

  // Initialize regular express for parsing variable step record
  // Expected format is:
  //   variableStep chrom=<str> [span=<integer number>]
  status = regcomp(
    &(reader->variable_regex), 
    "variableStep[[:space:]]+"
    "chrom=([^[:space:]:]+)[[:space:]]+"
    "span=([[:digit:]]+)", 
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->variable_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing variable step wiggle file: %s\n", 
      error_message
    );
  }

}

static void parse_wiggle_format_line(WIGGLE_READER *reader, char *line) {

  const size_t ERROR_MESSAGE_SIZE = 100;
  char error_message[ERROR_MESSAGE_SIZE];

  const size_t NUM_FIXED_SUBMATCHES = 3;
  regmatch_t fixed_matches[NUM_FIXED_SUBMATCHES];

  const size_t NUM_VAR_SUBMATCHES = 3;
  regmatch_t var_matches[NUM_VAR_SUBMATCHES];

  reader->format = INVALID_FMT;
  int status = regexec(&(reader->fixed_regex), line, NUM_FIXED_SUBMATCHES, fixed_matches, 0);
  if (!status) {
    reader->format = FIXED_WIGGLE_FMT;
  }
  else if (status != REG_NOMATCH ) {
    regerror(status, &(reader->fixed_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error checking for fixed step wiggle file: %s\n"
      "error message is %s\n",
      reader->filename, 
      error_message
    );
  }
  else {
    status = regexec(&(reader->variable_regex), line, NUM_VAR_SUBMATCHES, var_matches, 0);
    if (!status) {
      reader->format = VAR_WIGGLE_FMT;
    }
    else if (status != REG_NOMATCH ) {
      regerror(status, &(reader->variable_regex), error_message, ERROR_MESSAGE_SIZE);
      die(
        "Error checking for variable step wiggle file: %s\n"
        "error message is %s\n",
        reader->filename, 
        error_message
      );
    }
  }

  const size_t BUFF_SIZE = 100;
  char buffer[BUFF_SIZE];
  if (reader->format == FIXED_WIGGLE_FMT) {
    int len = fixed_matches[1].rm_eo - fixed_matches[1].rm_so;
    reader->chrom = mm_malloc(len + 1);
    strncpy(reader->chrom, line + fixed_matches[1].rm_so, len);
    len = fixed_matches[2].rm_eo - fixed_matches[2].rm_so;
    strncpy(buffer, line + fixed_matches[2].rm_so, len);
    reader->start = atoi(buffer);
    len = fixed_matches[2].rm_eo - fixed_matches[2].rm_so;
    strncpy(buffer, line + fixed_matches[2].rm_so, len);
    reader->step = atoi(buffer);
    len = fixed_matches[3].rm_eo - fixed_matches[3].rm_so;
    strncpy(buffer, line + fixed_matches[3].rm_so, len);
    reader->span = atoi(buffer);
  }
  else if (reader->format == VAR_WIGGLE_FMT) {
    int len = var_matches[1].rm_eo - var_matches[1].rm_so;
    reader->chrom = mm_malloc(len + 1);
    strncpy(reader->chrom, line + var_matches[1].rm_so, len);
    len = var_matches[2].rm_eo - var_matches[2].rm_so;
    strncpy(buffer, line + var_matches[2].rm_so, len);
    reader->span = atoi(buffer);
  }
  else {
    die(
      "Unable to determine type of wiggle format in %s.\n",
      reader->filename
    );
  }
}

WIGGLE_READER *create_wiggle_reader(const char *filename) {

    // Allocate reader
    WIGGLE_READER *reader = mm_malloc(sizeof(WIGGLE_READER));

    // Open wiggle file
    reader->wiggle_file = fopen(filename, "r");
    if (reader->wiggle_file == NULL) {
      die(
        "Unable to open wiggle file: %s.\nError message: %s.\n", 
        filename, 
        strerror(errno)
      );
    }

    // Read first line
    errno = 0;
    char *line = getline2(reader->wiggle_file);
    if (line == NULL) {
      feof(reader->wiggle_file) ?
          die(
            "Premature end of wiggle file %s.\n",
            reader->filename 
          )
          : 
          die(
            "Unable to open wiggle file: %s.\nError message: %s.\n", 
            reader->filename, 
            strerror(errno)
         );
    }

    // If line is track line read next line
    const char *track_marker = "track";
    const size_t track_marker_size = strlen(track_marker);
    if (strncmp(line, track_marker, track_marker_size) == 0) {
      line = getline2(reader->wiggle_file);
      if (line == NULL) {
        feof(reader->wiggle_file) ?
            die(
              "Premature end of wiggle file %s.\n",
              filename 
            )
            : 
            die(
              "Unable to open wiggle file: %s.\nError message: %s.\n", 
              filename, 
              strerror(errno)
            );
      }
    }

    // Initialize members
    reader->filename = strdup(filename);
    reader->chrom = NULL;
    reader->start = 0;
    reader->step = 0;
    reader->span = 1;

    // Parse format line using regular expressions
    setup_wiggle_regexp(reader);
    parse_wiggle_format_line(reader, line);
    
    return reader;
}

void free_wiggle_reader(WIGGLE_READER *reader);

BOOLEAN_T reset_wiggle_reader(WIGGLE_READER *reader) {
  return FALSE;
}

BOOLEAN_T get_next_wiggle_record(
  WIGGLE_READER *reader,
  char **chrom,
  size_t *start,
  size_t *step,
  size_t *span,
  double *value
) {
      // read next line from file
      // if line starts with track
      // if line starts with varStep parse chrom and span, and read next line
      // if line starts with fixedStep parse chrom, start, step, and span, and read next line
      // if currently fixedStep parse value and update start
      // if currently varStep parse start and value
    return FALSE;
}

int get_wiggle_eof(WIGGLE_READER *reader) {
  return feof(reader->wiggle_file);
}

const char* get_wiggle_filename(WIGGLE_READER *reader) {
  return reader->filename;
}
