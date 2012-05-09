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
  regex_t fixed_format_regex;
  regex_t fixed_value_regex;
  regex_t var_format_regex;
  regex_t var_value_regex;
};

static BOOLEAN_T is_track_line(const char *line) {

  const char *track_marker = "track";
  const size_t track_marker_size = strlen(track_marker);

  if (strncmp(line, track_marker, track_marker_size) == 0) {
    return TRUE;
  }
  else {
    return FALSE;
  }

}

static BOOLEAN_T is_format_line(const char *line) {

  const char *fixed_marker = "fixedStep";
  const size_t fixed_marker_size = strlen(fixed_marker);
  const char *var_marker = "variableStep";
  const size_t var_marker_size = strlen(var_marker);

  if (strncmp(line, fixed_marker, fixed_marker_size) == 0) {
    return TRUE;
  }
  else if (strncmp(line, var_marker, var_marker_size) == 0) {
    return TRUE;
  }
  else {
    return FALSE;
  }

}

static BOOLEAN_T read_wiggle_line(WIGGLE_READER *reader, char **line) {

  // Read next line from file
  errno = 0;
  *line = getline2(reader->wiggle_file);
  if (*line == NULL) {
    if (feof(reader->wiggle_file)) {
      return FALSE;
    }
    else {
      die(
        "Unable to read wiggle file: %s.\nError message: %s.\n", 
        reader->filename, 
        strerror(errno)
      );
    }
  }

  return TRUE;

}

static void setup_wiggle_regexp(WIGGLE_READER *reader) {

  const size_t ERROR_MESSAGE_SIZE = 100;
  char error_message[ERROR_MESSAGE_SIZE];

  // Initialize regular express for parsing fixed step format record
  // Expected format is:
  //   fixedStep chrom=<str> start=<integer number> [span=<integer number>]
  int status = 0;
  status = regcomp(
    &(reader->fixed_format_regex), 
    "fixedStep[[:space:]]+"
    "chrom=([^[:space:]:]+)[[:space:]]+"
    "start=([[:digit:]]+)[[:space:]]+"
    "span=([[:digit:]]+)",
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->fixed_format_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing fixed step wiggle file: %s\n", 
      error_message
    );
  }

  // Initialize regular express for parsing variable step format record
  // Expected format is:
  //   variableStep chrom=<str> [span=<integer number>]
  status = regcomp(
    &(reader->var_format_regex), 
    "variableStep[[:space:]]+"
    "chrom=([^[:space:]:]+)[[:space:]]+"
    "span=([[:digit:]]+)", 
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->var_format_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing variable step wiggle file: %s\n", 
      error_message
    );
  }

  // Initialize regular express for parsing variable step value record
  // Expected format is:
  //   <number> <number>
  status = regcomp(
    &(reader->var_value_regex), 
    "([[:digit:]]+)[[:space:]]+([[:digit:]]+)", 
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->var_value_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing variable step data in wiggle file: %s\n", 
      error_message
    );
  }

  // Initialize regular express for parsing fixed step value record
  // Expected format is:
  //   <number>
  status = regcomp(
    &(reader->fixed_value_regex), 
    "([[:digit:]]+)", 
    REG_EXTENDED | REG_ICASE | REG_NEWLINE
  );
  if (status != 0) {
    regerror(status, &(reader->fixed_value_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error while intitializing regular expression\n"
      "for parsing fixed step data in wiggle file: %s\n", 
      error_message
    );
  }
}

static void parse_wiggle_format_line(WIGGLE_READER *reader, const char *line) {

  const size_t ERROR_MESSAGE_SIZE = 100;
  char error_message[ERROR_MESSAGE_SIZE];

  const size_t NUM_FIXED_SUBMATCHES = 3;
  regmatch_t fixed_matches[NUM_FIXED_SUBMATCHES];

  const size_t NUM_VAR_SUBMATCHES = 3;
  regmatch_t var_matches[NUM_VAR_SUBMATCHES];

  reader->format = INVALID_FMT;
  int status = regexec(&(reader->fixed_format_regex), line, NUM_FIXED_SUBMATCHES, fixed_matches, 0);
  if (!status) {
    reader->format = FIXED_WIGGLE_FMT;
  }
  else if (status != REG_NOMATCH ) {
    regerror(status, &(reader->fixed_format_regex), error_message, ERROR_MESSAGE_SIZE);
    die(
      "Error checking for fixed step wiggle file: %s\n"
      "error message is %s\n",
      reader->filename, 
      error_message
    );
  }
  else {
    status = regexec(&(reader->var_format_regex), line, NUM_VAR_SUBMATCHES, var_matches, 0);
    if (!status) {
      reader->format = VAR_WIGGLE_FMT;
    }
    else if (status != REG_NOMATCH ) {
      regerror(status, &(reader->var_format_regex), error_message, ERROR_MESSAGE_SIZE);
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

static void parse_wiggle_value_line(
  WIGGLE_READER *reader,
  char *line,
  size_t *start,
  double *value
) {

  const size_t ERROR_MESSAGE_SIZE = 100;
  char error_message[ERROR_MESSAGE_SIZE];

  const size_t NUM_FIXED_SUBMATCHES = 1;
  regmatch_t fixed_matches[NUM_FIXED_SUBMATCHES];

  const size_t NUM_VAR_SUBMATCHES = 2;
  regmatch_t var_matches[NUM_VAR_SUBMATCHES];

  const size_t BUFF_SIZE = 100;
  char buffer[BUFF_SIZE];
  if (reader->format == FIXED_WIGGLE_FMT) {
    int status = regexec(&(reader->fixed_value_regex), line, NUM_FIXED_SUBMATCHES, fixed_matches, 0);
    if (!status) {
      *start = reader->start + reader->step;
      reader->start = *start;
      int len = fixed_matches[1].rm_eo - fixed_matches[1].rm_so;
      strncpy(buffer, line + fixed_matches[1].rm_so, len);
      *value = atof(buffer);
    }
    else if (status != REG_NOMATCH) {
      regerror(status, &(reader->fixed_format_regex), error_message, ERROR_MESSAGE_SIZE);
      die(
        "Error parsing fixed step value line in file: %s\n"
        "error message is %s\n",
        reader->filename, 
        error_message
      );
    }
  }
  else if (reader->format == VAR_WIGGLE_FMT) {
    int status = regexec(&(reader->var_value_regex), line, NUM_VAR_SUBMATCHES, var_matches, 0);
    if (!status) {
      int len = var_matches[1].rm_eo - var_matches[1].rm_so;
      strncpy(buffer, line + var_matches[1].rm_so, len);
      *start = atoi(buffer);
      reader->start = *start;
      len = var_matches[2].rm_eo - var_matches[2].rm_so;
      strncpy(buffer, line + var_matches[2].rm_so, len);
      *value = atof(buffer);
    }
    else if (status != REG_NOMATCH ) {
      regerror(status, &(reader->var_value_regex), error_message, ERROR_MESSAGE_SIZE);
      die(
        "Error parsing variable step value line in file: %s\n"
        "error message is %s\n",
        reader->filename, 
        error_message
      );
    }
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
    char *line = NULL;
    BOOLEAN result = read_wiggle_line(reader, &line);
    if (result == FALSE) {
      die(
        "Premature end of wiggle file %s.\n",
        filename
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
    
    myfree(line);
    return reader;
}

void free_wiggle_reader(WIGGLE_READER *reader) {
  myfree(reader->chrom);
  myfree(reader);
}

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

  char *line = NULL;
  BOOLEAN_T result = read_wiggle_line(reader, &line);
  if (result == TRUE) {

    if (is_track_line(line) == TRUE) {
      // Skip track lines
      myfree(line);
      result = read_wiggle_line(reader, &line);
    }

    if (is_format_line(line) == TRUE) {
      // Parse format lines and move to next line
      parse_wiggle_format_line(reader, line);
      myfree(line);
      result = read_wiggle_line(reader, &line);
    }

    if (result == TRUE) {
      parse_wiggle_value_line(reader, line, start, value);
      myfree(line);
    }
  }

  return result;
}

int get_wiggle_eof(WIGGLE_READER *reader) {
  return feof(reader->wiggle_file);
}

const char* get_wiggle_filename(WIGGLE_READER *reader) {
  return reader->filename;
}

