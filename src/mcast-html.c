#include <stdio.h>
#include "mcast-html.h"
#include "mcast-html-string.h"

void mcast_print_motif_array(FILE *output) {
};

void mcast_print_sequence_filename(FILE *output) {
};

void mcast_print_num_sequences() {
};
void mcast_print_num_residues() {
};
void mcast_print_pattern_filename() {
};
void mcast_print_best_possible_rc_matches() {
};
void mcast_print_results() {
};
void mcast_print_version() {
};
void mcast_print_release_date() {
};
void mcast_print_command_line() {
};
void mcast_print_bg_source() {
};
void mcast_print_background_freqs() {
};
void mcast_print_java_script_data() {
};

/**********************************************************************
 * This function saves MCAST results as an HTML file
 *********************************************************************/
void print_mcast_matches_as_html(
  MCAST_MATCH_T **mcast_matches,
  MHMMSCAN_OPTIONS_T *options
) {
  assert(options != NULL);
  assert(mcast_matches != NULL);

  FILE *mcast_file = fopen(options->html_path, "w");
  if (!mcast_file) {
    die("Couldn't open file %s for output.\n", options->html_path);
  }
  const int MAX_TAG_SIZE = 1000;
  int html_string_size = strlen(mcast_html_string);
  int i = 0;
  for (i = 0; i < html_string_size; ++i) {
    if (mcast_html_string[i] != '@') {
      fputc(mcast_html_string[i], mcast_file);
    }
    else {
      char buffer[MAX_TAG_SIZE];
      ++i;
      int j = 0;
      while (mcast_html_string[i] != '@') {
        buffer[j] = mcast_html_string[i];
        ++j;
        ++i;
      }
      buffer[j] = '\0';
      if (strcmp("sequence_filename", buffer) == 0) {
        mcast_print_version(mcast_file);
      }
      else if (strcmp("num_sequences", buffer) == 0) {
        mcast_print_num_sequences();
      }
    }
  }
}
