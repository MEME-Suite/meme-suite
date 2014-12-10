#include <stdio.h>
#include "mcast-html.h"
#include "mcast-html-string.h"
#include "motif.h"

/******************************************************************************
  Print JavaScript code defining an array of motifs 
  and their best possible matches.
 *****************************************************************************/
void mcast_print_motif_array(FILE *output, MOTIF_T *motifs, int num_motifs) {
   int i;
   fputs("\n", output);
   for (i = 0; i < num_motifs; i++) {
     MOTIF_T *motif = motif_at(motifs, i);
     MOTIF_T *rc_motif = NULL;
     char *motif_id = get_motif_id(motif);
     char *rc_motif_id = NULL;
     if (i < (num_motifs - 1)) {
       rc_motif = motif_at(motifs, i + 1);
       rc_motif_id = get_motif_id(rc_motif);
     }
     char *best_possible_match = get_best_possible_match(motif);
     if (rc_motif_id && strcmp(motif_id, rc_motif_id) == 0) {
       ++i; // Pair of identiical motif ids indicate forward/reverse pair.
       char *best_possible_rc_match = get_best_possible_match(rc_motif);
       fprintf(
           output,
          "      motifs[\"%s\"] = new Motif(\"%s\", \"nucleotide\", \"%s\", \"%s\");\n",
          motif_id,
          motif_id,
          best_possible_match,
          best_possible_rc_match
       );
       myfree(best_possible_rc_match);
     }
     else {
       fprintf(
           output,
          "      motifs[\"%s\"] = new Motif(\"%s\", \"nucleotide\", \"%s\", \"%s\");\n",
          motif_id,
          motif_id,
          best_possible_match,
          "" 
       );
     }
     myfree(best_possible_match);
   }
};

void mcast_print_sequence_filename(FILE *output, MHMMSCAN_OPTIONS_T *options) {
  fputs(options->seq_filename, output);
};

void mcast_print_num_sequences() {
};
void mcast_print_num_residues() {
};
void mcast_print_pattern_filename(FILE *output, MHMMSCAN_OPTIONS_T *options) {
  fputs(options->motif_filename, output);
};

void mcast_motif_list(FILE * output, MOTIF_T* motifs) {  
  const char *indent = "               ";
  fprintf(output, "%s<tr>\n", indent);
  fprintf(output, "%s<td>%s</td>\n", indent, "");
  fprintf(output, "%s<td>%d</td>\n", indent, 6);
  fprintf(output, "%s<td class=\"sequence\">\n", indent);
  fprintf(output, "%s%s\n", indent, "");
  fprintf(output, "%s</td>\n", indent);
  fprintf(output, "%s<td class=\"sequence\">\n", indent);
  fprintf(output, "%s%s\n", indent, "");
  fprintf(output, "%s</td>\n", indent);
  fprintf(output, "%s</tr>\n", indent);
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
  MOTIF_T *motifs,
  int num_motifs,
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
        mcast_print_sequence_filename(mcast_file, options);
      }
      else if (strcmp("pattern_filename", buffer) == 0) {
        mcast_print_pattern_filename(mcast_file, options);
      }
      else if (strcmp("num_sequences", buffer) == 0) {
        mcast_print_num_sequences();
      }
      else if (strcmp("motif_array", buffer) == 0) {
        mcast_print_motif_array(mcast_file, motifs, num_motifs);
      }
    }
  }
}
