#include <stdio.h>
#include "matrix.h"
#include "alphabet.h"
#include "config.h"
#include "mcast-html.h"
#include "mcast-html-string.h"
#include "motif.h"
#include "projrel.h"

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

void mcast_print_num_sequences(FILE *output, int num_seqs) {
  fprintf(output, "%d", num_seqs);
};

void mcast_print_num_residues(FILE *output, long num_residues) {
  fprintf(output, "%ld", num_residues);
};

void mcast_print_pattern_filename(FILE *output, MHMMSCAN_OPTIONS_T *options) {
  fputs(options->motif_filename, output);
};

void mcast_print_motif_list(FILE * output, MOTIF_T* motifs, int num_motifs) {
  fputs("\n", output);
  int i;
  for (i = 0; i < num_motifs; i++) {
    MOTIF_T *motif = motif_at(motifs, i);
    MOTIF_T *rc_motif = NULL;
    char *motif_id = get_motif_id(motif);
    int width = get_motif_length(motif);
    char *rc_motif_id = NULL;
    if (i < (num_motifs - 1)) {
      rc_motif = motif_at(motifs, i + 1);
      rc_motif_id = get_motif_id(rc_motif);
    }
    char *best_possible_match = get_best_possible_match(motif);
    char *best_possible_rc_match = NULL;
    if (rc_motif_id && strcmp(motif_id, rc_motif_id) == 0) {
      ++i; // Pair of identiical motif ids indicate forward/reverse pair.
      best_possible_rc_match = get_best_possible_match(rc_motif);
    }
    const char *indent = "               ";
    fprintf(output, "%s<tr>\n", indent);
    fprintf(output, "%s<td>%s</td>\n", indent, motif_id);
    fprintf(output, "%s<td>%d</td>\n", indent, width);
    fprintf(output, "%s<td class=\"sequence\">%s</td>\n", indent, best_possible_match);
    fprintf(output, "%s<td class=\"sequence\">%s</td>\n", indent, best_possible_rc_match);
    fprintf(output, "%s</tr>\n", indent);
    myfree(best_possible_match);
    myfree(best_possible_rc_match);
  }
};
 
const char *pick_color(int index) {
    const char *colors[] = {
      "aqua",
      "blue",
      "red",
      "fuchsia",
      "yellow",
      "lime",
      "teal",
      "#444444",
      "green",
      "silver",
      "purple",
      "olive",
      "navy",
      "maroon",
      "white"
    };

    return colors[index % 15];
}

void mcast_print_results(
  FILE *output,
  MCAST_MATCH_T **mcast_matches,
  int num_matches,
  MOTIF_T *motifs,
  int num_motifs,
  MHMMSCAN_OPTIONS_T *options
) {

  fprintf(
    output, 
    "<p>\n"
    "Each of the following %d matches has a <i>q</i>-value less than %g.\n"
    "<br>\n"
    "The motif matches shown have a position p-value less than %g.\n"
    "<br><b>Click on the arrow</b> (↧) next to the block diagram to view "
    "more information about a sequence.\n"
    "</p>\n",
    num_matches,
    options->p_thresh,
    options->motif_pthresh
  );
  fputs("<div style=\"text-align:left\">\n" ,output);
  int i;
  // Color bar for motifs
  for (i = 0; i < num_motifs; ++i) {
    MOTIF_T *motif = motif_at(motifs, i);
    MOTIF_T *rc_motif = NULL;
    char *motif_id = get_motif_id(motif);
    char *rc_motif_id = NULL;
    if (i < (num_motifs - 1)) {
      rc_motif = motif_at(motifs, i + 1);
      rc_motif_id = get_motif_id(rc_motif);
    }
    if (rc_motif_id && strcmp(motif_id, rc_motif_id) == 0) {
      ++i; // Pair of identiical motif ids indicate forward/reverse pair.
    }
    fprintf(
      output,
      "<table style=\"display:inline-block; padding:5px;\">"
      "<tr><td>"
      "<div style=\""
      "width: 20px; height: 20px; background-color:%s;border: 1px solid black\">"
      "</div></td>"
      "<td>Motif %s</td>"
      "</tr></table>\n",
      pick_color(i),
      motif_id
    );
  }
  fputs("</div>\n", output);
  fputs(
    "<table id=\"tbl_sequences\" style=\"width:100%; table-layout:fixed;\" border=\"0\">\n"
    "<thead><tr>\n"
    "<th class=\"col_more\"> </th>\n"
    "<th class=\"col_seq\">Sequence</th>\n"
    "<th class=\"col_start\">Start</th>\n"
    "<th class=\"col_stop\">Stop</th>\n"
    "<th class=\"col_score\">Score</th>\n"
    "<th class=\"col_pv\">\n"
    "<i>p</i>-value</th>\n"
    "<th class=\"col_ev\">\n"
    "<i>E</i>-value</th>\n"
    "<th class=\"col_qv\">\n"
    "<i>q</i>-value</th>\n"
    "<th class=\"col_extra\"> </th>\n"
    "<th class=\"col_more\"> </th>\n"
    "</tr></thead>\n"
    "<tbody>\n",
    output
  );
  for (i = 0; i < num_matches; ++i) {
    fprintf(
      output,
      "<tr>\n"
      "<td class=\"col_more\"> </td>\n"
      "<td class=\"col_seq\">%s</td>\n"
      "<td class=\"col_start\">%ld</td>\n"
      "<td class=\"col_stop\">%ld</td>\n"
      "<td class=\"col_score\">%g</td>\n"
      "<td class=\"col_pv\">%.3g</td>\n"
      "<td class=\"col_ev\">%.3g</td>\n"
      "<td class=\"col_qv\">%.3g</td>\n"
      "</tr>\n",
      get_mcast_match_seq_name(mcast_matches[i]),
      get_mcast_match_start(mcast_matches[i]),
      get_mcast_match_stop(mcast_matches[i]),
      get_mcast_match_score(mcast_matches[i]),
      get_mcast_match_pvalue(mcast_matches[i]),
      get_mcast_match_evalue(mcast_matches[i]),
      get_mcast_match_qvalue(mcast_matches[i])
    );
    int cluster_id = get_mcast_match_cluster_id(mcast_matches[i]);
    fprintf(
      output,
      "<tr class=\"col_bd\" id=\"cluster-%d_blocks\">\n"
      "<td class=\"col_more\">"
      "<a href=\"javascript:show_more('cluster-%d')\" "
      "class=\"more_arrow\" title=\"Toggle additional information\">↧</a></td>\n"
      "<td class=\"block_td\" colspan=\"8\">"
      "<div class=\"block_container\" id=\"cluster-%d_block_container\">\n"
      "<div class=\"block_plus_sym\">+</div>\n"
      "<div class=\"block_minus_sym\">-</div>\n"
      "<div class=\"block_rule\" style=\"width:28.3582089552239%\"></div>\n"
      "</div></td>\n"
      "</tr>\n",
      cluster_id,
      cluster_id,
      cluster_id
    );
  }
  fputs(
    "</tbody>\n"
    "</table>\n"
    "</div>\n"
    "</div>\n",
    output
  );
};

void mcast_print_version(FILE *output) {
  fprintf(output, "%s %s", VERSION, REVISION);
};

void mcast_print_release_date(FILE *output) {
  fputs(ARCHIVE_DATE, output);
};

void mcast_print_command_line(FILE *output, MHMMSCAN_OPTIONS_T *options) {
  fputs(options->command_line, output);
};

void mcast_print_bg_filename(FILE *output, MHMMSCAN_OPTIONS_T *options) {
    if (options->bg_filename == NULL) {
      fputs("non-redundant database", output);
    }
    else if (strcmp("--nrdb--", options->bg_filename) == 0) {
      fputs("non-redundant database", output);
    }
    else if (strcmp("--motif--", options->bg_filename) == 0) {
      fputs(options->motif_filename, output);
    }
    else if (strcmp("--uniform--", options->bg_filename) == 0) {
      fputs("uniform background", output);
    }
    else {
      fputs(options->bg_filename, output);
    }
};

void mcast_print_bg_freqs(
  FILE *output,
  ARRAY_T *bgfreqs,
  MHMMSCAN_OPTIONS_T *options
) {
  int asize = alph_size(options->alphabet, ALPH_SIZE);
  int i;
  for (i = 0; i < asize; i++) {
    if (i % 9 == 0) {
      fputc('\n', output);
    }
    fprintf(
      output,
      "%c: %1.3f ",
      alph_char(options->alphabet, i),
      get_array_item(i, bgfreqs)
    );
  }
};

void mcast_print_java_script_data() {
};

/**********************************************************************
 * This function saves MCAST results as an HTML file
 *********************************************************************/
void print_mcast_matches_as_html(
  MCAST_MATCH_T **mcast_matches,
  int num_matches,
  ARRAY_T *bgfreqs,
  MOTIF_T *motifs,
  int num_motifs,
  int num_seqs, 
  long num_residues,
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
        mcast_print_num_sequences(mcast_file, num_seqs);
      }
      else if (strcmp("num_residues", buffer) == 0) {
        mcast_print_num_residues(mcast_file, num_residues);
      }
      else if (strcmp("motif_array", buffer) == 0) {
        mcast_print_motif_array(mcast_file, motifs, num_motifs);
      }
      else if (strcmp("motif_list", buffer) == 0) {
        mcast_print_motif_list(mcast_file, motifs, num_motifs);
      }
      else if (strcmp("results", buffer) == 0) {
        mcast_print_results(
          mcast_file,
          mcast_matches,
          num_matches,
          motifs,
          num_motifs,
          options
        );
      }
      else if (strcmp("version", buffer) == 0) {
        mcast_print_version(mcast_file);
      }
      else if (strcmp("release_date", buffer) == 0) {
        mcast_print_release_date(mcast_file);
      }
      else if (strcmp("command_line", buffer) == 0) {
        mcast_print_command_line(mcast_file, options);
      }
      else if (strcmp("bg_source", buffer) == 0) {
        mcast_print_bg_filename(mcast_file, options);
      }
      else if (strcmp("background_freqs", buffer) == 0) {
        mcast_print_bg_freqs(mcast_file, bgfreqs, options);
      }
    }
  }
}
