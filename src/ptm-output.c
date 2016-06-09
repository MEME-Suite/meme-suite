#include "motif-in.h"
#include "cisml.h"
#include "config.h"
#include "make-ptm-motifs.h"
#include "ptm-html-string.h"
#include "io.h"

const int MAX_HTML_MATCHES = 1000;

/**********************************************************************
 * This function saves PTM results as a tab-delimited text file
 *********************************************************************/
void print_ptm_text_file(FILE *ptm_file, PTM_OPTIONS_T options, SUMMARY_T summary) {
  
//  fprintf(ptm_file, "Hello World! options: %lu %lu %lu %lu\n", summary.num_mod, summary.num_modtype, summary.num_mod_passing, summary.num_modtype_passing);
  fprintf(ptm_file, "MEME version %s\n\n", VERSION);
  fprintf(ptm_file, "Alphabet= %.*s\n\n", 20, summary.alph->symbols + 1);
  fprintf(ptm_file, "Background letter frequencies\n");
  
  char* alph_letters = summary.alph->symbols + 1;
  ARRAY_T * bgfreqs = summary.bgfreqs;
  
  int i;
  
  for (i = 0; i < strlen(alph_letters) - 4; ++i) {
    fprintf(ptm_file, "%c %f ", alph_letters[i], get_array_item_defcheck(i, bgfreqs));
  }
  fprintf(ptm_file, "\n\n");

  ARRAYLST_T * mod_table_keys = summary.mod_table_keys;
  
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    unsigned long num_passing = (unsigned long) arraylst_size(mod_entry->seq_array);
    if (num_passing >= options.min_occurences) {
      fprintf(ptm_file, "MOTIF %s\n", hash_get_entry_key(hash_entry));
      fprintf(ptm_file, "letter-probability matrix: alength= %d w= %d nsites= %lu E= 0\n", (int) ( strlen(alph_letters) - 4 ), options.width, num_passing);
      
      MATRIX_T * freqs = mod_entry->freqs;
      int j;
      int k;
      for (j = 0; j < options.width; j++) {
        for (k = 0; k < strlen(alph_letters) - 4; k++) {
          fprintf(ptm_file, "%f\t", get_matrix_cell_defcheck(j, k, freqs));
        }
        fprintf(ptm_file, "\n");
      }
      fprintf(ptm_file, "\n");
    }
  }

  
  
};

void ptm_print_version(FILE *ptm_file) {
  fprintf(ptm_file, "PTM version %s, (Release date: %s)", VERSION, ARCHIVE_DATE);
};

void ptm_print_command_line(FILE *ptm_file, PTM_OPTIONS_T options) {
  fputs(options.command_line, ptm_file);
};

void ptm_print_parameters(FILE *ptm_file, PTM_OPTIONS_T options) {
  
  fprintf(ptm_file, "PARAMETERS:\n");
  fprintf(ptm_file, "allow clobber: %s\n", (options.allow_clobber ? "true" : "false"));
  fprintf(ptm_file, "psm filename: %s\n", options.psm_filename);
  fprintf(ptm_file, "protein database filename: %s\n", options.protein_database_filename);
  fprintf(ptm_file, "eliminate-repeats: %s\n", (options.eliminate_repeats ? "true" : "false"));
  fprintf(ptm_file, "eliminate repeat width: %d\n", options.eliminate_repeat_width);
  fprintf(ptm_file, "filter: %s\n", (options.filter ? "true" : "false"));
  if (options.filter) {
    fprintf(ptm_file, "filter field: %s\n", options.filter_field);
    if (options.filter_type == lteq) {
      fprintf(ptm_file, "filter type: <=\n");
    } else if (options.filter_type == lt) {
      fprintf(ptm_file, "filter type: <\n");
    } else if (options.filter_type == eq) {
      fprintf(ptm_file, "filter type: =\n");
    } else if (options.filter_type == gt) {
      fprintf(ptm_file, "filter type: >\n");
    } else if (options.filter_type == gteq) {
      fprintf(ptm_file, "filter type: >=\n");
    } else {
      fprintf(ptm_file, "filter type is unknown!\n");
    }
  }
  fprintf(ptm_file, "filter threshold: %f\n", options.filter_threshold);
  fprintf(ptm_file, "min-occurences: %d\n", options.min_occurences);
  fprintf(ptm_file, "width: %d\n", options.width);
  fprintf(ptm_file, "single-motif-per-mass: %s\n", (options.single_motif_per_mass ? "true" : "false"));
  fprintf(ptm_file, "command line: %s\n", options.command_line);
  fprintf(ptm_file, "output dirname: %s\n", options.output_dirname);
  fprintf(ptm_file, "html path: %s\n", options.html_path);
  fprintf(ptm_file, "text path: %s\n", options.text_path);
  fprintf(ptm_file, "html filename: %s\n", options.HTML_FILENAME);
  fprintf(ptm_file, "text filename: %s\n", options.TEXT_FILENAME);
  fprintf(ptm_file, "\n");

  
};

void ptm_print_summary(FILE *ptm_file, PTM_OPTIONS_T options, SUMMARY_T summary) {
  
  fprintf(ptm_file, "SUMMARY:\n");
  fprintf(ptm_file, "<ul>");
  fprintf(ptm_file, "<li>Number of Mods: %lu</li>", summary.num_mod);
  fprintf(ptm_file, "<li>Number of Mod Types: %lu</li>", summary.num_modtype);
  fprintf(ptm_file, "<li>Number of Mods Passing Filters: %lu</li>", summary.num_mod_passing);
  fprintf(ptm_file, "<li>Number of Mod Types Passing Filters: %lu</li>", summary.num_modtype_passing);
  fprintf(ptm_file, "</ul>");
  
  ARRAYLST_T * mod_table_keys = summary.mod_table_keys;
  
  int i;
  for (i = 0; i < arraylst_size(mod_table_keys); ++i) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    fprintf(ptm_file, "<img src=\"%s\">\n<br>\n", mod_entry->motif_file_name);
  }
  
//  fprintf(ptm_file, "<img src=\"%s\">", make_path_to_file(options.output_dirname, "S[79.9].png"));
//  fprintf(ptm_file, "%s\n", options.output_dirname);
  
  fprintf(ptm_file, "\n");
  
};


/**********************************************************************
 * This function saves PTM results as an HTML file
 *********************************************************************/
void print_ptm_html_file(FILE *ptm_file, PTM_OPTIONS_T options, SUMMARY_T summary) {
  const int MAX_TAG_SIZE = 1000;
  int html_string_size = strlen(ptm_html_string);
  int i = 0;
  for (i = 0; i < html_string_size; ++i) {
    if (ptm_html_string[i] != '@') {
      fputc(ptm_html_string[i], ptm_file);
    }
    else {
      char buffer[MAX_TAG_SIZE];
        ++i;
      int j = 0;
      while (ptm_html_string[i] != '@' && j < (MAX_TAG_SIZE - 1)) {
        buffer[j] = ptm_html_string[i];
        ++j;
        ++i;
      }
      if (ptm_html_string[i] != '@') {
        die("PTM tag buffer length exceeded\n");
      }
      buffer[j] = '\0';
      if (strcmp("version", buffer) == 0) {
        ptm_print_version(ptm_file);
      }
      else if (strcmp("command_line", buffer) == 0) {
        ptm_print_command_line(ptm_file, options);
      }
      else if (strcmp("summary", buffer) == 0) {
        ptm_print_summary(ptm_file, options, summary);
      }
      else if (strcmp("parameters", buffer) == 0) {
        ptm_print_parameters(ptm_file, options);
      }
    }
  }
  
}

void create_directory(PTM_OPTIONS_T options) {
  
  const BOOLEAN_T PRINT_WARNINGS = FALSE;
  if (create_output_directory(
                              options.output_dirname,
                              options.allow_clobber,
                              PRINT_WARNINGS
                              )
      ) {
    // Failed to create output directory.
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }
}

/**********************************************************************
 * This function saves the PTM results as a set of files in a
 * directory:
 *
 *   html_filename will be the name of the HTML output
 *   text_filename will be the name of the plain text output
 *
 * allow_clobber will determine whether or not existing files will
 * be overwritten.
 *********************************************************************/
void print_ptm_results(PTM_OPTIONS_T options, SUMMARY_T summary) {
  
/*  const BOOLEAN_T PRINT_WARNINGS = FALSE;
  if (create_output_directory(
                              options.output_dirname,
                              options.allow_clobber,
                              PRINT_WARNINGS
                              )
      ) {
    // Failed to create output directory.
    die("Couldn't create output directory %s.\n", options.output_dirname);
  }*/
  
  // Print plain text.
  FILE *ptm_file = fopen(options.text_path, "w");
  if (!ptm_file) {
    die("Couldn't open file %s for output.\n", options.text_path);
  }
  print_ptm_text_file(ptm_file, options, summary);
  fclose(ptm_file);
  
  // Print HTML
  ptm_file = fopen(options.html_path, "w");
  if (!ptm_file) {
    die("Couldn't open file %s for output.\n", options.html_path);
  }
  print_ptm_html_file(ptm_file, options, summary);
  fclose(ptm_file);
}
