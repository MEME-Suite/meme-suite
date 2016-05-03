#include "motif-in.h"
#include "cisml.h"
#include "config.h"
#include "ptm.h"
#include "ptm-html-string.h"
#include "io.h"

const int MAX_HTML_MATCHES = 1000;

/**********************************************************************
 * This function saves PTM results as a tab-delimited text file
 *********************************************************************/
void print_ptm_text_file(FILE *ptm_file, PTM_OPTIONS_T options) {
  
  char *header = "Hello, World!";
  fputs(header, ptm_file);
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
  fprintf(ptm_file, "filter: %s\n", (options.filter ? "true" : "false"));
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
  fprintf(ptm_file, "filter threshold: %f\n", options.filter_threshold);
  fprintf(ptm_file, "occurences: %d\n", options.occurences);
  fprintf(ptm_file, "min-width: %d\n", options.min_width);
  fprintf(ptm_file, "max-width: %d\n", options.max_width);
  fprintf(ptm_file, "single-motif-per-mass: %s\n", (options.single_motif_per_mass ? "true" : "false"));
  fprintf(ptm_file, "purge: %s\n", (options.purge ? "true" : "false"));
  fprintf(ptm_file, "purge threshold: %s\n", options.purge_threshold);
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
  fprintf(ptm_file, "<li>Number of Mods: %ul</li>", summary.num_mod);
  fprintf(ptm_file, "<li>Number of Mod Types: %ul</li>", summary.num_modtype);
  fprintf(ptm_file, "<li>Number of Mods Passing Filters: %ul</li>", summary.num_mod_passing);
  fprintf(ptm_file, "<li>Number of Mod Types Passing Filters: %ul</li>", summary.num_modtype_passing);
  fprintf(ptm_file, "</ul>");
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
/*  FILE *ptm_file = fopen(options.text_path, "w");
  if (!ptm_file) {
    die("Couldn't open file %s for output.\n", options.text_path);
  }
  print_ptm_text_file(ptm_file, options);
  fclose(ptm_file);*/
  
  // Print HTML
  FILE *ptm_file = fopen(options.html_path, "w");
  if (!ptm_file) {
    die("Couldn't open file %s for output.\n", options.html_path);
  }
  print_ptm_html_file(ptm_file, options, summary);
  fclose(ptm_file);
}

