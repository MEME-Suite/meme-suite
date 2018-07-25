#include "motif-in.h"
#include "config.h"
#include "momo-output.h"
#include "momo-html-string.h"
#include "io.h"
#include "motif-spec.h"
#include "seq-reader-from-fasta.h"
#include "ceqlogo.h"
#include "momo-algorithm.h"
#include "momo-modl.h"
#include "fisher_exact.h"

const int MAX_HTML_MATCHES = 1000;

/**********************************************************************
 * This function saves MOMO results as a MEME motif file.
 *********************************************************************/
void print_momo_text_file(FILE *html_file, MOMO_OPTIONS_T options, SUMMARY_T summary) {
  
  fprintf(html_file, "MEME version %s\n\n", VERSION);
  fprintf(html_file, "Alphabet= %.*s\n\n", 20, summary.alph->symbols + 1);
  fprintf(html_file, "Background letter frequencies\n");
  
  const char* alph_letters = summary.alph_letters;
  ARRAY_T * bg_freqs = summary.bg_freqs;
  int i, j, k, l;
  
  for (i = 0; i < strlen(alph_letters); ++i) {
    fprintf(html_file, "%c %8.6f ", alph_letters[i], get_array_item_defcheck(i, bg_freqs));
  }
  fprintf(html_file, "\n\n");

  ARRAYLST_T * mod_table_keys = summary.mod_table_keys;
  
  for (i = 0; i < arraylst_size(mod_table_keys); i++) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    ARRAYLST_T* motifs = mod_entry->motifinfos;
    for (j = 0; j < arraylst_size(motifs); ++j) {
      MOTIF_INFO_T* motifinfo = arraylst_get(j, motifs);
      MOTIF_T* motif = motifinfo->motif;

      fprintf(html_file, "MOTIF %s\n", get_motif_id(motif));
      unsigned long motif_list_size = (unsigned long) arraylst_size(motifinfo->seqs);
      double m1, e1;
      exp10_logx(motif->log_evalue/log(10.0), m1, e1, 1);
      fprintf(html_file, "letter-probability matrix: alength= %d w= %d nsites= %lu E= %3.1fe%+04.0f\n", (int) (strlen(alph_letters)), options.width, motif_list_size, m1, e1);

      MATRIX_T* freqs = get_motif_freqs(motif);
      for (k = 0; k < options.width; k++) {
	for (l = 0; l < strlen(alph_letters); l++) {
	  fprintf(html_file, "%8.6f\t", get_matrix_cell_defcheck(k, l, freqs));
	}
	fprintf(html_file, "\n");
      }
      fprintf(html_file, "\n");
    }
  }
};

void momo_print_version(FILE *html_file) {
  fprintf(html_file, "MoMo version %s (Release date: %s)", VERSION, ARCHIVE_DATE);
};

void momo_finish_tsv_file(FILE *tsv_file, MOMO_OPTIONS_T options) {
  // Finish the TSV output
  char *version_message = "# MoMo (Modification Motifs): Version " VERSION " compiled on " __DATE__ " at " __TIME__ "\n";
  fprintf(tsv_file, "\n%s", version_message);
  fprintf(tsv_file, "# The format of this file is described at %s/%s.\n", SITE_URL, "doc/momo-output-format.html");
  fprintf(tsv_file, "# %s\n", options.command_line);
}

void momo_print_citing(FILE *html_file, MOMO_OPTIONS_T options) {
  fprintf(html_file, 
    "<p>If you use MoMo in your research, please cite the following paper:<br>\n"
    "%s\n<a href='%s'>[full text]</a></p>\n", 
    options.paper, options.link);
};

void momo_print_command_line(FILE *html_file, MOMO_OPTIONS_T options) {
  fputs(options.command_line, html_file);
};

void print_algorithm_name(MOMO_OPTIONS_T options, FILE *fp) {
  ALGORITHM_T algorithm = options.algorithm;
  if (algorithm == Simple) {
    fprintf(fp, "simple");
  } else if (algorithm == Motifx) {
    fprintf(fp, "motif-x");
  } else if (algorithm == Modl) { 
    fprintf(fp, "MoDL");
  } else {
    fprintf(fp, "UNKNOWN");
  }
}

void momo_print_parameters(FILE *html_file, MOMO_OPTIONS_T options) {
  int i;
  
  fprintf(html_file, "PARAMETERS:\n\n");
  
  // Algorithm
  fprintf(html_file, "algorithm: "); print_algorithm_name(options, html_file); fprintf(html_file, "\n");
  
  // PTM files
  ARRAYLST_T* phospho_filenames = options.phospho_filenames;
  fprintf(html_file, "post-translationally modified peptide filenames: \n");
  for (i = 0; i < arraylst_size(phospho_filenames); ++i) {
    char* phospho_filename = arraylst_get(i, phospho_filenames);
    fprintf(html_file, "\tfile %d: %s\n", i+1, phospho_filename);
  }

  // PTM types and mod pep column.
  FILETYPE_T filetype = options.filetype;
  FILETYPE_T bg_filetype = options.bg_filetype;
  if (filetype == Psm) {
    fprintf(html_file, "PTM filetype: %s\n", options.psm_type ? options.psm_type : "PSM");
    fprintf(html_file, "modified peptide column: '%s'\n", options.sequence_column);
  } else if (filetype == Prealigned) {
    fprintf(html_file, "PTM filetype: Raw\n");
  } else { // fasta
    fprintf(html_file, "PTM filetype: FASTA\n");
  }

  // Context sequence
  if (options.protein_database_filename) fprintf(html_file, "protein database filename: %s\n", options.protein_database_filename);
  if (options.protein_database_filename) {
    if (bg_filetype == Psm) {
      fprintf(html_file, "protein database format: PSM (error!)\n");
    } else if (bg_filetype == Prealigned) {
      fprintf(html_file, "protein database format: Raw\n");
    } else { // fasta
      fprintf(html_file, "protein database format: FASTA\n");
    }
  }
  
  fprintf(html_file, "motif width: %d\n", options.width);

  fprintf(html_file, "filter: %s\n", (options.filter ? "true" : "false"));
  if (options.filter) {
    fprintf(html_file, "\tfilter field: '%s'\n", options.filter_field);
    if (options.filter_type == Le) {
      fprintf(html_file, "\tfilter type: <=\n");
    } else if (options.filter_type == Lt) {
      fprintf(html_file, "\tfilter type: <\n");
    } else if (options.filter_type == Eq) {
      fprintf(html_file, "\tfilter type: =\n");
    } else if (options.filter_type == Gt) {
      fprintf(html_file, "\tfilter type: >\n");
    } else if (options.filter_type == Ge) {
      fprintf(html_file, "\tfilter type: >=\n");
    } else {
      fprintf(html_file, "\tfilter type is unknown!\n");
    }
    fprintf(html_file, "\tfilter threshold: %g\n", options.filter_threshold);
  }

  fprintf(html_file, "remove unknowns: %s\n", (options.remove_unknowns ? "true" : "false"));
  fprintf(html_file, "eliminate repeats: %s\n", options.eliminate_repeat_width > 0 ? "true" : "false");
  if (options.eliminate_repeat_width > 0)
    fprintf(html_file, "\teliminate repeat width: %d\n", options.eliminate_repeat_width);
  fprintf(html_file, "min occurrences: %d\n", options.min_occurrences);
  fprintf(html_file, "single motif per mass: %s\n", (options.single_motif_per_mass ? "true" : "false"));
  fprintf(html_file, "hash fasta: %s\n", (options.hash_fasta ? "true" : "false"));
  fprintf(html_file, "\thash fasta width: %d\n", options.hash_fasta_width);

  if (options.algorithm == Motifx) {
    fprintf(html_file, "score threshold: %g\n", options.score_threshold);
    fprintf(html_file, "p-value calculations: %s\n", options.harvard ? "inaccurate (emulate original motif-x)" : "accurate");
  }

  if (options.algorithm == Modl) {
    fprintf(html_file, "max motifs: %d\n", options.max_motifs);
    fprintf(html_file, "max iterations: %d\n", options.max_iterations);
    fprintf(html_file, "max no decrease iterations: %d\n", options.max_no_decrease);
  }
  
  // ints

  fprintf(html_file, "\n");
};

static int n_tests(
  char *motifid,
  int w,
  int alen
) {
  int i;
  int len = strlen(motifid);				// characters in motif name
  int n = w-1;						// non-key,non-X positions in motif
  // Get the number of non-key,non-X positions in the motif.
  for (i=0; i<len; i++) if (motifid[i] == 'X') n--;
  // Add one position for the final tests that failed if n < w-1.
  // if (n < w-1) n++; (removed because empirical p-values suffered)
  int n_tests = alen * n * (w - (n+1)/2.0);
  //printf("motif %s len %d w %d n %d n_tests %d\n", motifid, len, w, n, n_tests);
  return(n_tests);
} // n_tests

void momo_print_peptides(
  FILE *html_file, 
  MOMO_OPTIONS_T options, 
  SUMMARY_T summary
) {
  fprintf(html_file, "    <ul>\n");
  fprintf(html_file, "      <li>Algorithm: "); print_algorithm_name(options, html_file); fprintf(html_file, "</li>\n");
  fprintf(html_file, "      <li>Number of Mods: %lu</li>\n", summary.num_mod);
  fprintf(html_file, "      <li>Number of Mod Types: %lu</li>\n", summary.num_modtype);
  fprintf(html_file, "      <li>Number of Mods Passing Filters: %lu</li>\n", summary.num_mod_passing);
  fprintf(html_file, "      <li>Number of Mod Types Passing Filters: %lu</li>\n", summary.num_modtype_passing);
  fprintf(html_file, "    </ul><br>\n");
} // momo_print_peptides
  
void momo_print_motifs(
  FILE *html_file, 
  FILE *tsv_file, 
  MOMO_OPTIONS_T options, 
  SUMMARY_T summary
) {
  ARRAYLST_T * mod_table_keys = summary.mod_table_keys;
  int i, j, k;
  char *evalue_accurate = options.db_background ? "no" : "yes";

  for (i = 0; i < arraylst_size(mod_table_keys); ++i) {
    HASH_TABLE_ENTRY * hash_entry = arraylst_get(i, mod_table_keys);
    MOD_INFO_T * mod_entry = (MOD_INFO_T *) hash_get_entry_value(hash_entry);
    ARRAYLST_T * motifs = mod_entry->motifinfos;
    for (j = 0; j < arraylst_size(motifs); ++j) {
      MOTIF_INFO_T* currmotifinfo = arraylst_get(j, motifs);
      MOTIF_T * currmotif = currmotifinfo->motif;
      char* motifid = currmotif->id + 1;
      char* motif_name = mm_malloc(strlen(motifid) + 5);
      motif_name[0] = '\0';
      strncat(motif_name, motifid, strlen(motifid));
      strncat(motif_name, ".png", 4);
      
      char* logo_file = mm_malloc(strlen(options.output_dirname) + strlen(motifid) + 2);
      logo_file[0] = '\0';
      strncat(logo_file, options.output_dirname, strlen(options.output_dirname));
      strncat(logo_file, "/", 1);
      strncat(logo_file, motifid, strlen(motifid));
      CL_create1(currmotif, false, false, "MoMo", logo_file, false, true);
      
      if (options.algorithm == Motifx || options.algorithm == Modl) {
        double score = currmotifinfo->score;
        // to emulate original motif-x we use the counts in the remaining sequences;
	// otherwise we use all the matches in all the sequences
        int fg_matches, fg_size, bg_matches, bg_size;
        if (options.harvard) {
          fg_matches = currmotifinfo->fg_matches;
          fg_size = currmotifinfo->fg_size;
          bg_matches = currmotifinfo->bg_matches;
          bg_size = currmotifinfo->bg_size;
        } else {
          fg_matches = currmotifinfo->afg_matches;
          fg_size = currmotifinfo->afg_size;
          bg_matches = currmotifinfo->abg_matches;
          bg_size = currmotifinfo->abg_size;
        }
        // Get p-value, adjusted p-value and E-value.
        double n_tests = currmotifinfo->n_tests;
        double log_n_tests = log(n_tests);
	double m1, m2, m3;
	double e1, e2, e3;

        double log_pvalue = getLogFETPvalue(fg_matches, fg_size, bg_matches, bg_size, false);
	exp10_logx(log_pvalue/log(10.0), m1, e1, 1);

	double log_norm_pvalue = LOGEV(log_n_tests, log_pvalue);
	exp10_logx(log_norm_pvalue/log(10.0), m2, e2, 1);

        double log_evalue = log_pvalue + log_n_tests;
	exp10_logx(log_evalue/log(10.0), m3, e3, 1);

        double bg_fold = (double) fg_matches*bg_size / (bg_matches*fg_size);

	// Get p-value and E-value based on shuffled foreground.
	//int sfg_matches = currmotifinfo->sfg_matches;
	//int sfg_size = currmotifinfo->sfg_size;
	//double sfg_log_pvalue = getLogFETPvalue(fg_matches, fg_size, sfg_matches, sfg_size, false);
	//double sfg_log_evalue = currmotif->log_evalue = sfg_log_pvalue + log_n_tests;
	//double m2, e2;
	//exp10_logx(sfg_log_evalue/log(10.0), m2, e2, 1);
        // Get fold enrichements.
        //double bg_fold = (double) fg_matches*bg_size / (bg_matches*fg_size);
        //double sfg_fold = (double) fg_matches*sfg_size / (sfg_matches*fg_size);

        // Print TSV header if first motif.
	if (i==0 && j==0) fprintf(tsv_file, 
          //"motif\tscore\tfg match\tfg size\tbg match\tbg size\tfg/bg\tsfg match"
          //"\tsfg size\tfg/sfg\tE-value (fg vs bg)\tE-value (fg vs sfg)\n");
          "motif\tscore\tfg match\tfg size\tbg match\tbg size\tfg/bg\ttests"
          "\tp-value\tadjusted p-value\tE-value\tE-value accurate?\n");
	fprintf(html_file, 
          //"  <li>motif: %s score: %.2f fg: %d/%d bg: %d/%d fg/bg: %.1f"
	  //" sfg: %d/%d fg/sfg: %.1f E-value (fg vs bg): %3.1fe%+04.0f E-value (fg vs sfg): %3.1fe%+04.0f<br>\n",
          //motifid, score, fg_matches, fg_size, bg_matches, bg_size, bg_fold,
          //sfg_matches, sfg_size, sfg_fold, m1, e1, m2, e2);
          //motifid, score, fg_matches, fg_size, bg_matches, bg_size, bg_fold,
          //sfg_matches, sfg_size, sfg_fold, m1, e1, m2, e2);
          "  <li>motif: %s score: %.2f fg: %d/%d bg: %d/%d fg/bg: %.1f"
	  "  tests: %.0f <i>p</i>-value: %3.1fe%+04.0f adjusted <i>p</i>-value: %3.1fe%+04.0f <i>E</i>-value: %3.1fe%+04.0f"
          "  E-value accurate? %s<br>\n",
          motifid, score, fg_matches, fg_size, bg_matches, bg_size, bg_fold,
          n_tests, m1, e1, m2, e2, m3, e3, 
          evalue_accurate);
	fprintf(tsv_file, 
          //"%s\t%.2f\t%d\t%d\t%d\t%d\t%.1f" 
	  //"\t%d\t%d\t%.1f\t%3.1fe%+04.0f\t%3.1fe%+04.0f\n", 
          //motifid, score, fg_matches, fg_size, bg_matches, bg_size, bg_fold,
          //sfg_matches, sfg_size, sfg_fold, m1, e1, m2, e2);
          "%s\t%.2f\t%d\t%d\t%d\t%d\t%.1f" 
	  "\t%.0f\t%3.1fe%+04.0f\t%3.1fe%+04.0f\t%3.1fe%+04.0f\t%s\n", 
          motifid, score, fg_matches, fg_size, bg_matches, bg_size, bg_fold,
          n_tests, m1, e1, m2, e2, m3, e3, evalue_accurate);

        // Print the p-values for debugging.
	if (options.printp) { 
          //double m1, e1, m2, e2, m3, e3, m4, e4;

	  //exp10_logx(log_pvalue/log(10.0), m1, e1, 1);
          //double log_norm_pvalue = LOGEV(log_n_tests, log_pvalue);
	  //exp10_logx(log_norm_pvalue/log(10.0), m2, e2, 1);

	  //exp10_logx(sfg_log_pvalue/log(10.0), m3, e3, 1);
          //double sfg_log_norm_pvalue = LOGEV(log_n_tests, sfg_log_pvalue);
	  //exp10_logx(sfg_log_norm_pvalue/log(10.0), m4, e4, 1);
          //printf("%s ntests: %.0f p-value %4.2fe%+04.0f norm_p-value %4.2fe%+04.0f shuffled p-value %4.2fe%+04.0f shuffled norm_p-value: %4.2fe%+04.0f\n", motifid, ntests, m1, e1, m2, e2, m3, e3, m4, e4); 
          //printf("%s ntests: %d p-value %4.2fe%+04.0f norm_p-value %4.2fe%+04.0f shuffled p-value %4.2fe%+04.0f shuffled norm_p-value: %4.2fe%+04.0f\n", motifid, currmotifinfo->n_tests, m1, e1, m2, e2, m3, e3, m4, e4); 
          //printf("%s ntests: %d p-value %4.2fe%+04.0f norm_p-value %4.2fe%+04.0f shuffled p-value %4.2fe%+04.0f shuffled norm_p-value: %4.2fe%+04.0f score: %.2f \n", motifid, currmotifinfo->n_tests, m1, e1, m2, e2, m3, e3, m4, e4, score);
          printf("%s score: %.2f ntests: %.0f p-value: %4.2fe%+04.0f norm_p-value: %4.2fe%+04.0f E-value: %4.2fe%+04.0f E-value_accurate? %s\n", 
            motifid, score, n_tests, m1, e1, m2, e2, m3, e3, evalue_accurate);
        }
      } else if (options.algorithm == Simple) {
        currmotif->log_evalue = 0;
        // Print TSV header if first motif.
	if (i==0 && j==0) fprintf(tsv_file, "motif\tfg_matches\n");
        fprintf(html_file, "  <li>motif: %s fg_matches: %d<br>\n", motifid, currmotifinfo->fg_matches);
        fprintf(tsv_file, "%s\t%d\n", motifid, currmotifinfo->fg_matches);
      }
      
      fprintf(html_file, "      <img src=\"%s\" alt=\"sequence logo of motif\"><br>\n", motif_name);
      fprintf(html_file, 
        "      <button onclick=\"change_display('occ_%d_%d')\">Show/Hide Motif Occurrences</button>\n"
        "      <div style='display:none' id='occ_%d_%d'>\n"
        "        <pre class='console'>\n",
        i, j, i, j);
      for (k = 0; k < arraylst_size(currmotifinfo->seqs); ++k) {
        char* curr_motifinfo_seq = arraylst_get(k, currmotifinfo->seqs);
        fprintf(html_file, "%s\n", curr_motifinfo_seq);
      }
      fprintf(html_file, 
        "      </pre>\n"
        "    </div>\n"
        "    <br><br>\n"
        "  </li>\n"
      );
      
      // cleanup
      myfree(motif_name);
      myfree(logo_file);
    }
    // Print out MoDL log
    if (options.algorithm == Modl) {
      fprintf(html_file,
        "  <li>\n"
        "    <button onclick=\"change_display('log_%d')\"><b>Show/Hide MoDL Log:</b></button>\n"
        "    <div style='display:none' id='log_%d'>\n"
        "      <ul>\n"
        "        <li><b>MoDL Log</b></li>\n",
        i, i);
      MATRIX_T* bg_freqs = NULL;
      bg_freqs = get_count_matrix(bg_freqs, mod_entry->bg_seq_list, NULL, &options, &summary);
      for (j = 0; j < options.width; ++j) {
        for (k = 0; k < strlen(summary.alph_letters); ++k) {
          set_matrix_cell_defcheck(j,k,get_matrix_cell_defcheck(j,k,bg_freqs)/arraylst_size(mod_entry->bg_seq_list),bg_freqs);
        }
      }
      
      ARRAYLST_T* modl_ops = mod_entry->modl_ops;
      ARRAYLST_T* temp_list = arraylst_create();
      double minDL = INFINITY;
      for (j = 0; j < arraylst_size(modl_ops); ++j) {
        MODL_STEP_T* step = arraylst_get(j, modl_ops);
        fprintf(html_file, "      <li>STEP: %d, DL: %g<br>\n", j, step->score);
        do_step(step, temp_list, bg_freqs, options.max_motifs, &options, &summary, mod_entry);
        if (step->score < minDL) minDL = step->score;
        for (k = 0; k < arraylst_size(temp_list); ++k) {
          fprintf(html_file, "        %s<br>\n", regexmotif_to_string(arraylst_get(k, temp_list), mod_entry, &summary, &options));
        }
        fprintf(html_file, "      </li>\n");
      }
      fprintf(html_file, 
        "      </ul>\n"
        "    </div><br>\n"
        "    <b>Final DL: %g</b>\n" 
        "  <br><br></li>\n",
        minDL);
      free_matrix(bg_freqs);
    } // modl
  } // i
  
} // momo_print_motifs

/**********************************************************************
 * This function saves MOMO results as an HTML file
 *********************************************************************/
void print_momo_html_and_tsv_files(
  FILE *html_file, 
  FILE *tsv_file,
  MOMO_OPTIONS_T options, 
  SUMMARY_T summary
) {
  const int MAX_TAG_SIZE = 1000;
  int html_string_size = strlen(momo_html_string);
  int i = 0;
  for (i = 0; i < html_string_size; ++i) {
    if (momo_html_string[i] != '@') {
      fputc(momo_html_string[i], html_file);
    }
    else {
      char buffer[MAX_TAG_SIZE];
        ++i;
      int j = 0;
      while (momo_html_string[i] != '@' && j < (MAX_TAG_SIZE - 1)) {
        buffer[j] = momo_html_string[i];
        ++j;
        ++i;
      }
      if (momo_html_string[i] != '@') {
        die("MoMo tag buffer length exceeded\n");
      }
      buffer[j] = '\0';
      if (strcmp("version", buffer) == 0) {
        momo_print_version(html_file);
      }
      else if (strcmp("citing", buffer) == 0) {
        momo_print_citing(html_file, options);
      }
      else if (strcmp("command_line", buffer) == 0) {
        momo_print_command_line(html_file, options);
      }
      else if (strcmp("peptides", buffer) == 0) {
        momo_print_peptides(html_file, options, summary);
      }
      else if (strcmp("motifs", buffer) == 0) {
        momo_print_motifs(html_file, tsv_file, options, summary);
      }
      else if (strcmp("parameters", buffer) == 0) {
        momo_print_parameters(html_file, options);
      }
    }
  }
  momo_finish_tsv_file(tsv_file, options);
}

void create_directory(MOMO_OPTIONS_T options) {
  
  const bool PRINT_WARNINGS = false;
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
 * This function saves the MOMO results as a set of files in a
 * directory:
 *
 *   html_filename will be the name of the HTML output
 *   text_filename will be the name of the plain text output
 *
 * allow_clobber will determine whether or not existing files will
 * be overwritten.
 *********************************************************************/
void print_momo_results(MOMO_OPTIONS_T options, SUMMARY_T summary) {
  
  // Create directory for motifs to have a location
  create_directory(options);
  
  // Print HTML and TSV (must come first so it can set the E-values)
  FILE *html_file = fopen(options.html_path, "w");
  if (!html_file) {
    die("Couldn't open file %s for output.\n", options.html_path);
  }
  FILE *tsv_file = fopen(options.tsv_path, "w");
  if (!tsv_file) {
    die("Couldn't open file %s for output.\n", options.tsv_path);
  }
  print_momo_html_and_tsv_files(html_file, tsv_file, options, summary);
  fclose(html_file);
  fclose(tsv_file);

  // Print plain text.
  FILE *text_file = fopen(options.text_path, "w");
  if (!text_file) {
    die("Couldn't open file %s for output.\n", options.text_path);
  }
  print_momo_text_file(text_file, options, summary);
  fclose(text_file);
  
}
