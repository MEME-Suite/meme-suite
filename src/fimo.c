/********************************************************************
 * FILE: fimo.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 12/17/2004
 * PROJECT: MEME suite
 * COPYRIGHT: 2004-2007, UW
 ********************************************************************/

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "matrix.h"
#include "alphabet.h"
#include "cisml.h"
#include "dir.h"
#include "fasta-io.h"
#include "io.h"
#include "pssm.h"
#include "meme-io.h"
#include "string-list.h"
#include "simple-getopt.h"
#include "utils.h"
#include "xml-util.h"

#define MAX_PALINDROMIC_OVERLAP_ALLOWED 0.8
#define min(a,b)      (a<b)?a:b

#define HTML_STYLESHEET "fimo-to-html.xsl"
#define CSS_STYLESHEET "cisml.css"
#define TEXT_STYLESHEET "fimo-to-text.xsl"
#define GFF_STYLESHEET "fimo-to-gff.xsl"
#define XML_FILENAME "fimo.xml"
#define HTML_FILENAME "fimo.html"
#define TEXT_FILENAME "fimo.txt"
#define GFF_FILENAME "fimo.gff"

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

/**********************************************************************
 * This function saves the FIMO results as a set of files in a 
 * directory. The files include:
 *   fimo.xml which uses the CisML schema
 *   fimo.txt which uses plain text with tab-delimited columns
 *   fimo.gff which uses the gff file format.
 *********************************************************************/
static void output_full_results(
  CISML_T *cisml, 
  char *output_dirname, 
  BOOLEAN_T allow_clobber
) {

  // Create output directory
  if (create_output_directory(
       output_dirname, 
       allow_clobber, 
       FALSE /* Don't print warning messages */
      )
    ) {
    // Failed to create output directory.
    die("Couldn't create output directory %s.\n", output_dirname);
  }
  // Create the paths to the output files
  char *html_stylesheet_path = make_path_to_file(ETC_DIR, HTML_STYLESHEET);
  char *css_stylesheet_path = make_path_to_file(ETC_DIR, CSS_STYLESHEET);
  char *text_stylesheet_path = make_path_to_file(ETC_DIR, TEXT_STYLESHEET);
  char *gff_stylesheet_path = make_path_to_file(ETC_DIR, GFF_STYLESHEET);
  char *xml_path = make_path_to_file(output_dirname, XML_FILENAME);
  char *html_path = make_path_to_file(output_dirname, HTML_FILENAME);
  char *text_path = make_path_to_file(output_dirname, TEXT_FILENAME);
  char *gff_path = make_path_to_file(output_dirname, GFF_FILENAME);
  char *html_stylesheet_copy_path = make_path_to_file(output_dirname, HTML_STYLESHEET);
  char *css_stylesheet_copy_path = make_path_to_file(output_dirname, CSS_STYLESHEET);
  FILE *xml_file = fopen(xml_path, "w");
  if (!xml_file) {
    die("Couldn't open file %s for output.\n", xml_path);
  }

  // Output XML 
  print_cisml(xml_file, cisml);
  fclose(xml_file);

  // Output HTML
  print_xml_filename_to_filename_using_stylesheet(xml_path, html_stylesheet_path, html_path);

  // Output text
  print_xml_filename_to_filename_using_stylesheet(xml_path, text_stylesheet_path, text_path);

  // Output GFF
  print_xml_filename_to_filename_using_stylesheet(xml_path, gff_stylesheet_path, gff_path);

  // Copy XML to HTML and CSS stylesheets to output directory
  copy_file(html_stylesheet_path, html_stylesheet_copy_path);
  copy_file(css_stylesheet_path, css_stylesheet_copy_path);

  myfree(html_stylesheet_path);
  myfree(html_stylesheet_copy_path);
  myfree(css_stylesheet_path);
  myfree(css_stylesheet_copy_path);
  myfree(text_stylesheet_path);
  myfree(gff_stylesheet_path);
  myfree(xml_path);
  myfree(html_path);
  myfree(text_path);
  myfree(gff_path);
}

/**********************************************************************
 * This function saves the FIMO results as a set of files in a 
 * directory. The files include:
 *   fimo.xml which uses the CisML schema
 *   fimo.txt which uses plain text with tab-delimited columns
 *   fimo.gff which uses the gff file format.
 *********************************************************************/
static void output_only_text_results(CISML_T *cisml) {

  const char* etc_dir = get_meme_etc_dir();

  // Create the paths to the output files
  char *text_stylesheet_path = make_path_to_file((char*)etc_dir, TEXT_STYLESHEET);
  char tmp_filename[L_tmpnam]; 
  char *filename = tmpnam(tmp_filename);
  if (! filename) {
    die("Couldn't create temporary file for text results\n");
  }
  FILE *xml_file = fopen(filename, "w");
  if (!xml_file) {
    die("Couldn't open file %s for output.\n", "fimo.xml");
  }

  // Output XML 
  print_cisml(xml_file, cisml);
  fclose(xml_file);

  // Output text
  print_xml_filename_to_file_using_stylesheet(filename, text_stylesheet_path, stdout);

  myfree(text_stylesheet_path);
  remove(filename);

}

/*************************************************************************
 *  Build a Position Specific Scoring Matrix (PSSM) for a motif. 
 *  The matrix will contain one row for each position in the motif
 *  and one column for each possible nucleotide.
 *
 *  Caller is responsible for freeing the matrix.
 *************************************************************************/
static MATRIX_T* build_motif_pssm(
  MOTIF_T* motif, 
  ARRAY_T* bg_freqs 
) 
{
  assert(motif != NULL);
  assert(bg_freqs != NULL);

  const int alph_size = get_alph_size(ALPH_SIZE);
  const int num_motif_positions = get_num_rows(motif->freqs);

  MATRIX_T* pssm = allocate_matrix(num_motif_positions, alph_size);

  // Process in column major order to avoid re-calculating bg_likelihood
  double total_bg_likelihood = 0.0;
  double total_fg_likelihood = 0.0;
  int alph_index;
  for (alph_index = 0; alph_index < alph_size; alph_index++) {
    double bg_likelihood = get_array_item(alph_index, bg_freqs);
    total_bg_likelihood += bg_likelihood;
    int motif_position_index;
    for (motif_position_index = 0; 
      motif_position_index < num_motif_positions; 
      motif_position_index++) {
      double fg_likelihood = 
        get_matrix_cell(motif_position_index, alph_index, motif->freqs);
      total_fg_likelihood += fg_likelihood;
      double log_odds = my_log2(fg_likelihood / bg_likelihood);
      // Caution: we're avoiding the overhead of a function call here
      // by operating directly on the matrix data structure.
      pssm->rows[motif_position_index]->items[alph_index] = log_odds;
    }
  }

  const double epsilon = 0.001;
  assert((total_bg_likelihood - 1.0) < epsilon);
  assert((total_fg_likelihood - (double) num_motif_positions) < epsilon);

  return pssm;
}

/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each 
 * site in the sequence using the given nucleotide frequencies.
 *************************************************************************/
static void fimo_score_sequence(
  SEQ_T*          seq,
  MOTIF_T*        motif,
  ARRAY_T*        bg_freqs,
  char*           feature_type,
  char*           seq_name,
  double          pthresh,
  SCANNED_SEQUENCE_T* scanned_seq
)
{
  assert(seq != NULL);
  assert(motif != NULL);
  assert(bg_freqs != NULL);

  // Get data for sequence
  if (seq_name == NULL) {
    seq_name = get_seq_name(seq);
  }
  char* raw_seq = get_raw_sequence(seq);
  int seq_length = get_seq_length(seq);

  // Prepare storage for the string representing the portion  
  // of the reference sequence within the window.
  char* window_seq = (char *) mm_malloc(sizeof(char) * (motif->length + 1));
  window_seq[motif->length] = '\0';
  
  // Build PSSM for motif
  MATRIX_T* pssm = build_motif_pssm(motif, bg_freqs);

  // Build tables to translate log-odds scores to p-values
  scale_pssm(pssm, 100);
  ARRAY_T* pv_lookup = NULL;
  pv_lookup = get_pv_lookup(
    pssm, 
    100,
    get_num_cols(pssm), 
    bg_freqs
  );

  // Get a character for the strand.
  char strand = 0;
  if (motif->id!= NULL) {
    strand = *motif->id; /* FIXME: This will not work when we generalize
                            the motif naming convention. */
  }
  else {
    strand = '.';
  }

  int max_index = seq_length - motif->length + 1;
  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);

  // For each site in the sequence
  int seq_index;
  for (seq_index = 0; seq_index < max_index; seq_index++) {
    BOOLEAN_T skip_window = FALSE;
    BOOLEAN_T found_gap = FALSE;
    double log_odds = 0.0;

    if ((verbosity >= HIGH_VERBOSE) && (((seq_index + 1) % 10000000) == 0)) {
      fprintf(stderr, "Scoring position %d.\n", seq_index + 1);
    }

    // For each site in the motif window
    int motif_position;
    for (motif_position = 0; motif_position < motif->length; motif_position++) {
      char c = raw_seq[seq_index + motif_position];
      window_seq[motif_position] = c;

      // Check for gaps at this site
      if(c == '-' || c == '.') {
          found_gap = TRUE;
          skip_window = TRUE;
          break;
      }

      // Check for ambiguity codes at this site
      int alph_index = alphabet_index(c, alphabet);
      if (alph_index > alph_size) {
          skip_window = TRUE;
          break;
      }
      log_odds += get_matrix_cell(motif_position, alph_index, pssm);
    }

    if (skip_window == FALSE) {
      if ((int)log_odds >= get_array_length(pv_lookup)) {
	      log_odds = (float)(get_array_length(pv_lookup) - 1);
      }
      double pvalue = get_array_item((int) log_odds, pv_lookup);

      if (pvalue <= pthresh) {
        int start = 0;
        int stop = 0;
        if (strand == '-') {
          // Reverse the sense of start/stop for the reverse strand
          start = seq_index + motif->length;
          stop = seq_index + 1;
        }
        else {
          start = seq_index + 1;
          stop = seq_index + motif->length;
        }
        MATCHED_ELEMENT_T *element = 
          allocate_matched_element(start, stop, window_seq, scanned_seq);
        set_matched_element_score(element, log_odds);
        set_matched_element_pvalue(element, pvalue);
      } 
      else {
        add_scanned_sequence_scanned_element(scanned_seq);
      }
    }
  }

  free_array(pv_lookup);
  free_matrix(pssm); 
  myfree(window_seq);
}

/*************************************************************************
 * Entry point for fimo
 *************************************************************************/
int main(int argc, char *argv[]) {

  char* bg_filename = NULL;
  char *output_dirname = "fimo_out";
  BOOLEAN_T allow_clobber = TRUE;
  int max_seq_length = MAX_SEQ;
  char* motif_name = "motif"; // Use this motif name in the output.
  char* seq_name = NULL;      // Use this sequence name in the output.
  STRING_LIST_T* selected_motifs = NULL;
  double pthresh = 1e-6;
  double pseudocount = 0.1;
  BOOLEAN_T text_only = FALSE;
  BOOLEAN_T compute_qvalues = TRUE;
  program_name = "fimo";

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  const int num_options = 10;
  cmdoption const motif_scan_options[] = {
    {"bgfile", REQUIRED_VALUE},
    {"max-seq-length", REQUIRED_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"output-pthresh", REQUIRED_VALUE},
    {"no-qvalue", NO_VALUE},
    {"text", NO_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  int option_index = 0;

  // Define the usage message.
  char usage[] = 
    "USAGE: fimo [options] <motif file> <sequence file>\n"
    "\n"
    "   Options:\n"
    "     --bgfile <background> (default from NR sequence database)\n"
    "     --max-seq-length <int> (default=1e6)\n"
    "     --motif <id> (default=all)\n"
    "     --motif-pseudo <float> (default=0.1)\n"
    "     --o <output dir> (default=fimo_out)\n" 
    "     --oc <output dir> (default=fimo_out)\n" 
    "     --output-pthresh <float> (default 1e-6)\n"
    "     --no-qvalue\n"
    "     --text\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "\n"
    "   Use \'-\' for <sequence file> to read the database from standard input.\n"
    "   Use \'--bgfile motif-file\' to read the background from the motif file.\n"
    "\n";

  // Parse the command line.
  if (simple_setopt(argc, argv, num_options, motif_scan_options) != NO_ERROR) {
    die("Error processing command line options: option name too long.\n");
  }

  while (TRUE) { 
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

    // Read the next option, and break if we're done.
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    } 
    else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    if (strcmp(option_name, "bgfile") == 0){
      bg_filename = option_value;
    }
    else if (strcmp(option_name, "max-seq-length") == 0) {
      max_seq_length = (int)atof(option_value); // Use atof and cast to be able to read things like 1e8.
    } 
    else if (strcmp(option_name, "motif") == 0){
      if (selected_motifs == NULL) {
        selected_motifs = new_string_list();
      }
      add_string(option_value, selected_motifs);
    } 
    else if (strcmp(option_name, "motif-pseudo") == 0){
      pseudocount = atof(option_value);
    } 
    else if (strcmp(option_name, "o") == 0){
      // Set output directory with no clobber
      output_dirname = option_value;
      allow_clobber = FALSE;
    } 
    else if (strcmp(option_name, "oc") == 0){
      // Set output directory with clobber
      output_dirname = option_value;
      allow_clobber = TRUE;
    } 
    else if (strcmp(option_name, "output-pthresh") == 0){
      pthresh = atof(option_value);
    } 
    else if (strcmp(option_name, "no-qvalue") == 0){
      compute_qvalues = FALSE;
    } 
    else if (strcmp(option_name, "text") == 0){
      text_only = TRUE;
    } 
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
  }

  // Must have sequence and motif file names
  if (argc != option_index + 2) {
    fprintf(stderr, usage);
    exit(EXIT_FAILURE);
  } 
  char* meme_filename = argv[option_index];
  option_index++;
  char* fasta_filename = argv[option_index];
  option_index++;

  // Create cisml data structure for recording results
  CISML_T *cisml = allocate_cisml("fimo", meme_filename, fasta_filename);
  set_cisml_site_pvalue_cutoff(cisml, pthresh);

  /**********************************************
   * Read the motifs.
   **********************************************/
  int num_motifs = 0; 
  int num_motifs_after_rc = 0; 
  MOTIF_T motifs[2 * MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand;
  ARRAY_T* bg_freqs = NULL;
  BOOLEAN_T read_file = FALSE;

  // Assume MEME XML file.
  read_file = read_meme_xml_file(
     meme_filename,
     bg_filename,
     pseudocount,
     &num_motifs,
     motifs,
     &motif_occurrences,
     &has_reverse_strand,
     &bg_freqs
  );

  if (read_file == FALSE) {
    // Wasn't MEME XML, try old file format.
    read_meme_file(
       meme_filename,
       bg_filename,
       pseudocount,
       &num_motifs,
       motifs,
       &motif_occurrences,
       &has_reverse_strand,
       &bg_freqs
    );
  }
  // We don't make use of the motif occurence data
  free_string_list(motif_occurrences);

  // If both strands, make reverse complements.
  if (has_reverse_strand) {
    num_motifs_after_rc = num_motifs;
    add_reverse_complements(&num_motifs_after_rc, motifs);
    assert(num_motifs_after_rc == (2 * num_motifs));
  }

  /**************************************************************
   * Score each of the sites for each of the selected motifs.
   **************************************************************/
  int motif_index;
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {

    MOTIF_T* motif = &(motifs[motif_index]);
    char* motif_id = get_motif_id(motif);
    char* bare_motif_id = motif_id;
    // Drop the strand indicator from the motif id
    if (*bare_motif_id == '+' || *bare_motif_id == '-') {
      bare_motif_id++;
    }

    // Create cisml pattern and add to cisml record
    PATTERN_T *pattern = allocate_pattern(motif_id, motif_id);
    add_cisml_pattern(cisml, pattern);

    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(
        stderr, 
        "Using motif %s of width %d.\n",
        motif_id,
        motif->length
        );
    }

    // Open the FASTA file for reading.
    FILE* fasta_file = NULL;
    if (open_file(fasta_filename, "r", TRUE, "FASTA", "sequences", &fasta_file) == 0) {
      die("Couldn't open the file %s.\n", fasta_filename);
    }

    if ((selected_motifs == NULL)
      || (have_string(bare_motif_id, selected_motifs) == FALSE)) {

      // Read the FASTA file one sequence at a time.
      SEQ_T* sequence = NULL;
      while (read_one_fasta(fasta_file, max_seq_length, &sequence)) {

        seq_name = get_seq_name(sequence);

        // Create a scanned_sequence record and record it in pattern.
        SCANNED_SEQUENCE_T *scanned_seq = 
          allocate_scanned_sequence(seq_name, seq_name, pattern);
        set_scanned_sequence_length(scanned_seq, get_seq_length(sequence));
        
	if (verbosity >= HIGH_VERBOSE) {
	  fprintf(stderr, "Scoring forward strand.\n");
	}

        // Score the forward strand.
        fimo_score_sequence(
          sequence,
          motif, 
          bg_freqs, 
          motif_name, 
          seq_name, 
          pthresh,
          scanned_seq
        );

        // Score the reverse strand.
        if (has_reverse_strand) {
	  if (verbosity >= HIGH_VERBOSE) {
	    fprintf(stderr, "Scoring reverse strand.\n");
	  }
          MOTIF_T* rev_motif = &(motifs[num_motifs + motif_index]);
          fimo_score_sequence(
            sequence,
            rev_motif, 
            bg_freqs, 
            motif_name, 
            seq_name, 
            pthresh,
            scanned_seq
          );
        }

        free_seq(sequence);
         
      }  // All sequences parsed

      fclose(fasta_file);

      // Compute q-values, if requested.
      if (compute_qvalues) {
        pattern_calculate_qvalues(pattern);
      }

    } 
    else {
      if (verbosity >= NORMAL_VERBOSE) {
        fprintf(stderr, "Skipping motif %s.\n", motif_id);
      }
    }


  } // All motifs parsed

  // Write out results
  if (text_only) {
    output_only_text_results(cisml);
  }
  else {
    output_full_results(cisml, output_dirname, allow_clobber);
  }

  // Clean up.
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    free_motif(&motifs[motif_index]);
    if (has_reverse_strand) {
      free_motif(&motifs[num_motifs + motif_index]);
    }
  }
  free_array(bg_freqs);
  free_string_list(selected_motifs);
  free_cisml(cisml);

  return(0);
}

