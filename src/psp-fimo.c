/********************************************************************
 * FILE: psp-fimo.c
 * AUTHOR: Tom Whitington, using fimo.c as a template
 * CREATE DATE: 12/19/2008
 * PROJECT: MEME suite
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
#include "hash_alph.h"
#include "io.h"
#include "pssm.h"
#include "meme-io.h"
#include "string-list.h"
#include "simple-getopt.h"
#include "utils.h"
#include "xml-util.h"

#define MAX_PALINDROMIC_OVERLAP_ALLOWED 0.8
#define min(a,b)      (a<b)?a:b

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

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
  double*         priors_array;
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
  // Not calculating p-values => Don't need lookup table:
/*   scale_pssm(pssm, 100); */
/*   ARRAY_T* pv_lookup = NULL; */
/*   pv_lookup = get_pv_lookup( */
/*     pssm,  */
/*     100, */
/*     get_num_cols(pssm),  */
/*     bg_freqs */
/*   ); */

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
    double scaled_log_odds = 0.0;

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
      scaled_log_odds += get_matrix_cell(motif_position, alph_index, pssm);
    }

    /* If priors are being considered, then calculate the log posterior ratio
       score by factoring in the prior probability contribution.
       log(posterior ratio) = log(likelihood ratio) + log(prior odds) */
    double curr_prior = priors_array[seq_index];
    // Note: Scaling of score must be undone before log posterior ratio can
    // be calculated:
    log_posterior_ratio = get_unscaled_score(scaled_log_odds, motif->length)
      + log(curr_prior/(1 - curr_prior));

    /* Store the score for the current site. In original fimo, p-value
       thresholding was applied. In this version (psp-fimo), no thresholding
       is applied, hence information is stored for every site scored. This
       may not work, because the resulting memory usage (storing matched
       elements) might be too great. If it doesn't work, then I could try
       hard-coding printing of output here, rather than using the cisml
       data structure:
    */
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
    set_matched_element_score(element, log_posterior_ratio);
    

    /* p-values are no longer calculated, since I do not yet know how to
       calculate the p-value of a given log posterior ratio score. Therefore
       this block of code is commented out: */
/*     if (skip_window == FALSE) { */
/*       if ((int)scaled_log_odds >= get_array_length(pv_lookup)) { */
/* 	      scaled_log_odds = (float)(get_array_length(pv_lookup) - 1); */
/*       } */
/*       double pvalue = get_array_item((int) scaled_log_odds, pv_lookup); */

/*       if (pvalue <= pthresh) { */
/*         int start = 0; */
/*         int stop = 0; */
/*         if (strand == '-') { */
/*           // Reverse the sense of start/stop for the reverse strand */
/*           start = seq_index + motif->length; */
/*           stop = seq_index + 1; */
/*         } */
/*         else { */
/*           start = seq_index + 1; */
/*           stop = seq_index + motif->length; */
/*         } */
/*         MATCHED_ELEMENT_T *element = */
/*           allocate_matched_element(start, stop, window_seq, scanned_seq); */
/*         set_matched_element_score(element, get_unscaled_score(scaled_log_odds, motif->length)); */
/*         set_matched_element_pvalue(element, pvalue); */
/*       } */
/*       else { */
/*         add_scanned_sequence_scanned_element(scanned_seq); */
/*       } */
/*     } */
  }

  // Not calculating p-values => Don't need lookup table:
  // free_array(pv_lookup);
  free_matrix(pssm); 
  myfree(window_seq);
}

/*************************************************************************
 * Entry point for fimo
 *************************************************************************/
int main(int argc, char *argv[]) {

  char* bg_filename = NULL;
  char* priors_filename = NULL; // Position-specific priors filename
  FILE* priors_file = NULL;
  FILE* priors_file = NULL;
  char *output_dirname = "fimo_out";
  BOOLEAN_T allow_clobber = TRUE;
  int max_seq_length = MAX_SEQ;
  char* motif_name = "motif"; // Use this motif name in the output.
  char* seq_name = NULL;      // Use this sequence name in the output.
  STRING_LIST_T* selected_motifs = NULL;
  double pthresh = 1e-4;
  double qthresh = 1.0;
  double pseudocount = 0.1;
  BOOLEAN_T output_pthresh_set = FALSE;
  BOOLEAN_T output_qthresh_set = FALSE;
  BOOLEAN_T text_only = FALSE;
  BOOLEAN_T scan_both_strands = TRUE;
  BOOLEAN_T compute_qvalues = TRUE;
  program_name = "fimo";

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  const int num_options = 12;
  cmdoption const motif_scan_options[] = {
    {"bgfile", REQUIRED_VALUE},
    {"max-seq-length", REQUIRED_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"norc", NO_VALUE},
    {"o", REQUIRED_VALUE},
    {"oc", REQUIRED_VALUE},
    {"output-pthresh", REQUIRED_VALUE},
    {"output-qthresh", REQUIRED_VALUE},
    {"no-qvalue", NO_VALUE},
    {"psp", REQUIRED_VALUE},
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
    "     --norc\n"
    "     --o <output dir> (default=fimo_out)\n" 
    "     --oc <output dir> (default=fimo_out)\n" 
    "     --output-pthresh <float> (default 1e-4)\n"
    "     --output-qthresh <float> (default 1.0)\n"
    "     --no-qvalue\n"
    "     --psp <psp_filename> (default NULL)\n"
    "     --text\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "\n"
    "   Use \'-\' for <sequence file> to read the database from standard input.\n"
    "   Use \'--bgfile motif-file\' to read the background from the motif file.\n"
    "   Use \'--psp psp_filename\' to use the position-specific priors in the specified file.\n"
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
    else if (strcmp(option_name, "norc") == 0){
      scan_both_strands = FALSE;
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
      qthresh = 1.0;
      output_pthresh_set = TRUE;
    } 
    else if (strcmp(option_name, "output-qthresh") == 0){
      qthresh = atof(option_value);
      pthresh = 1.0;
      output_qthresh_set = TRUE;
    } 
    else if (strcmp(option_name, "no-qvalue") == 0){
      compute_qvalues = FALSE;
    } 
    else if (strcmp(option_name, "psp") == 0){
      priors_filename = option_value;

      // Try to open the specified file of priors:
      if (open_file(priors_filename, "r", TRUE, "FASTA-LIKE", "sequences", 
                    &priors_file) == 0) {
        die("Couldn't open the file %s.\n", priors_filename);
      }
    } 
    else if (strcmp(option_name, "text") == 0){
      text_only = TRUE;
    } 
    else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
  }

  // Check that qvalue options are consistent
  if (compute_qvalues == FALSE && output_qthresh_set == TRUE) {
    die("The --no-qvalue option cannot be used with the --output-qthresh options");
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
  set_cisml_site_qvalue_cutoff(cisml, qthresh);

  /**********************************************
   * Read the motifs.
   **********************************************/
  int num_motifs = 0; 
  int num_motifs_after_rc = 0; 
  MOTIF_T motifs[2 * MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand;
  ARRAY_T* bg_freqs = NULL;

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

  // We don't make use of the motif occurence data
  free_string_list(motif_occurrences);

  // If motifs use protein alphabet we will not scan both  strands
  ALPH_T alphabet_type = which_alphabet();
  if (alphabet_type == PROTEIN_ALPH) {
    scan_both_strands = FALSE;
  } 
  
  if (scan_both_strands == TRUE) {
    // Set up hash tables for computing reverse complement
    setup_hash_alph(DNAB);
    setalph(0);
    // Correct background by averaging on freq. for both strands.
    average_freq_with_complement(bg_freqs);
    int alph_size = get_alph_size(ALPH_SIZE);
    normalize_subarray(0, alph_size, 0.0, bg_freqs);
    fill_in_ambiguous_chars(FALSE, bg_freqs);
    // Make reverse complement motifs.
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
    PATTERN_T *pattern = allocate_pattern(bare_motif_id, bare_motif_id);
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
    if (open_file(fasta_filename, "r", TRUE, "FASTA", "sequences", 
		  &fasta_file) == 0) {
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

        /* If positional priors have been specified, then read the current
           sequence's priors in, and check that they are of the correct
           name and length: */
        double *priors_array = NULL;
        double psp_max;
        if (priors_file != NULL) {
          // Read the current sequence's array of priors in:
          char *seq_name_priors = NULL;
          int dummy_int = -1; // Priors width value is currently ignored
          int length; // Length of priors array returned by reader.
          read_psp(priors_file, &seq_name_priors, &dummy_int, &priors_array,
                      &psp_max, &length);

          // Check that current priors array has the correct label and length:
          if (strcmp(seq_name_priors, seq_name) != 0) {
            die("Priors sequence name and sequence name do not match:"
                seq_name_priors" "seq_name);
          }
          int seq_length = get_scanned_sequence_length(scanned_seq);
          if (seq_length != length) {
            die("Priors sequence length and sequence length do not match, for"
                "sequence "seq_name);
          }
        }

        if (verbosity >= DUMP_VERBOSE) {
          fprintf(stderr, "Scoring forward strand.\n");
        }

        // Score the forward strand.
        fimo_score_sequence(
          sequence,
          priors_array,
          motif, 
          bg_freqs, 
          motif_name, 
          seq_name, 
          pthresh,
          scanned_seq
        );

        // Score the reverse strand.
        if (scan_both_strands) {
          if (verbosity >= DUMP_VERBOSE) {
            fprintf(stderr, "Scoring reverse strand.\n");
          }
          MOTIF_T* rev_motif = &(motifs[num_motifs + motif_index]);
          fimo_score_sequence(
            sequence,
            priors_array,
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
        pattern_calculate_qvalues(pattern, qthresh);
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
    output_full_results(
      cisml, 
      output_dirname, 
      "fimo.xml",
      "fimo.html",
      "fimo.txt",
      "fimo.gff",
      allow_clobber
    );
  }

  // Clean up.
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    free_motif(&motifs[motif_index]);
    if (scan_both_strands) {
      free_motif(&motifs[num_motifs + motif_index]);
    }
  }
  free_array(bg_freqs);
  free_string_list(selected_motifs);
  free_cisml(cisml);

  return(0);
}

