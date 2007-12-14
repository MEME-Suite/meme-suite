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
#include "fasta-io.h"
#include "meme-io.h"
#include "motiph-scoring.h"
#include "scored-sites.h"
#include "string-list.h"
#include "simple-getopt.h"

#define MAX_PALINDROMIC_OVERLAP_ALLOWED 0.8
#define min(a,b)      (a<b)?a:b

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

/*************************************************************************
 * Entry point for fimo
 *************************************************************************/
int main(int argc, char *argv[]) {

  char* bg_filename = NULL;
  int max_seq_length = MAX_SEQ;
  char* motif_name = "motif"; // Use this motif name in the output.
  char* seq_name = NULL;      // Use this sequence name in the output.
  STRING_LIST_T* selected_motifs = NULL;
  double pthresh = 1e-6;
  const double default_pv_pthresh = 1e-6;
  //const double default_log_odds_pthresh = 2.0;
  const double default_log_odds_pthresh = -1e200;
  double pseudocount = 0.1;
  BOOLEAN_T qvalue = FALSE;
  BOOLEAN_T report_log_odds = FALSE;
  program_name = "fimo";

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  const int num_options = 9;
  cmdoption const motif_scan_options[] = {
    {"bgfile", REQUIRED_VALUE},
    {"log-odds", NO_VALUE},
    {"max-seq-length", REQUIRED_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-name", REQUIRED_VALUE},
    {"motif-pseudo", REQUIRED_VALUE},
    {"output-pthresh", REQUIRED_VALUE},
    {"qvalue", NO_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  int option_index = 0;

  // Define the usage message.
  char usage[] = 
    "USAGE: fimo [options] <motif file> <sequence file>\n"
    "\n"
    "   Options:\n"
    "     --bgfile <background> (default from motif file)\n"
    "     --log-odds\n"
    "     --max-seq-length <int> (default=1e6)\n"
    "     --motif <id> (default=all)\n"
    "     --motif-name <string> (default from motif file)\n"
    "     --motif-pseudo <float> (default=0.1)\n"
    "     --output-pthresh <float> (default 1e-6)\n"
    "     --qvalue\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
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
    else if (strcmp(option_name, "log-odds") == 0) {
      report_log_odds = TRUE;
      // Reporting log-odds changes the sense of the significance filter.
      if (pthresh == default_pv_pthresh) {
        pthresh = default_log_odds_pthresh;
      }
    } 
    else if (strcmp(option_name, "max-seq-length") == 0) {
      max_seq_length = atoi(option_value);
    } 
    else if (strcmp(option_name, "motif") == 0){
      if (selected_motifs == NULL) {
        selected_motifs = new_string_list();
      }
      add_string(option_value, selected_motifs);
    } 
    else if (strcmp(option_name, "motif-name") == 0){
      motif_name = option_value;
    } 
    else if (strcmp(option_name, "motif-pseudo") == 0){
      pseudocount = atof(option_value);
    } 
    else if (strcmp(option_name, "output-pthresh") == 0){
      pthresh = atof(option_value);
    } 
    else if (strcmp(option_name, "qvalue") == 0) {
      qvalue = TRUE;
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

  // FIXME: Alphabet should come from motif file.  WSN, 15 Nov 2007
  set_alphabet(verbosity, "ACGT");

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

  /* Asssume MEME XML file. */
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

  /****************************************************
   * Print the header.
   ****************************************************/
  print_cisml_header(argv[0]);
  print_cisml_parameters(
    meme_filename, 
    fasta_filename, 
    bg_filename, 
    pthresh, 
    argc, 
    argv
  );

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
    if (open_file(fasta_filename, "r", FALSE, "FASTA", 
      "sequences", &fasta_file) == 0) {
      die("Couldn't open the file %s.\n", fasta_filename);
    }

    if ((selected_motifs == NULL)
      || (have_string(bare_motif_id, selected_motifs) == FALSE)) {

      SCORED_SITES_T* site_list;
      site_list = new_scored_sites();
      print_cisml_pattern_start(bare_motif_id, bare_motif_id);
      
      // Read the FASTA file one sequence at a time.
      SEQ_T* sequence = NULL;
      while (read_one_fasta(fasta_file, max_seq_length, &sequence)) {

        seq_name = get_seq_name(sequence);
        print_cisml_scanned_sequence_start("", seq_name);

        // Score the forward strand.
        score_sequence(
                 sequence,
                 motif, 
                 bg_freqs, 
                 motif_name, 
                 seq_name, 
                 pthresh,
                 report_log_odds,
                 site_list
                 );

        // Score the reverse strand.
        if (has_reverse_strand) {
          motif = &(motifs[num_motifs + motif_index]);
          score_sequence(
             sequence,
             motif, 
             bg_freqs, 
             motif_name, 
             seq_name, 
             pthresh,
             report_log_odds,
             site_list
          );
        }

        free_seq(sequence);
         
        /****************************************
         * FIXME - develop better algorithm     *
         * and fix bugs in implementation       *
         * (doesn't match motif with rc         *
         // Remove overlapping palindromic motifs
              if (get_num_strings(printlines) > 1){
                remove_overlapping_palindromic_motifs(
                  printlines,
                  MAX_PALINDROMIC_OVERLAP_ALLOWED,
                  report_log_odds
                );
              }
        ***************************************/
      }  // All sequences parsed

      fclose(fasta_file);
      print_cisml_scanned_sequence_end();

      // Sort the sites.
      sort_sites(site_list);
      
      // If q-value option "on" replace p-values by q-values in printlines
      if (qvalue) {
        convert_scores_to_qvalues(site_list);
      }

      // Print the sites.
      print_scored_sites(program_name, site_list, stdout);
      free_scored_sites(site_list);

    } 
    else {
      if (verbosity >= NORMAL_VERBOSE) {
        fprintf(stderr, "Skipping motif %s.\n", motif_id);
      }
    }

    print_cisml_pattern_end();

  } // All motifs parsed

  print_cisml_trailer();

  /**************************************
   * Clean up.
   **************************************/
  for (motif_index = 0; motif_index < num_motifs; motif_index++) {
    free_motif(&motifs[motif_index]);
    if (has_reverse_strand) {
      free_motif(&motifs[num_motifs + motif_index]);
    }
  }
  free_array(bg_freqs);
  free_string_list(selected_motifs);

  return(0);
}

