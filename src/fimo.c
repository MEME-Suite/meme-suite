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
#include "simple-getopt.h"

#define MAX_PALINDROMIC_OVERLAP_ALLOWED 0.8
#define min(a,b)      (a<b)?a:b

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

void compute_qvalues(STRING_LIST_T* printlines);
static ARRAY_T* get_rank(ARRAY_T* array);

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

  set_alphabet(verbosity, "ACGT");


  /**********************************************
   * Read the motifs.
   **********************************************/
  char* meme_filename = argv[option_index];
  option_index++;
  int num_motifs = 0; 
  int num_motifs_after_rc = 0; 
  MOTIF_T motifs[2 * MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand;
  ARRAY_T* bg_freqs = NULL;
  BOOLEAN_T read_file = FALSE;

  /****************************************************
   * Open the FASTA file for reading.
   ****************************************************/
  char* fasta_filename = argv[option_index];
  option_index++;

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
   * Open the FASTA file for reading.
   ****************************************************/
  char* filename = argv[option_index];
  option_index++;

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
   * Score each of the sequences for each of the selected motifs.
   **************************************************************/
  int motif_index;
  for(motif_index = 0; motif_index < num_motifs; motif_index++) {

    SEQ_T* sequence = NULL;
    MOTIF_T* motif = &(motifs[motif_index]);
    char* motif_id = get_motif_id(motif);
    char* bare_motif_id = motif_id;
    FILE* fasta_file = NULL;
    if (open_file(fasta_filename, "r", TRUE, "FASTA", 
		  "sequences", &fasta_file) == 0) {
      die("Couldn't open the file %s.\n", filename);
    }
    while (read_one_fasta(fasta_file, max_seq_length, &sequence)) {
      MOTIF_T* motif = &(motifs[motif_index]);
      char* motif_id = get_motif_id(motif);
      char* bare_motif_id = motif_id;

    // Drop the strand indicator from the motif id
    if (*bare_motif_id == '+' || *bare_motif_id == '-') {
      bare_motif_id++;
    }

    STRING_LIST_T * printlines;
    printlines = new_string_list();

    if (selected_motifs == NULL 
        || have_string(bare_motif_id, selected_motifs) == FALSE) {

      print_cisml_pattern_start(bare_motif_id, bare_motif_id);

      
      FILE* fasta_file = NULL;
      if (open_file(fasta_filename, "r", TRUE, "FASTA", 
        "sequences", &fasta_file) == 0) {
        die("Couldn't open the file %s.\n", fasta_filename);
      }
      
      while (read_one_fasta(fasta_file, max_seq_length, &sequence)) {

        seq_name = get_seq_name(sequence);
        print_cisml_scanned_sequence_start("", seq_name);

        if (verbosity >= NORMAL_VERBOSE) {
          fprintf(
            stderr, 
            "Using motif %s of width %d.\n",
            motif_id, motif->length
          );
        }
       
        score_sequence(
          sequence,
          motif, 
          bg_freqs, 
          motif_name, 
          seq_name, 
          pthresh,
          report_log_odds,
          printlines
        );
        
        if (has_reverse_strand) {
          motif = &(motifs[num_motifs + motif_index]);
          if (verbosity >= NORMAL_VERBOSE) {
            fprintf(
              stderr, 
              "Using motif %s of width %d.\n",
              get_motif_id(motif), motif->length
            );
          }
       
          score_sequence(
            sequence,
            motif, 
            bg_freqs, 
            motif_name, 
            seq_name, 
            pthresh,
            report_log_odds,
            printlines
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
    }
  

        print_cisml_scanned_sequence_end();

      } // All sequences parsed
      fclose(fasta_file);
    
      // Sort the printlines
      sort_string_list_by_score(printlines, FALSE);
      
      // If q-value option "on" replace p-values by q-values in printlines
      if (qvalue){
        compute_qvalues(printlines);
      }
    
      print_cisml_pattern_end();
      free_string_list(printlines);
    }

  } // All motifs parsed

  /**************************************
   * Clean up.
   **************************************/

  print_cisml_trailer();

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

/*******************************************************************
  Compute and replace p-values by q-values in printlines
 ********************************************************************/
void compute_qvalues(STRING_LIST_T* printlines) {
  fprintf(stderr, "Computing qvalues\n");
  double pi0 = 1;

  // Sort the printlines
  sort_string_list_by_score(printlines, FALSE);
  ARRAY_T* pvalues = allocate_array(get_num_strings(printlines));
  
  // Get the pvalue array: Run through all the lines
  int i_line;
  int m = get_num_strings(printlines);
  for(i_line = 0; i_line < m; i_line++){

    // Parse the line
    // Define variables
    int c_seq_index_end, c_seq_index;
    float c_pvalue;
    char c_seq_name[100], c_program_name[100], 
      c_feature_type[100], c_dir, arbit, c_motif_sign, c_motif[100];

    // Current line (FIXME: access pvalue using score field)
    sscanf(get_nth_string(i_line, printlines),
	   "%s\t%s\t%s\t%d\t%d\t%g\t%c\t%c\tmotif \"%c%s\"",
	   c_seq_name,
	   c_program_name,
	   c_feature_type,
	   &c_seq_index,
	   &c_seq_index_end,
	   &c_pvalue,
	   &c_dir,
	   &arbit,
	   &c_motif_sign,
	   c_motif
	   );
    set_array_item(i_line, c_pvalue, pvalues);
  }
    
  // Get the rank array
  ARRAY_T* rank_array;
  rank_array = get_rank(pvalues);
    
  //Compute the qvalue'
  ARRAY_T* fdr = allocate_array(m);
  for(i_line = 0; i_line < m; i_line++){
    double pv, qvalue_temp, rank;
    pv = get_array_item(i_line, pvalues);
    rank = get_array_item(i_line, rank_array);
    qvalue_temp = (pi0 * m * pv) / rank;
    set_array_item(i_line, qvalue_temp, fdr);
  }
  

  // Compute the final qvalue
  set_array_item(m, min(get_array_item(m,fdr), 1), fdr);
  for(i_line = m-1; i_line >= 1; i_line--){
    set_array_item(i_line, 
		   min(get_array_item(i_line,fdr),
		       get_array_item(i_line,fdr)), 
		   fdr);
  }
  
  // Replace the pvalues by qvalues in printlines...
  for(i_line = 0; i_line < m; i_line++){
    // Parse the line
    // Define variables
    int c_seq_index_end, c_seq_index;
    float c_pvalue;
    char c_seq_name[100], c_program_name[100], c_seq[1000],
      c_feature_type[100], c_dir, arbit, c_motif_sign, c_motif[100];

    // Current line (FIXME: access pvalue using score field)
    sscanf(get_nth_string(i_line, printlines),
       "%s\t%s\t%s\t%d\t%d\t%g\t%c\t%c\tmotif \"%c%s \"%s\"\n",
       c_seq_name,
       c_program_name,
       c_feature_type,
       &c_seq_index,
       &c_seq_index_end,
       &c_pvalue,
       &c_dir,
       &arbit,
       &c_motif_sign,
       c_motif,
       c_seq
	   );
    
    double qvalue = get_array_item(i_line, fdr);
    char pline[1000];
    sprintf(pline,
	    "%s\t%s\t%s\t%d\t%d\t%g\t%c\t%c\tmotif \"%c%s \"%s\n",
	    c_seq_name,
	    c_program_name,
	    c_feature_type,
	    c_seq_index,
	    c_seq_index_end,
	    qvalue,
	    c_dir,
	    arbit,
	    c_motif_sign,
	    c_motif,
	    c_seq
	    );
    set_nth_string(pline, i_line, printlines);
  }

  free_array(pvalues);
  free_array(rank_array);
  free_array(fdr);
}

/*******************************************************************
  Computes rank array of a given sorted array
 ********************************************************************/
ARRAY_T* get_rank(ARRAY_T* sorted_array){
  int i_item = 0;
  int num_items;
  num_items = get_array_length(sorted_array);
  ARRAY_T* rank_array = allocate_array(num_items);
  
  int curr_rank = 1;
  int total_count = 1;
  
  // Set rank 1 (Note that array is sorted, we just need to 
  // take care of the fact that there could be equal values ...)
  
  set_array_item(i_item, curr_rank, rank_array);
  
  // Get the current value
  double value, prev_value;
  value = get_array_item(i_item, sorted_array);
  prev_value = value;
  
  for (i_item = 1; i_item < num_items; i_item++) {
    value = get_array_item(i_item, sorted_array);
    if (value == prev_value){
      set_array_item(i_item, curr_rank, rank_array);
      total_count ++;
    } else{
      total_count ++;
      curr_rank = total_count;
      set_array_item(i_item, curr_rank, rank_array);
    }
    prev_value = value;
  }
  return(rank_array);
}
