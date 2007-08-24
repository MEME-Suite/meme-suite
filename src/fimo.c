/********************************************************************
 * FILE: motiph.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 12/17/2004
 * PROJECT: EVOMCAST
 * COPYRIGHT: 2004-2007, UW
 ********************************************************************/

#include <assert.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "alignment.h"
#include "alphabet.h"
#include "clustalw-io.h"
#include "evomodel.h"
#include "fasta-io.h"
#include "meme-io.h"
#include "mhmm-state.h"
#include "motif.h"
#include "motiph-scoring.h"
#include "seq.h"
#include "simple-getopt.h"
#include "tree.h"
#define MAX_PALINDROMIC_OVERLAP_ALLOWED 0.8
#define min(a,b)      (a<b)?a:b

char* program_name = NULL;
VERBOSE_T verbosity = NORMAL_VERBOSE;

static ARRAY_T* read_bg_from_file(char* bg_filename);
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
  BOOLEAN_T wiggle_format = FALSE;
  BOOLEAN_T qvalue = FALSE;
  BOOLEAN_T report_log_odds = FALSE;
  program_name = "fimo";

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  const int num_options = 10;
  cmdoption const motif_scan_options[] = {
    {"pthresh", REQUIRED_VALUE},
    {"motif", REQUIRED_VALUE},
    {"motif-name", REQUIRED_VALUE},
    {"bgfile", REQUIRED_VALUE},
    {"max-seq-length", REQUIRED_VALUE},
    {"sequence-name", REQUIRED_VALUE},
    {"pseudocount", REQUIRED_VALUE},
    {"wiggle", NO_VALUE},
    {"log-odds", NO_VALUE},
    {"qvalue", NO_VALUE},
    {"verbosity", REQUIRED_VALUE}
  };

  int option_index = 0;

  // Define the usage message.
  char usage[1000] = "";
  strcat(usage, "USAGE: fimo [options] <sequences> <motif>\n");
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");

  // Motif parameters.
  strcat(usage, "     --motif <id> (default=all)\n");
  strcat(usage, "     --motif-name <string> (default from motif file)\n");

  // Miscellaneous parameters
  strcat(usage, "     --pthresh <float> (default 1e-6)\n");
  strcat(usage, "     --bgfile <background> (default from motif file)\n");
  strcat(usage, "     --max-seq-length <int> (default=1e6)\n");
  strcat(usage, "     --sequence-name <string> (default first sequence" \
                " in alignment)\n");
  strcat(usage, "     --pseudocount <float> (default=0.1)\n");
  strcat(usage, "     --wiggle\n");
  strcat(usage, "     --qvalue\n");
  strcat(usage, "     --log-odds\n");
  strcat(usage, "     --verbosity [1|2|3|4] (default 2)\n");
  strcat(usage, "\n");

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
    } else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }
    
    if (strcmp(option_name, "motif") == 0){
      if (selected_motifs == NULL) {
        selected_motifs = new_string_list();
      }
      add_string(option_value, selected_motifs);
    } else if (strcmp(option_name, "motif-name") == 0){
      motif_name = option_value;
    } else if (strcmp(option_name, "pthresh") == 0){
      pthresh = atof(option_value);
    } else if (strcmp(option_name, "bgfile") == 0){
      bg_filename = option_value;
    } else if (strcmp(option_name, "max-seq-length") == 0) {
      max_seq_length = atoi(option_value);
    } else if (strcmp(option_name, "sequence-name") == 0){
      seq_name = option_value;
    } else if (strcmp(option_name, "pseudocount") == 0){
      pseudocount = atof(option_value);
    } else if (strcmp(option_name, "wiggle") == 0) {
      wiggle_format = TRUE;
    } else if (strcmp(option_name, "qvalue") == 0) {
      qvalue = TRUE;
    } else if (strcmp(option_name, "log-odds") == 0) {
      report_log_odds = TRUE;
      // Reporting log-odds changes the sense of the significance filter.
      if (pthresh == default_pv_pthresh) {
        pthresh = default_log_odds_pthresh;
      }
    } else if (strcmp(option_name, "verbosity") == 0){
      verbosity = atoi(option_value);
    }
  }

  // Must have tree and alignment file names (SHADOW)
  // or sequence and motif file names (MOTIF_SCAN).
  if (argc != option_index + 2) {
    fprintf(stderr, usage);
    exit(EXIT_FAILURE);
  } 

  set_alphabet(verbosity, "ACGT");

  /****************************************************
   * Open the FASTA file for reading.
   ****************************************************/
  char* filename = argv[option_index];
  option_index++;

  /**********************************************
   * Read the motifs.
   **********************************************/
  char* meme_filename = argv[option_index];
  int num_motifs = 0; 
  int num_motifs_after_rc = 0; 
  MOTIF_T motifs[2 * MAX_MOTIFS];
  STRING_LIST_T* motif_occurrences = NULL;
  BOOLEAN_T has_reverse_strand;
  ARRAY_T* bg_freqs = NULL;
  option_index++;
  read_meme_file(
    meme_filename, 
    pseudocount, 
    &num_motifs, 
    motifs, 
    &motif_occurrences,
    &has_reverse_strand,
    &bg_freqs
  );
  // We don't make use of the motif occurence data
  free_string_list(motif_occurrences);
  // If both strands, make reverse complements.
  if (has_reverse_strand) {
    num_motifs_after_rc = num_motifs;
    add_reverse_complements(&num_motifs_after_rc, motifs);
    assert(num_motifs_after_rc == (2 * num_motifs));
  }

  /**********************************************
   * Determine the background frequencies.
   **********************************************/
  if (bg_filename != NULL) {
    // Discard bg freqs taken from motif file in favor
    // of freqs taken from specified bg file.
    free_array(bg_freqs);
    bg_freqs = read_bg_from_file(bg_filename);
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Read background frequencies from %s.\n", bg_filename);
    }
  } 
  else {
    // We've already taken the background freq. from motif file 
    if (verbosity >= NORMAL_VERBOSE) {
      fprintf(stderr, "Read background frequencies from MEME file.\n");
    } 
  }

  /**************************************************************
   * Score each of the sequences for each of the selected motifs.
   **************************************************************/
  int motif_index;
  for(motif_index = 0; motif_index < num_motifs; motif_index++) {
    SEQ_T* sequence = NULL;
    
    STRING_LIST_T * printlines;
    printlines = new_string_list();
    
    FILE* fasta_file = NULL;
    if (open_file(filename, "r", TRUE, "FASTA", 
		  "sequences", &fasta_file) == 0) {
      die("Couldn't open the file %s.\n", filename);
    }
    while (read_one_fasta(fasta_file, max_seq_length, &sequence)) {
      MOTIF_T* motif = &(motifs[motif_index]);
      char* motif_id = get_motif_id(motif);
      char* bare_motif_id = motif_id;

      // We may have specified on the command line that
      // only certain motifs were to be used.
      if (selected_motifs != NULL) {
        if (*bare_motif_id == '+' || *bare_motif_id == '-') {
          // The selected  motif id won't included a strand indicator.
          bare_motif_id++;
        }
        if (have_string(bare_motif_id, selected_motifs) == FALSE) {
          continue;
        }
      }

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
        wiggle_format,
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
          wiggle_format,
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
    } // All sequences parsed
    fclose(fasta_file);
    
    // Sort the printlines
    sort_string_list_by_score(printlines, FALSE);
    
    // If q-value option "on" replace p-values by q-values in printlines
    if (qvalue){
      compute_qvalues(printlines);
    }
    
    // Print the lines
    int i_line;
    for(i_line = 0; i_line < get_num_strings(printlines); i_line++){
      // Print this line in the requested format.
      if (wiggle_format) {
	int seq_index_end = 0;
	float pvalue;
	char c_seq_name[100], 
          c_program_name[100], 
          c_feature_type[100];
	int c_seq_index = 0;
    
	sscanf(
	       get_nth_string(i_line, printlines),
	       "%s\t%s\t%s\t%d\t%d\t%g",
	       c_seq_name,
	       c_program_name,
	       c_feature_type,
	       &c_seq_index,
	       &seq_index_end,
	       &pvalue
	       );
	
	c_seq_index -= 1;
	
	printf(
	       "%s\t%d\t%d\t%6.3g\n",
	       c_seq_name,
	       c_seq_index,
	       c_seq_index + 1,
	       -1 * (log(pvalue) / log(10.0))
	       );
      } 
      else {
	printf("%s", get_nth_string(i_line, printlines));
      }
    }
  
    free_string_list(printlines);

  }// All motifs parsed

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

/*******************************************************************
  Read the background nucleotide frequenices from a file
 ********************************************************************/
ARRAY_T* read_bg_from_file(char* bg_filename) {

  FILE* bg_file = NULL;
  if (open_file(bg_filename, "r", TRUE, "background", 
                "background nucleotide frequencies", &bg_file) == 0) {
    die("Couldn't open the file %s.\n", bg_filename);
  }
  
  // Read four nucleotide frequencies from file
  const int bufsize = 80;
  char line[bufsize];
  char word[bufsize];
  int num_read = 0;
  float a_freq = 0.0;
  float c_freq = 0.0;
  float t_freq = 0.0;
  float g_freq = 0.0;
  while (TRUE) {
    if (fgets(line, 80, bg_file) == NULL) {
      break;
    }
    if (sscanf(line, "# %s", word) == 1) {
      continue;
    }
    if (sscanf(line, "A %f", &a_freq) == 1) {
      num_read++;
      continue;
    }
    if (sscanf(line, "C %f", &c_freq)) {
      num_read++;
      continue;
    }
    if (sscanf(line, "G %f", &g_freq) == 1) {
      num_read++;
      continue;
    }
    if (sscanf(line, "T %f", &t_freq) == 1) {
      num_read++;
      continue;
    }
    // Once we've read the four frequences we don't
    // need to read any more.
    if (num_read == 4) {
      break;
    }
  }

  fclose(bg_file);

  if (num_read != 4) {
    die("Can't read background frequences from file %s.\n", bg_filename);
  }

  int alph_size = get_alph_size(ALPH_SIZE);
  char* alphabet = get_alphabet(FALSE);
  ARRAY_T* bg_freqs = allocate_array(alph_size);
  int index = 0;
  index = alphabet_index('A', alphabet);
  set_array_item(index, a_freq, bg_freqs);
  index = alphabet_index('C', alphabet);
  set_array_item(index, c_freq, bg_freqs);
  index = alphabet_index('G', alphabet);
  set_array_item(index, g_freq, bg_freqs);
  index = alphabet_index('T', alphabet);
  set_array_item(index, t_freq, bg_freqs);

  return bg_freqs;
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
  

  //Compute the final qvalue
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
