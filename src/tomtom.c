/**************************************************************************
 * FILE: tomtom.c
 * AUTHOR: Shobhit Gupta
 * CREATE DATE: 02-21-06
 * PROJECT: TOMTOM
 * DESCRIPTION: Motif-Motif comparison using the score statistic. 
 **************************************************************************/
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include "utils.h"       // Generic utilities. 
#include "motif.h"	 // Needed for complement_dna_freqs. 
#include "mhmm-state.h"	 // HMM.
#include "matrix.h"      // Routines for floating point matrices. 
#include "array.h"       // Routines for floating point arrays. 
#include "alphabet.h"	 // The alphabet.
#include "fasta-io.h"
#include "meme-io.h"
#include "simple-getopt.h"
#include "pssm.h"
#include "tomtom.h"
#include "fitevd.h"
#include "fisher2.h"
#include "float.h"

#define DEFAULT_TRANS_PSEUDO   0.1
#define MAX_TARGETS 5000
#define MAX_QUERYS 5000
#define BINS 100
#define ITERATIONS 1000

//Definitions for chi square
#define ITMAX 100
#define EPS 3.0e-7
#define FPMIN 1.0e-30
#define MIN_TARGET_DATABASE_SIZE 50

VERBOSE_T verbosity = NORMAL_VERBOSE;
float PSEUDOCOUNT = 1.0;
#ifdef MAIN

int main(int argc, char *argv[])
{
  /**********************************************
   * Initialize command line parameters
   **********************************************/
  char* query_filename = NULL;
  char* target_filename = NULL;
  char* distance_measure = "rms"; 
  float ethresh = 10;
  char* program_mode = "normal";
  
  /**********************************************
   * Command line parsing.
   **********************************************/
  int option_count = 8;			// Must be updated if list below is
  cmdoption const motif_scan_options[] = {
    {"ethresh", OPTIONAL_VALUE},
    {"query", REQUIRED_VALUE},
    {"target", REQUIRED_VALUE},
    {"dist", OPTIONAL_VALUE},
    {"mode", OPTIONAL_VALUE},
    {"internal", OPTIONAL_VALUE},
    {"min-overlap", OPTIONAL_VALUE},
    {"pseudocount", OPTIONAL_VALUE}
  };
  
  int option_index = 0;
  
   /**********************************************
    * Define the usage message.
    **********************************************/
  char usage[1000] = "";
  strcat(usage, "\n   USAGE: tomtom [options] -query <query file> -target <target file>\n");
  strcat(usage, "\n");
  strcat(usage, "   Options:\n");
  strcat(usage, "     -ethresh <float>\t\tE-value cutoff for alignments; default: 10\n");
  strcat(usage, "     -dist allr|chi|fisher|pearson|rms|kullback|sandelin\n\t\t\t\tdistance metric for scoring alignments;\n\t\t\t\tdefault: rms (Euclidean distance)\n");
  strcat(usage, "     -internal\t\t\tonly allow internal alignments;\n\t\t\t\tdefault: allow overhangs\n");
  strcat(usage, "     -min-overlap <int>\t\tminimum overlap between query and target;\n\t\t\t\tdefault: 1\n");
  strcat(usage, "     -pseudocount <float>\tOnly applied if -dist allr|chi|kullback;\n\t\t\t\tdefault: 1.0\n");
  strcat(usage, "\n");

   /**********************************************
    * Parse the command line.
    **********************************************/
   if (simple_setopt(argc, argv, option_count, motif_scan_options) != NO_ERROR) 
     {
       die("Error: option name too long.\n");
     }
   BOOLEAN_T internal = FALSE;
   int min_overlap = 1;
   while (TRUE) { 
    int c = 0;
    char* option_name = NULL;
    char* option_value = NULL;
    const char * message = NULL;

  /*   Read the next option, and break if we're done. */
    c = simple_getopt(&option_name, &option_value, &option_index);
    if (c == 0) {
      break;
    } else if (c < 0) {
      (void) simple_getopterror(&message);
      die("Error processing command line options (%s)\n", message);
    }

    if (strcmp(option_name, "ethresh") == 0){
      ethresh = atof(option_value);
     } else if (strcmp(option_name, "query") == 0){
      query_filename = option_value;
    } else if (strcmp(option_name, "target") == 0) {
      target_filename = option_value;
    } else if (strcmp(option_name, "dist") == 0) {
      distance_measure = option_value;
    } else if (strcmp(option_name, "mode") == 0) {
      program_mode = option_value;
    } else if (strcmp(option_name, "internal") == 0) {
      internal = TRUE;
    } else if (strcmp(option_name, "min-overlap") == 0) {
      double temp_var;
      temp_var = atof(option_value);
      min_overlap = rint(temp_var);
    } else if (strcmp(option_name, "pseudocount") == 0) {
      PSEUDOCOUNT = atof(option_value);
    }
  }
  if ((query_filename == NULL)||(target_filename == NULL)) {
    fprintf(stderr, usage);
    exit(EXIT_FAILURE);
  }

  /**********************************************
   * Read the motifs.
   **********************************************/

  /* General variables for reading the meme file */
  int num_motifs_query = 0;
  BOOLEAN_T has_reverse_strand_query = FALSE;
  MOTIF_T motifs_query[MAX_QUERYS];
  STRING_LIST_T* motif_occurrences = NULL;
  ARRAY_T* bg_freqs_query;
  read_meme_file(
		 query_filename,
     PSEUDOCOUNT,
		 &num_motifs_query,
		 motifs_query,
		 &motif_occurrences,
		 &has_reverse_strand_query,
		 &bg_freqs_query
		 );

  int num_motifs_target = 0;
  MOTIF_T motifs_target[MAX_TARGETS];
  ARRAY_T* bg_freqs_target = NULL;
  BOOLEAN_T has_reverse_strand_target = FALSE;
  read_meme_file(
		 target_filename,
     PSEUDOCOUNT,
		 &num_motifs_target,
		 motifs_target,
		 &motif_occurrences,
		 &has_reverse_strand_target,
		 &bg_freqs_target
		 );
  add_reverse_complements(&num_motifs_target, motifs_target);


  /* Check for Small target databases (multiply by 2 for reverse complements) */
  if (num_motifs_target < (MIN_TARGET_DATABASE_SIZE * 2)) {
    fprintf(stderr, 
	    "\nWarning: Target database size too small (%d). Provide at least %d motifs for accurate p-value computation\n\n", 
	    num_motifs_target/2, MIN_TARGET_DATABASE_SIZE);
  }
  int motif_index_query;
  int motif_index_target;
  int total_target_length = 0;
  int max_motif_length = 0;

  for(motif_index_target = 0; motif_index_target < num_motifs_target;
      motif_index_target++){
    MOTIF_T* motif_target = &(motifs_target[motif_index_target]);
    total_target_length += motif_target->length;
    if (max_motif_length < motif_target->length){
      max_motif_length = motif_target->length;
    }
    /*   Remove the ambiguous letter columns */
    while(get_num_cols(motif_target->freqs) > motif_target->alph_size)
      {
	remove_matrix_col(motif_target->alph_size, motif_target->freqs);
      }
  }

  /*   Remove the ambiguous letter columns for query*/
  for(motif_index_query = 0; motif_index_query < num_motifs_query;
      motif_index_query++){
    MOTIF_T* motif_query = &(motifs_query[motif_index_query]);
    while(get_num_cols(motif_query->freqs) > motif_query->alph_size)
      {
	remove_matrix_col(motif_query->alph_size, motif_query->freqs);
      }
    if (max_motif_length < motif_query->length){
      max_motif_length = motif_query->length;
    }
  }

  /* Background distribution array for the infinite alphabet*/
  ARRAY_T* bg_freqs_mod;
  bg_freqs_mod = allocate_array(total_target_length); 
  ATYPE bf;
  bf = 1 / ( (double) total_target_length);
  init_array(bf, bg_freqs_mod);

 /*  Recurse over the set of query motifs and target motifs */
  printf("#Query ID\tTarget ID\tOptimal offset");
  printf("\tE-value\tOverlapping bases\t");
  printf("Query consensus\tTarget consensus\tOrientation\n");

  /* Decide the number of Runs based on the mode */
  int query_iterations = num_motifs_query;
  int num_motifs_database = num_motifs_target;
  if (strcmp(program_mode, "dep") == 0) {
    num_motifs_database = num_motifs_target - 1;
  } else if (strcmp(program_mode, "qq") == 0) {
    query_iterations = ITERATIONS;
    num_motifs_database = num_motifs_target - 1;
  }

  /* Recurse over the set of queries. */
  for(motif_index_query = 0; motif_index_query < query_iterations;
      motif_index_query++){
    STRING_LIST_T * printlines_list;
    printlines_list = new_string_list();

    fprintf(stderr, "Processing query %d out of %d \n", 
	    motif_index_query + 1, query_iterations);
    int curr_query_index = motif_index_query;
    int target_database_length = total_target_length;
    int num_motifs_database = num_motifs_target;

    /* Take a random query index if NOT in normal mode */
    if (strcmp(program_mode, "normal") != 0) {
      curr_query_index = my_drand() * (num_motifs_query-1);
    }

    MOTIF_T* motif_query = &(motifs_query[curr_query_index]);

    if (strcmp(program_mode, "normal") != 0) {
      target_database_length = total_target_length -
	motif_query->length;
      num_motifs_database = num_motifs_target - 1;
    }

    /*  Initialize an array to store the columnwise scores. */
    MATRIX_T* all_columnwise_scores;
    all_columnwise_scores = allocate_matrix(
					    motif_query->length,
					    target_database_length
					    );
    
    int index_col_all_columnwise_scores = 0;
    int *target_lengths; /* Array to store lengths of target motifs */
    target_lengths = malloc(num_motifs_database * sizeof(int));
    int target_lengths_index = 0;
    STRING_LIST_T* motif_id_target = new_string_list();
    STRING_LIST_T* motif_cons_target = new_string_list();

    /* Recurse over the set of targets. */
    for(motif_index_target = 0; motif_index_target < num_motifs_target;
	motif_index_target++){
      MOTIF_T* motif_target = &(motifs_target[motif_index_target]);  ;

      /* Allow Query & target to be same only in normal mode */
      BOOLEAN_T evaluate = TRUE;
      if (strcmp(program_mode, "normal") != 0) {
	char q_id[100];
	strcpy(q_id, "+");
	strcat(q_id, get_motif_id(motif_query));
	if (strcmp(get_motif_id(motif_target),
		   q_id) == 0) {
	  evaluate = FALSE;
	}
      }

      if (evaluate) {
	add_string(get_motif_id(motif_target), motif_id_target);
	
	/* Add target Consensus Sequence to string list*/
	char* target_cons;
	get_cons(motif_target->freqs, &target_cons);
	add_string(target_cons, motif_cons_target);	
	
	/* Compute columnwise scores */
	MATRIX_T* pairwise_column_scores;
	pairwise_column_scores = allocate_matrix(
						 motif_query->length,
						 motif_target->length
						 );

	/* Compute score matrix based on the distance measure */
	if (strcmp(distance_measure, "pearson") == 0) {
	  pearson_scores(
			 motif_query,
			 motif_target,
			 bg_freqs_target,
			 &pairwise_column_scores,
			 program_mode
			 );
	} else if (strcmp(distance_measure, "chi") == 0) {
	  chi_square_scores(
			    motif_query,
			    motif_target,
			    bg_freqs_target,
			    &pairwise_column_scores,
			    program_mode
			    );
	} else if (strcmp(distance_measure, "fisher") == 0) {
	  fisher_irvin_scores(
			      motif_query,
			      motif_target,
			      bg_freqs_target,
			      &pairwise_column_scores,
			      program_mode
			      );
	} else if (strcmp(distance_measure, "allr") == 0) {
	  allr_scores(
		      motif_query,
		      motif_target,
		      bg_freqs_target,
		      &pairwise_column_scores,
		      program_mode
		      );
	} else if (strcmp(distance_measure, "rms") == 0) {
	  rms_scores(
		     motif_query,
		     motif_target,
		     bg_freqs_target,
		     &pairwise_column_scores,
		     program_mode
		     );
	} else if (strcmp(distance_measure, "kullback") == 0) {
	  kullback_scores(
			  motif_query,
			  motif_target,
			  bg_freqs_target,
			  &pairwise_column_scores,
			  program_mode
			  );
	} else if (strcmp(distance_measure, "sandelin") == 0) {
	  sandelin_scores(
			  motif_query,
			  motif_target,
			  bg_freqs_target,
			  &pairwise_column_scores,
			  program_mode
			  );
	} else {
	  fprintf(stderr,
		  "Invalid Distance measure [allr|pearson|fisher|chi|kullback|sandelin|rms]\n" 
		  );
	}

	/* Update the background frequency array */
	int index_rows;
	for(index_rows = 0;index_rows < pairwise_column_scores->num_rows;
	    index_rows++){
	  int index_columns;
	  for(index_columns = 0;
	      index_columns < pairwise_column_scores->num_cols;
	      index_columns++){
	    set_matrix_cell(
			    index_rows,
			    index_columns + index_col_all_columnwise_scores,
			    get_matrix_cell(index_rows,
					    index_columns,
					    pairwise_column_scores),
			    all_columnwise_scores
			    );
	  }
	}

	index_col_all_columnwise_scores +=
	  get_num_cols(pairwise_column_scores);
	target_lengths[target_lengths_index] = motif_target->length;
	target_lengths_index++;
	free_matrix(pairwise_column_scores);

      } /* The check for same query target */
    }/* Parsing all targets for the query done. */

    /* Scale the pssm */
    scale_pssm(all_columnwise_scores, BINS);

      /* Shuffle database if not in normal mode */
    if (strcmp(program_mode, "normal") != 0) {

	/* Shuffle the target database columns */
	shuffle_matrix_cols(all_columnwise_scores, FALSE);
	
	/* Shuffle the Query */
	shuffle_matrix_cols(all_columnwise_scores, TRUE);
      }

    /* Compute the pvalue distributions */
    int num_pv_lookup_array;
    num_pv_lookup_array = (pow(all_columnwise_scores->num_rows, 2)
			   + (all_columnwise_scores->num_rows))/2;
    
    int address_index = 0;
    MATRIX_T* reference_matrix;
    reference_matrix = allocate_matrix(
				       all_columnwise_scores->num_rows,
				       all_columnwise_scores->num_rows
				       );
    init_matrix(-1, reference_matrix);
    MATRIX_T* pv_lookup_matrix;

    int num_array_lookups = (BINS * max_motif_length) + 1;
    pv_lookup_matrix = allocate_matrix(
				       num_pv_lookup_array,
				       num_array_lookups
				       );
    init_matrix(0, pv_lookup_matrix);

    /* Compute the motif scores */
    int colid = 0; /* Stores the lengths  of already read columns */
    for(motif_index_target = 0;
	motif_index_target < num_motifs_database; motif_index_target++){

      MATRIX_T* pairwise_subset;
      pairwise_subset = allocate_matrix(
					motif_query->length,
					target_lengths[motif_index_target]
					);
    
      /* Get a query-target pair from the overall score matrix. */
      int col_index;
      for(col_index = 0; col_index < target_lengths[motif_index_target];
	  col_index++){
	ARRAY_T* temp_array = NULL;
	temp_array = get_matrix_column(col_index + colid,
				       all_columnwise_scores);
	set_matrix_column(temp_array, col_index, pairwise_subset);
	free_array(temp_array);
      }

      /* Compute the score and offset wrt the minimum pvalue CORRECTED. */
      double ALLR_SCORE = 0;
      int optimal_offset = -1;
      double optimal_pvalue = 1;
      int overlapping_bases = -1;

      ALLR_SCORE = compare_motifs(
				  pairwise_subset,
				  &optimal_offset,
				  reference_matrix,
				  pv_lookup_matrix,
				  &optimal_pvalue,
				  program_mode,
				  &overlapping_bases,
				  distance_measure,
				  internal,
				  min_overlap,
				  &address_index,
				  all_columnwise_scores,
				  target_database_length,
				  bg_freqs_mod
				  );

      /* Override min-ovrelap if query is smaller than min-overlap */
      int mo;
      mo = min_overlap;
      if (pairwise_subset->num_rows < mo) {
	mo = pairwise_subset->num_rows;
      }
      if (pairwise_subset->num_cols < mo) {
	mo = pairwise_subset->num_cols;
      }
      /* Correct the motif pvalue (minimization across several pvalues).
	 Configurations mulitiplied by 2, because later the minimum of 
	 the two strands will be taken LATER. Both stands have the same
	 number of total_configurations, thus muliplication by 2.*/
      int total_configurations = pairwise_subset->num_rows
	+ pairwise_subset->num_cols - (2 * mo) + 1;
      
      /* Correct the total number of configurations for internal alignments */
      if (internal) {
	total_configurations = abs(pairwise_subset->num_rows
				   - pairwise_subset->num_cols) + 1;
      }
      double motif_pvalue = EV(optimal_pvalue,
			       total_configurations * 2);

      /* Correct for multiple testing (evalue) */
      double evalue = motif_pvalue * num_motifs_target / 2;
      
      /* Check for pvalue and evalue cutoffs (if specified) */
     /*  -1 means that the threshold was not defined */
      int print_comp = 1;
      if ((ethresh != -1) && (evalue > ethresh)){
	print_comp = 0;
      }

      /* Consensus Sequence */
      char* query_cons;
      get_cons(motif_query->freqs, &query_cons);
 
      /* Offset_by_length */
      int offset_by_length = optimal_offset - motif_query->length;

      /* Print out the optimal overlap of query with target */
      if (print_comp == 1) {
	char pline[1000];
/* 	sprintf(pline, "%s\t%s\t%g\t%d\t%g\t%g\t%d\t%s\t%s\t%g",  */
/* 		motif_query->id, get_nth_string(motif_index_target,  */
/* 						motif_id_target), */
/* 		ALLR_SCORE, offset_by_length, motif_pvalue, evalue, */
/* 		overlapping_bases, query_cons, */
/* 		get_nth_string(motif_index_target, motif_cons_target), */
/* 		optimal_pvalue); */

	sprintf(pline, "%s\t%s\t%d\t%g\t%d\t%s\t%s\t%g", 
		motif_query->id, get_nth_string(motif_index_target, motif_id_target),
		offset_by_length, evalue,
		overlapping_bases, query_cons,
		get_nth_string(motif_index_target, motif_cons_target),
		optimal_pvalue);
	add_string_with_score(pline, printlines_list, evalue);
      }
      
      colid += target_lengths[motif_index_target];
      free_matrix(pairwise_subset);
    } /* Scores computed for all targets */

    /* Sort the stringlist */
    sort_string_list_by_score(printlines_list, FALSE);
  
    /* Free all the matrices/arrays related to the current query */
    free_matrix(reference_matrix);
    free_matrix(pv_lookup_matrix);
    free_matrix(all_columnwise_scores);
    free_string_list(motif_id_target);
    free_string_list(motif_cons_target);
    free(target_lengths);
     
    STRING_LIST_T* printlines_final;
    printlines_final = new_string_list();
    select_strand(printlines_list, printlines_final);

    int i_stored = 0;
    for (i_stored = 0; i_stored < get_num_strings(printlines_final);
	 i_stored++) {
      printf("%s\n", get_nth_string(i_stored, printlines_final));
    }

    free_string_list(printlines_final);
    free_string_list(printlines_list);

 }/*  The loop across the queries. */
  free_motif(motifs_query);
  free_motif(motifs_target);
  free_array(bg_freqs_query);
  free_array(bg_freqs_target);
  free_array(bg_freqs_mod);
  return (0);
}/* Main tomtom*/
#endif

/**************************************************************************
*
*	get_pv_lookup_new
*
*	Create a lookup table for motif scores.
*
*	Returns an array of pdf values:
*		pv[x] = Pr(score >= x)
*	for 0<=x<=range*w.
*
*	Assumes:
*		1) motif scores are non-negative, integral
*		2) background model is 0-order Markov
*
* The last four parameters are specific to tomtom (described below).
* For all other usege, these frour parameters can be passed as 
* NULL, -1,  NULL, NULL.
*
* Four additional parameters for tomtom: 
* Four additional parameters are added for tomtom to store the 
* intermediate arrays. For this purpose, a pvalue matrix is passed 
* on together with a reference matrix. One integer pointer is passed 
* that stores the last row number of the p-value matrix. Another integer 
* is passed to report which query column to start with
*
**************************************************************************/
ARRAY_T* get_pv_lookup_new(
  MATRIX_T* pssm,			// The PSSM.
  int range,					// Maximum score in PSSM.
  int alen,		        // Alphabet size.
  ARRAY_T* background,	// The background model.
  int index_start, //Start position of query motif column (tomtom only)
  int * address_index,  // index: last row of pv_lookup_matrix (tomtom only)
  MATRIX_T* reference_matrix, // reference_matrix (tomtom only)
  MATRIX_T* pv_lookup_matrix // pv_lookup_matrix (tomtom only)
  ) {
  int i;
  int w = get_num_rows(pssm);
  int size = w*range+1;
  ARRAY_T* pv;

  /* Get the pdf. */
  pv = get_pdf_lookup_new(pssm, w, alen, range, background, 
			  index_start, &(*address_index),
			  reference_matrix, pv_lookup_matrix);
  
  /* Get 1-cdf from the pdf. */
  for (i=size-2; i>=0; i--) {
    double p = get_array_item(i, pv) + get_array_item(i+1, pv);
    set_array_item(i, MIN(1.0, p), pv);
  }
  
  /* Return pvalue lookup table. */
  return(pv);
} // get_pv_lookup


/**************************************************************************
*
*	get_pdf_lookup_new
*
*	Create a lookup table for the pdf.
*
*	Returns an array of pdf values:
*		pdf[x] = Pr(score == x)
*	for 0<=x<=range*w.
*
*	Assumes:
*		1) motif scores are non-negative, integral
*		2) background model is 0-order Markov
*
* The last four parameters are specific to tomtom (described below).
* For all other usege, these frour parameters can be passed as 
* NULL, -1,  NULL, NULL.
*
* Four additional parameters for tomtom: 
* Four additional parameters are added for tomtom to store the 
* intermediate arrays. For this purpose, a pvalue matrix is passed 
* on together with a reference matrix. One integer pointer is passed 
* that stores the last row number of the p-value matrix. Another integer 
* is passed to report which query column to start with
*
**************************************************************************/
static ARRAY_T* get_pdf_lookup_new(
  MATRIX_T* pssm,   // The PSSM.
  int w,	    // Width of PSSM.
  int alen,	    // Length of alphabet.
  int range,		// Range of scores.
  ARRAY_T* background,	// Background model.
  int index_start,      //Start position of query motif column (tomtom only)
  int * address_index, // index: last row of pv_lookup_matrix (tomtom only)
  MATRIX_T* reference_matrix, // reference_matrix (tomtom only)
  MATRIX_T* pv_lookup_matrix // pv_lookup_matrix (tomtom only)
)
{
  int start = index_start;
  int stop = index_start;

  int i, j, k;
  int size = w*range+1;
  ARRAY_T* pdf_old = allocate_array(size); 
  ARRAY_T* pdf_new = allocate_array(size); 

  init_array(0, pdf_new);
  set_array_item(0, 1, pdf_new);		// Prob(0)

  // Compute the pdf recursively.
  for (i=0; i<w; i++) {
    int max = i * range;
    swap(ARRAY_T*, pdf_new, pdf_old)
    for (k=0; k<=max+range; k++) set_array_item(k, 0, pdf_new);
    for (j=0; j<alen; j++) {
      int s = (int) get_matrix_cell(i, j, pssm);
      for(k=0; k<=max; k++) {
        double old = get_array_item(k, pdf_old);
        if (old != 0) {
          double new = get_array_item(k+s, pdf_new) + 
            (old * get_array_item(j, background));
          set_array_item(k+s, new, pdf_new);
        } // old
      } // k
    } // j

    if (reference_matrix != NULL) {
      int curr_address_index = 0;
      curr_address_index = (int) get_matrix_cell(start, 
						 stop, 
						 reference_matrix);
      if (curr_address_index == -1) {
	ARRAY_T* transient_array;
	transient_array = allocate_array(get_array_length(pdf_new));
	copy_array(pdf_new, transient_array);
	
	/* Get 1-cdf from the pdf. */
	int ii;
	for (ii=size-2; ii>=0; ii--) {
	  double p = get_array_item(ii, transient_array) +
	    get_array_item(ii+1, transient_array);
	  set_array_item(ii, MIN(1.0, p), transient_array);
	}
	
	int temp_index;
	for(temp_index = 0; temp_index < get_array_length(transient_array);
	    temp_index++){
	  set_matrix_cell(*address_index, temp_index,
			  get_array_item(temp_index, transient_array),
			  pv_lookup_matrix);
	}
	
	set_matrix_cell(start,
			stop,
			(double) *address_index,
			reference_matrix);
	free_array(transient_array);
	*address_index = *address_index + 1;
      }
      stop = stop + 1;
    } // reference matrix (for tomtom only) 
  } // i

  // Free space.
  free_array(pdf_old);
  
  // Return the pdf.
  return(pdf_new);
}


/**************************************************************************
 * Processes a block of sorted tomtom output lines (selects strand).
 **************************************************************************/
void select_strand(STRING_LIST_T* lines, 
		   STRING_LIST_T* final_output){  
  /* Define some string limits */
  int MAX_MOTIF_LENGTH = 100;
  int MAX_LINE_LENGTH = 100;
  int i_line;
  STRING_LIST_T* completed_ids;
  completed_ids = new_string_list();

  for (i_line = 0; i_line < get_num_strings(lines); i_line++){
    int offset, overlap;
    float evalue, uncorrected_pvalue;
    char query_id[MAX_MOTIF_ID_LENGTH+1], target_id[MAX_MOTIF_ID_LENGTH+1];
    char query_consensus[MAX_MOTIF_LENGTH+1]; 
    char target_consensus[MAX_MOTIF_LENGTH+1]; 

    sscanf(get_nth_string(i_line, lines), 
	   "%s\t%s\t%d\t%g\t%d\t%s\t%s\t%g", 
	   query_id, target_id, &offset, &evalue,
	   &overlap, query_consensus, target_consensus, 
	   &uncorrected_pvalue); 
    
    /* Get the orientation */
    char orientation = '-';
    if (target_id[0] == '+') {
      orientation = '+';
    }
    
    //int new_target = (abs(atoi(target_id)));
    char new_target_id[MAX_MOTIF_ID_LENGTH+1];
    //sprintf(new_target_id, "%d", new_target);
    sprintf(new_target_id, "%s", target_id+1);

    if (!have_string(new_target_id, completed_ids)) {
      char curr_line[MAX_LINE_LENGTH+MAX_MOTIF_ID_LENGTH+1];
      
      sprintf(curr_line, "%s\t%s\t%d\t%g\t%d\t%s\t%s\t%c",
	      query_id, new_target_id, offset,
	      evalue, overlap, query_consensus,
	      target_consensus, orientation);
      
      add_string(curr_line, final_output);

      add_string(new_target_id, completed_ids);
    }
  }
  
  /* Free memory */
  free_string_list(completed_ids);

}/* Function select_strand_new */

/**************************************************************************
 * Gets the consensus DNA sequence from a pssm.
 **************************************************************************/
void get_cons(MATRIX_T* freqs, char** cons){
  int index_rows;
  int index_cols;
  char curr_cons[1000] = "";
  STRING_LIST_T* alph = new_string_list();

  if (get_num_cols(freqs) == 4) {
    add_string("A", alph);
    add_string("C", alph);
    add_string("G", alph);
    add_string("T", alph);
  } else {
    add_string("A", alph);
    add_string("C", alph);
    add_string("D", alph);
    add_string("E", alph);
    add_string("F", alph);
    add_string("G", alph);
    add_string("H", alph);
    add_string("I", alph);
    add_string("K", alph);
    add_string("L", alph);
    add_string("M", alph);
    add_string("N", alph);
    add_string("P", alph);
    add_string("Q", alph);
    add_string("R", alph);
    add_string("S", alph);
    add_string("T", alph);
    add_string("V", alph);
    add_string("W", alph);
    add_string("Y", alph);
  }

  for (index_rows = 0; index_rows < get_num_rows(freqs);
       index_rows++) {
    int curr_index;
    curr_index = -1;
    float max;
   max = 0;
    
    for (index_cols = 0; index_cols < get_num_cols(freqs);
	 index_cols++) {
      if (get_matrix_cell(index_rows, index_cols, freqs) > max){
	max = get_matrix_cell(index_rows, index_cols, freqs);
	curr_index = index_cols;
      }
    }
    char * temp;
    temp = strcat(curr_cons, get_nth_string(curr_index, alph));
  }
  *cons = curr_cons;
  free_string_list(alph);
} /* Function get_cons */


/**************************************************************************
 * Computes the optimal offset and score corresponding to the smallest
 + pvalue.
 **************************************************************************/
double compare_motifs (
		       MATRIX_T* pairwise_column_scores, 
		       int *optimal_offset, 
		       MATRIX_T* reference_matrix, 
		       MATRIX_T* pv_lookup_matrix, 
		       double *optimal_pvalue,
		       char* mode,
		       int *overlapping_bases,
		       char* distance_measure,
		       BOOLEAN_T internal,
		       int min_overlap,
		       int * address_index,
		       MATRIX_T* all_columnwise_scores,
		       int target_database_length,
		       ARRAY_T* bg_freqs_mod
		       ){
  
  double SCORE = 0;
  int $first_pass;
  $first_pass = 1;

  /*  Slide one profile over another */
  int total_configurations = pairwise_column_scores->num_rows
    + pairwise_column_scores->num_cols - 1;
  int current_configuration;
  int overlap = -1;
  for(current_configuration = 1;
      current_configuration <= total_configurations;
      current_configuration++){

    /* Check if this configuration should be processed (internal)*/
    BOOLEAN_T process = TRUE;
    if (internal) {
      int max, min;
      max = pairwise_column_scores->num_rows;
      min = pairwise_column_scores->num_cols;
      if (max < min) {
	int temp;
	temp = min;
	min = max;
	max = temp;
      }
      if (!((current_configuration <= max) 
	    && (current_configuration >= min))) {
	process = FALSE;
      }
    }

    /* Check if this configuration should be processed (min_overlap)*/
    /* Override min-overlap if query/target is smaller than min-overlap */

    int mo;
    mo = min_overlap;
    if (pairwise_column_scores->num_rows < mo) {
      mo = pairwise_column_scores->num_rows;
    }
    if (pairwise_column_scores->num_cols < mo) {
      mo = pairwise_column_scores->num_cols;
    }

    if (mo > 1) {
      int max, min;
      min = mo;
      max = pairwise_column_scores->num_rows 
	+ pairwise_column_scores->num_cols - mo;
      if (!((current_configuration <= max) 
	    && (current_configuration >= min))) {
	process = FALSE;
      }
    }

    if (process) {
      double pvalue = 1;
      double TEMP_SCORE = 0;
      int current_overlap = -1;
      
      /* Compute the score and pvalue for the current configuration */
      TEMP_SCORE = compute_overlap_score(
					 pairwise_column_scores,
					 current_configuration,
					 reference_matrix,
					 pv_lookup_matrix,
					 &pvalue,
					 &current_overlap,
					 mode,
					 distance_measure,
					 &(*address_index),
					 all_columnwise_scores,
					 target_database_length,
					 bg_freqs_mod
					 );

      if (current_overlap > 0) {
	/* Keep the configuration with the lowest pvalue. 
	   If pvalue is the same, keep the largest overlap */
	if ($first_pass == 1){
	  SCORE = TEMP_SCORE;
	  *optimal_offset = current_configuration;
	  *optimal_pvalue = pvalue;
	  overlap = current_overlap;
	  $first_pass = 0;
	}
	else{
	  if (pvalue == *optimal_pvalue){
	    if (overlap < current_overlap){
	      SCORE = TEMP_SCORE;
	      *optimal_offset = current_configuration;
	      *optimal_pvalue = pvalue;
	      overlap = current_overlap;
	    }
	  }
	  else{
	    if(pvalue < *optimal_pvalue){
	      SCORE = TEMP_SCORE;
	      *optimal_offset = current_configuration;
	      *optimal_pvalue = pvalue;
	      overlap = current_overlap;
	    }
	  }
	}/* For the pvalue minimization condition */
      } /* Overlap > 0 (happens sometimes if min-overlap is overridden by target motif length)*/
    } /* Process */
  } /* Loop over configurations. */
  *overlapping_bases = overlap;
  return SCORE;
} /* Function compare_motifs */

/**************************************************************************
 * Computes the score for a particular configuration
 **************************************************************************/
double compute_overlap_score (MATRIX_T* pairwise_column_scores, 
			      int current_configuration, 
			      MATRIX_T* reference_matrix, 
			      MATRIX_T* pv_lookup_matrix, 
			      double *pvalue, 
			      int *current_overlap,
			      char* mode,
			      char* distance_measure,
			      int* address_index,
			      MATRIX_T* all_columnwise_scores,
			      int target_database_length,
			      ARRAY_T* bg_freqs_mod){
  
  /* Initialize the columns from where the comparion needs to be started */
  int current_target_column = 0;
  int current_query_column = 0;
  if (current_configuration <= pairwise_column_scores->num_rows){
    current_target_column = 0;
    current_query_column = pairwise_column_scores->num_rows
      - current_configuration;
  } 
  else{
    current_query_column = 0;
    current_target_column = current_configuration
      - pairwise_column_scores->num_rows;
  }

  int count_overlap = 0;
  double temporary_score = 0;

  int index_start;
  int index_stop;
  index_start = current_query_column;
 
 /*   Recurse over the overlapping columns */
  do {
    double SC;
    SC = get_matrix_cell(current_query_column, current_target_column, 
			 pairwise_column_scores);

    temporary_score = temporary_score + SC;

    current_query_column++;
    current_target_column++;
    count_overlap++;
  } while ((current_query_column < pairwise_column_scores->num_rows)
	   &&(current_target_column < pairwise_column_scores->num_cols));
  
  index_stop = current_query_column - 1;/* -1 for the last increment */
  *current_overlap = count_overlap; 

  int curr_address_index = 0;
  curr_address_index = (int) get_matrix_cell(index_start, 
					     index_stop, 
					     reference_matrix);

  if (curr_address_index == -1) {
    
    MATRIX_T* subset = NULL;
    get_matrix_rows(index_start, index_stop,
		    all_columnwise_scores, &subset);
    
    ARRAY_T* pv_lookup;
    pv_lookup = get_pv_lookup_new(
				  subset,
				  BINS,
				  target_database_length,/* alphabet size */
				  bg_freqs_mod,
				  index_start,
				  &(*address_index),
				  reference_matrix,
				  pv_lookup_matrix
				  );
      
    free_array(pv_lookup);
    free_matrix(subset);
    curr_address_index = *address_index - 1;
  }

  /* Look up the integer score in the corresponding pvlookup array */
  int integral_score = 0;
  integral_score = (int) temporary_score;

  *pvalue = get_array_item(integral_score, 
			   get_matrix_row(curr_address_index,
					  pv_lookup_matrix));
  
  
  /* Print out pvalues for position qq plot */
  if (strcmp(mode, "qq") == 0) {
    printf("%g \n", *pvalue);
  }
  return(temporary_score);
} /* Function compute_overlap_score */

/**************************************************************************
 * Computes ALLR scores for all columns of the query matrix against target
 * motif. This can then be used to by compute_allr.
 **************************************************************************/
void allr_scores(MOTIF_T* query_motif, 
		 MOTIF_T* target_motif, 
		 ARRAY_T* background, 
		 MATRIX_T** score,
		 char* mode){

  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {

      double SCORE_F = 0;
      double SCORE_NUMERATOR = 0;
      double SCORE_DENOMINATOR = 0;
      int index; /* Index corresponds to the alphabets. */

      for (index = 0; index < query_motif->alph_size; index++) {
	/* The numerator of the ALLR */
 double nr_part1, nr_part2; 
	/* 	Part 1 of the numerator  */
	nr_part1 = (((target_motif->num_sites + PSEUDOCOUNT)*
	  (get_matrix_cell(index_target, index,
			  target_motif->freqs) + (PSEUDOCOUNT/target_motif->alph_size))) /* nb  for target */
	 * log((get_matrix_cell(index_query, index,
			       query_motif->freqs) + (PSEUDOCOUNT/query_motif->alph_size))
	       / get_array_item(index,
				background))); /* Likelihood for query */
	 /*  Part 2 of the numerator */
	nr_part2 = (((query_motif->num_sites + PSEUDOCOUNT)*
	  (get_matrix_cell(index_query, index,
			  query_motif->freqs) + (PSEUDOCOUNT/query_motif->alph_size))) /* nb  for query */
	 * log((get_matrix_cell(index_target, index,
			       target_motif->freqs) + (PSEUDOCOUNT/target_motif->alph_size))
	       / get_array_item(index,
				background))); /* Likelihood for target */
	 /* Sum of the two parts. */
 SCORE_NUMERATOR += nr_part1 + nr_part2;
      /*  The denominoator of the ALLR */
      SCORE_DENOMINATOR += (
			    ((query_motif->num_sites + PSEUDOCOUNT)
			     *  (get_matrix_cell(index_query,
						index,
						query_motif->freqs) + PSEUDOCOUNT /query_motif->alph_size))/* nb for query */
			    + ((target_motif->num_sites + PSEUDOCOUNT)
			       * (get_matrix_cell(index_target,
						 index,
						 target_motif->freqs) + PSEUDOCOUNT /target_motif->alph_size))/* nb for target */
			    ); /* Sum of nb for query and nb for target */

      } /* Nr and Dr of the score summed over the entire alphabet. */
      SCORE_F = SCORE_NUMERATOR / SCORE_DENOMINATOR;
      set_matrix_cell(index_query, index_target, SCORE_F, *score);

      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function ALLR scores */

 /**************************************************************************
 * Computes eucleidian distance between all columns of the query matrix 
 * This score is not normalized on length and cannot be used without a 
 * normalization criterion as our DP based p-value approach.
 **************************************************************************/
void rms_scores(MOTIF_T* query_motif, 
		MOTIF_T* target_motif, 
		ARRAY_T* background, 
		MATRIX_T** score,
		char* mode){
  
  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {

      double SCORE_T = 0;
      
      int index; /* Index corresponds to the alphabets. */
      for (index = 0; index < query_motif->alph_size; index++) {

	double query_freq = get_matrix_cell(index_query,
					    index,
					    query_motif->freqs);
	double target_freq = get_matrix_cell(index_target,
					     index,
					     target_motif->freqs);
	/* Eucleidian distance */
	double sq;
	sq = pow((query_freq - target_freq), 2);
	SCORE_T = SCORE_T + sq;
      } 
      double SCORE_F;
      SCORE_F = - sqrt(SCORE_T);
      set_matrix_cell(index_query, index_target, SCORE_F, *score);
      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function rms*/

 /**************************************************************************
 * Computes sandelin distance between all columns of the query matrix 
 * This score is not normalized on length and cannot be used without a 
 * normalization criterion as our DP based p-value approach.
 **************************************************************************/
void sandelin_scores(MOTIF_T* query_motif, 
		     MOTIF_T* target_motif, 
		     ARRAY_T* background, 
		     MATRIX_T** score,
		     char* mode){
  
  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {

      double SCORE_T = 0;
      
      int index; /* Index corresponds to the alphabets. */
      for (index = 0; index < query_motif->alph_size; index++) {

	double query_freq = get_matrix_cell(index_query,
					    index,
					    query_motif->freqs);
	double target_freq = get_matrix_cell(index_target,
					     index,
					     target_motif->freqs);
	/* Eucleidian distance */
	double sq;
	sq = pow((query_freq - target_freq), 2);
	SCORE_T = SCORE_T + sq;
      } 
      double SCORE_F;
      SCORE_F = 2 - SCORE_T;
      set_matrix_cell(index_query, index_target, SCORE_F, *score);
      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function sandelin*/

/**************************************************************************
 * Computes Kullback-Leiber for all columns of the query matrix against target
 * motif. This can then be used to by compute_overlap_scores. Note we use
 * a modified Kullback-leiber for computing single column scores. We do not
 * divide the score by the width. This division is replaced by our DP based 
 * p-value computation.
 **************************************************************************/
void kullback_scores(MOTIF_T* query_motif, 
		     MOTIF_T* target_motif, 
		     ARRAY_T* background, 
		     MATRIX_T** score,
		     char* mode){  
  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {
      double SCORE_F = 0;
      int index; /* Index corresponds to the alphabets. */
      for (index = 0; index < query_motif->alph_size; index++) {
	double query_freq = get_matrix_cell(index_query,
					    index,
					    query_motif->freqs) + PSEUDOCOUNT / query_motif->alph_size;
	double target_freq = get_matrix_cell(index_target,
					     index,
					     target_motif->freqs) + PSEUDOCOUNT / target_motif->alph_size;
	/* Average Kullback */
	double avg_kull;
	avg_kull = ((query_freq * log10(query_freq/target_freq))
	  + (target_freq * log10(target_freq/query_freq))) / 2;
	SCORE_F = SCORE_F + avg_kull;
      } 
      SCORE_F = SCORE_F * -1;
      set_matrix_cell(index_query, index_target, SCORE_F, *score);
      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function Kullback*/


/**************************************************************************
 * Computes Pearson scores for all columns of the query matrix against target
 * motif. This can then be used to by compute_overlap_scores.
 **************************************************************************/
void pearson_scores(MOTIF_T* query_motif, 
		    MOTIF_T* target_motif, 
		    ARRAY_T* background, 
		    MATRIX_T** score,
		    char* mode){
   
   /*   Define the average values */
   double x_bar = 1 / query_motif->alph_size;
   double y_bar = 1 / target_motif->alph_size;

  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {

      double SCORE_F = 0;
      double SCORE_NUMERATOR = 0;
      double SCORE_SQ_DENOMINATOR_1 = 0;
      double SCORE_SQ_DENOMINATOR_2 = 0;

      int index; /* Index corresponds to the alphabets. */
      for (index = 0; index < query_motif->alph_size; index++) {
	/* The numerator of the Pearson */
	SCORE_NUMERATOR += (get_matrix_cell(index_query,
					    index,
					    query_motif->freqs) - x_bar) 
	* (get_matrix_cell(index_target,
			   index,
			   target_motif->freqs) - y_bar);
	
	/*  The denominoator of the Pearson */
	SCORE_SQ_DENOMINATOR_1 += pow((get_matrix_cell(index_query,
					    index,
					    query_motif->freqs) - x_bar), 
				      2);
	SCORE_SQ_DENOMINATOR_2 += pow((get_matrix_cell(index_target,
					    index,
					    target_motif->freqs) - y_bar), 
				      2);
      } /* Nr and Dr components summed over the entire alphabet. */

      /*       Compute the Denominator */
      double SCORE_SQ_DENOMINATOR = SCORE_SQ_DENOMINATOR_1
	* SCORE_SQ_DENOMINATOR_2;
      double SCORE_DENOMINATOR = sqrt(SCORE_SQ_DENOMINATOR);

      SCORE_F = SCORE_NUMERATOR / SCORE_DENOMINATOR;
      set_matrix_cell(index_query, index_target, SCORE_F, *score);
      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function pearson */

/**************************************************************************
 * Computes Chi square scores for all columns of the query matrix against 
 * target motif. This can then be used to by compute_overlap_score.
 **************************************************************************/

void chi_square_scores(MOTIF_T* query_motif, 
		       MOTIF_T* target_motif, 
		       ARRAY_T* background, 
		       MATRIX_T** score,
		       char* mode){
  
  /* Degrees of freedom */
  double df;
  df = 3;

  /* Compute the margin column */
  double row_n_query = query_motif->num_sites;
  double row_n_target = target_motif->num_sites;
  double row_n = row_n_query + row_n_target;
  
  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {
      double SCORE_F = 0;
      /* Compute the margin row */
      double *col_n; /* Array to contents of the margin row. */
      col_n = malloc(query_motif->alph_size * sizeof(double));
 	
      int index;/*  Alphabets */
      for (index = 0; index < query_motif->alph_size; index++) {

	/* Sum the query and target frequencies for the alphabet letter */
	col_n[index] = ((query_motif->num_sites + PSEUDOCOUNT)
			* ((get_matrix_cell(index_query,
					   index,
					   query_motif->freqs) + PSEUDOCOUNT/query_motif->alph_size)
			   )) /* Query frequency */
	  + ((target_motif->num_sites + PSEUDOCOUNT)
	     * ((get_matrix_cell(index_target,
				index,
				target_motif->freqs) + PSEUDOCOUNT/target_motif->alph_size)
		)); /* Target frequency */
      }
      
      /* Compute the score */
      for (index = 0; index < query_motif->alph_size; index++) {
	double n_o_query = ((query_motif->num_sites + PSEUDOCOUNT)
			    * ((get_matrix_cell(index_query,
					       index,
					       query_motif->freqs) + PSEUDOCOUNT/query_motif->alph_size)
			       ));
	double n_o_target = ((target_motif->num_sites + PSEUDOCOUNT)
			     * ((get_matrix_cell(index_target,
						index,
						target_motif->freqs) + PSEUDOCOUNT/target_motif->alph_size)
				));

	double n_e_query = col_n[index] * row_n_query / row_n;
	double n_e_target = col_n[index] * row_n_target / row_n;
	/* Increment the score for query and target terms */
	SCORE_F += (pow((n_o_query - n_e_query), 2)) / n_e_query;
	SCORE_F += (pow((n_o_target - n_e_target), 2)) / n_e_target;
      }
      /* Compute the p-value */
      double PVALUE;
      double a, b;
      a = 0.5 * df;
      b = 0.5 * SCORE_F;
      
      PVALUE = gammq(a, b);     

      set_matrix_cell(index_query, index_target,
		      PVALUE, *score);
         
      free(col_n); /* The array storing sum of column frequencies */

      /* Print out to analyze dependence on number of sites */
      if (strcmp(mode, "dep") == 0) {
	printf("%s\t%s\t%d\t%d\t%g\t%f\t%f\n", query_motif->id,
	       target_motif->id, index_query, index_target, SCORE_F,
	       query_motif->num_sites, target_motif->num_sites);
      }
    } /* Target motif */
  } /* Query motif */
} /* Function chi square */

/**************************************************************************
 * Gammq function: used for chi square (Numerical recepies in C).
 **************************************************************************/
float gammq (float a, float x) {
  void gcf(float *gammcf, float a, float x, float *gln);
  void gser(float *gamser, float a, float x, float *gln);
  float gamser, gammcf, gln;

  if (x < 0.0 || a <= 0.0) fprintf(stderr, 
				   "Invalid arguments in routine gammq");
  if (x < (a + 1.0)) {
    gser(&gamser, a, x, &gln);
    return 1.0 - gamser;
  } else {
    gcf(&gammcf, a, x, &gln);
    return gammcf;
  }
}

/**************************************************************************
 * Gammq function: used for chi square (Numerical recepies in C).
 **************************************************************************/
float gammp (float a, float x) {
  void gcf(float *gammcf, float a, float x, float *gln);
  void gser(float *gamser, float a, float x, float *gln);
  float gamser, gammcf, gln;

  if (x < 0.0 || a <= 0.0) fprintf(stderr, 
				   "Invalid arguments in routine gammp");
  if (x < (a + 1.0)) {
    gser(&gamser, a, x, &gln);
    return gamser;
  } else {
    gcf(&gammcf, a, x, &gln);
    return 1.0 - gammcf;
  }
}

/**************************************************************************
 * gcf function: used for chi square (Numerical recepies in C).
 **************************************************************************/
void gcf (float *gammcf, float a, float x, float *gln) {
  double gammln(double xx);
  int i;
  float an, b, c, d, del, h;

  *gln = gammln(a);
  b = x + 1.0 - a;
  c= 1.0 / FPMIN;
  d = 1.0 / b;
  h = d;

  for (i = 1; i <= ITMAX; i++){
    an = -i * (i - a);
    b += 2.0;
    d = an * d + b;
    if (fabs(d) < FPMIN) d = FPMIN;
    c = b + an / c;
    if (fabs(c) < FPMIN) c = FPMIN;
    d = 1.0 / d;
    del = d * c;
    h *= del;
    if (fabs(del - 1.0) < EPS) break;
  }
  if (i > ITMAX) fprintf(stderr, "a too large, ITMAX too small in gcf");
  *gammcf = exp(-x + a * log(x) - (*gln)) * h;
}

/**************************************************************************
 * gser function: used for chi square (Numerical recepies in C).
 **************************************************************************/
void gser (float *gamser, float a, float x, float *gln) {
  double gammln(double xx);
  int n;
  float sum, del, ap;

  *gln = gammln(a);
  if (x <= 0.0) {
    if (x < 0.0) fprintf(stderr, "x is less than 0 in routine gser");
    *gamser = 0.0;
    return;
  } else {
    ap = a;
    del = sum = 1.0 / a;
    for (n = 1; n <= ITMAX; n++) {
      ++ap;
      del *= x / ap;
      sum += del;
      if (fabs(del) < fabs(sum) * EPS) {
	*gamser = sum * exp(-x + a * log(x) - (*gln));
	return;
      }
    }
    fprintf(stderr, "a too large, ITMAX too small in routine gser");
    return;
  }
}
/**************************************************************************
 * Computes Fisher-Irvin scores for all columns of the query matrix against 
 * target motif. This can then be used to by compute_overlap_score.
 **************************************************************************/

void fisher_irvin_scores(MOTIF_T* query_motif, 
			 MOTIF_T* target_motif, 
			 ARRAY_T* background, 
			 MATRIX_T** score,
			 char* mode){
  /* Compute the margin column */
  int row_n_query, row_n_target, n;
  row_n_query = (int) query_motif->num_sites;
  row_n_target = (int) target_motif->num_sites;
  n = row_n_query + row_n_target;

  /*   Recurse pairwise over the columns */
  int index_query;
  int index_target;
  for (index_query = 0; index_query < query_motif->length;
       index_query++) {
    for (index_target = 0; index_target < target_motif->length;
	 index_target++) {
      int index;/*  Alphabets */
      double *table;
      table = malloc(2 * query_motif->alph_size * sizeof(double));
      int table_index = 0;

      for (index = 0; index < query_motif->alph_size; 
	   index++) {
	/* Sum the query and target frequencies for the alphabet letter */
	/* No need to subtract the extra 0.25 - rint takes care of that. */
	int quer_fre = (int) rint((query_motif->num_sites
				   * get_matrix_cell(index_query,
						     index,
						     query_motif->freqs)));
	int targ_fre = (int) rint((target_motif->num_sites
				   * get_matrix_cell(index_target,
						     index,
						     target_motif->freqs)));

	table[table_index] = (float) (quer_fre);
	table_index += 1;
	table[table_index] = (float) (targ_fre);
	table_index += 1;
      }
      int apop_nrow = 2;
      int apop_ncol = query_motif->alph_size;
      double expect;
      double percent;
      double emin;
      double prt;
      double pre;
      int workspace;

      expect = 5.0;// For Coheran condition (Hybrid algorithm)
      percent = 80;
      emin = 1;
      workspace = 200000;
      if (query_motif->alph_size > 4) {
	workspace = 100000000; // 100 Megs, Usually  more than this.
      }
      fexact(&apop_nrow, &apop_ncol, table, &apop_nrow, &expect, &percent,
	     &emin, &prt, &pre, &workspace);

      set_matrix_cell(index_query, index_target,
		      pre, *score);
      free(table);
    } /* Target motif */
  } /* Query motif */
} /* Function fisher irvin */

/**************************************************************************
 * Returns the binomial coefficient (n choose k)(Numerical recepies in C).
 **************************************************************************/
double bico (int n, int k) {
  double factln (int n);
  
  double bic;
  bic = floor(0.5 + exp ( factln (n) - factln (k) - factln (n-k)));

  static double inf,zero,neg_inf; //initially zero
  inf=1.0/zero;
  neg_inf=-1.0/zero;
  if ((bic == inf) || 
      (bic== neg_inf)) {
    bic = 0;
    fprintf(stderr, "inf in function bico: %d %d %g\n", n, k, bic);
    exit(2);
  } else if (isnan(bic)) {
    bic = -50;
    fprintf(stderr, "nan in function bico: %d %d %g\n", n, k, bic);
    exit(2);
  }
  return bic;
  /* The floor function cleans up roundoff error for small values of n and k */
}

/**************************************************************************
 * Returns ln(n!)(Numerical recepies in C).
 **************************************************************************/
double factln (int n) {
  double gammln(double xx);
  static double a[101];
  if (n < 0) fprintf(stderr, "Negative factorial\n");
  if (n <= 1) return 0.0;
  if (n <= 100) return a[n] ? a[n] : (a[n] = gammln(n + 1.0));
  else return gammln(n+1.0);
}

/**************************************************************************
 * Gamma function (Numerical recepies in C).
 **************************************************************************/
double gammln (double xx) {
  double x, y, tmp, ser;
  static double cof[6] = {76.18009172947146, -86.50532032941677,
			  24.01409824083091, -1.231739572450155,
			  0.1208650973866179e-2, -0.5395239384953e-5};
  int j;
  y = x = xx;
  tmp = x + 5.5;
  tmp -= (x + 0.5) * log(tmp);
  ser = 1.000000000190015;
  for (j = 0; j <= 5; j++) ser += cof[j] / ++y;
  return -tmp + log(2.5066282746310005 * ser / x);
}

/*
 * Local Variables:
 * mode: c
 * c-basic-offset: 2
 * End:
 */
