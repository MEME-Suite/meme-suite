/********************************************************************
 * FILE: rha.c
 * AUTHOR: Fabian Buske
 * CREATE DATE: 13/07/2010
 * PROJECT: MEME suite
 * COPYRIGHT: 2010, UQ
 *
 * RAH (rna hybridization affinity) is between two RNA molecules
 * based on a seed region provided.
 *
 * RAH works on RNA data only (DNA is converted to RNA).
 ********************************************************************/

#define DEFINE_GLOBALS
#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <ctype.h>
#include <time.h>
#include <errno.h>
#include "matrix.h"
#include "alphabet.h"
#include "cisml.h"
#include "fasta-io.h"
#include "string-list.h"
#include "simple-getopt.h"
#include "array.h"
#include "seq.h"
#include "alphabet.h"
#include "macros.h"
#include "matrix.h"
#include "gendb.h"
#include "background.h"
#include "hash_alph.h"

#include "rha_scan.h"

const int GFF_FORMAT = 0; // GFF file format
const int CISML_FORMAT = 1; // cisML file format

char* program_name = NULL;

// this is done this way to avoid linking issues
VERBOSE_T verbosity = NORMAL_VERBOSE;

void print_score(char* program_name, CISML_T* cisml, FILE* gff_file);


/*************************************************************************
 * Entry point for rha
 *************************************************************************/
int main(int argc, char *argv[]) {
  int max_seq_length = MAX_SEQ;
  STRING_LIST_T* selected_queries = NULL;
  STRING_LIST_T* ignored_queries = new_string_list();
  double dinucleotide_pseudocount = 0.01;
  int output_format = CISML_FORMAT;
  program_name = "rha";
  int scoring = SUM_ENERGY;
  int seed_region_start = 0;
  int seed_region_end = 8;
  double error_rate = 0.01;
  BOOLEAN_T use_antiseed = FALSE;
  BOOLEAN_T use_wobble = FALSE;
  double antiseed_pseudocount= 0.1;
  clock_t c0, c1; /* measuring cpu_time */
  CISML_T *cisml;
  int i;
  int k=6;
  int last = 0;
  int xdrop = 2;

  /**********************************************
   * COMMAND LINE PROCESSING
   **********************************************/

  const int num_options = 13;
  cmdoption const query_scan_options[] = {
    { "max-seq-length", REQUIRED_VALUE },
    { "query", REQUIRED_VALUE },
    { "dinucleotide-pseudo", REQUIRED_VALUE },
    { "error-rate", REQUIRED_VALUE },
    { "seed", REQUIRED_VALUE },
    { "use-antiseed", REQUIRED_VALUE },	  
    { "antiseed-pseudo", REQUIRED_VALUE },	  
    { "k", REQUIRED_VALUE },
	{ "o-format", REQUIRED_VALUE },
	{ "use-wobble", REQUIRED_VALUE },
    { "scoring", REQUIRED_VALUE },
    { "verbosity", REQUIRED_VALUE },
    { "last", REQUIRED_VALUE }
  };

  int option_index = 0;

  // Define the usage message.
  char usage[] = "USAGE: rha [options] <query file> <target file> [<background file>]\n"
    "\n"	
    "     Rna Hybridization Affinity (rha) scores two sets of rna sequences for their \n"
    "                                      affinity to pairwise hybridize \n"
    "\n"	
    "     <query file>\tsequence set containing small RNAs such as miRNAs  \n"
	"     <target file>\tsequence set containing the RNA targets such as all 3' UTRs of a genome.\n"
	"     \t\t\tBoth files need to be in fasta format.\n"
	"     <background file>\tbackground di-nucleotide distribution\n"
	"     \t\t\trequired only for [avg-odds] and [max-odds] scoring \n"
    "\n"
    "   Options:\n"
    "     --query <id>\t\t\tUse only the query identified by <id>.\n"
    "       \t\t\t\t\tThis option may be repeated.\n"
    "     --scoring [avg-odds|max-odds|\tIndicates whether the average or the maximum odds or whether\n"
	"                avg-energy|max-energy|\tenergy scores (max, average, summed) should be calculated\n"
	"                sum-energy]\t\t(default: sum-energy)\n"
    "     --use-antiseed [on|off]\t\tReport log10(query score / anti-seed score).\n"
	"       \t\t\t\t\tThe anti-seed is complementary to the query seed and is used to \n"
	"       \t\t\t\t\tapproximate the degree of the targeted substring to be involved in\n"
	"       \t\t\t\t\tintra-molecular base-pairing, which requires unfolding prior to\n"
	"       \t\t\t\t\thybridization with the query (default off).\n"
    "     --antiseed-pseudo <float>\t\tThe value <float> is added to both the query scoring\n"
	"       \t\t\t\t\tand anti-seed scoring. Only used with antiseed enabled\n"
	"       \t\t\t\t\t(default 0.01).\n"
    "     --dinucleotide-pseudo <float>\tThe value <float> times the background\n"
    "       \t\t\t\t\tfrequency is added to the count of each\n"
    "       \t\t\t\t\tdinucleotide when creating \n"
    "       \t\t\t\t\tthe likelihood ratio matrix.\n"
    "       \t\t\t\t\t(default: %g)\n"
    "     --error-rate [0,100]\t\tPercentage of tolerated errors (non-pairing nucleotides)\n"
    "       \t\t\t\t\tthat can occur outside the seed region when using the \n"
	"       \t\t\t\t\t[avg-odds|max-odds] scoring scheme [default: 10 percent]\n"
    "     --seed <i,j>\t\t\tIndicates the seed region in the query used for matching.\n"
    "       \t\t\t\t\tWhere i corresponds to the start and j to the end index,\n"
	"       \t\t\t\t\tboth inclusive (default: 1,9).\n"
    "       \t\t\t\t\tPositive values indicate a seed with respect to the 5' end,\n"
    "       \t\t\t\t\tnegative values indicate a seed with respect to the 3' end\n"
    "       \t\t\t\t\tof a query sequence.\n"
    "       \t\t\t\t\tNote, the seed works in conjunction with the k parameter.\n"
    "     --k <int>\t\t\t\tIndicates the size of a perfect hybridizing substring required\n"
	"       \t\t\t\t\tin the seed. The maximum k is defined by the length of the \n"
	"       \t\t\t\t\tseed region (default 6).\n"
    "     --use-wobble [on|off]\t\tIndicates whether wobble base pairing (G-U) is permitted\n"
	"       \t\t\t\t\twhen searching for an initial hit in the seed (default off).\n"
    "     --o-format [gff|cisml]\t\tOutput file format (default: cisml)\n"
    "     --verbosity [1|2|3|4]\t\tControls amount of screen output (default: %d).\n"
    "     --max-seq-length <int>\t\tSet the maximum length allowed for \n"
    "       \t\t\t\t\ttarget sequences. (default: %d)\n"
    "     --last <int>\t\t\tUse only scores of (up to) last <n>\n"
    "       \t\t\t\t\tsequence positions to compute RHA.\n"
    "\n";

  // Parse the command line.
  if (simple_setopt(argc, argv, num_options, query_scan_options) != NO_ERROR) {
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
      die("Error processing command line options (%s).\n", message);
    } else if (strcmp(option_name, "max-seq-length") == 0) {
		max_seq_length = atoi(option_value);
    } else if (strcmp(option_name, "query") == 0) {
	if (selected_queries == NULL) {
	  selected_queries = new_string_list();
	}
	add_string(option_value, selected_queries);
    } else if (strcmp(option_name, "dinucleotide-pseudo") == 0) {
	dinucleotide_pseudocount = atof(option_value);
    } else if (strcmp(option_name, "o-format") == 0) {
      if (strcmp(option_value, "gff") == 0)
	output_format = GFF_FORMAT;
      else if (strcmp(option_value, "cisml") == 0)
	output_format = CISML_FORMAT;
      else {
	if (verbosity >= NORMAL_VERBOSE)
	  fprintf(stderr, "Output format not known. Use standard instead (cisML).\n");
	output_format = CISML_FORMAT;
      }
    } else if (strcmp(option_name, "verbosity") == 0) {
	verbosity = atoi(option_value);
    } else if (strcmp(option_name, "use-wobble") == 0) {
		if (strcmp(option_value, "on") == 0)
			use_wobble = TRUE;
		else if (strcmp(option_value, "off") == 0)
			use_wobble = FALSE;
		else {
			fprintf(stderr,"use-wobble specification not recognized: %s\n", option_value);
			die("");
		}	
	} else if (strcmp(option_name, "use-antiseed") == 0) {
		if (strcmp(option_value, "on") == 0)
			use_antiseed = TRUE;
		else if (strcmp(option_value, "off") == 0)
			use_antiseed = FALSE;
		else {
			fprintf(stderr,"use-antiseed specification not recognized: %s\n", option_value);
			die("");
		}
	} else if (strcmp(option_name, "antiseed-pseudo") == 0) {
		antiseed_pseudocount = atof(option_value);
    } else if (strcmp(option_name, "scoring") == 0) {
      if (strcmp(option_value, "max-odds") == 0)
		  scoring = MAX_ODDS;
      else if (strcmp(option_value, "avg-odds") == 0)
		  scoring = AVG_ODDS;
      else if (strcmp(option_value, "avg-energy") == 0)
		  scoring = AVG_ENERGY;
      else if (strcmp(option_value, "max-energy") == 0)
		  scoring = MAX_ENERGY;
      else if (strcmp(option_value, "sum-energy") == 0)
		  scoring = SUM_ENERGY;
	  else if (strcmp(option_value, "max-pairs") == 0)
		  scoring = MAX_PAIRS;
	  else if (strcmp(option_value, "avg-pairs") == 0)
		  scoring = AVG_PAIRS;
	  else if (strcmp(option_value, "sum-seeds") == 0)
		  scoring = SUM_SEEDS;
	  else if (strcmp(option_value, "avg-seeds") == 0)
		  scoring = AVG_SEEDS;
      else
	die("Specified scoring scheme not known.\n", message);
    } else if (strcmp(option_name, "k") == 0) {
		k = atoi(option_value);
		if (k<=1){
			die("k needs to be greater or equal to 2.\n");
		} 			
    } else if (strcmp(option_name, "error-rate") == 0) {
      error_rate = atoi(option_value);
		if (error_rate < 0 || error_rate > 100){
			die("Error-rate needs to be between 0 and 100%.\n");
		} else {
			error_rate = error_rate/100.0;
		}
    } else if (strcmp(option_name, "seed") == 0) {
		sscanf(option_value,"%d,%d",&seed_region_start,&seed_region_end);
		if (seed_region_start==0 || seed_region_end == 0){
			die("0 not allowed as index for seed. Index starts counting at 1.\n");
		} else if (seed_region_start*seed_region_end<0){
			die("Both seed numbers must be of the same sign.\n");
		} 
		if (seed_region_start > 0) {
			--seed_region_start;
		} else if (seed_region_start < 0) {
			++seed_region_start;
		}
		if (seed_region_end > 0) {
			--seed_region_end;
		} else if (seed_region_end < 0) {
			++seed_region_end;
		}
    } else if (strcmp(option_name, "last") == 0) {
      int i = 0;
      if (option_value[0] == '-') ++i;
      while (option_value[i] != '\0') {
        if (!isdigit(option_value[i])) {
          die("Specified parameter 'last' contains non-numeric characters.\n");
        }
        ++i;
      }
      last = atoi(option_value);
      if (errno != 0) {
        die("Specified parameter 'last' could not be parsed as "
			"a number as:\n%s\n",strerror(errno));
      }
      if (last < 0) {
        die("Specified parameter 'last' had negative value (%d) "
			"when only postive or zero values are allowed \n", last);
      }
    }
  }
  if (k > abs(seed_region_end-seed_region_start)+1){
	  die("k cannot be greater then the region spanned by the seed.\n");
  }
	
  // Check all required arguments given
  int req_args = 2;
  if (scoring == MAX_ODDS || scoring == AVG_ODDS) {
		req_args = 3;
  }
  if (argc != option_index + req_args) {
	fprintf(stderr, usage, dinucleotide_pseudocount, verbosity, max_seq_length);
	exit(EXIT_FAILURE);
}

  // Get required arguments. 
  char* query_filename = argv[option_index];
  option_index++;
  char* target_filename = argv[option_index];
  option_index++;
  char* bg_filename;
  if (req_args == 3) {			// required unless --sdbg given
	bg_filename = argv[option_index];
	option_index++;
  }
		
  if (verbosity >= HIGHER_VERBOSE) 
  	fprintf(stderr, "Parameter proccessing successful.\n");
	
  // measure time
  c0 = clock();

	
  // Create cisml data structure for recording results
  set_alphabet(verbosity, "ACGTU");
  cisml = allocate_cisml(program_name, query_filename, target_filename);
  if (req_args == 3) {	
	  set_cisml_background_file(cisml, bg_filename);
  }
  /**********************************************
   * Read the queries and background model.
   **********************************************/
  int num_queries = 0;
  int num_queries_all = 0;
  // reverse seed signs since sequence will be reserved too
  seed_region_end *= -1;
  seed_region_start *= -1;
	
  SEQ_T** query_seqs;
  SEQ_T** antiseed_seqs = NULL;
  // Open the query FASTA file for reading.
  FILE* query_file = NULL;
  if (open_file(query_filename, "r", FALSE, "FASTA", "sequences", &query_file) == 0) {
  	die("Couldn't open the file %s.\n", query_filename);
  }
  read_many_fastas(query_file, max_seq_length, &num_queries, &query_seqs); 
  fclose(query_file); // close file 
	
  if (verbosity >= NORMAL_VERBOSE) 
    fprintf(stderr, "Number of queries in file %d.\n", num_queries);

  // make a CISML pattern to hold scores for each query
  PATTERN_T** patterns = NULL;
  Resize(patterns, num_queries, PATTERN_T*);
  if (use_antiseed)
	  Resize(antiseed_seqs, num_queries, SEQ_T*);
	
  int query_index;
  int seed_covered;
	
  for (query_index = 0; query_index < num_queries; ++query_index){
    SEQ_T* query = query_seqs[query_index];
    char* query_id = get_seq_name(query);
    // add to patterns  
    patterns[query_index] = allocate_pattern(query_id, "");
    add_cisml_pattern(cisml, patterns[query_index]);
	  
    seed_covered = (min(abs(seed_region_end),get_seq_length(query)))        // seed region end or query length
					- (min(abs(seed_region_start),get_seq_length(query)))+1; // seed region start or query length
	if (seed_covered < k){
		add_string(query_id, ignored_queries);
		if (verbosity >= NORMAL_VERBOSE) {
			fprintf(stderr, "Ignore query sequence %s due to insufficient "
					"sequence length for seed region.\n", query_id);
		}
	} else { 
		// reverse sequence to 3'-5' orientation
		char* raw_query_seq = get_raw_sequence(query);
		sequence_reverse(raw_query_seq);
		make_int_sequence(query);

		// add antiseed as well if requested
		if (use_antiseed){  
			char* buffer = mm_malloc(sizeof(char) * seed_covered+1);
			buffer[0] = '\0';
			if (seed_region_end > 0){ // seed wrt 3' end
				strncpy(buffer, get_raw_sequence(query)+abs(seed_region_start), seed_covered);
			} else {// seed wrt 5' end
				int lo = (get_seq_length(query)-1) - (min(abs(seed_region_end),get_seq_length(query)));
				strncpy(buffer, get_raw_sequence(query)+lo, seed_covered);
			}
			SEQ_T* antiseed_seq = allocate_seq(query_id, "antiseed", 0, buffer);
			sequence_complement(get_raw_sequence(antiseed_seq));
			sequence_reverse(get_raw_sequence(antiseed_seq));
			make_int_sequence(antiseed_seq);
			antiseed_seqs[query_index] = antiseed_seq;
//			fprintf(stderr,"query %s\nantiseed %s\n",get_raw_sequence(query),get_raw_sequence(antiseed_seq));
			myfree(buffer);
		}
	}
  }
  if (verbosity >= HIGHER_VERBOSE) 
 	fprintf(stderr, "Reading in queries successful.\n");

  // Open the FASTA file for reading.
  FILE* target_file = NULL;
  if (open_file(target_filename, "r", FALSE, "FASTA", "sequences", &target_file) == 0) {
    die("Couldn't open the file %s.\n", target_filename);
  }
  if (verbosity >= NORMAL_VERBOSE) {
    if (last == 0) {
      fprintf(stderr, "Using entire sequence\n");
    } else {
      fprintf(stderr, "Limiting sequence to last %d positions.\n", last);
    }
  }
  if (verbosity >= HIGHER_VERBOSE) 
	fprintf(stderr, "Opening target file successful.\n");

  /**************************************************************
   * Read in all sequences and score with each query
   **************************************************************/
  int seq_counter = 0;
  SEQ_T* target_seq = NULL;
  while (read_one_fasta(target_file, max_seq_length, &target_seq)) {
    seq_counter++;
	make_int_sequence(target_seq);
	  
    char* seq_name = get_seq_name(target_seq);
    int seq_len = get_seq_length(target_seq);
    int scan_len;
    if (last != 0) {
      scan_len = last;
    } else {
      scan_len = seq_len;
    }

	if (verbosity >= DUMP_VERBOSE) { // starting time
		int iix = 0;
		fprintf(stderr, "target sequence\n %s\n ", get_raw_sequence(target_seq));
		for (iix=0;iix<get_seq_length(target_seq);++iix){
			fprintf(stderr, "%d", get_int_sequence(target_seq)[iix]);
		}
		fprintf(stderr,"\n");
	}
    /**************************************************************
     * Process all queries.
     **************************************************************/
    for (query_index = 0; query_index < num_queries; query_index++) {
      PATTERN_T *pattern = patterns[query_index];
      SEQ_T* query = query_seqs[query_index];
      char* query_id = get_seq_name(query);
      if (verbosity >= HIGH_VERBOSE) {
        fprintf(stderr, "Using query %s of width %d.\n", query_id, get_seq_length(query));
      }
	  if (verbosity >= DUMP_VERBOSE) { // starting time
		int iix = 0;
		fprintf(stderr, "query sequence\n %s\n ", get_raw_sequence(query));
		for (iix=0;iix<get_seq_length(query);++iix){
			fprintf(stderr, "%d", get_int_sequence(query)[iix]);
		}
		fprintf(stderr,"\n");
	  }
      if (((selected_queries == NULL) || (have_string(query_id, selected_queries) == TRUE)) && 
		  !(have_string(query_id, ignored_queries) == TRUE)) {
        if (verbosity >= HIGHER_VERBOSE) {
          fprintf(stderr, "Scanning %s sequence with length %d "
              "abbreviated to %d with query %s with length %d.\n",
              seq_name, seq_len, scan_len, query_id, get_seq_length(query));
        }
        // check if scanned component of sequence has sufficient length for the query
		if (verbosity >= NORMAL_VERBOSE && scan_len <  k) {
          fprintf(stderr, "%s too short for k to match. Skipping!\n", seq_name);
          continue;
        }
        // Create a scanned_sequence record and save it in the pattern.
        SCANNED_SEQUENCE_T *scanned_seq = allocate_scanned_sequence(seq_name, seq_name, pattern);
        set_scanned_sequence_length(scanned_seq, scan_len);

        if (use_antiseed){ // scan with antiseed normalization
			rha_scan_with_antiseed(target_seq, query_seqs[query_index], antiseed_seqs[query_index],
							  scoring, k, seed_region_start, seed_region_end, last, error_rate, 
							  xdrop, antiseed_pseudocount, use_wobble, scanned_seq);
			  
		} else { // scan without antiseed normalization
			// scan the sequence using average/maximum query affinity
			rha_scan_without_antiseed(target_seq, query_seqs[query_index], scoring, k, seed_region_start, 
							  seed_region_end, last, error_rate, xdrop, use_wobble, scanned_seq);
		}
      } else {
        if (verbosity >= HIGH_VERBOSE) fprintf(stderr, "Skipping query %s.\n", query_id);
      }
    } // All queries parsed

    free_seq(target_seq);

  } // read sequences

  fclose(target_file);
  if (verbosity >= HIGH_VERBOSE) fprintf(stderr, "(%d) sequences read in.\n", seq_counter);
  if (verbosity >= NORMAL_VERBOSE) fprintf(stderr, "Finished          \n");

  // output results
  if (output_format == GFF_FORMAT) {
    print_score(program_name, cisml, stdout);
  } else if (output_format == CISML_FORMAT) {
    print_cisml(stdout, cisml, TRUE, NULL, FALSE);
  } else {
    die("Output format invalid!\n");
  }

  /**************************************
   * Clean up.
   **************************************/
  for (query_index = 0; query_index < num_queries; query_index++) {
	if (use_antiseed && !(have_string(get_seq_name(query_seqs[query_index]), ignored_queries) == TRUE))
		free_seq(antiseed_seqs[query_index]);
    free_seq(query_seqs[query_index]);
  }
  free_cisml(cisml);
  free_string_list(selected_queries);
  free_string_list(ignored_queries);
  myfree(patterns);
  myfree(query_seqs);
  myfree(antiseed_seqs);
	
  // measure time
  if (verbosity >= NORMAL_VERBOSE) { // starting time
    c1 = clock();
    fprintf(stderr, "cycles (CPU);            %ld cycles\n", (long) c1);
    fprintf(stderr, "elapsed CPU time:        %f seconds\n", (float) (c1-c0) / CLOCKS_PER_SEC);
  }
  return (0);
}

/**********************************************************************
 print_score()

 outputs the scores in a gff format
 **********************************************************************/
void print_score(char* program_name, CISML_T* cisml, FILE* gff_file) {

  // iterate over all patterns
  int num_patterns = get_cisml_num_patterns(cisml);
  if (num_patterns > 0) {
    PATTERN_T **patterns = get_cisml_patterns(cisml);
    int i = 0;
    for (i = 0; i < num_patterns; ++i) {
      char* pattern_id = get_pattern_accession(patterns[i]);
      // iterate over all sequences
      int num_seq = 0;
      num_seq = get_pattern_num_scanned_sequences(patterns[i]);
      SCANNED_SEQUENCE_T **sequences = get_pattern_scanned_sequences(
		      patterns[i]);
      int j = 0;
      for (j = 0; j < num_seq; ++j) {
	double score = 0.0;
        double pvalue = 1.0;

	if (has_scanned_sequence_score(sequences[j])) {
	  score = get_scanned_sequence_score(sequences[j]);
        }
	if (has_scanned_sequence_pvalue(sequences[j])) {
	  pvalue = get_scanned_sequence_pvalue(sequences[j]);
	}
	fprintf(gff_file, "%s", get_scanned_sequence_accession(
			sequences[j]));
	fprintf(gff_file, "\t%s", program_name);
	fprintf(gff_file, "\trha");
	fprintf(gff_file, "\t1"); // Start
	fprintf(gff_file, "\t%d", get_scanned_sequence_length(
			sequences[j])); // End
	fprintf(gff_file, "\t%g", score); // Score
	fprintf(gff_file, "\t%g", pvalue); // Score
	fprintf(gff_file, "\t."); // Strand
	fprintf(gff_file, "\t."); // Frame
	fprintf(gff_file, "\t%s\n",pattern_id); // Comment
      } // num_seq
    } // num_pattern
  } // pattern > 0
}

