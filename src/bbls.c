/******************************************************************************
* BBLS
* A Branch Length Algorithm for scoring TFBS 
* Written by Chris Leat commencing 21st July 2010
*based on fimo.c as template
* with apologies to Xie et al. and Stark et al.
*******************************************************************************/
#define DEFINE_GLOBALS
#define MAX_MOTIFS_BBLS 1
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
#include "meme-io.h"
#include "projrel.h"
#include "pssm.h"
#include "simple-getopt.h"
#include "string-list.h"
#include "utils.h"
#include "xml-util.h"
#include "alignment.h"
						


char* program_name = "bbls";
VERBOSE_T verbosity = NORMAL_VERBOSE;
typedef struct bblsoptions {
	
	BOOLEAN_T allow_clobber;      // Allow overwritting of files in output directory.
	BOOLEAN_T output_score_thresh_set; // p-value threshold has been set from command line.
	BOOLEAN_T scan_both_strands;  // Scan forward and reverse strands
	BOOLEAN_T text_only;          // Generate only plain text output
	char* bg_filename;                     // Name of file file containg background freq.
	char* command_line;                    // Full command line
	char* meme_filename;                   // Name of file containg motifs.
	char* motif_name;                      // Use this motif name in the output.
	char* output_dirname;                  // Name of the output directory
	char* seq_filename;                    // Name of file containg sequences.
	char* seq_name;						   // Use this sequence name in the output.
	char* tree_filename;				   // tree file name.
	char *cisml_path; // Path to CisML XML output file	
	const char* CISML_FILENAME;   // Name of CisML XML output file.
	const char* HTML_STYLESHEET;  // Name of HTML XSLT stylesheet.
	int max_seq_length; // Maximum allowed sequence length.
	int max_stored_scores; // Maximum number of matches to store per pattern.
	int num_species; //number of species in fasta file
	
	double pseudocount; // Pseudocount added to Motif PSFM.
	double pthresh;     // Maximum p-value to report.
	double qthresh;     // Maximum q-value to report.
	double output_score_thresh; //minimum score threshold to report
	double sequence_score_thresh; //minimum score in ref species to trigger bbls calc
	
	ALPH_T alphabet;    // Alphabet specified by MEME file.
	STRING_LIST_T* selected_motifs; // Indices of requested motifs.
	int num_seqs;     // Number of sequences in FASTA file
	int num_residues; // Number of residues in FASTA file
	
	char* pval_lookup_filename;   // Print p-value lookup table.
	char *text_path; // Path to FIMO plain-text output file
	
	const char* TEXT_FILENAME;    // Name of plain-text output file.
		
	const char* usage; // Usage statment
	
} BBLS_OPTIONS_T;

/***********************************************************************
 Process command line options
 ***********************************************************************/
static void process_command_line(
								 int argc,
								 char* argv[],
								 BBLS_OPTIONS_T *options
) {
	
	// Define command line options.
	const int num_options = 11;
	cmdoption const bbls_options[] = {
		{"bgfile", OPTIONAL_VALUE},
		{"max-seq-length", REQUIRED_VALUE},
		{"max-stored-scores", REQUIRED_VALUE},
		{"motif", REQUIRED_VALUE},
		{"motif-pseudo", OPTIONAL_VALUE},
		{"norc", NO_VALUE},
		{"o", REQUIRED_VALUE},
		{"oc", REQUIRED_VALUE},
		{"output-score-thresh", REQUIRED_VALUE},
		{"sequence-score-thresh", REQUIRED_VALUE},
		{"verbosity", REQUIRED_VALUE} // This option is hidden from users.
	};
	
	// Define the usage message.
	options->usage =
    "USAGE: bbls [options] <motif file> <sequence file> <tree file> \n"
    "\n"
    "   Options:\n"
    "     --bgfile <background> (default is to use motif file --uniform-- will set uniform bg)\n"
    "     --max-seq-length <int> (default=2.5e8)\n"
    "     --max-stored-scores <int> (default=100000)\n"
    "     --motif <id> (default=all)\n"
    "     --motif-pseudo <float> (default=0.1)\n"
    "     --norc (don't scan both strands) \n"
    "     --o <output dir> (default=fimo_out)\n"
    "     --oc <output dir> (default=fimo_out)\n"
    "     --output-score-thresh <float> (default xxx)\n"
    "     --sequence-score-thresh <float> (default yyy)\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "\n"
    "   Use \'-\' for <sequence file> to read the database from standard input.\n"
    "\n";
	
	int option_index = 0;
	
	/* Make sure various options are set to NULL or defaults. */
	options->allow_clobber = TRUE; //options is a pointer to a structure of type BBLS_OPTIONS_T, hence -> operator
	options->output_score_thresh_set = FALSE;
	options->scan_both_strands = FALSE;
	options->text_only = TRUE;
	
	options->bg_filename = "motif-file"; //motif-file is default source of background- not local background
	options->command_line = NULL;
	options->meme_filename = NULL;
	options->motif_name = "motif";
	options->seq_name = NULL;
	options->output_dirname = "bbls_out";
	options->seq_filename = NULL;
	options->tree_filename = NULL;
	
	options->max_seq_length = MAX_SEQ;
	options->max_stored_scores = 100000;
	
	options->pseudocount = 0.1;
	options->output_score_thresh = 2;
	options->sequence_score_thresh = 2.0;
	options->selected_motifs = new_string_list();
	options->num_seqs = 0;
	options->num_species = 0;
	options->pval_lookup_filename = NULL;
	options->pthresh = 1e-3;
	options->qthresh=0.9;
	verbosity = 2;
	
	simple_setopt(argc, argv, num_options, bbls_options);
	
	// Parse the command line.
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
			options->bg_filename = option_value;
		}
		else if (strcmp(option_name, "max-seq-length") == 0) {
			// Use atof and cast to be able to read things like 1e8.
			options->max_seq_length = (int)atof(option_value);
		}
		else if (strcmp(option_name, "max-stored-scores") == 0) {
			// Use atof and cast to be able to read things like 1e8.
			options->max_stored_scores = (int)atof(option_value);
		}
		else if (strcmp(option_name, "motif") == 0){
			 (options->motif_name =option_value);
		}
		else if (strcmp(option_name, "motif-pseudo") == 0){
			options->pseudocount = atof(option_value);
		}
		else if (strcmp(option_name, "norc") == 0){
			options->scan_both_strands = FALSE;
		}
		else if (strcmp(option_name, "o") == 0){
			// Set output directory with no clobber
			options->output_dirname = option_value;
			options->allow_clobber = FALSE;
		}
		else if (strcmp(option_name, "oc") == 0){
			// Set output directory with clobber
			options->output_dirname = option_value;
			options->allow_clobber = TRUE;
		}
		else if (strcmp(option_name, "output-score-thresh") == 0){
			options->output_score_thresh = atof(option_value);
			
		}
		else if (strcmp(option_name, "sequence-score-thresh") == 0){
			options->sequence_score_thresh = atof(option_value);
			
		}
				
		else if (strcmp(option_name, "verbosity") == 0){
			verbosity = atoi(option_value);
		}
		
	}
		
	// Must have sequence and motif file names
	if (argc != option_index + 3) {
		fprintf(stderr, "%s", options->usage);
		exit(EXIT_FAILURE);
	}
	// Record the command line
	options->command_line = get_command_line(argc, argv);
	
	// Record the input file names
	options->meme_filename = argv[option_index];
	option_index++;
	options->seq_filename = argv[option_index];
	option_index++;
	options->tree_filename = argv[option_index];
	option_index++;	
	// Set up path values for needed stylesheets and output files.
	
	options->TEXT_FILENAME = "bbls.txt";
	
	options->CISML_FILENAME = "cisml.xml";	
	options->text_path = make_path_to_file(options->output_dirname, options->TEXT_FILENAME);
	options->cisml_path = make_path_to_file(options->output_dirname, options->CISML_FILENAME);	
}
/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each
 * site in the sequence using the given nucleotide frequencies.
 *************************************************************************/

static void bbls_score_sequence(
								BOOLEAN_T       text_only,
								SEQ_T*          seq,
								MOTIF_T*        motif,
								ARRAY_T*        bg_freqs,
								char*           feature_type,
								char*           seq_name,
								double          pthresh,
								PSSM_T*         pssm,
								double * score_vector
)
{
	assert(seq != NULL);
	assert(motif != NULL);
	assert(bg_freqs != NULL);
	
	ARRAY_T* pv_lookup = pssm->pv;
	MATRIX_T* pssm_matrix = pssm->matrix;
	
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
	
	// Get a character for the strand.
	char strand = 0;
	if (motif->id!= NULL) {
		strand = *motif->id; // FIXME: This will not work when we generalize 
		 //the motif naming convention. 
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
		
		BOOLEAN_T process_window = TRUE;
		double scaled_log_odds = 0.0;
		
		if ((verbosity >= HIGH_VERBOSE) && (((seq_index + 1) % 10000000) == 0)) {
			fprintf(stderr, "Scoring position %d.\n", seq_index + 1);
		}
		
		// For each site in the motif window
		int motif_position;
		for (motif_position = 0; motif_position < motif->length; motif_position++) {
			
			char c = raw_seq[seq_index + motif_position];
			int alph_index = alphabet_index(c, alphabet);
			window_seq[motif_position] = c;
			
			// Check for gaps and ambiguity codes at this site
			if(c == '-' || c == '.' || alph_index >= alph_size) {
				process_window = FALSE;
				break;
			}
			
			scaled_log_odds += get_matrix_cell(motif_position, alph_index, pssm_matrix);
			
		}
		
		if (process_window == TRUE) {
			
			
					
			
			*(score_vector+seq_index) = get_unscaled_pssm_score(scaled_log_odds, pssm);
			
				
		
		
		}
	}
	
	myfree(window_seq);
}
int make_index_vectors(ALIGNMENT_T * alignment_in, //IN
					   int * ref_seq_index, // IN
					   SEQ_T ** ungapped_sequences, //OUT
					   int ** indexes//OUT
)
{ 
	
	int num_sequences=get_num_aligned_sequences(alignment_in);//FIXME currently assumes that the ref sequence is 0
	SEQ_T ** gapped_sequences;
	gapped_sequences=(SEQ_T**)malloc(num_sequences*sizeof(SEQ_T*));
	
	//indexes=(int **)malloc((num_sequences)*sizeof(int*));
	//*(gapped_sequences+*ref_seq_index)=get_alignment_sequence(*ref_seq_index,alignment_in);
	*(gapped_sequences+0)=get_alignment_sequence(0,alignment_in);
	*(ungapped_sequences+0)=copy_sequence(*(gapped_sequences+0));
	int num_gapped_chars;
	num_gapped_chars=get_seq_length(*(gapped_sequences+0));
	int seq_idx; 
	//fprintf(stderr, "Treating sequence %s as reference species \n",get_seq_name(*(gapped_sequences+*ref_seq_index)));
	fprintf(stderr, "Treating sequence %s as reference species \n",get_seq_name(*(gapped_sequences+0)));
	for (seq_idx=1;seq_idx<num_sequences;seq_idx++){
		*(gapped_sequences+seq_idx)=get_alignment_sequence(seq_idx, alignment_in);//place ungapped sequences where they are accessible
		*(ungapped_sequences+seq_idx)=copy_sequence(*(gapped_sequences+seq_idx));//initialise ungapped sequences
		*(indexes+seq_idx)=(int*)malloc(num_gapped_chars*sizeof(int));//allocate the indexing vectors
	}
	//ok now have the gapped sequences in accessible form
	//now go through the reference sequence, removing gaps and copying its ungapped indices to the other sequences' int_seq vector
	int i;
	int j;
	int count=0;
	char letter;
	
	for (i=0;i<num_gapped_chars;i++){
		letter = get_seq_char(i,*(gapped_sequences+0)); //get next char from ungapped ref sequence
		if (letter != '-'){
			set_seq_char(count, letter, *(ungapped_sequences+0));
			
			for (j=1;j<num_sequences;j++){
				*(i + *(indexes+j))=count;
			}
			
			count++;
			
		}else{
			for (j=1;j<num_sequences;j++){
				*(i + *(indexes+j))=count;
			}
		}
		set_seq_lgth(*(ungapped_sequences+0), count);
		set_seq_char(count, '\n', *(ungapped_sequences+0));		
		
		
		
	}
		//free memory for working variables
	for (seq_idx=0;seq_idx<num_sequences;seq_idx++){
		free(*(gapped_sequences+seq_idx));
		
	}	
	
}					   
					   

int main(int argc, char *argv[]) {
	
	BBLS_OPTIONS_T options;
	char temp;
	
	/**********************************************
	 * COMMAND LINE PROCESSING
	 **********************************************/
	process_command_line(argc, argv, &options);
	/**********************************************
	 * Read the motifs.
	 **********************************************/
	int num_motifs = 0;
	int num_motifs_after_rc = 0;
	int ref_seq_index = 0;  // Which sequence provides reference coords.
	MOTIF_T motifs[2*MAX_MOTIFS_BBLS];
	BOOLEAN_T has_reverse_strand;
	ARRAY_T* bg_freqs = NULL;
	
	read_meme_file(
				   options.meme_filename,
				   options.bg_filename,
				   options.pseudocount,
				   WANT_PSPM,  //need PSPMs
				   &num_motifs,
				   motifs,
				   NULL, //motif occurrences, not used
				   &has_reverse_strand,
				   &bg_freqs
				   );
	
	// Open the FASTA file for reading.
	FILE* clustal_file = NULL;
	if (open_file(options.seq_filename, "r", TRUE, "FASTA", "sequences",
				  &clustal_file) == 0) {
		die("Couldn't open the file %s.\n", options.seq_filename);
	}	
	// We don't make use of the motif occurence data
	
	// If motifs use protein alphabet we will not scan both strands
	ALPH_T alphabet_type = which_alphabet();
	if (alphabet_type == PROTEIN_ALPH) {
		die("There is a problem with the motif - it is a protein motif");
	}
	else {
		options.alphabet = DNA_ALPH;
	}
	
	if (options.scan_both_strands == TRUE) {
		// Set up hash tables for computing reverse complement
		setup_hash_alph(DNAB);
		setalph(0);
		// Correct background by averaging on freq. for both strands.
		average_freq_with_complement(bg_freqs);
		int alph_size = get_alph_size(ALPH_SIZE);
		normalize_subarray(0, alph_size, 0.0, bg_freqs);
		fill_in_ambiguous_chars(FALSE, bg_freqs);
		// Make reverse complement motifs.
		add_reverse_complements(&num_motifs, motifs);
	}
			
	
	int motif_index;
	for (motif_index = 0; motif_index < num_motifs; motif_index++) {
		
		MOTIF_T* motif = &(motifs[motif_index]);
		char* motif_id = get_motif_id(motif);
		char* bare_motif_id = motif_id;
		
		// Drop the strand indicator from the motif id
		if (*bare_motif_id == '+' || *bare_motif_id == '-') {
			bare_motif_id++;
		}
		
		if ((get_num_strings(options.selected_motifs) == 0)
			|| (have_string(bare_motif_id, options.selected_motifs) == TRUE)) 
		{
			if (verbosity >= NORMAL_VERBOSE) {
				fprintf(
						stderr,
						"Using motif %s of width %d.\n",
						motif_id,
						motif->length
						);
			}
			
			// Build PSSM for motif and tables for p-value calculation.
			// FIXME: the non-averaged freqs should be used for p-values
			
						
			if (verbosity >= NORMAL_VERBOSE) {
				int iii;
				fprintf(stderr,"DNA background frequencies used are: \n");
				for (iii=0;iii<15;iii++){
					//set_array_item(iii,0.25,bg_freqs);
					fprintf(stderr,"%10.3e \n",get_array_item(iii,bg_freqs));	
				}
				
			}
				
					
			PSSM_T* pos_pssm = build_motif_pssm(motif, bg_freqs, bg_freqs, PSSM_RANGE, 0, FALSE);
									
			// If required, do the same for the reverse complement motif.
			MOTIF_T* rev_motif = NULL;
			PSSM_T* rev_pssm = NULL;
			if (options.scan_both_strands) {
				rev_motif = motif + 1;
				++motif_index;
				motif_id = get_motif_id(rev_motif);
				// FIXME: the non-averaged freqs should be used for p-values
				rev_pssm = build_motif_pssm(rev_motif, bg_freqs, bg_freqs, PSSM_RANGE, 0, FALSE);
				if (verbosity >= NORMAL_VERBOSE) {
					fprintf(
							stderr,
							"Using motif %s of width %d.\n",
							motif_id,
							motif->length
							);
				}
			}
				
					 
			
			options.num_seqs = 0;
			options.num_residues = 0;
			SEQ_T* sequence = NULL;
			
			// Read the clustalW file.
			int current_ref_seq_index = ref_seq_index;
			ALIGNMENT_T* alignment = read_alignment_from_file(options.seq_filename,
															  FALSE, // Sort?
															  FALSE, // Remove gaps?
															  &current_ref_seq_index);
			if (verbosity >= NORMAL_VERBOSE) {
				fprintf(stderr, "Read alignment from %s.\n", options.seq_filename);
			}
			int jjj;
			char * seq_name = NULL;
			int seq_length;
			int num_sequences=get_num_aligned_sequences(alignment);
			for (jjj=0;jjj<get_num_aligned_sequences(alignment);jjj++){
				//look at sequences and learn to access them.
				sequence=get_alignment_sequence(jjj,alignment);
				
				seq_length = get_seq_length(sequence);
				
				++options.num_seqs;
				options.num_residues += seq_length;
				
				if (options.seq_name) {
					seq_name = options.seq_name;
				}
				else {
					seq_name = get_seq_name(sequence);
				}
				fprintf(stderr," %s %5d \n", seq_name, seq_length);
			}
			SEQ_T ** ungapped_sequences;
			int ** index_table;
			ungapped_sequences=(SEQ_T**)malloc(num_sequences*sizeof(SEQ_T*));
			index_table=(int **)malloc((num_sequences)*sizeof(int*));
			make_index_vectors(alignment, &current_ref_seq_index, ungapped_sequences,index_table);	
			int iii;
			//int jjj;
			for (iii=0;iii<40;iii++){
				jjj=*(iii+*(index_table+1));
				fprintf(stderr,"%5d %5d %s\n",iii,jjj,*(ungapped_sequences+2));			
			}	
			
							
			if (verbosity >= DUMP_VERBOSE) {
				fprintf(stderr, "Scoring forward strand.\n");
			}
			double * score_vector;
			if (0) {
				// Score the forward strand.
				
				score_vector=(double*)malloc(seq_length*sizeof(double));
				bbls_score_sequence(
									options.text_only,
									sequence,
									motif,
									bg_freqs,
									options.motif_name,
									seq_name,
									options.pthresh,
									pos_pssm,
									score_vector
									);
				int iii;
				for (iii=0;iii<seq_length;iii++){
					
					fprintf(stderr,"%5d %10.3e \n",iii,score_vector[iii]);	
				}
			}
			//fprintf(stderr,"num positions scanned %5d", get_scanned_sequence_num_matched_elements(scanned_seq));
			
			// Score the reverse strand.
			if (options.scan_both_strands) {
				if (verbosity >= DUMP_VERBOSE) {
					fprintf(stderr, "Scoring reverse strand.\n");
				}
				bbls_score_sequence(
									options.text_only,
									sequence,
									rev_motif,
									bg_freqs,
									options.motif_name,
									seq_name,
									options.pthresh,
									rev_pssm,
									score_vector
									);
			}
			free(score_vector);
			
			free_seq(sequence);
			
		 
				
		
		
					
			//rewind(fasta_file);
			
			// Free memory associated with this motif.
			free_pssm(pos_pssm);
			free_pssm(rev_pssm);
			
		}
		else {
			if (verbosity >= NORMAL_VERBOSE) {
				fprintf(stderr, "Skipping motif %s.\n", motif_id);
			}
		}
		
		
	} 
	
	
	return 0;
	}

