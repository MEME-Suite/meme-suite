/******************************************************************************
* BBLS
* A bayesian Branch Length Algorithm for scoring TFBS 
* Written by Chris Leat commencing 21st July 2010
* based on fimo.c and motiph.c as template
* based upon Xie et al. "Motifmap a human genome-wide map of candidate regulatory motif sites"
* The maximum length of the output data is (ref seq length)-(motif length) +1
* Modications from the original Xie description include 
		*a gaussian weighting function for smoothly decreasing the impact of site PWM upon leaf scores as Mult. Algn. distance increases
		*a posterior probability is computed from the likelihood ratio of the PWM score.   Xie specifies a linear function of LLR
		*all positions in the reference genome receive a BBLS
		*The BBLS is symmetric (if not filtered on ref genome pwm score) wrt species. : thus a poor pwm scoring site on the reference 
			genome might receive a high bbls due to other species scores - including at shifted locations due to the use of windowing.
			However this site could not bind the TF.  A way of combining the PWM on the ref genome and the bbls is to convert the bbls
			to a prior for the reference species (although a posterior in terms of the prob. of other species tree having a conserved 
			motif, given the other species sequences, and assuming highest leaf score on the reference species) and to multiply this 
			by the reference species posterior.  This dispenses with arbitrary thresholds.
*******************************************************************************/
#define DEFINE_GLOBALS
#define MAX_MOTIFS_BBLS 1
#define MAX_ALIGNMENT_NAME 40     // Longest alignment ID.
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
#include "tree.h"
						


char* program_name = "bbls";
VERBOSE_T verbosity = NORMAL_VERBOSE;
typedef struct bblsoptions {
	
	BOOLEAN_T allow_clobber;      // Allow overwritting of files in output directory.
	BOOLEAN_T output_score_thresh_set; // p-value threshold has been set from command line.
	BOOLEAN_T scan_both_strands;  // Scan forward and reverse strands
	BOOLEAN_T text_only;          // Generate only plain text output
	int window_method;		// 0 - uniform weighting in window, 1- gaussian weighting in window
	int bbls_method;        // 0 - Xie symmetric bbls method, 1 - assymetric treatment of ref species
	int std_out;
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
	int num_species; //number of species in fasta file
	double pseudocount; // Pseudocount added to Motif PSFM.
	double output_score_thresh; //minimum score threshold to report
	double half_window;//window width to allow unaligned species scores to support a ref species score
	double motif_prior; // prior probability of finding a motif instance, used to compute the posterior from the likelihood
	double scale_bbls; // used to transform bbls to LLR.  From Xie, LLR>=k*bbls+const....scale_bbls is k
	ALPH_T alphabet;    // Alphabet specified by MEME file.
	STRING_LIST_T* selected_motifs; // Indices of requested motifs.
	int num_seqs;     // Number of sequences in FASTA file
	int num_residues; // Number of residues in FASTA file
	char* pval_lookup_filename;   // Print p-value lookup table.
	char *text_path; // Path to bbls plain-text output file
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
	const int num_options = 15;
	cmdoption const bbls_options[] = {
		{"bgfile", OPTIONAL_VALUE},
		{"max-seq-length", REQUIRED_VALUE},
		{"motif", REQUIRED_VALUE},
		{"motif-pseudo", OPTIONAL_VALUE},
		{"half-window", OPTIONAL_VALUE},
		{"window-method", OPTIONAL_VALUE},
		{"scale-bbls",OPTIONAL_VALUE},
		{"bbls-method", REQUIRED_VALUE},
		{"norc", NO_VALUE},
		{"o", REQUIRED_VALUE},
		{"oc", REQUIRED_VALUE},
		{"std-out",OPTIONAL_VALUE},
		{"output-score-thresh", REQUIRED_VALUE},
		{"motif-prior",OPTIONAL_VALUE},
		{"verbosity", REQUIRED_VALUE} // This option is hidden from users.
	};
	
	// Define the usage message.
	options->usage =
    "USAGE: bbls [options] <motif file> <sequence file> <tree file> \n"
    "\n"
    "   Options:\n"
    "     --bgfile <background> (default is to use motif file --uniform-- will set uniform bg)\n"
    "     --max-seq-length <int> (default=2.5e8)\n"
	"	  --bbls-method <int> 0 - symmetric; 1 - ref-species specific (default 1)\n"
    "     --motif <id> (default=all)\n"
    "     --motif-pseudo <float> (default=0.1)\n"
	"	  --half-window <int> (default=10)\n"
	"	  --window-method <int> 0 - default uniform, 1 -gaussian\n"
	"	  --scale-bbls <float> (default 1000)\n"
    "     --norc (don't scan both strands, default do scan both) \n"
	"	  --std-out (default send to file)\n"
    "     --o <output dir> (default=bbls_out)\n"
	"	  --oc <output dir> (default bbls_out)\n"
    "     --output-score-thresh <float> (default 0.0)\n"
	"	  --motif-prior <float> (default 0.001)\n"
    "     --verbosity [1|2|3|4] (default 2)\n"
    "\n"
    "   Use \'-\' for <sequence file> to read the database from standard input.\n"
    "\n";
	
	int option_index = 0;
	
	/* Make sure various options are set to NULL or defaults. */
	options->allow_clobber = TRUE; //options is a pointer to a structure of type BBLS_OPTIONS_T, hence -> operator
	options->output_score_thresh_set = FALSE;
	options->scan_both_strands = TRUE;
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
	options->half_window=10;
	options->window_method=0;
	options->bbls_method=1; // asymmetric method wrt species
	options->scale_bbls=1000;
	options->std_out=0;
	
	options->pseudocount = 0.1;
	options->output_score_thresh = 0;
	
	options->selected_motifs = new_string_list();
	options->num_seqs = 0;
	options->num_species = 0;
	options->pval_lookup_filename = NULL;
	
	options->motif_prior=0.001;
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
		//else if (strcmp(option_name, "max-stored-scores") == 0) {
			// Use atof and cast to be able to read things like 1e8.
			//options->max_stored_scores = (int)atof(option_value);
		//}
		else if (strcmp(option_name, "motif") == 0){
			 (options->motif_name =option_value);
		}
		else if (strcmp(option_name, "motif-pseudo") == 0){
			options->pseudocount = atof(option_value);
		}
		else if (strcmp(option_name, "half-window") == 0){
			options->half_window = atof(option_value);
		}
		else if (strcmp(option_name, "window-method") == 0){
			options->window_method = atof(option_value);
		}
		else if (strcmp(option_name, "bbls-method") == 0){
			options->bbls_method = atof(option_value);
		}
		else if (strcmp(option_name, "scale-bbls") == 0){
			options->scale_bbls = atof(option_value);
		}		
		else if (strcmp(option_name, "norc") == 0){
			options->scan_both_strands = FALSE;
		}
		else if (strcmp(option_name, "std-out") == 0){
			options->std_out = 1;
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
		else if (strcmp(option_name, "verbosity") == 0){
			verbosity = atoi(option_value);
		}
		else if (strcmp(option_name, "motif-prior") == 0){
			options->motif_prior = atof(option_value);
			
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
								int				make_posterior,	//in
								SEQ_T*          seq,			//in
								MOTIF_T*        motif,			//in
								ARRAY_T*        bg_freqs,		//in
								char*           feature_type,
								char*           seq_name,
								double          motif_prior,	//in
								PSSM_T*         pssm,			//in
								double * score_vector			//out
)
{
	assert(seq != NULL);
	assert(motif != NULL);
	assert(bg_freqs != NULL);
	
	ARRAY_T* pv_lookup = pssm->pv;
	MATRIX_T* pssm_matrix = pssm->matrix;
	double scalew = get_pssm_scale(pssm);
	double offset = get_pssm_offset(pssm);
	int scaled_zero_score=nint(-offset*scalew);//scaled pssm score for 0 score
	int scaled_worst_score=1;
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
	double scaled_log_odds;
	double llr; //log (likelihood ratio)
	double lr; // likelihood ratio
	int seq_index;
	for (seq_index = 0; seq_index < max_index; seq_index++) {
		
		BOOLEAN_T process_window = TRUE;
		scaled_log_odds = 0.0;
		
		if ((verbosity >= HIGH_VERBOSE) && (((seq_index + 1) % 10000000) == 0)) {
			fprintf(stderr, "Scoring position %d.\n", seq_index + 1);
		}
		
		// For each site in the motif window
		int motif_position;
		for (motif_position = 0; motif_position < motif->length; motif_position++) {
			
			char c = raw_seq[seq_index + motif_position];
			if (c!='.' && c!='N' && c!='n'){ // workaround for lack of ambiguous characters N or . in pssm design.
				int alph_index = alphabet_index(c, alphabet);
								
				// Check for gaps and ambiguity codes at this site
				if(c == '-' || alph_index >= alph_size) {
				process_window = FALSE;
					break;
				}
				
				scaled_log_odds += get_matrix_cell(motif_position, alph_index, pssm_matrix);
			}else{ //must be an unknown character, in which case it is treated same as linear combination of background, score is unaffected 
				scaled_log_odds += scaled_worst_score;
				//scaled_log_odds += scaled_zero_score; //equivalent of adding zero to unscaled log-odds score
				
			}
			
		}
		
		if (process_window == TRUE) {
					
			llr=get_unscaled_pssm_score(scaled_log_odds, pssm);  //llr is the unscaled log odds
			lr=pow(2,llr); //compute linear likelihood ratio
			if (make_posterior==1){
				*(score_vector+seq_index) = (lr*motif_prior)/(1-motif_prior+(lr*motif_prior));  //return a posterior if requested
			}else{
				*(score_vector+seq_index) = lr;	//return just likelihood ratio if requested
			}
						
		}
	}
	
	myfree(window_seq);
}
//end bbls_score_sequence

/***************************************************************************
 *multiple alignment indexing and ungapping function
 ***************************************************************************/
int make_index_vectors(ALIGNMENT_T * alignment_in, //IN
					   int * ref_seq_index, // IN
					   SEQ_T ** ungapped_sequences, //OUT
					   int ** indexes,//OUT
					   int verbosity //IN
)
{ 
	
	int num_sequences=get_num_aligned_sequences(alignment_in);//FIXME currently assumes that the ref sequence is 0
	SEQ_T ** gapped_sequences;
	gapped_sequences=(SEQ_T**)malloc(num_sequences*sizeof(SEQ_T*));//allocate pointers( for number of sequences) for gapped sequences
	*(gapped_sequences+0)=get_alignment_sequence(0,alignment_in);
	*(ungapped_sequences+0)=copy_sequence(*(gapped_sequences+0)); //should be ok - allocated by copy 
	int num_gapped_chars;
	num_gapped_chars=get_seq_length(*(gapped_sequences+0));
	int seq_idx; 
	if (verbosity>=NORMAL_VERBOSE){
		fprintf(stderr, "Treating sequence %s as reference species \n",get_seq_name(*(gapped_sequences+0)));
	}
	for (seq_idx=1;seq_idx<num_sequences;seq_idx++){
		*(gapped_sequences+seq_idx)=get_alignment_sequence(seq_idx, alignment_in);//place ungapped sequences where they are accessible
		*(ungapped_sequences+seq_idx)=copy_sequence(*(gapped_sequences+seq_idx));//initialise ungapped sequences
		*(indexes+seq_idx)=(int*)malloc((num_gapped_chars+1)*sizeof(int));//allocate the indexing vectors
	}
	//ok now have the gapped sequences in accessible form
	//now go through the reference sequence, removing gaps and copying its ungapped indices to the other sequences' index vectors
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
		set_seq_char(count, '\0', *(ungapped_sequences+0));	//terminate string	
		
	}
	/* now ungap the other sequences
	 ********************************************/
	for (j=1;j<num_sequences;j++){
		count=0;
		int tmpidx;
		for (i=0;i<num_gapped_chars;i++){
			letter=get_seq_char(i, *(gapped_sequences+j));//get next character
			tmpidx=*(i+*(indexes+j));
			if (letter !='-'){
				set_seq_char(count, letter, *(ungapped_sequences+j));
				*(count+*(indexes+j))=tmpidx;
				count++;
				
			}
					
			
		}
		set_seq_lgth(*(ungapped_sequences+j), count);
		set_seq_char(count, '\0', *(ungapped_sequences+j)); //terminate string
				  
		
		
	}
		//free memory for working variables
	
	//free(gapped_sequences);  //these are just an area of memory that point inside alignment (to where the sequences are actually stored)
	
}					   
//end make_index_vectors

/************************************************************************************
 *function to convert tree to tabular structure
 ************************************************************************************/
void bbls_make_tree_index(
						  const TREE_T * in_tree,			//in
						  const int num_nodes,				//in
						  const int row_number,				//in current node row number
						  const int row_number_sib,			//in my sibling's row number
						  const int row_number_parent,		//in my parent's row number
						  int *next_row,					//inout next available slot
						  int tree_index_table[][4],		//out
						  char * tree_labels[],				//out
						  double length_vector[]			//out
)
{
	
	int child0_row, child1_row;
	TREE_T * tree;
	length_vector[row_number]=get_length(in_tree); //won't ever be used
	//tree_labels[next_row]=(char*)malloc(max_label*sizeof(char));  // big to store just a null
	tree_labels[row_number]=get_label(in_tree);  // we know the root can't be a leaf
	
	tree_index_table[row_number][3]=row_number_sib;// no sibling node of root
	tree_index_table[row_number][2]=row_number_parent;//  no parent node of root
	if (!is_leaf(in_tree)) {
		
		child0_row=*next_row;
		*next_row=*next_row+1;
		
		child1_row=*next_row;  // allocate row positions for direct children
		*next_row=*next_row+1;
		//tree_index_table[child0_row][2]=row_number;
		//tree_index_table[child1_row][2]=row_number;	// fill the parent locations of its children
		tree_index_table[row_number][0]=child0_row;
		tree_index_table[row_number][1]=child1_row;
		tree=get_nth_child(0, in_tree);
		bbls_make_tree_index(tree,num_nodes,child0_row,child1_row,row_number,next_row,tree_index_table,tree_labels,length_vector);
		tree=get_nth_child(1, in_tree);
		bbls_make_tree_index(tree,num_nodes,child1_row,child0_row,row_number,next_row,tree_index_table,tree_labels,length_vector);	
	}else{
		tree_index_table[row_number][0]=-1;//no children so write -1 as index
		tree_index_table[row_number][1]=-1;	
	}
}

/**************************************************************************
 *function to fill the values of the probability that the complement tree has
 * no leaves that are motif instances (single position only)
 **************************************************************************/

void bbls_fill_comp_tree(double p_comp_tree_zero[],
						 double p_sigma_zero[],
						 int  tree_index_table[][4],
						 const int row){
	int c1;
	int c2;
	int parent_index=tree_index_table[row][2];
	int sister_index=tree_index_table[row][3];
	double sister_P=p_sigma_zero[sister_index];
	double parent_P=p_comp_tree_zero[parent_index];
	p_comp_tree_zero[row]=parent_P*sister_P;
	c1=tree_index_table[row][0];
	c2=tree_index_table[row][1];
	if (c1!=-1){
	bbls_fill_comp_tree(p_comp_tree_zero,p_sigma_zero,tree_index_table,c1);
	}
	if (c2!=-1){
	bbls_fill_comp_tree(p_comp_tree_zero,p_sigma_zero,tree_index_table,c2);
	}

}
/**************************************************************************
 *Use the leaf scores and tree information to compute the bbls for a site
 **************************************************************************/

double bbls_compute_bbls(const int  tree_index_table[][4],
						 const int leaf2tree_order[],
						 const int align2tree[],
						 const double leaf_scores[],
						 const int num_sequences,
						 const int num_nodes,
						 const double length_vector[],
						 const int method,
						 const int both_strands
){
	
	////////////////////////////////////////////////////
	//fill the node not-motif probabilities P(sigma(i)=0)
	int i=0;
	int c1;
	int c2;
	double bbls;
	
	int j=align2tree[i];//i and j refer to living and hypothetical species numbers, not position in sequence
	double p_sigma_zero[num_nodes];
	double p_comp_tree_zero[num_nodes];
	double bbls_length_vector[num_nodes];
	p_sigma_zero[j]=1-leaf_scores[i];//we want to calculate the posterior bbls, given that reference position has a conserved motif - ref species pwm score will be used later 
	
	
	for (i=1;i<num_sequences;i++){
		// -first place the leaf values of the (not-motif) probability into the relevant vector
		j=align2tree[i];
		p_sigma_zero[j]=1-leaf_scores[i];
	}
	//now progress towards the root of the tree, filling in the p_sigma_zero (pruning algorithm)
	for (i=0;i<(num_nodes-num_sequences);i++){
		j=leaf2tree_order[i]; //next node to fill
		c1=tree_index_table[j][0];
		c2=tree_index_table[j][1];
		p_sigma_zero[j]=p_sigma_zero[c1]*p_sigma_zero[c2];
		
	}
	////////////////////////////////////////////////////
	//fill the bbls lengths in the same order - l(i)* in Xie
	for (i=0;i<num_sequences;i++){
		// -first place the leaf values of the branch lengths into the relevant vector*/
		j=align2tree[i];
		bbls_length_vector[j]=length_vector[j];//
	}
	for (i=0;i<(num_nodes-num_sequences);i++){
		j=leaf2tree_order[i]; //next node to fill
		c1=tree_index_table[j][0];
		c2=tree_index_table[j][1];
		bbls_length_vector[j]=length_vector[j]+((1-p_sigma_zero[c1])*bbls_length_vector[c1]+(1-p_sigma_zero[c2])*bbls_length_vector[c2])/(1-p_sigma_zero[j]);
		
	}
	////////////////////////////////////////////////////
	//fill the complement tree probabilities
	i=leaf2tree_order[num_nodes-num_sequences-1];
	p_comp_tree_zero[i]=1; //root has 1 by definition 
	c1=tree_index_table[i][0];
	c2=tree_index_table[i][1];
	bbls_fill_comp_tree(p_comp_tree_zero,p_sigma_zero,tree_index_table,c1);
	bbls_fill_comp_tree(p_comp_tree_zero,p_sigma_zero,tree_index_table,c2);
	////////////////////////////////////////////////////
	//  Compute bbls   Compute bbls   Compute bbls
	////////////////////////////////////////////////////
	bbls=0;
	
	for (i=0;i<(num_nodes-num_sequences);i++){
		j=leaf2tree_order[i]; //no particular order is actually required, but this is as good as any
		c1=tree_index_table[j][0];
		c2=tree_index_table[j][1];
		bbls=bbls+(1-p_sigma_zero[c1])*(1-p_sigma_zero[c2])*p_comp_tree_zero[j]*(bbls_length_vector[c1]+bbls_length_vector[c2]);
	}
	
	return bbls;
	
	
}


/***********************************************************************
 * function to compute the leaf values for the non-reference species, 
 * from the pwm scores (converted to posteriors) on the ungapped non-reference species.
 * Takes into account allowable MA errors or movement of the TFBS site etc, via a window 
 * with a uniform or optional gaussian weighting  function.
 *leaf scores are placed into vectors equal in length to the ungapped reference species length
 ***********************************************************************/

void bbls_get_leaf_scores(int index_table[],			//IN
						  double raw_score_vector_f[],	//IN
						  double raw_score_vector_r[],	//IN
						  int scan_both_strands,		//IN
						  int ref_seq_length,			//IN
						  int this_seq_length,			//IN
						  double leaf_scores_matrix[],	//OUT
						  int method,					//IN
						  int half_window				//IN
						   ){
	int i,j,k,upper_limit,lower_limit;
	double raw_score;
	const double pi=3.1412;
	//first zero the leaf scores
	for (j=0;j<ref_seq_length;j++){
		leaf_scores_matrix[j]=0;
	}
	//now go through the raw scores, attributing them towards leaves within the window range
	if (method==0){ //Attribute leaves to ref location using square window function
		for (i=0;i<this_seq_length;i++){
			raw_score=raw_score_vector_f[i];
			if (scan_both_strands){
			if (raw_score<raw_score_vector_r[i]) raw_score=raw_score_vector_r[i];
			}
			j=index_table[i]; //what is corresponding position in the ref sequence?
			lower_limit=j-half_window; //lower end of positions in ref seq affected by this position
			if (lower_limit<0) lower_limit=0;
			upper_limit=j+half_window; // upper limit of positions in ref seq affected by this position
			if (upper_limit>=ref_seq_length) upper_limit=ref_seq_length-1;
			for (k=lower_limit;k<upper_limit+1;k++){
				if (raw_score>leaf_scores_matrix[k]) leaf_scores_matrix[k]=raw_score;
						
			}
		}
	}else{ //attribute leaves to reference location using gaussian window function
		double sigma;
		int new_half_window;
		if (half_window!=0){
			sigma=half_window/sqrt(2*pi); //sigma is sized to give the same integral as the rectangular window
			new_half_window=nint(4*sigma); //truncation limit ... a compromise between accuracy and computation time
		}else{
			sigma=1; //prevent division by zero error for 0 window
			new_half_window=half_window;
		}
		double inverse_2_sigma_squared=1/(2*sigma*sigma);
		double gaussian_window[new_half_window+1];
		double new_score;
		int subscript;
		for (k=0;k<new_half_window+1;k++){ //fill window function with pre-computed values
			gaussian_window[k]=exp(-1*inverse_2_sigma_squared*k*k);
		}
		for (i=0;i<this_seq_length;i++){
			raw_score=raw_score_vector_f[i];
			if (scan_both_strands){
				if (raw_score<raw_score_vector_r[i]) raw_score=raw_score_vector_r[i];
			}
			j=index_table[i];
			lower_limit=-1*new_half_window;
			if (lower_limit+j<0) lower_limit=-1*j;
			upper_limit=new_half_window;
			if ((upper_limit+j)>=ref_seq_length) upper_limit=ref_seq_length-j-1;
			for (k=lower_limit;k<upper_limit+1;k++){
				subscript=nint(fabs(k));
				new_score=raw_score*gaussian_window[subscript];
				if (new_score>leaf_scores_matrix[k+j]) leaf_scores_matrix[k+j]=new_score;
			}
			
		}
			
	}
		
}
void bbls_write_text_file(int length,
						  double * forward_pwm,
						  double * reverse_pwm,
						  double * bbls,
						  double * bbls_joint,
						  double * bbls_priors,
						  int bbls_method,
						  double thresh,
						  char * text_path,
						  BOOLEAN_T allow_clobber,
						  BOOLEAN_T both_strands,
						  int std_out,
						  char * name)
{
	double PWM;
	if (std_out == 0) {
		//open text file
		FILE * fp;
		FILE * fp2;
		char * filename;
		char * filename2;
		char * text_path2=(char*)malloc(MAX_ALIGNMENT_NAME *sizeof(char));
	
		
		int i;
		if (bbls_method==0){
			filename=strcat(text_path,".symmetric");
			fp=fopen(filename,"w");
			fprintf(fp, ">%s\n",name);
			for (i=0;i<length;i++){
				if (bbls[i]>thresh)	fprintf(fp,"%d %10.3e\n",i,bbls[i]);
			}
			fprintf(fp,"\n");
			
		}else if (bbls_method==1){//bbls_method=1: bbls of non-reference used as prior 
			strcpy(text_path2,text_path);
			filename=strcat(text_path, ".priors");
			filename2=strcat(text_path2,".joint");
			fp=fopen(filename,"w");
			fp2=fopen(filename2,"w");
			//fprintf(fp, ">%s\n",name);
			fprintf(fp2,">%s\n",name);
			for (i=0;i<length;i++){
				//fprintf(fp,"%10.3e ",bbls_priors[i]);
				if (bbls_joint[i]>thresh) fprintf(fp2,"%d %9.2e\n",i,bbls_joint[i]);
			}
			fprintf(fp,"\n");
			fprintf(fp2,"\n");
			fflush(fp2);
			fclose(fp2);
		
		}
		else{//bbls_method ==3 run a simple PWM
			filename=strcat(text_path,".pwm_only");
			fp=fopen(filename,"w");
			fprintf(fp, ">%s\n",name);
			for (i=0;i<length;i++){ 
				PWM=forward_pwm[i];
				if (reverse_pwm[i]>PWM && both_strands) PWM=reverse_pwm[i];
				if (PWM>thresh)	fprintf(fp,"%d %10.3e 0 0 \n",i,PWM);
				
			}
			
			fprintf(fp,"\n");
		}
		free(text_path2);
		fflush(fp);
		fclose(fp);
		
	}else{ //print to STDOUT
		int i;
		if (bbls_method==0){
			//printf(">%s \n",name);
			for (i=0;i<length;i++){
				if (bbls[i]>thresh)	printf("%d %10.3e %9.2e %9.2e \n",i,bbls[i],forward_pwm[i],reverse_pwm[i]);
			}
							
			printf("\n");
			
		}else if(bbls_method==1){//bbls_method=1: bbls of non-reference used as prior 
			//printf(">%s \n",name);
			for (i=0;i<length;i++){
				
				if (bbls_joint[i]>thresh) printf("%d %10.3e %9.2e %9.2e \n",i,bbls_joint[i],forward_pwm[i],reverse_pwm[i]);
			}
			printf("\n");
		}else{//a third run option - used for PWM scans on ref species alone, e.g. when ref species alone is provided in the MA, or for comparisons
			
			for (i=0;i<length;i++){ 
				PWM=forward_pwm[i];
				if (reverse_pwm[i]>PWM && both_strands) PWM=reverse_pwm[i];
				if (PWM>thresh)	printf("%d %10.3e 0 0 \n",i,PWM);
				
			}

			printf("\n");
		}
		
	}
	
	
	
	
}
/************************************************************************
 *Entry point for bbls
 ************************************************************************/

int main(int argc, char *argv[]) {
	
	BBLS_OPTIONS_T options;
	char temp;
	
	/**********************************************
	 * COMMAND LINE PROCESSING
	 **********************************************/
	process_command_line(argc, argv, &options);
	/**********************************************
	 * Read the motif.
	 **********************************************/
	if (verbosity>=DUMP_VERBOSE){
	fprintf(stderr,"motif prior probability is %5.3e \n",options.motif_prior);
	}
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
	
	/***********************************************************************
	* Open the CLUSTALW file for reading.
	 ***********************************************************************/
	FILE* clustal_file = NULL;
	if (open_file(options.seq_filename, "r", TRUE, "FASTA", "sequences",
				  &clustal_file) == 0) {
		die("Couldn't open the file %s.\n", options.seq_filename);
	}
	
	
	
	/**************************************************************************
	 *Read the clustalW file.
	 **************************************************************************/
	
	
	int current_ref_seq_index = ref_seq_index;
	ALIGNMENT_T* alignment = read_alignment_from_file(options.seq_filename,
													  FALSE, // Sort?
													  FALSE, // Remove gaps?
													  &current_ref_seq_index);
	if (verbosity >= NORMAL_VERBOSE) {
		fprintf(stderr, "Read alignment from %s.\n", options.seq_filename);
	}
	
	char * seq_name = NULL;
	int seq_length;
	int num_sequences=get_num_aligned_sequences(alignment);
	if (num_sequences == 1) options.bbls_method=2; //if only one sequence then force a simple PWM scan on the reference species
	options.num_seqs=num_sequences;
	SEQ_T ** ungapped_sequences;
	int ** index_table;
	SEQ_T* sequence = NULL;
	ungapped_sequences=(SEQ_T**)malloc(num_sequences*sizeof(SEQ_T*));
	index_table=(int **)malloc((num_sequences)*sizeof(int*));
	/************************************************
	 *ungap alignments and make index tables for later scanning
	 ************************************************/
	
	make_index_vectors(alignment, &current_ref_seq_index, ungapped_sequences,index_table,verbosity);	
	if (verbosity>=NORMAL_VERBOSE){
		int j;
		int seq_length_ungapped=0;
		for (j=0;j<num_sequences;j++){
			//print out gapped and ungapped lengths.
			sequence=get_alignment_sequence(j,alignment);
			
			seq_length = get_seq_length(sequence);
			seq_length_ungapped = get_seq_length(*(ungapped_sequences+j));
			seq_name = get_seq_name(sequence);
			//free_seq(sequence);
			fprintf(stderr,"Sequence name %s gapped length %6d ungapped length %6d\n", seq_name, seq_length,seq_length_ungapped);
		}
	}
	
		
	/*************************************************************************
	 * Process the motifs
	 ************************************************************************/
	
	// If motifs use protein alphabet we will flag and die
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
			
	
	int motif_index=0;
	//for (motif_index = 0; motif_index < num_motifs; motif_index++) { single motif scanned only}
	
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
	
	// Build PSSM for motif and tables for p-value calculation.
	// FIXME: the non-averaged freqs should be used for p-values
	
				
	if (verbosity >= DUMP_VERBOSE) {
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
	
	
	/*****************************************************************************************
	 *   do a PWM scan of all the ungapped sequences for later combination into a BBLS
	 ****************************************************************************************/
	if (options.bbls_method == 2) {
		num_sequences =1; //number of sequences can be forced to one if user requests - then bbls mimics fimo
		if (verbosity >= NORMAL_VERBOSE) {
			fprintf(stderr, "bbls doing PWM scan on ref seq only: either one sequence in alignment or bbls_method set = 2\n");
		}	
	}
	double ** score_matrix; //the arrays pointed to will hold the leaf posterior (i.e. after scanning) probabilities of being a motif site (transformed from likelihood)
	//if (options.scan_both_strands){  //FIXME
		score_matrix=(double**)malloc(2*num_sequences*sizeof(double*));
		
	//}else{
	//score_matrix=(double**)malloc(num_sequences*sizeof(double*));
	//}
	
	int i;
	int make_posterior;
	for (i=0;i<num_sequences;i++) { //for each ungapped sequence  
		// Score the forward strand.
		seq_length=get_seq_length(*(ungapped_sequences+i))-motif->length+1; //length of vector required to hold scores
		seq_name=get_seq_name(*(ungapped_sequences+i));
		if (i==0 && options.bbls_method==1){
			make_posterior=0; //for the reference species, if the bbls is used in the posterior, then leave the likelihood ratio
		}else{
			make_posterior=1; //for other species and for reference if straight bbls, convert all likelihood ratios to a posterior 
		}
		*(score_matrix+i)=(double*)malloc(seq_length*sizeof(double));
		if (verbosity >= NORMAL_VERBOSE) {
			fprintf(stderr, "Scoring forward strand.\n");
		}			
		bbls_score_sequence(
							make_posterior,
							*(ungapped_sequences+i),
							motif,
							bg_freqs,
							options.motif_name,
							seq_name,
							options.motif_prior,
							pos_pssm,
							*(score_matrix+i)
							);
		int iii;
		if (verbosity>=DUMP_VERBOSE){
			for (iii=0;iii<seq_length;iii++){
				if (*(iii+*(score_matrix+i))>0.05 && i!=0){
					int j=*(iii+*(index_table+i));
					fprintf(stderr,"%5s %5d %5d %10.3e \n",seq_name,j,iii,*(iii+*(score_matrix+i)));	
				}
												
			}
		}
		if (options.scan_both_strands){//score the reverse strand if requested
			
			if (verbosity >= NORMAL_VERBOSE) {
			fprintf(stderr, "Scoring reverse strand.\n");
			}
			*(score_matrix+num_sequences+i)=(double*)malloc(seq_length*sizeof(double));
			bbls_score_sequence(
							make_posterior,
							*(ungapped_sequences+i),
							rev_motif,
							bg_freqs,
							options.motif_name,
							seq_name,
							options.motif_prior,
							rev_pssm,
							*(score_matrix+num_sequences+i)//reverse strand scores sit in places num_sequences:(2*num_sequences-1) of score_matrix
							);

			int iii;
			if (verbosity>=DUMP_VERBOSE){
				for (iii=0;iii<seq_length;iii++){
					if (*(iii+*(score_matrix+num_sequences+i))>0.05 && i!=0){
						int j=*(iii+*(index_table+i));
						fprintf(stderr,"%5s %5d %5d %10.3e \n",seq_name,j,iii,*(iii+*(score_matrix+num_sequences+i)));	
					}
					
				}
			}
		
		}
		
	}				
	
		
	
	// Free memory associated with this motif.
	free_pssm(pos_pssm);
	free_pssm(rev_pssm);
		/******************************************************************************************************
	//generate the leaf probabilities at locations corresponding to the reference genome ungapped positions
	//this can be done in various ways depending on how wide a window is used, whether maximums or averages 
	//are used, and what kind of window function is used
	 *****************************************************************************************************/
	
	//first we need a matrix to hold the new leaf scores, of identical length to the reference ungapped sequence
	int ref_seq_length=get_seq_length(*(ungapped_sequences+0));// 0 redundant but makes explicit we are interested in the ref.
	int length_bbls=ref_seq_length-motif->length+1;  //same as length of scored positions in reference sequence.This is the number of scored positions output
	int seq_index;
	double **leaf_scores_matrix=(double**)malloc(num_sequences*sizeof(double*));
	
	if (options.bbls_method!=2){ //avoid tree processing if simple PWM of reference species only

		for (seq_index=1;seq_index<num_sequences;seq_index++){
			leaf_scores_matrix[seq_index]=(double*)malloc(ref_seq_length*sizeof(double));
		}
		
		
		int this_seq_length;
		int window_method=options.window_method;//
		int half_window=options.half_window;//allowable movement of motifs in other species in MA
		
		for (seq_index=1;seq_index<num_sequences;seq_index++){
			this_seq_length=get_seq_length(*(ungapped_sequences+seq_index));
			bbls_get_leaf_scores(*(index_table+seq_index),*(score_matrix+seq_index),*(score_matrix+num_sequences+seq_index),
								 options.scan_both_strands,ref_seq_length-motif->length+1,this_seq_length-motif->length+1,
								 leaf_scores_matrix[seq_index], window_method, half_window);
			
			
			
		}
		
		
		/**************************************************************************************************
		 * Read the phylogenetic tree.
		 **************************************************************************************************/
		
		TREE_T* tree = read_tree_from_file(options.tree_filename);
		
		// Verify that the tree doesn't have duplicate species.
		STRING_LIST_T* tree_ids = make_leaf_list(tree);
		if (has_duplicates("Duplicate IDs in tree:", tree_ids)) {
			exit(1);
		}
			
		free_string_list(tree_ids);
		
		int num_leaves=leaf_count(tree);
		int num_nodes=1+get_num_edges(tree);
		
		/*************************************************************************************************
		* convert the phylo tree into tabular format for rapid identification of parent, 
		* sibling and child nodes.
		**************************************************************************************************/
		int tree_index_table[num_nodes][4];//col 0: row# of child 0, col 1: row# of child 1, col 2: row# of parent, col 3: row# of sibling 
		
		
		char * tree_labels[num_nodes]; // pointers to char strings holding node labels (which are in storage allocated by the tree)
		double length_vector[num_nodes]; //the vector of edges' lengths on the root side of the nodes
		
		int next_row=1;
		
		bbls_make_tree_index(tree, num_nodes, 0,-1,-1,&next_row,tree_index_table, tree_labels, length_vector);
		if (verbosity>=DUMP_VERBOSE){
			fprintf(stderr,"read phylogenetic tree from file %s\n",options.tree_filename); 
			fprintf(stderr," number of extant species (leaves) %d number of nodes %d \n",num_leaves,num_nodes);
			int iii;
			fprintf(stderr,"array form of phylogenetic tree - index of -1 indicates N/A\n" );
			fprintf(stderr,"index \t name \t child 0  child 1 parent sibling \t length\n");
			for (iii=0;iii<num_nodes;iii++){
			fprintf(stderr,"%d \t %10s \t %3d \t %3d \t %3d \t %3d \t %10.2e  \n",
					iii,
					tree_labels[iii],
					tree_index_table[iii][0],
					tree_index_table[iii][1],
					tree_index_table[iii][2],
					tree_index_table[iii][3],
					length_vector[iii]);
			}
		}
		/*********************************************************************************************
		 * identify the row numbers (leaves) of the phylo tree table which correspond 
		 * to the index numbers of the multiple alignments
		 *********************************************************************************************/
		int j;
		int align2tree[num_sequences];
		for (i=0;i<num_sequences;i++){
			seq_name=get_seq_name(*(ungapped_sequences+i));
			j=0;
			while ((*seq_name != *tree_labels[j]) && (j<num_nodes)){
				j++;
			}
			if (*seq_name == *tree_labels[j]) {
				align2tree[i]=j; //that's what we're after.
				if (verbosity>=DUMP_VERBOSE){
					fprintf(stderr," alignment index: %d tree row: %d \n", i,align2tree[i]);
				}
			}else{
				die("unable to match alignment label %s with any tree label \n",seq_name);
			}
				
		}
		
		
		/********************************************************************************************
		 *work out the node filling order for going from leaves to root
		 *This is used to fill p(sigma=0) values
		 ********************************************************************************************/
		double p_sigma_zero[num_nodes]; //the vector of probabilties that a motif instance doesn't occur at a node:P(sigma=0)  More efficent than p(sigma=1)
		double p_comp_tree_zero[num_nodes]; //the vector of probabilities that the complement tree contains 0 instances of motif in its leaves
		double bbls_length_vector[num_nodes];// the vector of the bbls weighted branch length below a node
		int leaf2tree_order[num_nodes-num_sequences]; //a sequential list for the sequence of filling node numbers with p_sigma_zero
		int node_flags[num_nodes];
		int c1,c2;
		{ // work out order to fill p_sigma_zero up the tree - a fairly slow algorithm but only done once
			for (i=0;i<num_nodes;i++){ //fill values with 0 to flag unfilled locations
				node_flags[i]=0;		
			}
			for (i=0;i<num_sequences;i++){
				// -first place the leaf values to 1 to flag being filled*/
				j=align2tree[i];
				node_flags[j]=1;//this is a simple version that doesn't allow motif movement - FIXME with a function
			}
			j=0;
			int finished=0; //not finished
			while(!finished){
				finished=1;// will stop if no unfilled nodes are found
				for (i=0;i<num_nodes;i++){
					if (node_flags[i]!=1){
						//does this node have 2 filled children: if so it can be filled
						c1=tree_index_table[i][0];
						c2=tree_index_table[i][1];
						if (node_flags[c1]==1 && node_flags[c2]==1){
							node_flags[i]=1;
							leaf2tree_order[j]=i;
							j++;					
						}else{
							finished=0; //more cycles through required.  try to fill a different node.
							if (c1==-1 || c2 ==-1) { // there is a problem - fewer alignments were provided than there are tree leaves
								die("There are fewer alignment sequences than leaves in the tree - see e.g. row %d  \n",i);
							}
							
						}
					}
							
				}
			}
		}// now have a list of node (row) numbers that can be expected to have available children values, if processed in order. 
		//  This avoids working this out for each position ad nauseum
			
		
		double temp_exp;
		double bbls_post;
		double bbls_ref_one;
		double bbls_ref_zero;
		double delta_bbls;
		double LRforward;
		double LRreverse;
		double Reference_Posterior_f;
		double Reference_Posterior_r;
		double scale_bbls=options.scale_bbls;  // used to transform the bbls to LLR:  LLR=scale_bbls*bbls+Const
		double bbls_prior=options.motif_prior; //FIXME this might require being set independently
		//int bbls_method=options.bbls_method;		// 0 - symmetric bbls, 1 - ref species specific 
		
		double * bbls=(double*)malloc(length_bbls*sizeof(double));//the final score vector
		double * bbls_joint=(double*)malloc(length_bbls*sizeof(double));//the final assymetrical joint probability
		double * bbls_posteriors=(double*)malloc(length_bbls*sizeof(double));
		
		
		i=leaf2tree_order[num_nodes-num_sequences-1];
		length_vector[i]=0;//The branch length from the root justs adds a constant term that is not relevant
		int iii;
		for (iii=0;iii<length_bbls;iii++) {
					
			//first distribute leaf scores for non-reference species
			double *leafscores=(double*)malloc(num_sequences*sizeof(double)); 
			for (i=1;i<num_sequences;i++){
				*(leafscores+i)=leaf_scores_matrix[i][iii];
				if (*(leafscores+i) < bbls_prior) *(leafscores+i) = bbls_prior; //for gapped other species assume a prior level of leaf score
			}

			if (options.bbls_method==0){//Xie original bbls - symmetrical method
				*(leafscores+0)=*(iii+*(score_matrix+0));// reference species
				if (options.scan_both_strands){
					if (*(leafscores+0)<(*(iii+*(score_matrix+num_sequences+0)))) *(leafscores+0)=(*(iii+*(score_matrix+num_sequences+0)));
				}
				bbls[iii]=bbls_compute_bbls(tree_index_table,leaf2tree_order,align2tree,leafscores,num_sequences,num_nodes,length_vector,options.bbls_method,options.scan_both_strands);
			}else{ //method using BBLS on non-reference species to form a prior for reference species posterior probability
				*(leafscores+0)=1;
				bbls_ref_one = bbls_compute_bbls(tree_index_table,leaf2tree_order,align2tree,leafscores,num_sequences,num_nodes,length_vector,options.bbls_method,options.scan_both_strands);
				*(leafscores+0)=bbls_prior;  //bbls_prior is the probability assigned to the worst scores
				bbls_ref_zero = bbls_compute_bbls(tree_index_table,leaf2tree_order,align2tree,leafscores,num_sequences,num_nodes,length_vector,options.bbls_method,options.scan_both_strands);			
				delta_bbls=bbls_ref_one-bbls_ref_zero;
				assert(delta_bbls >= 0);
				temp_exp=exp(scale_bbls*bbls_ref_zero/(1+delta_bbls/bbls_ref_zero))*bbls_prior;
				assert(temp_exp >= bbls_prior);
				bbls_post=temp_exp/(temp_exp+1);
				bbls_posteriors[iii]=bbls_post;
				LRforward=*(iii+*(score_matrix+0));
				Reference_Posterior_f=LRforward*bbls_post/(LRforward*bbls_post+1-bbls_post); 
				
				if (options.scan_both_strands){
					LRreverse=*(iii+*(score_matrix+num_sequences+0));
					Reference_Posterior_r=LRreverse*bbls_post/(LRreverse*bbls_post+1-bbls_post);
					if (Reference_Posterior_f<Reference_Posterior_r) {
						bbls_joint[iii]=Reference_Posterior_r;
					}else{
						bbls_joint[iii]=Reference_Posterior_f;
					}
				}else{
					bbls_joint[iii]=Reference_Posterior_f;
				}
			}
			
			if (bbls_joint[iii]>options.output_score_thresh && options.bbls_method && verbosity>=NORMAL_VERBOSE){
				fprintf(stderr, "pos: %d bbls|ref=1: %10.2e joint prob: %10.2e \n",iii,bbls_post,bbls_joint[iii]);
			}
			if (bbls[iii]>options.output_score_thresh && !options.bbls_method && verbosity>=NORMAL_VERBOSE){
				fprintf(stderr, "pos: %d bbls: %10.4e \n",iii,bbls[iii]);
				
			}		
		}
		
		
		 bbls_write_text_file(length_bbls,
							  *(score_matrix+0),
							  *(score_matrix+num_sequences),
							  bbls,
							  bbls_joint,
							  bbls_posteriors,
							  options.bbls_method,
							 options.output_score_thresh,
							 options.text_path,
							 options.allow_clobber,
							  options.scan_both_strands,
							  options.std_out,
							  get_seq_name(*(ungapped_sequences)));
		
		//free memory
		
		for (seq_index=1;seq_index<num_sequences;seq_index++){
			free(leaf_scores_matrix[seq_index]);
			free_seq (ungapped_sequences[seq_index]);
			free(index_table[seq_index]);
			
		}
		if (options.scan_both_strands){
			for (seq_index=0;seq_index<(2*num_sequences);seq_index++){
				free(score_matrix[seq_index]);
			}
		}else{
			for (seq_index=0;seq_index<num_sequences;seq_index++){
				free(score_matrix[seq_index]);
			}
		}
		free_alignment(alignment);
		free(ungapped_sequences);
		free(index_table);
		free(score_matrix);
		free(leaf_scores_matrix);
		free(bbls_joint);						
		free(bbls);
		free(bbls_posteriors);
	}else{
		bbls_write_text_file(length_bbls,
							 *(score_matrix+0),
							 *(score_matrix+num_sequences),
							 *(score_matrix+0),//dummy argument
							 *(score_matrix+0),//dummy argument
							 *(score_matrix+0),//dummy argument
							 options.bbls_method,
							 options.output_score_thresh,
							 options.text_path,
							 options.allow_clobber,
							 options.scan_both_strands,
							 options.std_out,
							 get_seq_name(*(ungapped_sequences)));
		free_alignment(alignment);
		free_seq(ungapped_sequences[0]);
		free(score_matrix[0]);
		if (options.scan_both_strands){
			free(score_matrix[1]);
		}
				 
	}
	return 0;
}

