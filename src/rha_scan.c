/**********************************************************************
 * FILE: rha_scan.c
 * AUTHOR: Fabian Buske 
 * PROJECT: MEME / GOMO
 * COPYRIGHT: 2010, UQ
 * VERSION: $Revision: 1.0$
 * DESCRIPTION: Routines to perform rna hybridization affinity scans
 *
 **********************************************************************/

#include "rha_scan.h"
#include "background.h"
#include "rna_energy_data.h"
#include "utils.h"

#define sqrt2 sqrt(2.0)
#define MAX_VALUE 10000000.0

/*************************************************************************
 * reverse the sequence orientation
 ************************************************************************/
inline void sequence_reverse(char* sequence)
{
	int i;
	int len = (int)strlen(sequence);
	char reverse_sequence[len+1];
	for (i=0; i<len; ++i)
		reverse_sequence[len-1-i] = sequence[i];
	reverse_sequence[len] = '\0';
	strncpy(sequence, reverse_sequence, len+1);
	return;
}

/*************************************************************************
 * reverse the sequence orientation
 ************************************************************************/
inline void sequence_complement(char* sequence)
{
	int i;
	int len = (int)strlen(sequence);
	for (i=0; i<len; ++i){
		switch (toupper(sequence[i])){
			case 'A': sequence[i]='U'; break;
			case 'C': sequence[i]='G'; break;
			case 'G': sequence[i]='C'; break;
			case 'T': sequence[i]='A'; break;
			case 'U': sequence[i]='A'; break;
			default : sequence[i]='N'; break;	// any other character ('N')
		}
	}
}

/*************************************************************************
 * Translate char to int  
 ************************************************************************/
inline int char2int_base(char base)
{
	switch (toupper(base)){
		case 'A': return 0; break;
		case 'C': return 1; break;
		case 'G': return 2; break;
		case 'T': return 3; break;
		case 'U': return 3; break;
		default : return 4; break;	// any other character ('N')
	}
}

/*************************************************************************
 * Convert sequence to integer representation 
 ************************************************************************/
inline void make_int_sequence(SEQ_T* sequence)
{
	int i_seq;
//	fprintf(stderr,"%s\n",get_raw_sequence(sequence));
	allocate_int_sequence(sequence);
	for (i_seq = 0; i_seq < get_seq_length(sequence); ++i_seq) {
		(get_int_sequence(sequence))[i_seq] = char2int_base(get_raw_sequence(sequence)[i_seq]); 
//		fprintf(stderr,"%d",get_int_sequence(sequence)[i_seq]);
	}
//	fprintf(stderr,"\n");	
}

/*************************************************************************
 * Convert sequence to dna alphabet
 ************************************************************************/
inline void make_dna_sequence(SEQ_T* sequence)
{
	int i_seq;
	for (i_seq = 0; i_seq < get_seq_length(sequence); ++i_seq) {
		if ((get_raw_sequence(sequence))[i_seq] == 'T')
			(get_raw_sequence(sequence))[i_seq] = 'U'; 
	}
}

/*************************************************************************
 * Convert sequence to rna alphabet
 ************************************************************************/
inline void make_rna_sequence(SEQ_T* sequence)
{
	int i_seq;
	for (i_seq = 0; i_seq < get_seq_length(sequence); ++i_seq) {
		if ((get_raw_sequence(sequence))[i_seq] == 'U')
			(get_raw_sequence(sequence))[i_seq] = 'T'; 
	}
}

/*************************************************************************
 * Holds whether two bases can pair
 ************************************************************************/
//											"  A      C      G     T/U    N"
const BOOLEAN_T does_pair_wobble[5][5]={	{FALSE, FALSE, FALSE, TRUE,  FALSE}, // "A"
											{FALSE, FALSE, TRUE,  FALSE, FALSE}, // "C"
											{FALSE, TRUE,  FALSE, TRUE,  FALSE}, // "G"
											{TRUE,  FALSE, TRUE,  FALSE, FALSE}, // "T/U"
											{FALSE, FALSE, FALSE, FALSE, FALSE}, // "N"
											};
const BOOLEAN_T does_pair_watsoncrick[5][5]={	{FALSE, FALSE, FALSE, TRUE,  FALSE}, // "A"
											{FALSE, FALSE, TRUE,  FALSE, FALSE}, // "C"
											{FALSE, TRUE,  FALSE, FALSE, FALSE}, // "G"
											{TRUE,  FALSE, FALSE, FALSE, FALSE}, // "T/U"
											{FALSE, FALSE, FALSE, FALSE, FALSE}, // "N"
											};

//						"A  C  G T/U N"
const int kbp[5][5]={	{6, 6, 6, 0, 6}, // "A"
						{6, 6, 1, 6, 6}, // "C"
						{6, 2, 6, 4, 6}, // "G"
						{3, 6, 5, 6, 6}, // "T/U"
						{6, 6, 6, 6, 6}, // "N"
						};

inline double sum(double a, double b)
{
	return ((a==MAX_VALUE) || (b==MAX_VALUE)) ? MAX_VALUE : a+b;
}

/*************************************************************************
 * Find a run of size k in the seed region that matches
 ************************************************************************/
int find_seed_5prime(
	int* target_seq,  // target sequence in interger representation
	int target_index, // target offset (leftmost)
	int target_end,   // last possible index for target
	int* query_seq,   // query sequence in interger representation
	int query_index,  // query offset (leftmost)
	int query_end,    // last possible index for query
	int r_length,     // size of seed range
	int k,            // size of perfect match required in seed range
	const BOOLEAN_T does_pair[5][5], // the permitted pairings
	int* target_left, // left hit index for target (OUT)
	int* target_right,// right hit index for target (OUT)
	int* query_left,  // left hit index for query (OUT)
	int* query_right  // right hit index for query (OUT)
){
	int run = 0;
	int offset;
	int matches = 0;
	for (offset=max(0,target_index-target_end); r_length-offset+run >= k && offset <= target_end && offset <= query_end;++offset){
//		fprintf(stderr,"%d %d %d %d=%d?\n",target_index, target_index-offset, query_index, target_seq[target_index-offset],query_seq[query_index-offset]);
		if (does_pair[target_seq[target_index-offset]][query_seq[query_index-offset]]){
			++run;
			// is the run of hits of required size k and longer than any previously found one?
			if (run >= k && run > matches){
				// new hit found, set indices
				*target_left =  (target_index)-offset;
				*target_right = *target_left+run-1;
				*query_left = (query_index)-offset;
				*query_right = (*query_left)+run-1;
				matches = run;
			}
		} else { // mismatch resets match run
			run = 0;
		}
	}
	return matches;
}

/*************************************************************************
 * Find a run of size k in the seed region that matches
 ************************************************************************/
int find_seed_3prime(
	int* target_seq,  // target sequence in interger representation
	int target_index, // target offset (leftmost)
	int target_len,
	int* query_seq,   // query sequence in interger representation
	int query_index,  // query offset (leftmost)
	int query_len,
	int r_length,     // size of seed range
	int k,            // size of perfect match required in seed range
	const BOOLEAN_T does_pair[5][5], // the permitted pairings
	int* target_left, // left hit index for target (OUT)
	int* target_right,// right hit index for target (OUT)
	int* query_left,  // left hit index for query (OUT)
	int* query_right  // right hit index for query (OUT)
){
	int run = 0;
	int offset;
	int matches = 0;
	for (offset=max(0,-target_index); r_length-offset+run >= k && target_index+offset <= target_len && query_index+offset <= query_len;++offset){
//		fprintf(stderr,"%d %d %d %d=%d?\n",target_index, target_index+offset, query_index, target_seq[target_index+offset],query_seq[query_index+offset]);
		if (does_pair[target_seq[target_index+offset]][query_seq[query_index+offset]]){
			++run;
			// is the run of hits of required size k and longer than any previously found one?
			if (run >= k && run > matches){
				// new hit found, set indices
				*target_left =  (target_index)+offset+1-run;
				*target_right = (target_index)+offset;
				*query_left = (query_index)+offset+1-run;
				*query_right = (query_index)+offset;
				matches = run;
			}
		} else { // mismatch resets match run
			run = 0;
		}
	}
	return matches;
}

/*************************************************************************
 * Extend a seed up to a given xdrop and sdjusts the seed borders 
 * (left,right) of both the query and the target accordingly
 ************************************************************************/
inline void extend_seed(
	int* target_seq,  // target sequence in interger representation
	int target_len,   // length of target sequence
	int* query_seq,   // query sequence in interger representation
	int query_len,    // length of query sequence
	int xdrop,        // xdrop permitted when extending seed 
	double error_rate,// error-rate indicating tolerated errors for hit
	int* target_left, // left hit index for target (OUT)
	int* target_right,// right hit index for target (OUT)
	int* query_left,  // left hit index for query (OUT)
	int* query_right  // right hit index for query (OUT)

){
	double match = 1.0;
	double mismatch = max((-1.0/error_rate) + 1, -query_len);
	int score_dropoff = (int)max(xdrop * (-mismatch), 1);
	score_dropoff *= -1;
	double tmpScore = 0.0;
	
	//left extension
	int xPos = (*target_left)-1;
	int yPos = (*query_left)-1;
	int last = 0;
	while ((tmpScore > score_dropoff) && (xPos >= 0) && (yPos>=0)){
		if (does_pair_wobble[target_seq[xPos]][query_seq[yPos]]){
			last = 0;
			tmpScore += 1.0;
			if (tmpScore > 0)
				tmpScore = 0.0;
		} else{
			tmpScore += mismatch;
			++last;
		}
		--xPos;
		--yPos;
	}
	// adjust left seed indices
	*target_left = xPos+last+1;
	*query_left = yPos+last+1;
	
	//right extension
	xPos = (*target_right)+1;
	yPos = (*query_right)+1;
	
	last = 0;
	tmpScore= 0;
	while ((tmpScore > score_dropoff) && (xPos < target_len) && (yPos < query_len)){
		if (does_pair_wobble[target_seq[xPos]][query_seq[yPos]]){
			last = 0;
			tmpScore += 1.0;
			if (tmpScore > 0)
				tmpScore = 0;
		}else{
			tmpScore += mismatch;
			++last;
		}
		++xPos;
		++yPos;
	}
	// adjust left seed indices
	*target_right = xPos-last-1;
	*query_right = yPos-last-1;
}

/*************************************************************************
 * create runs of mismatches
 * Triple contains <seed offset mismatch begin, seed offset mismatch end, total errors in sequence>
 ************************************************************************/
inline void	fill_mismatch_runs(
							   int* target_seq,  // target sequence in interger representation
							   int*  query_seq,  // query sequence in interger representation
							   int* target_left, // left hit index for target (OUT)
							   int* target_right,// right hit index for target (OUT)
							   int* query_left,  // left hit index for query (OUT)
							   int* query_right, // right hit index for query (OUT)
							   int*** runs,      // array of mismatch runs (OUT)
							   int* run_length   // mismatch run length (OUT)
){
	int rl = 3;
	Resize((*runs), rl, int*);
	int index = 0;
	int total_errors = 0;
	int mismatch_begin = 0;
	int i = mismatch_begin;
	int seed_length = (*target_right)-(*target_left)+1;
	
	// Count mismatches at the leftmost positions
	while(i < seed_length && ! does_pair_wobble[target_seq[(*target_left)+i]][query_seq[(*query_left)+i]]) {
		++i;
		++total_errors;
	}
	// add mismatch run even if it is 0
	{
		int* run = (int *)mm_malloc(sizeof(int) * 3);
		run[0] = mismatch_begin;
		run[1] = i;
		run[2] = total_errors;
		
		(*runs)[index++] = run;
	}
	
	// iterate over alignment and append mismatch runs
	while (i < seed_length){
		// skip matches
		while(i < seed_length && does_pair_wobble[target_seq[(*target_left)+i]][query_seq[(*query_left)+i]]){
			++i;
		}
		mismatch_begin = i;
		// skip and count mismatches
		while(i < seed_length && !does_pair_wobble[target_seq[(*target_left)+i]][query_seq[(*query_left)+i]]){
			++i;
			++total_errors;
		}
		
		// reallocate memory if required
		while (index >= rl){
			rl += 5;
			Resize((*runs), rl, int*);
		}
		// add mismatch run
		int* run = (int *)mm_malloc(sizeof(int) * 3);
		run[0] = mismatch_begin;
		run[1] = i;
		run[2] = total_errors;
		(*runs)[index++] = run;
	}
	// shrink to required size
//	Resize(*runs, index, int*);

	*run_length = index;
}

/*************************************************************************
 * Check if fragment is a match 
 ************************************************************************/
inline BOOLEAN_T
is_match(int* left,        // left mismatch triple
		 int* right,       // right mismatch triple
		 double error_rate // error rate
){
	// compute mismatches and length
	int errors = right[2] - left[2] - (right[1] - right[0]);
	int length = right[0] - left[1];
	
	// check error rate
	return errors/(double)(length) <= error_rate;
}

/*************************************************************************
 * Check if fragment is a match 
 ************************************************************************/
inline int
count_pairs(int* left, // left mismatch triple
			int* right // right mismatch triple
){
	// compute mismatches and length
	int errors = right[2] - left[2] - (right[1] - right[0]);
	int length = right[0] - left[1];
	
	// check error rate
	return (length-errors);
}

/*************************************************************************
 * Find the longest hit
 ************************************************************************/
inline void longest_hit(int* target_seq,
						int* query_seq,
						double error_rate, 
						int match_min_length,
						int* target_left,
						int* target_right,
						int* query_left,
						int* query_right,
					    int* pairs		      //OUT
){
	int i;
	int** runs = NULL;
	int run_length = 0;
	fill_mismatch_runs(target_seq, query_seq, target_left, target_right, query_left, query_right, &runs, &run_length);
	
	int b_offset = 0;
	int e_offset = 0;
	int min_length = match_min_length - 1;
	
	// borer up to which the begin of the seed is able to fulfil the minimum length constraint
	int i1 = 0;
	int i2 = run_length -1;
	int seed_bb = runs[i2][0] - match_min_length;
	int seed_eb = runs[i1][1] + match_min_length;
	
//	fprintf(stderr,"%d %d %d - %d %d %d\n",runs[i1][0],runs[i1][1],runs[i1][2],runs[i2][0],runs[i2][1],runs[i2][2]);
	while (runs[i1][1] + min_length < runs[i2][0] && runs[i1][1] <= seed_bb) {
		while (runs[i1][1] + min_length < runs[i2][0] && runs[i2][1] >= seed_eb) {
			if(is_match(runs[i1], runs[i2], error_rate)) {
				b_offset = runs[i1][1];
				e_offset = runs[i2][0]-1; // subtract one since the seed end is inclusive
				min_length = e_offset - b_offset;
				(*pairs) = count_pairs(runs[i1], runs[i2]);
				break;
			}
			--i2;
		}
		i2 = run_length -1;
		++i1;
	}
	
	// adjust the hit borders
	*target_right = (*target_left)+e_offset;
	*query_right = (*query_left)+e_offset;
	*target_left = (*target_left)+b_offset;
	*query_left = (*query_left)+b_offset;

	// free memory
	for (i=0;i<run_length;++i){
		myfree(runs[i]);
	}
	myfree(runs);
}

///*************************************************************************
// * Compute odds
// ************************************************************************/
//inline double 
//compute_logodds(SEQ_T* target,
//				double* a_cp,
//				int order,
//				int target_left,
//				int target_right
//){
//	int i;
//	char* seq = get_raw_sequence(target);
//	double target_logprob = 0.0;
//	double anti_target_logprob = 0.0;
//	/* compute probability for each position in hit */
//	int ipos;					// gets reset by ambig
//	// compute prob for hit
//	for (i=target_left,ipos=0; i<=target_right; ++i) {	/* position of "a" */
//		int lp = MIN(ipos+1, order+1);		/* substring length */
//		char *wa = &seq[i-lp+1];			/* next wa */
//		char *wa_end = &seq[i+1];			/* position after wa */
//		char save = *wa_end;			/* save character after wa */
//		*wa_end = '\0';				/* make wa a string */
//		int index = s2i(wa);			/* index into conditional probs */
//		double log_pwa;				/* log Pr(a | w) */
//		if (index < 0) {				// set prob to 1 and reset ipos
//			log_pwa = 0;
//			ipos = 0;
//		} else { 
//			log_pwa = log(a_cp[index]);		/* log Pr(a | w) */
//			ipos++;
//		}
//		target_logprob += log_pwa;
//		*wa_end = save;				/* restore seq */
//	}
//	
//	// reset
//	seq = get_raw_sequence(target);
//	// create hybrid sequence pool
//	STRING_LIST_T* was1 = new_string_list();
//	char* tmp_string = "";
//	add_string(tmp_string, was1);
//	// set alphabet
//	char* alp = "ACGT";
//	int alph_size = (int)strlen(alp);
//	int j,l;
//	// compute prob for all anti-targets
//	for (i=target_right,ipos=0; i>=target_left; --i) {	/* position of "a" */
//		int lp = MIN(ipos+1, order+1);		/* substring length */
//		char a = seq[i];  /* a */
//		// find all pairing nucleotides
//		STRING_LIST_T* tmp = new_string_list();
//		double pwa=0;
//		for (j=0;j<alph_size;++j){
//			if (does_pair_watsoncrick[char2int_base(alp[j])][char2int_base(a)]){
//				// extend all existing strings by 
//				for (l=0;l<get_num_strings(was1);++l){
//					char* so = get_nth_string(l,was1);
//					if (strlen(so)<order+1){
//						char sn[strlen(so)+2];
//						strncpy(sn, so, strlen(so));
//						sn[strlen(so)] = alp[j];
//						sn[strlen(so)+1] = '\0';
//						int index = s2i(sn);
//						if (index < 0){
//							pwa += (a_cp[index]);
//							ipos = -1;
//							break;
//						} else {
//							pwa += a_cp[index];		/* log Pr(a | w) */
//							if (! have_string(sn, tmp))
//								add_string(sn, tmp);
//						}
//					} else {
//						char sn[strlen(so)+1];
//						strncpy(sn, so+1, strlen(so)-1);
//						sn[strlen(so)-1] = alp[j];
//						sn[strlen(so)] = '\0';
//						int index = s2i(sn);
//						if (index < 0){
//							pwa = 0;
//							ipos = -1;
//							break;
//						} else {
//							pwa += a_cp[index];		/* log Pr(a | w) */
//							if (! have_string(sn, tmp))
//								add_string(sn, tmp);
//						}
//					}
//				}
//			}
//		}
//		ipos++;
//		free_string_list(was1);
//		was1 = tmp;
//
//		anti_target_logprob += log(pwa);
//	}	
//	free_string_list(was1);
//	return target_logprob - anti_target_logprob;
//}

/*************************************************************************
 * energy functions
 ************************************************************************/
double 
stacking(int bp_i, 
		 int bp_j, 
		 int bp_p_i, 
		 int bp_p_j)
{
	
	if ((does_pair_wobble[bp_p_i][bp_p_j] == TRUE) && (does_pair_wobble[bp_i][bp_j] == TRUE))
		return stacking_energies[64*bp_i+16*bp_p_i+4*bp_j+bp_p_j];
	else
		return MAX_VALUE;
}

double loops(
			 int loopsize, 
			 int bp_i, 
			 int bp_j, 
			 int bp_p_i, 
			 int bp_p_j, 
			 int bp_i_p1, 
			 int bp_j_m1, 
			 int bp_p_i_m1, 
			 int bp_p_j_p1)
{
	if ((does_pair_wobble[bp_p_i][bp_p_j] == FALSE) || (does_pair_wobble[bp_i][bp_j] == FALSE))
		return MAX_VALUE;
	else
	{
		double e = 0.0;
		switch( loopsize ){
			case 0: break;
			case 1: e += interior_loop1_energy[96*kbp[bp_i][bp_j]+24*bp_i_p1+4*kbp[bp_p_i][bp_p_j]+bp_j_m1];break;
			case 2: e += interior_loop2_energy[1536*kbp[bp_i][bp_j]+256*kbp[bp_p_i][bp_p_j]+64*bp_i_p1+16*bp_j_m1+4*bp_p_i_m1+bp_p_j_p1];break;
			default:  die("loop to large"); break;
		}
		return e;
	}
}

/*************************************************************************
 * extent the seed as long as the energy decreases and at most 
 * 2 subsequent mismatches occur
 ************************************************************************/
inline double 
score_energy(int* target_seq,
			 int target_len,
			 int* query_seq,
			 int query_len,
			 int target_left,
			 int target_right,
			 int query_left,
			 int query_right,
			 int* matchlength // (OUT)
){

	int offset;
	double min_energy,overall_min_energy = MAX_VALUE;
	double hit_score=0;		// energy score of the current hit
	double score_list[3] = {0.0,0.0,0.0}; // holds of up to 2 prior position scores
	int mm_count;			// counter of consequtive non-improved energy scores
	double in_stack = 0.0;  // score for stacking di-nucleotide pairs
	double in_loop1 = 0.0;  // score for loop of size 1 
	double in_loop2 = 0.0;  // score for loop of size 2
	int offset_left = 0;    // number of positions to which the left indexes should be shifted
	int offset_right = 0;   // number of positions to which the right indexes should be shifted
	int hit_length = target_right-target_left+1; // current length of the hit
	
	// calculate energy in perfect matching hit region
	for (offset=0;offset<hit_length-1;++offset){
		min_energy = MAX_VALUE;
		// sum up energies hit pairing region
		in_stack += stacking(target_seq[target_right-offset-1], query_seq[query_right-offset-1], 
							  target_seq[target_right-offset], query_seq[query_right-offset]);
		// keep track on last two positions
		score_list[2] = score_list[1];
		score_list[1] = score_list[0];
		score_list[0] = in_stack;
																		
		if (in_stack < overall_min_energy){
			overall_min_energy = in_stack;
		} 
	}
	
	// try to extend beyond left end of match region (3')
	mm_count = 0;
	for (offset=hit_length-1;query_right-offset>0 && target_right-offset>0 && mm_count<=2 ;++offset){
		min_energy = MAX_VALUE;
		// score if the pairs stack
		in_stack = sum(score_list[0],
					   stacking( target_seq[target_right-offset-1], 
								 query_seq[query_right-offset-1], 
								 target_seq[target_right-offset], 
								 query_seq[query_right-offset]
					 ));
		// score if loop of size=1 occurs
		in_loop1 = sum(score_list[1], 
					   loops(1,target_seq[target_right-offset-1], 
							 query_seq[query_right-offset-1],
							 target_seq[target_right-offset+1], 
							 query_seq[query_right-offset+1], 
							 target_seq[target_right-offset], 
							 query_seq[query_right-offset], 
							 target_seq[target_right-offset], 
							 query_seq[query_right-offset]
					 ));
		// score if loop of size=2 occurs
		in_loop2 = sum(score_list[2], 
					   loops(2,target_seq[target_right-offset-1], 
							 query_seq[query_right-offset-1],
							 target_seq[target_right-offset+2],
							 query_seq[query_right-offset+2],
							 target_seq[target_right-offset], 
							 query_seq[query_right-offset], 
							 target_seq[target_right-offset+1], 
							 query_seq[query_right-offset+1]
					 ));
		// get the best match
		min_energy = min(min_energy, in_stack);
		min_energy = min(min_energy, in_loop1);
		min_energy = min(min_energy, in_loop2);

		score_list[2] = score_list[1];
		score_list[1] = score_list[0];
		score_list[0] = min_energy;
		
		if (min_energy < overall_min_energy){
			overall_min_energy = min_energy;
			offset_left = offset-(hit_length-1)+1; // number of additional positions on the left side
			mm_count = 0;
		} else
			++mm_count;
	}		
	hit_score = overall_min_energy;
	
	// try to extend right beyond match region (5')

	// reset values
	overall_min_energy = 0;
	score_list[2] = 0;
	score_list[1] = 0;
	score_list[0] = 0;
	
	// TODO: check for bugs
	mm_count = 0;
	for (offset=1;offset < query_len-(query_left+hit_length) && target_len > offset+target_left+hit_length+1 && mm_count<=2 ;++offset){
		min_energy = MAX_VALUE;
		// score if the pairs stack
		in_stack = sum(score_list[0],
					   stacking(target_seq[target_right+offset-1], 
							    query_seq[query_right+offset-1], 
							    target_seq[target_right+offset], 
							    query_seq[query_right+offset]
					));
		// score if loop of size=1 occurs
		if (offset>1){
			in_loop1 = sum(score_list[1], 
						   loops(1, target_seq[target_right+offset-1], 
								 query_seq[query_right+offset-1], 
								 target_seq[target_right+offset+1], 
								 query_seq[query_right+offset+1], 
								 target_seq[target_right+offset], 
								 query_seq[query_right+offset], 
								 target_seq[target_right+offset], 
								 query_seq[query_right+offset]
						 ));
		} else
			in_loop1 = MAX_VALUE;
		
		// score if loop of size=2 occurs
		if (offset > 2){
			in_loop2 = sum(score_list[2], 
						   loops(2, target_seq[target_right+offset-1], 
								 query_seq[query_right+offset-1],
								 target_seq[target_right+offset+2],
								 query_seq[query_right+offset+2],
								 target_seq[target_right+offset], 
								 query_seq[query_right+offset], 
								 target_seq[target_right+offset+1], 
								 query_seq[query_right+offset+1]
								 ));
		} else
			in_loop2 = MAX_VALUE;

		// get the best match
		min_energy = min(min_energy, in_stack);
		min_energy = min(min_energy, in_loop1);
		min_energy = min(min_energy, in_loop2);

		score_list[2] = score_list[1];
		score_list[1] = score_list[0];
		score_list[0] = min_energy;
		
		if (min_energy < overall_min_energy){
			overall_min_energy = min_energy;
			offset_right = offset+1;
			mm_count = 0;
		} else
			++mm_count;
	}
	
	hit_score += overall_min_energy;
	target_left -= offset_left;
	query_left -= offset_left;
	*matchlength = offset_left+hit_length+offset_right;
	// convert negative energy to positive scores
	return -hit_score;
}

/*************************************************************************
 * extend an initial hit
 ************************************************************************/
inline void extend_hit(
	int* int_target_seq,  // target sequence in interger representation
	int target_len,   // length of target sequence
	int* int_query_seq,   // query sequence in interger representation
	int query_len,    // length of query sequence
	int k,
	int detected_pairs,
	int xdrop,        // xdrop permitted when extending seed 
	double error_rate,// error-rate indicating tolerated errors for hit
	int method,		 // method for hit extension
	int target_left, // left hit index for target 
	int target_right,// right hit index for target
	int query_left,  // left hit index for query
	int query_right, // right hit index for query
	double* score,   // score (OUT)
	int* matchlength // matchlength (OUT)
){
	*score = 0.0;
	if (detected_pairs < k){
		return;
	} else {	
		if ((method == AVG_PAIRS || method == MAX_PAIRS)){
			extend_seed(int_target_seq, target_len, int_query_seq, query_len, xdrop, error_rate, 
						&target_left, &target_right, &query_left, &query_right);
			longest_hit(int_target_seq, int_query_seq,  error_rate, k,
						&target_left, &target_right, &query_left, &query_right, &detected_pairs);
			*score = detected_pairs;
			*matchlength = detected_pairs;
		} else if ((method == SUM_SEEDS || method == AVG_SEEDS)){
			*score = 1.0;
			*matchlength = detected_pairs;		
		} else if (method == AVG_ENERGY || method == MAX_ENERGY || method == SUM_ENERGY){
			*score = score_energy(int_target_seq, target_len, int_query_seq, query_len, 
								 target_left, target_right, query_left, query_right, matchlength);	
			
		} 
	}
}

inline double score_position_from_3prime(
	int* int_target_seq,
	int seq_index,
	int target_len,
	int* int_query_seq,
	int query_index,
	int query_len,
	int method,			// method used for scoring (IN)
	int seed_length,		// size of seed range
	int k,
	double error_rate,		// the error rate (IN)
	int xdrop,				// the xdrop (IN)
	BOOLEAN_T use_wobble,	// whether to permit GU base pairing in the seed
	int* matchlength		// size of match (OUT)
){
	int detected_pairs=0;
	int target_left=0; 
	int target_right=0; 
	int query_left=0; 
	int query_right=0;
	double score = 0.0;
	if (use_wobble){
		detected_pairs = find_seed_3prime(int_target_seq, seq_index, target_len-1, int_query_seq, query_index, query_len-1, seed_length, 
										  k, does_pair_wobble, &target_left, &target_right, &query_left, &query_right);
	} else {
		detected_pairs = find_seed_3prime(int_target_seq, seq_index, target_len-1, int_query_seq, query_index, query_len-1, seed_length, 
										  k, does_pair_watsoncrick, &target_left, &target_right, &query_left, &query_right);			
	}
	
	extend_hit(int_target_seq, target_len, int_query_seq, query_len, k, detected_pairs, xdrop, error_rate, method,
			   target_left, target_right, query_left, query_right, &score, matchlength);
	
	if (verbosity >= HIGH_VERBOSE && score > 0){
		fprintf(stderr,"match: target [%d,%d] - query[%d,%d]\n",target_left, target_right, query_left, query_right);
	}
	return score;
}

inline double score_position_from_5prime(
	int* int_target_seq,
	int seq_index,
	int target_len,
	int* int_query_seq,
	int query_index,
	int query_len,
	int method,			// method used for scoring (IN)
	int seed_length,		// size of seed range
	int k,
	double error_rate,		// the error rate (IN)
	int xdrop,				// the xdrop (IN)
	BOOLEAN_T use_wobble,	// whether to permit GU base pairing in the seed
	int* matchlength		// size of match (OUT)
){
	int detected_pairs=0;
	int target_left=0; 
	int target_right=0; 
	int query_left=0; 
	int query_right=0;
	double score = 0.0;
	if (use_wobble){
		detected_pairs = find_seed_5prime(int_target_seq, seq_index, min(seq_index,target_len-1), int_query_seq, query_index, query_len-1, seed_length, 
										  k, does_pair_wobble, &target_left, &target_right, &query_left, &query_right);
	} else {
		detected_pairs = find_seed_5prime(int_target_seq, seq_index, min(seq_index,target_len-1), int_query_seq, query_index, query_len-1, seed_length, 
										  k, does_pair_watsoncrick, &target_left, &target_right, &query_left, &query_right);			
	}
	extend_hit(int_target_seq, target_len, int_query_seq, query_len, k, detected_pairs, xdrop, error_rate, method,
			   target_left, target_right, query_left, query_right, &score, matchlength);
	
	if (verbosity >= HIGH_VERBOSE && score > 0){
		fprintf(stderr,"match: target [%d,%d] - query[%d,%d]\n",target_left, target_right, query_left, query_right);
	}
	return score;
}

/*************************************************************************
 * Calculate the odds score for each motif-sized window at each
 * site in the sequence using the given nucleotide frequencies.
 *
 * This function is a lightweight version based on the one contained in
 * motiph-scoring. Several calculations that are unnecessary for gomo
 * have been removed in order to speed up the process.
 * Scores sequence with up to two motifs.
 *************************************************************************/
double score_sequence(
  SEQ_T* target,	// sequence to scan (IN)
  SEQ_T* query,	// sequence to scan (IN)
  int method,			// method used for scoring (IN)
  int k,				// size of requires perfect match
  int seed_start,		// start of a seed
  int seed_end,			// end of the seed
  int last,				// score only last <n> or
						// score all if <n> is zero (IN)
  double error_rate,	// the error rate (IN)
  int xdrop,			// the xdrop (IN)
  BOOLEAN_T use_wobble,	// whether to permit GU base pairing in the seed
  BOOLEAN_T both_sides,
  BOOLEAN_T* isFeasible	// FLAG indicated if there is at least one position
						// where the motif could be matched against (OUT)
)
{	
  int* int_target_seq = get_int_sequence(target);
  int* int_query_seq = get_int_sequence(query);
  int target_len = get_seq_length(target);
  int query_len = get_seq_length(query);
  int seed_length = abs(seed_end-seed_start);
  int n = target_len - k + 2*(seed_length-k) + 1;

  if (verbosity >= DUMP_VERBOSE) {
    fprintf(stderr, "Debug query: target_length: %d query_length: %d n: %d.\n",  target_len, query_len, n);
  }

	
  // Get alphabet;
  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);

  // Dependent on the "last" parameter, change the starting point
  int start;
  int N_scored;
  if (last > 0 && last < target_len) {
    start = target_len - last;
    N_scored  = (last - k + 2*(seed_length-k) + 1);	// number of sites scored
  } else {
    start = 0;
    N_scored  = n;				// number of sites scored
  }

  // For each motif (positive and reverse complement)
  double max_score = 0.0;
  double sum_score = 0.0;
  double requested_score = 0.0;
  int i,c;

  if (verbosity >= HIGHER_VERBOSE) {
    fprintf(stderr, "Starting scan at position %d .\n", target_len-1);
  }
	

	// For each site in the sequence
	int seq_index, seq_index_rev;
	int query_index, query_index_rev;
	double score, score_rev;
	int max_target_index = target_len-1+(seed_length-k);
	int min_target_index = 0-(seed_length-k);
	
	// search seed
	if (seed_end < 0){ // start from 5' end (right)
		query_index = query_len-1-abs(seed_start);
		query_index_rev = abs(seed_start);
		// check each valid position in the target
		for (seq_index = max_target_index,c = 0; c< N_scored; --seq_index,++c) {
			int matchlength = 0;
			score = score_position_from_5prime(int_target_seq, seq_index, target_len, 
								   int_query_seq, query_index, query_len, 
								   method, seed_length+1, k, error_rate, xdrop, use_wobble, &matchlength);
			if (score == 0.0) continue;

			score_rev = 0.0;
			if (both_sides ){
				int matchlength_rev = 0;
				// search the opposite seed allowing wooble pairs per default
				for (seq_index_rev = max(min_target_index,seq_index-query_len); seq_index_rev <= seq_index-matchlength-k ; ++seq_index_rev) {
					double tmp_score = score_position_from_3prime(int_target_seq, seq_index_rev, seq_index-matchlength, 
													  int_query_seq, query_index_rev, query_len-matchlength, 
													  method, seed_length+1, k, error_rate, xdrop, TRUE, &matchlength_rev);
					if (tmp_score > score_rev)
						score_rev = tmp_score;
				}
				if (score_rev==0.0)
					score = 0.0;
				else
					score += score_rev;
			}
			score += score_rev;
			sum_score += score;
			if (score > max_score) max_score = score;	// max of score
		}	
		
	} else {// start from 3' end (left)
		query_index = abs(seed_start);
		query_index_rev = query_len-1-abs(seed_start);	
		// check each valid position in the target
		for (seq_index = min_target_index,c=0; c < N_scored ; ++seq_index,++c) {
			int matchlength = 0;
			score = score_position_from_3prime(int_target_seq, seq_index, target_len, 
								   int_query_seq, query_index, query_len, 
								   method, seed_length+1, k, error_rate, xdrop, use_wobble, &matchlength);
			if (score == 0.0) continue;
			
			score_rev = 0.0;
			if (both_sides){
				int matchlength_rev = 0;
				// search the opposite seed allowing wooble pairs per default
				for (seq_index_rev = min(seq_index+query_len,max_target_index); seq_index_rev >= seq_index+matchlength+k; --seq_index_rev) {
					double tmp_score = score_position_from_5prime(int_target_seq, seq_index_rev, target_len, 
													  int_query_seq, query_index_rev, query_len-matchlength, 
													  method, seed_length+1, k, error_rate, xdrop, TRUE, &matchlength_rev);
					if (tmp_score > score_rev)
						score_rev = tmp_score;
				}
				if (score_rev==0.0)
					score = 0.0;
				else
					score += score_rev;
			}
			sum_score += score;
			if (score > max_score) max_score = score;	// max of score
		}
		
	}
	if (verbosity >= HIGH_VERBOSE){
		fprintf(stderr, "%g %g %g\n" ,score, sum_score, max_score);
	}	

  if (verbosity >= HIGHER_VERBOSE) {
    fprintf(stderr, "Scored %d positions with the sum odds %f and the max odds %f.\n", N_scored, sum_score, max_score);
  }

  // has there been anything matched at all?
  if (N_scored == 0){
	  *isFeasible = FALSE;
	  return 0.0;
    // return odds as requested 
  } else if (method == AVG_ENERGY || method == AVG_PAIRS || method == AVG_SEEDS) {
    requested_score = sum_score / (double)N_scored;	// mean
  } else if (method == MAX_ENERGY|| method == MAX_PAIRS) {
    requested_score = max_score;			// maximum
  } else if (method == SUM_ENERGY || method == SUM_SEEDS) {
	requested_score = sum_score;			// sum
  }

  return(requested_score);
} // score_sequence

/**********************************************************************
  rha_scan()

  Scan a given sequence with a specified query using either
  average motif affinity scoring or maximum one. 
 
  The result will be stored in the scanned_sequence parameter.
 **********************************************************************/
void rha_scan(
   SEQ_T* target,		// the target sequence to scan (IN)  
   SEQ_T* query,		// the query sequence to scan with (IN)  
   int scoring,         // AVG_ODDS, MAX_VALUE_ODDS, AVG_SCORE, MAX_VALUE_SCORE (IN)
   int k,				// size of requires perfect match
   int seed_start,		// start of a seed
   int seed_end,		// end of the seed
   int last,			// use only the last <n> positions,
						// specify 0 to use all positions (IN)
   double error_rate,	// the error rate (IN)
   int xdrop,			// the xdrop (IN)
   BOOLEAN_T use_wobble,// whether to permit GU base pairing in the seed
   BOOLEAN_T both_sides,// screen with seed from opposite side as well
   SCANNED_SEQUENCE_T* scanned_seq // the scanned sequence results (OUT)
) 
{
  assert(target != NULL);
  assert(query != NULL);

  // FLAG indicates if sequence was suitable for motif matching
  BOOLEAN_T isFeasible = TRUE;
	
  // Score the sequence.
  double score = score_sequence(target, query, 
								scoring, k, seed_start, seed_end, last, error_rate, 
								xdrop, use_wobble, both_sides, &isFeasible);
  if (both_sides)
	  score += score_sequence(target, query, 
							  scoring, k, -seed_start, -seed_end, last, error_rate, 
							  xdrop, use_wobble, both_sides, &isFeasible);
	
  set_scanned_sequence_score(scanned_seq, score);

} 

// rha_scan
