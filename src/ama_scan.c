/**********************************************************************
 * FILE: ama_scan.c
 * AUTHOR: Fabian Buske / Robert McLeay for refactoring / T L Bailey
 * PROJECT: MEME
 * COPYRIGHT: 2007-2008, UQ
 * VERSION: $Revision: 1.0$
 * DESCRIPTION: Routines to perform average motif affinity scans
 *
 **********************************************************************/

#include "ama_scan.h"

#define sqrt2 sqrt(2.0)

char* motif_name = "motif";

/*************************************************************************
 * Converts the motif frequency matrix into a odds matrix
 *************************************************************************/
void convert_to_odds_matrix(MOTIF_T* motif, ARRAY_T* bg_freqs){
	const int alph_size = get_alph_size(ALPH_SIZE);
	int motif_position_index,alph_index;

	const int num_motif_positions = get_num_rows(motif->freqs);
	for (alph_index=0;alph_index<alph_size;++alph_index){
		double bg_likelihood = get_array_item(alph_index, bg_freqs);
		for (motif_position_index=0;motif_position_index<num_motif_positions;++motif_position_index){
			motif->freqs->rows[motif_position_index]->items[alph_index] /= bg_likelihood;
		}
	}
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
		SEQ_T*        seq,			// sequence to scan (IN)
		MOTIF_T*      pos_motif,		// motif already converted to odds values (IN)
		MOTIF_T*      neg_motif,		// motif already converted to odds values (IN)
		int    	      method 			// method used for scoring (IN)
		)
{
	assert(seq != NULL);
	assert(pos_motif != NULL);

	char* raw_seq = get_raw_sequence(seq);
	int seq_length = get_seq_length(seq);
	int n = seq_length - pos_motif->length + 1;
        int n_motifs = neg_motif ? 2 : 1;

	char* alphabet = get_alphabet(FALSE);
	int alph_size = get_alph_size(ALPH_SIZE);
	//double* odds =  (double*) mm_malloc(sizeof(double)*n*n_motifs);
	double* log_odds =  (double*) mm_malloc(sizeof(double)*n*n_motifs);
	int seq_index;

	int i;
	int N = n_motifs * n;		// number of sites
	int N_scored = N;		// number of sites scored

	// For each motif (positive and reverse complement)
	for (i=0; i<n_motifs; i++) {
	  MOTIF_T *motif = i==0 ? pos_motif : neg_motif;
	  // For each site in the sequence
	  for (seq_index = 0; seq_index < n; seq_index++) {
	    //double odd = 1.0;
	    double log_odd = 0;
	    // For each position in the motif window
	    int motif_position;
	    for (motif_position = 0; motif_position < motif->length; motif_position++) {
	      char c = raw_seq[seq_index + motif_position];
	      // Check for gaps at this site
	      if(c == '-' || c == '.') { N_scored--; log_odd = my_log2(0); break; }
	      // Check for ambiguity codes at this site
	      int alph_index = alphabet_index(c, alphabet);
	      if (alph_index > alph_size) { N_scored--; log_odd = my_log2(0); break; }
	      //odd *= get_matrix_cell(motif_position, alph_index, motif->freqs);
	      odd += get_matrix_cell(motif_position, alph_index, motif->freqs);
	    } // position
	    odds[(i*n) + seq_index] = EXP2(odd);
	  } // site
	} // motif

	// return odds as requested (MAX or AVG scoring)
	double requested_odds = 0.0;
	if (method == AVG_ODDS) {
	  for (seq_index = 0; seq_index < N; seq_index++) {
	    requested_odds += odds[seq_index];
	  }
	  requested_odds /= N_scored;		// mean
	} else if (method == MAX_ODDS) {
	  for (seq_index = 0; seq_index < N; seq_index++) {
	    if (odds[seq_index] > requested_odds) {
	      requested_odds = odds[seq_index];	// maximum
	    }
	  }
	}

	myfree(odds);
	return requested_odds;
}

/**********************************************************************
  ama_sequence_scan()

  scan a given sequence with a specified motif using either
  average motif affinity scoring or maximum one. In addition z-scores
  may be calculated.

  The motif has to be converted to odds in advance (in order
  to speed up the scanning). Use convert_to_odds_matrix() once for each
  motif.

  The result will be stored in the scanned_sequence parameter
 **********************************************************************/
void ama_sequence_scan(
		SEQ_T* sequence,	// the sequence to scan INPUT
		MOTIF_T* motif,		// the motif to scan with (converted to odds matrix) INPUT
		MOTIF_T* rev_motif, 	// the reversed motif
		int scoring,		// the scoring function to apply AVG_ODDS or MAX_ODDS INPUT
		int zscoring,		// the number of shuffled sequences used for z-score computation INPUT
		SCANNED_SEQUENCE_T* scanned_seq,	// where the results are put
		BOOLEAN_T scan_both_strands			//Should we scan with both motifs and combine scores
		) {
	assert(zscoring >= 0);

	if (! scan_both_strands) rev_motif = NULL;

	// Score the sequence.
	double odds = score_sequence(
			sequence,
			motif,
			rev_motif,
			scoring 
			);
	set_scanned_sequence_score(scanned_seq, odds);

	// Compute the p-value of the AVG_ODDS score.
        if (scoring == AVG_ODDS) {
          int n_motifs = scan_both_strands ? 2 : 1;
          double len = n_motifs * get_seq_length(sequence) - motif->length + 1;
	  //set_scanned_sequence_pvalue(scanned_seq, pvalue);
	}

	// compute z score
	if (zscoring>0){
		// Create a temp pattern
		PATTERN_T *shuffle_pattern = allocate_pattern("shuffled", "shuffled");

		double* shuffle_scores = mm_malloc(sizeof(double)*zscoring);

		/* create the shuffled sequences*/
		int i;
		int seed = 0;
		for (i=0;i<zscoring;++i){
			SEQ_T* shuffled_s =  NULL;
			shuffle_sequence(sequence,seed+i,&shuffled_s);

			char* shuffled_seq_name = "shuffled sequences";

			// Create a scanned_sequence record and record it in pattern.
			SCANNED_SEQUENCE_T *shuffled_random_seq =
				allocate_scanned_sequence(shuffled_seq_name, shuffled_seq_name, shuffle_pattern);
			set_scanned_sequence_length(shuffled_random_seq, get_seq_length(shuffled_s));

			// Score the sequence.
			double z_odds = score_sequence(
					shuffled_s,
					motif,
					rev_motif,
					scoring 
					);

			free_seq(shuffled_s);
			shuffle_scores[i] = z_odds;
		} // sequence shuffling

		ZSCORE_T *z = allocate_zscore(shuffle_scores, zscoring);
		double zscore = get_zscore_z(z,odds);
		if (verbosity >= HIGH_VERBOSE) {
			fprintf(stderr, "Motif %s Sequence %s transformed score %g to z-score %g.\n",get_motif_id(motif), get_scanned_sequence_accession(scanned_seq),odds,zscore);
		}
		set_scanned_sequence_score(scanned_seq, zscore);

		/* free shuffle related stuff since its not required anymore */
		free_pattern(shuffle_pattern);
		myfree(shuffle_scores);
		destroy_zscore(z);
	} // z score computation
}
