/****************************************************************************
 * FILE: motiph_scoring.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 12/03/2004
 * PROJECT: EVOMCAST
 * DESCRIPTION: Define scores using the ratio of log-likelihoods
 * between foreground an background models.
 * COPYRIGHT: 2004, UW
 ****************************************************************************/
#include <assert.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "motiph-scoring.h"
#include "alphabet.h"
#include "motif.h"
#include "mhmm-state.h"
#include "pssm.h"
#include "utils.h"

extern char* program_name;

/*************************************************************************
 * Convert the string representing an alignment column into an integer
 * which will be the column index for that alignment column in the PSSM.
 * If the alphabet has m characters, and the alignment columns have n entries,
 * the array of all alignment columns is conveniently numbered by the set of
 * consecutive n-digit base m numerals: 
 *   AAAA = 0000, AAAC = 0001, ..., TTTG = 3332, TTTT = 3333.
 *************************************************************************/
static int hash_alignment_col(char* alignment_col, int alignment_col_size) {

  // The alignment column must have at least
  // one character aside from the terminating null.
  assert(alignment_col_size >= 1);
  assert(alignment_col != NULL);

  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);
  int hash = 0;
  int place = 1;
  int i;
  for (i = alignment_col_size - 1; i >= 0; i--) {
    // Find alignment column character in alphabet
    int j;
    for (j = 0; j < alph_size; j++) {
      if (alignment_col[i] == alphabet[j]) {
        break;
      }
    }
    if (j == alph_size)  {
      die("Alignment character %c not found in alphabet\n", alignment_col[i]);
    }
    hash += j * place;
    place *= alph_size;
  }

  return hash;
}
                       
/*************************************************************************
 * Convert an integer representing a column in a PSSM into the
 * corresponding alignment column string. 
 * If the alphabet has m characters, and the alignment columns have n entries,
 * the array of all alignment columns is conveniently numbered by the set of
 * consecutive n-digit base m numerals: 
 *   AAAA = 0000, AAAC = 0001, ..., TTTG = 3332, TTTT = 3333.
 * The caller must allocate the memory for the alignment column string. 
 * The memory required is the number of sequences in the alignment, plus one
 * for the terminating null.
 *************************************************************************/
void unhash_alignment_col(
  int alignment_col_index, 
  char *alignment_col, 
  int alignment_col_size
) {
  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);

  assert(alignment_col_index >= 0);
  assert(
    alignment_col_index < pow(
      (double) alph_size, 
      (double) alignment_col_index
    )
  );
  assert(alignment_col != NULL);
  assert(alignment_col_size >= 1);
  
  alignment_col[alignment_col_size] = '\0';
  int i, j;
  for (i = alignment_col_size - 1; i >= 0; i--) {
    j = alignment_col_index % alph_size;
    alignment_col_index -= j;
    alignment_col[i] = alphabet[j];
    alignment_col_index /= alph_size;
  }

}

/*************************************************************************
 *  Build array containing the counts of columns in the alignment
 *  Caller is responsible for freeing the returned array.
 *  If input parameter "freqs" is NULL, allocates the array.
 *  Otherwise, the counts are added to the existing counts in the counts
 *  array.
 *************************************************************************/
ARRAY_T* build_alignment_column_counts(
  ALIGNMENT_T* alignment,
  ARRAY_T* counts 
) 
{

  assert(alignment != NULL);

  int alph_size = get_alph_size(ALPH_SIZE);

  // Calculate number of possible alignment columns
  // and create storage for counting occurences.
  int num_seqs = get_num_aligned_sequences(alignment);
  int num_alignment_cols = (int) pow((double) alph_size, (double) num_seqs);
  if (counts == NULL) {
    counts = allocate_array(num_alignment_cols);
  }

  // Count how many examples of each column occur in the alignment.
  // Skip columns that contain gaps or ambiguity characters.
  int alignment_length = get_alignment_length(alignment);
  char* alignment_col = mymalloc(sizeof(char) * (num_seqs + 1));
  alignment_col[num_seqs] = 0;
  int i, h;
  for(i = 0; i < alignment_length; i++) {
    get_alignment_col(i, alignment_col, alignment);
    if (strchr(alignment_col, '-') != NULL) { continue; }
    if (strchr(alignment_col, '.') != NULL) { continue; }
    if (strchr(alignment_col, 'N') != NULL) { continue; }
    if (strchr(alignment_col, 'n') != NULL) { continue; }
    if (strchr(alignment_col, 'X') != NULL) { continue; }
    if (strchr(alignment_col, 'x') != NULL) { continue; }
    h = hash_alignment_col(alignment_col, num_seqs);
    incr_array_item(h, 1, counts);
  }

  return counts;
}

/*************************************************************************
 *  Build a Position Specific Scoring Matrix (PSSM) for alignment columns
 *  given a phylogenetic tree and an array of evolutionary models. 
 *  The first model in the array is assumed to be the background model. 
 *  The PSSM will have one row for each model, and one column for each 
 *  possible alignment column.
 *
 *  The elements of the PSSM are the log-odds scores for the corresponding
 *  model and alignment column.
 *
 *  The caller is responsible for freeing the returned PSSM.
 *************************************************************************/
MATRIX_T* build_alignment_pssm(
  STRING_LIST_T* seq_names, 
  int num_models,
  EVOMODEL_T** models, 
  TREE_T* tree, 
  GAP_SUPPORT_T gap_support
) 
{
  assert(seq_names != NULL);
  assert(num_models >= 2);
  assert(models != NULL);
  assert(tree != NULL);

  SUBSTMATRIX_TABLE_T* substmatrix_table = NULL;
  SUBSTMATRIX_ARRAY_T* bg_substmatrices = NULL;
  SUBSTMATRIX_ARRAY_T* fg_substmatrices = NULL;

  // The number of possible alignment columns is (alph_size^column_height)
  // The column height is given by the number of leaves in the tree.
  int alph_size = get_alph_size(ALPH_SIZE);
  MODEL_TYPE_T model_type = get_model_type(models[0]);
  int num_leaves;
  if (model_type == SINGLE_MODEL) {
    num_leaves = 1;
  }
  else {
    num_leaves = leaf_count(tree);
    if (model_type != AVERAGE_MODEL) {
      // Create a table of the transition probability matrices
      // for each model and each edge of the tree.
      substmatrix_table = make_substmatrix_table(tree, num_models, models);
      // Get the array of substitution matrices for the
      // background model
      bg_substmatrices = get_substmatrix_array_from_table(substmatrix_table, 0);
    }
  }

  int num_alignment_cols = (int) pow((double) alph_size, (double) num_leaves);
  char* alignment_col = mymalloc((num_leaves + 1) * sizeof(char));
  MATRIX_T* pssm = allocate_matrix(num_models, num_alignment_cols);
  EVOMODEL_T* bg_model = models[0];

  // Process in column major order to avoid re-calculating bg_likelihood
  int col_index;
  double total_bg_likelihood = 0.0;
  double total_fg_likelihood = 0.0;
  for (col_index = 0; col_index < num_alignment_cols; col_index++) {
    // Translate the column number into a string giving the
    // bases for that column.
    unhash_alignment_col(
      col_index, 
      alignment_col, 
      num_leaves
    );
    // Calculate the likelihood for this column using the background model.
    double bg_likelihood = site_likelihood(
      alignment_col, 
      seq_names, 
      tree,
      model_type,
      get_model_equil_freqs(bg_model),
      bg_substmatrices,
      gap_support
    );
    int row_index = 0;
    set_matrix_cell(row_index, col_index, bg_likelihood, pssm);
    total_bg_likelihood += bg_likelihood;

    for (row_index = 1; row_index < num_models; row_index++) {
      if (model_type != SINGLE_MODEL && model_type != AVERAGE_MODEL) {
        // Get the array of substitution matrices for the
        // current foreground model.
        fg_substmatrices =
          get_substmatrix_array_from_table(substmatrix_table, row_index);
      }
      // Calculate the log-odds for this column using the
      // foreground and background models.
      double fg_likelihood = site_likelihood(
        alignment_col, 
        seq_names, 
        tree, 
        model_type,
        get_model_equil_freqs(models[row_index]),
        fg_substmatrices,
        gap_support
      );
     total_fg_likelihood += fg_likelihood;

      double log_odds = my_log2(fg_likelihood / bg_likelihood);
      set_matrix_cell(row_index, col_index, log_odds, pssm);
      free_substmatrix_array(fg_substmatrices);
    }
  }

  free_substmatrix_array(bg_substmatrices);
  free_substmatrix_table(substmatrix_table);
  myfree(alignment_col);

  return pssm;
}

/*************************************************************************
 *  Build a Position Specific Scoring Matrix (PSSM) for a motif. 
 *  The matrix will contain one row for each position in the motif
 *  and one column for each possible nucleotide.
 *
 *  Caller is responsible for freeing the matrix.
 *************************************************************************/
static MATRIX_T* build_motif_pssm(
  MOTIF_T* motif, 
  ARRAY_T* bg_freqs, 
  double pseudocounts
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
      if (pseudocounts > 0.0) { 
        fg_likelihood = 
          (fg_likelihood + (alph_size * pseudocounts * bg_likelihood)) 
            / (1.0 + (alph_size * pseudocounts));
      }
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

/****************************************************************************
 *  This function implements the Felsentein pruning algorithm for evaluating 
 *  the log likelihood of a phylogentic tree for a given site in an alignment. 
 *  It sums over all possible base assignments of the internal nodes 
 *  using the law of total probability and recursively calls itself until it 
 *  reaches the tree leaves. At the leaves paths through the tree whose final
 *  base doesn't match the appropriate sequence site are "pruned" 
 *  by returning a value of 0.0.
 ****************************************************************************/
static double pruning_algorithm(
  char* alignment_col,
  STRING_LIST_T* seq_names,
  int root_base,
  TREE_T* tree,
  SUBSTMATRIX_ARRAY_T* substmatrix_array,
  GAP_SUPPORT_T gap_support
) 
{
  assert(alignment_col != NULL);
  assert(seq_names != NULL);
  assert(tree != NULL);
  assert(substmatrix_array != NULL);

  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);
  assert(root_base < alph_size);

  int new_root_base = 0;
  double sum = 0.0; // Sum for normal case.
  double min = 0.0; // Minimum for min_gap strategy.
  double result = 0.0;
  if (is_leaf(tree) == TRUE) {
    // End of recursion, get character at this leaf
    char* name = get_label(tree);
    int i = get_index_in_string_list(name, seq_names);
    if (i == -1) {
      // No sequence matches the leaf label
      die("No sequence in the alignment matches the tree "
          "node labeled %s.\n", name);
    }
    char new_char = alignment_col[i];
    new_root_base = alphabet_index(new_char, alphabet);
    assert(new_root_base < alph_size);

    if (root_base == new_root_base) {
      result = 1.0;
    }
    else if (
          gap_support == WILDCARD_GAP 
          && (new_root_base == '-' || new_root_base == '.')
        ) {
        result = 1.0;
    } 
    else {
        result = 0.0;
    }
  } 
  else {
    result = 1.0;
    int num_children = get_num_children(tree);
    int c = 0;
    for (c = 0; c < num_children; c++) {
      min = HUGE;
      sum = 0.0;
      TREE_T* child = get_nth_child(c, tree);
      MATRIX_T* prob_matrix = 
        get_substmatrix_for_time(substmatrix_array, get_length(child));
      assert(prob_matrix != NULL);

      // Call recursively for each child
      for (new_root_base = 0; new_root_base < alph_size; new_root_base++) {

        double prior = get_matrix_cell(root_base, new_root_base, prob_matrix);
        double prob = pruning_algorithm(
          alignment_col, 
          seq_names, 
          new_root_base, 
          child,
          substmatrix_array, 
          gap_support
        );

        // Implement minimum gap-handling strategy: choose
        // the base that minimizes the score.
        if (gap_support == MIN_GAPS) {

          if (is_leaf(child)) {
            char child_char;
            // Get the character at this leaf.
            int i = get_index_in_string_list(get_label(child), seq_names);
            child_char = alignment_col[i];
            // Is it a gap character?
            if ((child_char == '-') || (child_char == '.')) {
              if (prior < min) {
                // FIXME: Add a user-specified multiplicative factor.
                min = prior;
              }
            }
          }
        }

        // Normal case: just sum all the values.
        sum = sum + (prior * prob);

      }

      if ((gap_support == MIN_GAPS) && (min != HUGE)) {
        result = result * min;
      } 
      else {
        result = result * sum;
      }
      if (prob_matrix != NULL) {
        free_matrix(prob_matrix);
      }

    }

  }

  return result;
}

/****************************************************************************
 * Remove motif-scan output lines containing
 * palindromic hits on opposite strand.
 ****************************************************************************/
void remove_overlapping_palindromic_motifs(
  STRING_LIST_T* lines,
  double allowed_overlap) 
{
  // Sort list of motifs by position in the sequence
  sort_string_list_by_score(lines, FALSE);

  // Compare every line for overlap with previous line
  int i_line;
  
  // Index 0 excluded because we compare current with PREVIOUS lines.
  for (i_line = 1; i_line < get_num_strings(lines); i_line ++){
    // Define variables
    int c_seq_index_end, p_seq_index_end;
    float c_pvalue, p_pvalue;
    char c_seq_name[100], p_seq_name[100],
      c_program_name[100], p_program_name[100],
      c_feature_type[100], p_feature_type[100];
    int c_seq_index, p_seq_index;
    char c_dir, p_dir, arbit, c_motif_sign, p_motif_sign;
    char p_motif[100], c_motif[100];

    // Current line
    sscanf(get_nth_string(i_line, lines),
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
    
    // Previous line
    sscanf(get_nth_string(i_line-1, lines),
     "%s\t%s\t%s\t%d\t%d\t%g\t%c\t%c\tmotif \"%c%s\"",
     p_seq_name,
     p_program_name,
     p_feature_type,
     &p_seq_index,
     &p_seq_index_end,
     &p_pvalue,
     &p_dir,
     &arbit,
     &p_motif_sign,
     p_motif
     );  
    
    if ((strcmp(c_seq_name, p_seq_name) == 0) 
	&& (strcmp(c_motif, p_motif) == 0) && 
	(c_dir != p_dir)){

       // Get the overlap
      int overlap = 0;
      
      if ((p_seq_index >= c_seq_index) 
	  && (p_seq_index <= c_seq_index_end)) {
 
	overlap = (c_seq_index_end - p_seq_index + 1); 
  
      } else if ((p_seq_index_end >= c_seq_index) 
		 && (p_seq_index_end <= c_seq_index_end)) {
	
	overlap = p_seq_index_end - c_seq_index + 1; 
	
      } else if ((p_seq_index_end <= c_seq_index_end) 
		 && (p_seq_index >= c_seq_index)) {
	
	overlap = p_seq_index_end - p_seq_index + 1; 
	
      } else if ((c_seq_index_end <= p_seq_index_end) 
		 && (c_seq_index >= p_seq_index)) {
	
	overlap = c_seq_index_end - c_seq_index + 1; 
	
      }
            
      // Compute percentage overlap.
      double c_overlap;
      c_overlap = (double) ((float) overlap) / 
	((float) (c_seq_index_end 
		  - c_seq_index + 1));
      double p_overlap;
      p_overlap = (double) ((float) overlap) / 
	((float) (p_seq_index_end 
		  - p_seq_index + 1));
      
      // Delete, if one of the motif overlap is above theshold
      if ((c_overlap >= allowed_overlap) ||
	  (p_overlap >= allowed_overlap)) {
	
	if (c_pvalue > p_pvalue) {
	  // Delete current line
	  remove_string(get_nth_string(i_line, lines), 
			lines);
	} else {
	  // Delete previous line
	  remove_string(get_nth_string(i_line-1, lines), 
			lines);
	}
	
      }
    }
  }
}


/****************************************************************************
 *  Calculate the log likelihood of a phylogenetic tree
 *  at one site in the alignment.
 ****************************************************************************/
double site_likelihood(
  char* alignment_col,
  STRING_LIST_T* seq_names,
  TREE_T* tree,
  MODEL_TYPE_T model_type,
  ARRAY_T* priors,
  SUBSTMATRIX_ARRAY_T* substmatrix_array,
  GAP_SUPPORT_T gap_support) 
{
  assert(alignment_col != NULL);
  assert(seq_names != NULL);
  assert(tree != NULL);

  char* alphabet = get_alphabet(FALSE);
  int alpha_size = get_alph_size(ALPH_SIZE);
  int i = 0;
  double likelihood = 0.0;
  if (model_type == SINGLE_MODEL) {
    // Calculate likelihood directly from PSFM
    i = alphabet_index(*alignment_col, alphabet);
    likelihood = get_array_item(i, priors);
  } 
  else if (model_type == AVERAGE_MODEL) {
    // Calculate likelihood as the *product* of the likelihoods
    // of the bases in the column.  This corresponds to *summing*
    // the log-likelihoods.
    likelihood = 1.0;
    while (*alignment_col != '\0') {
      i = alphabet_index(*alignment_col, alphabet);
      likelihood *= get_array_item(i, priors);
      alignment_col++;
    }
  } 
  else {
    // Calcluate likelihood using Felsenstein pruning algorithm
    int root_base = 0;
    for (root_base = 0; root_base < alpha_size; root_base++) {
      double prob = pruning_algorithm(
        alignment_col, 
        seq_names, 
        root_base, 
        tree, 
        substmatrix_array, 
        gap_support
      );
      double prior = get_array_item(root_base, priors);
      likelihood += (prob * prior);
    }
  }

  free_array(priors);

  return likelihood;
}

/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each 
 * site in the sequence using the given nucleotide frequencies.
 *************************************************************************/
void score_sequence(
  SEQ_T* seq,
  MOTIF_T* motif,
  ARRAY_T* bg_freqs,
  double pseudocounts,
  char* feature_type,
  char* seq_name,
  double pthresh,
  BOOLEAN_T wiggle_format,
  STRING_LIST_T* printlines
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
  char* window_seq = (char *) mymalloc(sizeof(char) * (motif->length + 1));
  window_seq[motif->length] = '\0';
  
  // Build PSSM for motif
  MATRIX_T* pssm = build_motif_pssm(motif, bg_freqs, pseudocounts);
  

  // Build tables to translate log-odds scores to p-values
  scale_pssm(pssm, 100);


  ARRAY_T* pv_lookup = get_pv_lookup(
    pssm, 
    100,
    get_num_cols(pssm), 
    bg_freqs
  );

  // Get a character for the strand.
  char strand = 0;
  if (motif->id!= NULL) {
    strand = *motif->id; /* FIXME: This will not work when we generalize
          the motif naming convention. */
  }
  else {
    strand = '.';
  }

  // Print a row corresponding to the entire sequence.
  if (wiggle_format) {
    printf("track type=wiggle_0 name=%s(%c) description=%s(%c)\n",
     seq_name,
     strand,
     seq_name,
     strand
     );
  } else {
    printf(
      "%s\tmotif-scan\tsequence\t1\t%d\t.\t+\t.\t\n",
      seq_name,
      seq_length
    );
  }

  int max_index = seq_length - motif->length + 1;
  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);
  // For each site in the sequence
  int seq_index;

  for (seq_index = 0; seq_index < max_index; seq_index++) {
    BOOLEAN_T skip_window = FALSE;
    BOOLEAN_T found_gap = FALSE;
    BOOLEAN_T found_ambiguity = FALSE;
    double log_odds = 0.0;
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
      if(alph_index > alph_size) {
          found_ambiguity = TRUE;
          skip_window = TRUE;
          break;
      }
      log_odds += get_matrix_cell(motif_position, alph_index, pssm);
    }

    if (skip_window == FALSE) {
      double pvalue = get_array_item((int) log_odds, pv_lookup);
      if (pvalue <= pthresh) {
        char pline[1000];
        sprintf(pline,
          "%s\t%s\t%s\t%d\t%d\t%6.4g\t%c\t.\tmotif \"%s\";Sequence \"%s\"\n",
          seq_name,
          program_name,
          feature_type,
          seq_index + 1,
          seq_index + motif->length,
          pvalue,
          strand,
          motif->id,
          window_seq
        );
        add_string_with_score(pline, printlines, seq_index);
      }
    }
  }

  free_array(pv_lookup);
  free_matrix(pssm); 
  myfree(window_seq);
}

/*************************************************************************
 * Calculate the log odds score and p-value for each motif-sized window 
 * at each site in the specified sequence of the alignment using 
 * the given evolutionary models.
 *************************************************************************/
void score_sequence_in_alignment(
  int ref_seq_index,
  ALIGNMENT_T* alignment,
  char* feature_type,
  char* motif_id,
  char* seq_name,
  int window_size,
  EVOMODEL_T** models,
  MATRIX_T* pssm,
  ARRAY_T* pv_lookup,
  int* coord_conv_table,
  GAP_SUPPORT_T gap_support,
  double gap_cost,
  double pthresh
) 
{
  assert(alignment != NULL);
  assert(feature_type != NULL);
  assert(models != NULL);

  // Prepare storage for the string representing 
  // the current alignment column.
  int alignment_length = get_alignment_length(alignment);
  int num_sequences = get_num_aligned_sequences(alignment);
  char* alignment_col = mymalloc(sizeof(char) * (num_sequences + 1));

  // Prepare storage for the string representing the portion  
  // of the reference sequence within the window.
  char* window_seq = (char *) mymalloc(sizeof(char) * (window_size + 1));
  window_seq[window_size] = '\0';

  SEQ_T* ref_seq = get_alignment_sequence(ref_seq_index, alignment);

  // Build a descriptive name for the sequence being scored.
  // If the user provided a sequence ID, use that.
  char* align_name = NULL;
  char* full_name = NULL;
  if (seq_name != NULL) {
    full_name = seq_name;
  } 
  else {
    seq_name = get_seq_name(ref_seq);
    align_name = get_alignment_name(alignment);
    full_name = (char*) mymalloc(
      sizeof(char) * (strlen(align_name) + strlen(seq_name) + 2)
    );
    strcpy(full_name, align_name);
    strcat(full_name, ".");
    strcat(full_name, seq_name);
  }

  // Print a row corresponding to the entire reference sequence.
  printf(
    "%s\t%s\tsequence\t1\t%d\t.\t+\t.\t\n", 
    full_name, 
    program_name, 
    coord_conv_table[alignment_length - 1]
  );

  // For each site in the alignment 
  int i;
  for (i = 0; i < alignment_length - window_size + 1; i++) {

    double log_odds = 0.0;
    BOOLEAN_T skip_window = FALSE;
    BOOLEAN_T found_gap = FALSE;
    BOOLEAN_T found_ambiguity = FALSE;

    // For each site in the motif window
    int j;
    for (j = 0; j < window_size; j++) {

      // Check for gaps at this site
      if (alignment_site_has_gaps(i + j, alignment) == TRUE) {

        found_gap = TRUE;

         // The default is to skip the entire window without printing a score
        if (gap_support == SKIP_GAPS) {
          skip_window = TRUE;
          break;
        } 
        else if (gap_support == FIXED_GAP_COST) {
          log_odds -= gap_cost;
          continue;
        } 
        else if ((gap_support == WILDCARD_GAP) ||
                   (gap_support == MIN_GAPS)) {
          ;
        } else {
          die("Unrecognized level of gap support: %d\n", gap_support);
        }
      }

      // Check for ambiguity characters at this site
      if (alignment_site_ambiguous(i + j, alignment) == TRUE) {
        skip_window = TRUE;
        found_ambiguity = TRUE;
        break;
      }
      
      window_seq[j] = get_seq_char(i + j, ref_seq);
      int alignment_col_index;
      if (get_model_type(models[0]) == SINGLE_MODEL) {
        alignment_col_index = alphabet_index(
          window_seq[j], 
          get_alphabet(FALSE)
        );
      }
      else {
        get_alignment_col(i + j, alignment_col, alignment);
        alignment_col_index = hash_alignment_col(
          alignment_col, 
          num_sequences
        );
      }

      // Compute the log-odds scores.
      log_odds += get_matrix_cell(j, alignment_col_index, pssm);
      if (verbosity >= DUMP_VERBOSE) {
        fprintf(
          stderr,
          "%s %d\tlog_odds: %6.4g\n",
          full_name, 
          coord_conv_table[i + j], 
          log_odds 
        );
      }
    }

    // Either we are not skipping over gaps or no gaps were encountered.
    if (skip_window == FALSE) {

      if (verbosity >= HIGH_VERBOSE) {
        fprintf(
          stderr,
          "%s\tlog_odds: %6.4g\n",
          full_name, 
          log_odds 
        );
      }

      myassert(TRUE,
         (int)log_odds < get_array_length(pv_lookup),
         "Log-odds for %s:%d=%s out of range (%g >= %d).\n",
         full_name,
         i,
         window_seq,
         log_odds, 
         get_array_length(pv_lookup));

      // Retrieve the p-value corresponding to this log-odds.
      double pvalue = get_array_item((int) log_odds, pv_lookup);
      if (pvalue <= pthresh) {
        char strand = 0;
        if (motif_id != NULL) {
          strand = *motif_id;
          printf(
            "%s\t%s\t%s\t%d\t%d\t%6.4g\t%c\t.\tmotif \"%s\";Sequence \"%s\"\n", 
            full_name, 
            program_name,
            feature_type, 
            coord_conv_table[i], 
            coord_conv_table[i + window_size - 1], 
            pvalue, 
            strand,
            motif_id,
            window_seq
          );
        }
        else {
          strand = '.';
          printf(
            "%s\t%s\t%s\t%d\t%d\t%6.4g\t%c\t.\tSequence \"%s\"\n", 
            full_name, 
            program_name,
            feature_type, 
            coord_conv_table[i], 
            coord_conv_table[i + window_size - 1], 
            pvalue, 
            strand,
            window_seq
          );
        }
      }
    }
  }

  // Clean up memory.
  if (full_name != seq_name) {
    myfree(full_name);
  }
  myfree(alignment_col);
  myfree(coord_conv_table);
  myfree(window_seq);
}
