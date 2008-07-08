/****************************************************************************
 * FILE: motiph_scoring.c
 * AUTHOR: William Stafford Noble, Charles E. Grant, Timothy L. Bailey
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
  // The column height is given by the number of labels in the tree.
  int alph_size = get_alph_size(ALPH_SIZE);
  // Use the first column, not the background column (0) because
  // AVERAGE_MODEL has JC_MODEL in background column.
  MODEL_TYPE_T model_type = get_model_type(models[1]);
  //int num_leaves;
  int num_labels;		// TLB; Count labels, not leaves to get size
				// of multiple alignment.
  if (model_type == SINGLE_MODEL) {
    num_labels = 1;
  }
  else {
    num_labels = label_count(tree);
    // Create a table of the transition probability matrices
    // for each model and each edge of the tree.
    // One model is needed for the background to compute column frequencies
    // for the AVERAGE_MODEL.
    substmatrix_table = make_substmatrix_table(
      tree, 
      (model_type == AVERAGE_MODEL) ? 1 : num_models, 
      models
    );
    // Get the array of substitution matrices for the
    // background model
    bg_substmatrices = get_substmatrix_array_from_table(substmatrix_table, 0);
  }

  int num_alignment_cols = (int) pow((double) alph_size, (double) num_labels);
  char* alignment_col = mm_malloc((num_labels + 1) * sizeof(char));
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
      num_labels
    );

    // Calculate the likelihood for this column using the background model.
    double bg_likelihood = site_likelihood(
      alignment_col, 
      seq_names, 
      tree,
      (model_type == AVERAGE_MODEL) ? JC_MODEL : model_type,
      get_model_equil_freqs(bg_model),
      bg_substmatrices,
      gap_support
    );

    // save background likelihood of this column for use as column frequency
    int row_index = 0;
    set_matrix_cell(row_index, col_index, bg_likelihood, pssm);

    // recompute likelihood if using AVERAGE_MODEL for use in the
    // denominator of the log-odds
    if (model_type == AVERAGE_MODEL) {
      bg_likelihood = site_likelihood(
	alignment_col, 
	seq_names, 
	tree,
	model_type,
	get_model_equil_freqs(bg_model),
	bg_substmatrices,
	gap_support
      );
    }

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
  ARRAY_T* bg_freqs 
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
 *  TLB: Compute
 *    Pr(t | r(t)=root_base), where "t" is the tree and "r(t)" is the base
 *  assigned to the root of t.
 ****************************************************************************/
static double pruning_algorithm(
  char* alignment_col,
  STRING_LIST_T* seq_names,
  int root_base,			// base at "root" of current subtree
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
    new_root_base = get_base_from_node(
      tree, 
      seq_names, 
      alignment_col, 
      alphabet, 
      alph_size
    );

    if (root_base == new_root_base) {
      // TLB; Pr(T | r(t)=observed_base)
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
    // TLB; Pr(t | r(t) = root_base) = \prod_{children(t)} Pr(child | r(t) = root_base)
    for (c = 0; c < num_children; c++) {
      min = HUGE_VAL;
      sum = 0.0;
      TREE_T* child = get_nth_child(c, tree);
      MATRIX_T* prob_matrix = 
        get_substmatrix_for_time(substmatrix_array, get_length(child));
      assert(prob_matrix != NULL);

      // TLB
      // Pr(child | r(t) = root_base) = 
      //   \sum_{x \in \alphabet} Pr(r(t)->x | time=d) Pr(child | r(child)=x)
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

      if ((gap_support == MIN_GAPS) && (min != HUGE_VAL)) {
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
 *  This function is our first implementation of the Felsentein pruning 
 *  algorithm for evaluating the log likelihood of a phylogentic tree for a 
 *  given site in an alignment. 
 *  It sums over all possible base assignments of the internal nodes 
 *  using the law of total probability and recursively calls itself until it 
 *  reaches the tree leaves. At the leaves paths through the tree whose final
 *  base doesn't match the appropriate sequence site are "pruned" 
 *  by returning a value of 0.0.
 ****************************************************************************/
static double old_pruning_algorithm(char* alignment_col,
                                STRING_LIST_T* seq_names,
                                char old_base,
                                TREE_T* tree,
                                EVOMODEL_T* model,
                                GAP_SUPPORT_T gap_support) {
  char new_base = 0;
  char* name = NULL;
  int a, b; // Indices for old base and new base 
  int c; // Index for child nodes
  int i;
  int alph_size = 0;
  int num_children = 0;
  double prior = 0.0;
  double prob = 0.0;
  double result = 0.0;
  double sum = 0.0; // Sum for normal case.
  double min = 0.0; // Minimum for min_gap strategy.
  double t = 0.0;
  TREE_T* child = NULL;
  MATRIX_T* prob_matrix = NULL;

  if (is_leaf(tree) == TRUE) {
    // End of recursion, get character at this leaf
    name = get_label(tree);
    i = get_index_in_string_list(name, seq_names);
    if (i == -1) {
      // No sequence matches the leaf label
      die("No sequence in the alignment matches the tree "
          "node labeled %s.\n", name);
    }
    new_base = alignment_col[i];
    if (old_base == new_base || new_base == 'N' || old_base == 'N') {
      result = 1.0;
    } else if (gap_support == WILDCARD_GAP && 
               (new_base == '-' || new_base == '.')) {
        result = 1.0;
    } else {
        result = 0.0;
    }
  } else {
    result = 1.0;
    num_children = get_num_children(tree);
    alph_size = get_alph_size(ALPH_SIZE);
    for (c = 0; c < num_children; c++) {
      min = HUGE_VAL;
      sum = 0.0;
      child = get_nth_child(c, tree);
      t = get_length(child);
      prob_matrix = old_get_model_prob_matrix(model, t);
      a = alphabet_index(old_base, get_alphabet(FALSE));
      // Call recursively for each child
      for (b = 0; b < alph_size; b++) {
        new_base = get_alph_char(b);
        prior = get_matrix_cell(a, b, prob_matrix);
        prob = old_pruning_algorithm(alignment_col, seq_names, new_base, child,
                                 model, gap_support);

        // Implement minimum gap-handling strategy: choose
        // the base that minimizes the score.
        if (gap_support == MIN_GAPS) {

          if (is_leaf(child)) {
            char child_char;

            // Get the character at this leaf.
            i = get_index_in_string_list(get_label(child), seq_names);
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
      if ((gap_support == MIN_GAPS) && (min != HUGE_VAL)) {
        result = result * min;
      } else {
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

  } else if (model_type == AVERAGE_MODEL) {
    // Calculate likelihood as the *product* of the likelihoods
    // of the bases in the column.  This corresponds to *summing*
    // the log-likelihoods.
    likelihood = 1.0;
    while (*alignment_col != '\0') {
      i = alphabet_index(*alignment_col, alphabet);
      likelihood *= get_array_item(i, priors);
      alignment_col++;
    }

  } else {
    // Calcluate likelihood using Felsenstein pruning algorithm
    int root_base = 0;
    int start_base = 0;
    int end_base = alpha_size - 1;

    // TLB; Check if the root is labeled with a sequence.
    // If it is, this is the target genome.
    // Use the observed base only as the ancestor base.
    if (has_label(tree)) {			// target genome at root
      // TLB; Only compute conditional probability given target at root
      start_base = end_base = get_base_from_node(
        tree, 
        seq_names, 
        alignment_col, 
        alphabet, 
        alpha_size);
    } 

    for (root_base = start_base; root_base <= end_base; root_base++) {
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

/****************************************************************************
 *  Calculate the log likelihood of a phylogenetic tree
 *  at one site in the alignment.
 ****************************************************************************/
static double old_site_likelihood(char* alignment_col,
  STRING_LIST_T* seq_names,
  TREE_T* tree,
  ARRAY_T* priors,
  EVOMODEL_T* model,
  GAP_SUPPORT_T gap_support) {

  char* a = NULL;
  int alpha_size = 0;
  int i, num_seq;
  double prob = 0.0;
  double prior = 0.0;
  double likelihood = 0.0;
  MODEL_TYPE_T model_type;

  assert(model != NULL);

  a = get_alphabet(FALSE);
  model_type = get_model_type(model);
  if (model_type == SINGLE_MODEL) {
    // Calculate likelihood directly from PSFM
    i = alphabet_index(*alignment_col, a);
    likelihood = get_array_item(i, priors);
  } else if (model_type == AVERAGE_MODEL) {
    // Calculate likelihood directly from PSFM averaged over 
    // bases in alignment column.
    num_seq = 0;
    while (*alignment_col != '\0') {
      i = alphabet_index(*alignment_col, a);
      likelihood += get_array_item(i, priors);
      alignment_col++;
      num_seq++;
    }
    likelihood = likelihood / num_seq;
  } else {
    // Calculate likelihood using Felsenstein pruning algorithm
    alpha_size = get_alph_size(ALPH_SIZE);
    for (i = 0; i < alpha_size; i++) {
      prob = old_pruning_algorithm(alignment_col, seq_names, get_alph_char(i), 
                               tree, model, gap_support);
      prior = get_array_item(i, priors);
      likelihood += (prob * prior);
    }
  }

  return likelihood;
}

/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each 
 * site in the sequence using the given nucleotide frequencies.
 *************************************************************************/
void score_sequence(
  SEQ_T*          seq,
  MOTIF_T*        motif,
  ARRAY_T*        bg_freqs,
  char*           feature_type,
  char*           seq_name,
  double          pthresh,
  SCANNED_SEQUENCE_T* scanned_seq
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
  char* window_seq = (char *) mm_malloc(sizeof(char) * (motif->length + 1));
  window_seq[motif->length] = '\0';
  
  // Build PSSM for motif
  MATRIX_T* pssm = build_motif_pssm(motif, bg_freqs);

  // Build tables to translate log-odds scores to p-values
  scale_pssm(pssm, 100);
  ARRAY_T* pv_lookup = NULL;
  pv_lookup = get_pv_lookup(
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

  int max_index = seq_length - motif->length + 1;
  char* alphabet = get_alphabet(FALSE);
  int alph_size = get_alph_size(ALPH_SIZE);

  // For each site in the sequence
  int seq_index;
  for (seq_index = 0; seq_index < max_index; seq_index++) {
    BOOLEAN_T skip_window = FALSE;
    BOOLEAN_T found_gap = FALSE;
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
      if (alph_index > alph_size) {
          skip_window = TRUE;
          break;
      }
      log_odds += get_matrix_cell(motif_position, alph_index, pssm);
    }

    if (skip_window == FALSE) {
      if ((int)log_odds >= get_array_length(pv_lookup)) {
	      log_odds = (float)(get_array_length(pv_lookup) - 1);
      }
      double pvalue = get_array_item((int) log_odds, pv_lookup);

      if (pvalue <= pthresh) {
        int start = 0;
        int stop = 0;
        if (strand == '-') {
          // Reverse the sense of start/stop for the reverse strand
          start = seq_index + motif->length;
          stop = seq_index + 1;
        }
        else {
          start = seq_index + 1;
          stop = seq_index + motif->length;
        }
        MATCHED_ELEMENT_T *element = 
          allocate_matched_element(start, stop, window_seq, scanned_seq);
        set_matched_element_score(element, log_odds);
        set_matched_element_pvalue(element, pvalue);
      } 
      else {
        add_scanned_sequence_scanned_element(scanned_seq);
      }
    }
  }

  free_array(pv_lookup);
  free_matrix(pssm); 
  myfree(window_seq);
}

/*************************************************************************
 * Calculate the log odds score score at a single position.
 *************************************************************************/
double slowly_compute_logodds(
  int            i,
  char*          alignment_col,
  ALIGNMENT_T*   alignment,
  STRING_LIST_T* seq_names,
  TREE_T*        tree,
  ARRAY_T*       bg_freqs,
  EVOMODEL_T*    fg_model,
  EVOMODEL_T*    bg_model
  )
{
  // Compute the foreground and background scores.
  get_alignment_col(i, alignment_col, alignment);
  double fg_result = old_site_likelihood(alignment_col, seq_names, tree,
					   bg_freqs, fg_model, SKIP_GAPS);
  double bg_result = old_site_likelihood(alignment_col, seq_names, tree,
					   bg_freqs, bg_model, SKIP_GAPS);

  // Compute the log-odds score.
  double log_odds = my_log2(fg_result / bg_result);
  return(log_odds);
}


/*************************************************************************
 * Calculate the log odds score and p-value for each motif-sized window 
 * at each site in the specified sequence of the alignment using 
 * the given evolutionary models.
 * Returns number of sites scored (not skipped).
 *************************************************************************/
int score_sequence_in_alignment(
  int             ref_seq_index,
  ALIGNMENT_T*    alignment,
  char*           feature_type,
  char*           motif_id,
  TREE_T*         tree,
  char*           seq_name,
  int             window_size,
  EVOMODEL_T**    models, 
  ARRAY_T*        bg_freqs,
  MATRIX_T*       pssm,
  ARRAY_T*        pv_lookup,
  int*            coord_conv_table,
  GAP_SUPPORT_T   gap_support,
  double          gap_cost,
  double          pthresh,
  SCORED_SITES_T* scored_sites
) 
{
  assert(alignment != NULL);
  assert(feature_type != NULL);
  assert(models != NULL);

  // This function has two modes: fast and memory-intensive, or slow and not memory-intensive.
  // The function will operate in fast mode, unless the pssm argument is null.
  if (pssm == NULL) {
    assert(tree != NULL);
    assert(bg_freqs != NULL);
    assert(pv_lookup == NULL);
  } else {
    assert(tree == NULL);
    assert(bg_freqs == NULL);
    assert(pv_lookup != NULL);
  }

  // keep track of how many positions were scored
  int n_scored = 0;

  // Prepare storage for the string representing 
  // the current alignment column.
  int alignment_length = get_alignment_length(alignment);
  int num_sequences = get_num_aligned_sequences(alignment);
  char* alignment_col = mm_malloc(sizeof(char) * (num_sequences + 1));

  // Prepare storage for the string representing the portion  
  // of the reference sequence within the window.
  char* window_seq = (char *) mm_malloc(sizeof(char) * (window_size + 1));
  window_seq[window_size] = '\0';
  SEQ_T* ref_seq = get_alignment_sequence(ref_seq_index, alignment);

  // Prepare storage for the logodds scores and Booleans for the current window.
  double* window_logodds = (double*) mm_malloc(sizeof(double) * window_size);
  BOOLEAN_T* window_gaps = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN_T) * window_size);
  BOOLEAN_T* window_ambiguous = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN_T) * window_size);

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
    full_name = (char*) mm_malloc(
      sizeof(char) * (strlen(align_name) + strlen(seq_name) + 2)
    );
    strcpy(full_name, align_name);
    strcat(full_name, ".");
    strcat(full_name, seq_name);
  }

  // For each site in the alignment 
  int i;
  for (i = 0; i < alignment_length - window_size + 1; i++) {

    // Fill in the log-odds scores and Booleans for each position in this window.
    int j;
    for (j = 0; j < window_size; j++) {

      // Get the reference character at this position.
      window_seq[j] = get_seq_char(i + j, ref_seq);

      // Check for a gap at this position.
      window_gaps[j] = alignment_site_has_gaps(i + j, alignment);

      // Check for ambiguity character at this position.
      window_ambiguous[j] = alignment_site_ambiguous(i + j, alignment);

      // Compute log-odds quickly or slowly, depending upon availability of the PSSM.
      if ((window_ambiguous[j] == TRUE) || (window_gaps[j] == TRUE)) {
	window_logodds[j] = 0.0;
      } else if (pssm != NULL) {
	int alignment_col_index;
	if (get_model_type(models[0]) == SINGLE_MODEL) {
	  alignment_col_index = alphabet_index(window_seq[j], get_alphabet(FALSE));
	} else {
	  get_alignment_col(i + j, alignment_col, alignment);
	  alignment_col_index = hash_alignment_col(alignment_col, num_sequences);
	}
	window_logodds[j] = get_matrix_cell(j, alignment_col_index, pssm);
      } else {
	window_logodds[j] = slowly_compute_logodds(i, alignment_col, alignment, 
						   get_species_names(alignment), tree, bg_freqs,
						   models[1], models[0]);
      }
    }

    // Compute the total log-odds score across the window.
    double log_odds = 0.0;
    BOOLEAN_T skip_window = FALSE;
    for (j = 0; j < window_size; j++) {

      // Check for gaps at this site
      if (window_gaps[j] == TRUE) {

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
      if (window_ambiguous[j] == TRUE) {
        skip_window = TRUE;
        break;
      }
      
      // Sum the log-odds scores.
      log_odds += window_logodds[j];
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

      // Retrieve the p-value corresponding to this log-odds.
      double pvalue = 0.0;
      if (pssm != NULL) {
	if ((int)log_odds >= get_array_length(pv_lookup)) {
	  log_odds = (float)(get_array_length(pv_lookup) - 1);
	}
	pvalue = get_array_item((int) log_odds, pv_lookup);
      }

      // Store information about this site.
      if (motif_id != NULL) {
        if (pvalue <= pthresh) { 
          char strand = *motif_id; 
          add_scored_site( 
            full_name,
            feature_type, 
            coord_conv_table[i], 
            coord_conv_table[i + window_size - 1],
            coord_conv_table[alignment_length - 1], 
            log_odds, 
            pvalue, 
            strand, 
            motif_id,
            window_seq, 
            scored_sites
          ); 
        } 
        else { 
          increment_total_sites(scored_sites); 
        } 
      }

      n_scored++;
    }
  }

  // Clean up memory.
  if (full_name != seq_name) {
    myfree(full_name);
  }
  myfree(alignment_col);
  myfree(window_seq);
  myfree(window_logodds);
  myfree(window_gaps);
  myfree(window_ambiguous);
  return(n_scored);
} // score_sequence_in_alignment

/*************************************************************************
 * Calculate the log odds score for one position in the given
 * alignment using the given foreground and background model.
 *
 * This version of the function does use a p-value lookup table.
 * Therefore, it is much slower but takes up less memory and hence
 * works for larger trees.
 *
 * Also, currently, this version scores a single site, whereas
 * the other version of this function scores windows.
 *************************************************************************/
int slowly_score_sequence_in_alignment(
  int             ref_seq_index,
  ALIGNMENT_T*    alignment,
  char*           feature_type,
  char*           motif_id,
  TREE_T*         tree,
  char*           seq_name,
  int             window_size,
  EVOMODEL_T**    models,
  // PSSM
  // pv_lookup
  ARRAY_T*        bg_freqs,
  int*            coord_conv_table,
  GAP_SUPPORT_T   gap_support,
  double          gap_cost,
  // pthresh
  SCORED_SITES_T* scored_sites
  )
{
  // keep track of how many positions were scored
  int n_scored = 0;

  // Prepare storage for the string representing 
  // the current alignment column.
  int alignment_length = get_alignment_length(alignment);
  int num_sequences = get_num_aligned_sequences(alignment);
  char* alignment_col = mymalloc(sizeof(char) * (num_sequences + 1));

  // Prepare storage for the string representing the portion  
  // of the reference sequence within the window.
  char* window_seq = (char *) mm_malloc(sizeof(char) * (window_size + 1));
  window_seq[window_size] = '\0';
  SEQ_T* ref_seq = get_alignment_sequence(ref_seq_index, alignment);
  STRING_LIST_T* seq_names = get_species_names(alignment);

  // Prepare storage for the logodds scores and Booleans for the current window.
  double* window_logodds = (double*) mm_malloc(sizeof(double) * window_size);
  BOOLEAN_T* window_gaps = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN_T) * window_size);
  BOOLEAN_T* window_ambiguous = (BOOLEAN_T*) mm_malloc(sizeof(BOOLEAN_T) * window_size);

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
    full_name = (char*) mm_malloc(
      sizeof(char) * (strlen(align_name) + strlen(seq_name) + 2)
    );
    strcpy(full_name, align_name);
    strcat(full_name, ".");
    strcat(full_name, seq_name);
  }

  // For each site in the alignment 
  int i = 0;
  for (i = 0; i < alignment_length; i++) {

    // Skip gaps without printing a score.
    if (alignment_site_has_gaps(i, alignment) == TRUE) {
      if (verbosity >= DUMP_VERBOSE) {
	fprintf(stderr, "Gap at position %d.\n", i);
      }
      continue;
    }

    // Fill in the log-odds scores and Booleans for each position in this window.
    int j;
    for (j = 0; j < window_size; j++) {

      // Compute the foreground and background scores.
      window_seq[j] = get_seq_char(i + j, ref_seq);

      // Check for a gap at this position.
      window_gaps[j] = alignment_site_has_gaps(i + j, alignment);

      // Check for ambiguity character at this position.
      window_ambiguous[j] = alignment_site_ambiguous(i + j, alignment);

      window_logodds[j] = slowly_compute_logodds(i, alignment_col, alignment, seq_names, tree, bg_freqs,
						 models[1], models[0]);
    }

    // Compute the total log-odds score across the window.
    double log_odds = 0.0;
    BOOLEAN_T skip_window = FALSE;
    for (j = 0; j < window_size; j++) {

      // Check for gaps at this site
      if (window_gaps[j] == TRUE) {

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
      if (window_ambiguous[j] == TRUE) {
        skip_window = TRUE;
        break;
      }
      
      // Sum the log-odds scores.
      log_odds += window_logodds[j];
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

      // Store this site in memory.
      if (motif_id != NULL) {
	add_scored_site( 
			full_name,
			feature_type,
			coord_conv_table[i], 
			coord_conv_table[i + window_size - 1],
			coord_conv_table[alignment_length - 1], 
			log_odds, 
			0,  // pvalue
			'.', // strand
			"", // motif_id,
			window_seq,
			scored_sites
			); 
      } else {
	increment_total_sites(scored_sites);
      }
      n_scored++;
    }
  }

  // Clean up memory.
  if (full_name != seq_name) {
    myfree(full_name);
  }
  myfree(alignment_col);
  myfree(window_seq);
  myfree(window_logodds);
  myfree(window_gaps);
  myfree(window_ambiguous);
  return(n_scored);
} // slowly_score_sequence_in_alignment

/*************************************************************************
 * Get the (index of) the base in the sequence in the alignment column
 * corresponding to the given tree node.
 *************************************************************************/
int get_base_from_node(
  TREE_T* node,
  STRING_LIST_T* seq_names,
  char* alignment_col, 
  char* alphabet, 
  int alph_size
)
{
  char* name = get_label(node);
  int i = get_index_in_string_list(name, seq_names);
  if (i == -1) {
    // No sequence matches the leaf label
    die("No sequence in the alignment matches the tree "
          "node labeled %s.\n", name);
  }
  char new_char = alignment_col[i];
  int base = alphabet_index(new_char, alphabet);
  assert(base < alph_size);

  return(base);
} // get_sequence_index_from_node
