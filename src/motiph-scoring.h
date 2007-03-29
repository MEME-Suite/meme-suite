/****************************************************************************
 * FILE: motiph_scoring.h
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 12/03/2004
 * PROJECT: EVOMCAST
 * DESCRIPTION: Evaluate the log-likelihood of a phylogenetic tree
 * given an alignment and an evolutionary model.
 * COPYRIGHT: 2004, UW
 ****************************************************************************/
#ifndef MOTIPH_SCORING_H
#define MOTIPH_SCORING_H

#ifndef MOTIPH
#define MOTIPH 0
#endif

#ifndef SHADOW
#define SHADOW 0
#endif

#ifndef SCAN
#define SCAN 0
#endif

#include "alignment.h"
#include "evomodel.h"
#include "motif.h"
#include "seq.h"
#include "substmatrix-table.h"
#include "tree.h"

/****************************************************************************
 *  Calculate the likelihood of a phylogenetic tree at one column 
 *  in an alignment.
 ****************************************************************************/
double site_likelihood(
  char* alignment_col,
  STRING_LIST_T* seq_names,
  TREE_T* tree,
  MODEL_TYPE_T model_type,
  ARRAY_T* priors,
  struct substmatrix_array* substmatrix_array,
  GAP_SUPPORT_T gap_support
);

/****************************************************************************
 * Remove motif-scan output lines containing
 * palindromic hits on opposite strand.
 ****************************************************************************/
void remove_overlapping_palindromic_motifs(
  STRING_LIST_T* lines,
  double allowed_overlap
);

/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each 
 * site in the sequence using the given motif and background nucleotide 
 * frequencies.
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
);

/*************************************************************************
 * Calculate the log odds score for each motif-sized window at each 
 * site in the specified sequence of the alignment using the given model.
 *************************************************************************/
void score_sequence_in_alignment(
  int seq_index,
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
);
/*************************************************************************
 *  Build a Position Specific Scoring Matrix (PSSM) for an alignment
 *  and an array of evolutionary models. The first model in the array
 *  is assumed to be the background model. The PSSM will have one row
 *  for each model, and one column for each possible alignment column.
 *  The elements of the PSSM are the log-odds scores for the corresponding
 *  model and alignment column.
 *
 *  Caller is responsible for freeing the matrix.
 *************************************************************************/
MATRIX_T* build_alignment_pssm(
  STRING_LIST_T* seq_names,
  int num_models,
  EVOMODEL_T** models,
  TREE_T* tree,
  GAP_SUPPORT_T gap_support
);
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
);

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
);

#endif
