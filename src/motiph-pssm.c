/****************************************************************************
 * FILE: motiph_pssm.c
 * AUTHOR: William Stafford Noble, Tim Bailey, Charles E. Grant
 * CREATE DATE: 11-01-2005
 * PROJECT: Meta-meme
 * DESCRIPTION: Provide Position Specific Scoring Matrix (pssm) for motiph.
 * COPYRIGHT: 2005, UW
 ****************************************************************************/

MATRIX_T *make_pssm(EVOMODEL_T* fg_models[], 
                    EVOMODEL_T* bg_model, TREE_T* tree) {
  // Create list of all possible alignment columns
  // Create a matrix: rows indicte which motif position, 
  //                  columns indicate which alignment column
  // For each possible column calculate score using by taking
  // the log ratio of the foreground model to the background model
  // for that aligment column for each foreground model.
  // Score for that model and that alignment column is put into
}
