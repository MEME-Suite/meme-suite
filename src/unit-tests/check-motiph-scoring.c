/****************************************************************************
 * FILE: check-motiph-scoring.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/16/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test evolutionary models for nucleotide substitutions
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "check-motiph-scoring.h"
#include "../matrix.h"
#include "../alphabet.h"
#include "../clustalw-io.h"
#include "../evomodel.h"
#include "../motiph-scoring.h"
#include "../substmatrix-table.h"
#include "../tree.h"
#include "../utils.h"

//VERBOSE_T verbosity = NORMAL_VERBOSE;
const double epsilon = 0.01;
static ALPH_T* DNA_ALPH = NULL;
char* program_name = NULL;

void test_likelihoods(TREE_T* tree, ALIGNMENT_T* alignment,
  EVOMODEL_T* fg_model, 
  EVOMODEL_T* bg_model);

 /****************************************************************************
 *  This function implements the analytic expression for the probability of a 
 *  two-leaf tree given in Eqn. (8.9) on page 199 of Durbin, et al, 
 *  "Biological Sequence Analysis".
 ****************************************************************************/
double analytic_probability(int num_identical, int num_subst, 
  double t1, double t2, double rate) {
  return 1.0 / pow(16.0, num_identical + num_subst) 
    * pow(1.0 + 3.0 * exp(-4.0 * rate * (t1 + t2) / 3.0), num_identical)
    * pow(1.0 - exp(-4.0 * rate * (t1 + t2) / 3.0), num_subst);
}

 /****************************************************************************
 *  This function implements the analytic expression for the log likelihood
 *  ratio of a *  two-leaf tree.
 ****************************************************************************/
double analytic_LLR(int num_identical, int num_subst, 
    double t1, 
    double t2, 
    double fg_rate, 
    double bg_rate) {
  double fg_prob
    = analytic_probability(num_identical, num_subst, t1, t2, fg_rate);
  double bg_prob
    = analytic_probability(num_identical, num_subst, t1, t2, bg_rate);
  return (my_log2(fg_prob) - my_log2(bg_prob));
}

/*******************************************************************
 * This function tests our implemenation of the Felsenstein pruning
 * algorithm
 ********************************************************************/
void test_likelihoods(TREE_T* tree,
  ALIGNMENT_T* alignment,
  EVOMODEL_T* fg_model, 
  EVOMODEL_T* bg_model) 
{
  char alignment_col[3];
  int site_index = 0;
  int length = 0;
  double fg_likelihood = 1.0;
  double bg_likelihood = 1.0;
  EVOMODEL_T* models[2];
  double t1, t2;
  TREE_T *child0, *child1;
  ARRAY_T* priors = NULL;
  STRING_LIST_T* species_names = NULL;

  child0 = get_nth_child(0, tree);
  child1 = get_nth_child(1, tree);
  priors = allocate_array(alph_size_full(DNA_ALPH));
  set_array_item(0, 0.25, priors);
  set_array_item(1, 0.25, priors);
  set_array_item(2, 0.25, priors);
  set_array_item(3, 0.25, priors);
  length = get_alignment_length(alignment);
  species_names = get_species_names(alignment);

  // Create a table of the transtion probability matrices
  // for each model and each edge of the tree.
  models[0] = bg_model;
  models[1] = fg_model;
  for (t1 = 0.25; t1 <= 1.0; t1 += 0.25) {
    set_length(t1, child0);
    for (t2 = 0.25; t2 <= 1.0; t2 += 0.25) {
      fg_likelihood = 1.0;
      bg_likelihood = 1.0;
      set_length(t2, child1);
      struct substmatrix_table* substmatrix_table =
        make_substmatrix_table(DNA_ALPH, tree, 2, models);
      struct substmatrix_array* bg_substmatrix_array =
        get_substmatrix_array_from_table(substmatrix_table, 0);
      struct substmatrix_array* fg_substmatrix_array =
        get_substmatrix_array_from_table(substmatrix_table, 1);
      // The log likelihood of a tree is the sum of
      // log likelihoods for each site in the alignment.
      for (site_index = 0; site_index < length; site_index++) {
        get_alignment_col(site_index, &(alignment_col[0]), alignment);
        fg_likelihood *= site_likelihood(
          DNA_ALPH,
          &(alignment_col[0]), 
          species_names, 
          tree, 
          get_model_type(fg_model),
          get_model_equil_freqs(fg_model),
          fg_substmatrix_array, 
          SKIP_GAPS
        );
        bg_likelihood *= site_likelihood(
          DNA_ALPH,
          &(alignment_col[0]), 
          species_names, 
          tree, 
          get_model_type(bg_model),
          get_model_equil_freqs(bg_model),
          bg_substmatrix_array, 
          SKIP_GAPS
        );
      }
      double computed_value
        = my_log2(fg_likelihood) - my_log2(bg_likelihood);
      double analytic_value = analytic_LLR(2, 2, t1, t2, 1.0, 2.0);
      fail_unless(fabs(computed_value - analytic_value) < epsilon, 
        "Computed LLR incorrect at t1 = %f, t2 = %f "
        "analytic LLR = %f, computed LLR = %f", 
        t1, t2, analytic_value, computed_value);
      free_substmatrix_array(fg_substmatrix_array);
      free_substmatrix_array(bg_substmatrix_array);
      free_substmatrix_table(substmatrix_table);
    }
  }
  free_array(priors);
  free_string_list(species_names);
}

/*******************************************************************
 * This function tests our implemenation of the matrix exponentiation.
 ********************************************************************/
START_TEST(test_matrix_exponential) {
  int i,j;
  double raw_matrix_a[4][4] = {
    { -3.0,  1.0,  1.0,  1.0},
    {  1.0, -3.0,  1.0,  1.0},
    {  1.0,  1.0, -3.0,  1.0},
    {  1.0,  1.0,  1.0, -3.0}
  };
  MATRIX_T* a;
  MATRIX_T* result;
  double t;
  double r, s;
  double q11, q12;
  double sum, value;

  a = allocate_matrix(4, 4);
  fill_matrix((double *) raw_matrix_a, a);
  for (t = 0.0; t < 4.0; t += 0.10) {
    r = 0.25 * (1.0 + 3.0 * exp(-4.0 * t));
    s = 0.25 * (1.0 -  exp(-4.0 * t));
    result = matrix_exponential(t, a);
    for (i = 0; i < 4; i++) {
      sum = 0.0;
      for (j = 0; j < 4; j++) {
        value = get_matrix_cell(i, j, result);
        sum += value;
      }
    }
    q11 = get_matrix_cell(0, 0, result);
    q12 = get_matrix_cell(0, 1, result);
    // printf("%4.2f\t%6.2f\t%6.2f\t%6.2f\t%6.2f\n", t, r, s, q11, q12);
    fail_unless(fabs((q11 - r) < epsilon),
      "test_matrix_exponential failed: r = %f, q11 = %f t = %f", r, q11, t);
    fail_unless(fabs((q12 - s) < epsilon),
      "test_matrix_exponential failed: r = %f, q11 = %f t = %f", r, q11, t);
    free_matrix(result);
  }
  free_matrix(a);
}
END_TEST

/****************************************************************************
 *  This function peforms basic testing of the evolutionary model and 
 *  Felsenstein pruning algorithm code in Motiph. It calculates the 
 *  log-likelihood  of the tree (A:t1, B:t2) using the Jukes-Cantor model 
 *  and the alignment in the file simple.aln.
 *
 *  The calculated log likelihood for this tree and alignment can be compared 
 *  to the result of the analytic express for the likelihood of a two-leaf
 *  tree given in Eqn. (8.9) on page 199 of Durbin, et al, "Biological
 *  Sequence Analysis".
 *
 ****************************************************************************/
START_TEST(test_site_likelihood) {

  char* alignment_filename = NULL;
  char* tree_filename = NULL;
  FILE* alignment_file = NULL;
  FILE* tree_file = NULL;
  ALIGNMENT_T* the_alignment = NULL;
  TREE_T* the_tree = NULL;
  EVOMODEL_T* fg_model = NULL;
  EVOMODEL_T* bg_model = NULL;
  ARRAY_T* freqs = NULL;

  program_name = "test_evo_models";
  freqs = allocate_array(4);
  set_array_item(0, 0.25, freqs);
  set_array_item(1, 0.25, freqs);
  set_array_item(2, 0.25, freqs);
  set_array_item(3, 0.25, freqs);

  // Read the alignment
  alignment_filename = "simple.aln";
  if (open_file(alignment_filename, "r", 1, "alignment", 
                "alignment", &alignment_file) == 0) {
    exit(1);
  }
  read_clustalw(alignment_file, &the_alignment);
  fclose(alignment_file);

  // Read the tree
  tree_filename = "test.tree";
  if (open_file(tree_filename, "r", 1, "tree", "tree", &tree_file) == 0) {
    exit(1);
  }
  read_tree(tree_file, &the_tree);
  fclose(tree_file);
  
  // Test Jukes-Cantor model for DNA base substitution
  fg_model = make_model(JC_MODEL, 1.0, 0.5, 0.0, freqs, FALSE);
  bg_model = make_model(JC_MODEL, 2.0, 0.5, 0.0, freqs, FALSE);
  test_likelihoods(the_tree, the_alignment, fg_model, bg_model);

  free_model(fg_model);
  free_model(bg_model);
  free_array(freqs);
  free_tree(TRUE, the_tree);
  free_alignment(the_alignment);
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_motiph_scoring_suite (void) {
  Suite *s = suite_create("\nUnit tests for motiph-scoring\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_matrix_exponential);
  tcase_add_test(standard, test_site_likelihood);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
