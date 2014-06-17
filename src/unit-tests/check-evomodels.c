/****************************************************************************
 * FILE: check-evomodels.c
 * AUTHOR: William Stafford Noble, Charles E. Grant
 * CREATE DATE: 10/16/2006
 * PROJECT: EVOMCAST
 * DESCRIPTION: Test evolutionary models for nucleotide substitutions
 * COPYRIGHT: 2006, UW
 ****************************************************************************/
#include <math.h>
#include <stdlib.h>
#include "check-evomodels.h"
#include "../evomodel.h"
#include "../alphabet.h"
#include "../matrix.h"

static const double epsilon = 0.000001;
static ALPH_T* alph;

/*******************************************************************
 * This function compares the transition probabilility matrix for two
 * evolutionary models. It fails if the any of the distinct matrix elements 
 * differ during a short time interval (t = 0.0, 2.0).
 ********************************************************************/
void compare_prob_matrices_for_models( EVOMODEL_T* model1, EVOMODEL_T* model2) {
  const char* name1 = get_model_name(model1);
  const char* name2 = get_model_name(model2);
  double t;
  for (t = 0.0; t < 2.0; t += 0.2) {
    MATRIX_T* m1 = get_model_prob_matrix(alph, t, model1);
    MATRIX_T* m2 = get_model_prob_matrix(alph, t, model2);
    fail_unless(
      fabs(get_matrix_cell(0, 0, m1) - get_matrix_cell(0, 0, m2)) < epsilon,
      "%s and %s Model A -> A transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(0, 1, m1) - get_matrix_cell(0, 1, m2)) < epsilon,
      "%s and %s Model A -> C transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(0, 2, m1) - get_matrix_cell(0, 2, m2)) < epsilon,
      "%s and %s Model A -> G transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(0, 3, m1) - get_matrix_cell(0, 3, m2)) < epsilon,
      "%s and %s Model A -> G transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(1, 1, m1) - get_matrix_cell(1, 1, m2)) < epsilon,
      "%s and %s Model C -> C transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(1, 2, m1) - get_matrix_cell(1, 2, m2)) < epsilon,
      "%s and %s Model C -> G transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(1, 3, m1) - get_matrix_cell(1, 3, m2)) < epsilon,
      "%s and %s Model C -> T transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(2, 2, m1) - get_matrix_cell(2, 2, m2)) < epsilon,
      "%s and %s Model G -> G transition prob. disagree at time %3.1f", 
      name1, name2, t);
    fail_unless(
      fabs(get_matrix_cell(2, 3, m1) - get_matrix_cell(2, 3, m2)) < epsilon,
      "%s and %s Model G -> T transition prob. disagree at time %3.1f", 
      name1, name2, t);
    free_matrix(m1);
    free_matrix(m2);
  }
}

/*******************************************************************
 * This function tests that each row of a transition probability
 * matrix sums to 1.
 ********************************************************************/
void check_matrix_row_sums(MATRIX_T * p, char* model_name) {
    int i, j;
    double sum;
    for (i = 0; i < 4; i++) {
      sum = 0.0;
      for (j = 0; j < 4; j++) {
        sum += get_matrix_cell(i, j, p);
      }
      fail_unless(fabs(sum - 1.0) < epsilon,
        "Row %d of %s transition probability matrix didn't sum to 1.0\n", 
        i,
        model_name
      );
    }
}

/*******************************************************************
 * This function tests that the unique elements of a two
 * transition probability matricies are equal.
 ********************************************************************/
void check_matrix_equality(
  MATRIX_T* r, 
  MATRIX_T* p, 
  double t, 
  char* model_name
) {
  fail_unless(
    fabs(get_matrix_cell(0, 0, r) - get_matrix_cell(0, 0, p)) < epsilon,
    "%s rate matrix A -> A transition prob. incorrect at time %3.1f", 
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(0, 1, r) - get_matrix_cell(0, 1, p)) < epsilon,
    "%s rate matrix A -> C transition prob. incorrect at time %3.1f", 
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(0, 2, r) - get_matrix_cell(0, 2, p)) < epsilon,
    "%s rate matrix A -> G transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(0, 3, r) - get_matrix_cell(0, 3, p)) < epsilon,
    "%s rate matrix A -> T transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(1, 1, r) - get_matrix_cell(1, 1, p)) < epsilon,
    "%s rate matrix C -> C transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(1, 2, r) - get_matrix_cell(1, 2, p)) < epsilon,
    "%s rate matrix C -> G transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(1, 3, r) - get_matrix_cell(1, 3, p)) < epsilon,
    "%s rate matrix C -> T transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(2, 2, r) - get_matrix_cell(2, 2, p)) < epsilon,
    "%s rate matrix G -> G transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(2, 3, r) - get_matrix_cell(2, 3, p)) < epsilon,
    "%s rate matrix G -> T transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
  fail_unless(
    fabs(get_matrix_cell(3, 3, r) - get_matrix_cell(3, 3, p)) < epsilon,
    "%s rate matrix T -> T transition prob. incorrect at time %3.1f",
    model_name,
    t
  );
}

/*******************************************************************
 * This function tests our implementation of the transition probability
 * matrix for the JC evolutionary model against the analytic value for 
 * the JC over a short time interval (t = 0.0, 2.0).
 ********************************************************************/
START_TEST(test_jc_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* jc_model = make_jc_model(1.0, equil_freqs);
  free_array(equil_freqs);
  double* param_values = get_model_param_values(jc_model);
  double rate = param_values[0];
  double t;
  for (t = 0.0; t < 2.0; t += 0.2) {
    // Analytic express for JC model
    // From "Biological Sequence Analysis, page 195"
    double st = 0.25 * (1.0 - exp(-4.0 * rate * t / 3.0));
    double rt = 1 - 3.0 * st;
    MATRIX_T* m = get_model_prob_matrix(alph, t, jc_model);
    fail_unless(fabs(get_matrix_cell(0, 0, m) - rt) < epsilon,
      "JC Model A -> A transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 1, m) - st) < epsilon,
      "JC Model A -> C transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 2, m) - st) < epsilon,
      "JC Model A -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 3, m) - st) < epsilon,
      "JC Model A -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 1, m) - rt) < epsilon,
      "JC Model C -> C transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 2, m) - st) < epsilon,
      "JC Model C -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 3, m) - st) < epsilon,
      "JC Model C -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(2, 2, m) - rt) < epsilon,
      "JC Model G -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(2, 3, m) - st) < epsilon,
      "JC Model G -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(3, 3, m) - rt) < epsilon,
      "JC Model T -> T transition prob. incorrect at time %3.1f", t);
    free_matrix(m);
  }
  free_model(jc_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the transition probability
 * matrix for the K2 evolutionary model against the analytic value for 
 * the K2 over a short time interval (t = 0.0, 2.0).
 ********************************************************************/
START_TEST(test_k2_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* k2_model = make_k2_model(1.0, equil_freqs, 0.5);
  free_array(equil_freqs);
  double* param_values = get_model_param_values(k2_model);
  double rate = param_values[0];
  double transition_transversion = param_values[1];
  double t;
  for (t = 0.0; t < 2.0; t += 0.2) {
    // Analytic express for K2 model
    // From "Biological Sequence Analysis, page FIXME"
    double st = 0.25 * (1.0 
      - exp(-2.0 * rate * t /(transition_transversion + 1.0)));
    double ut = 0.25 * (1.0 
      + exp(-2.0 * rate * t /(transition_transversion + 1.0))
      - 2.0 * exp(-(rate * t * (2.0 * transition_transversion + 1.0)
      / (transition_transversion + 1.0))));
    double rt = 1.0 - 2.0 * st - ut;
    MATRIX_T* m = get_model_prob_matrix(alph, t, k2_model);
    fail_unless(fabs(get_matrix_cell(0, 0, m) - rt) < epsilon,
      "K2 Model A -> A transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 1, m) - st) < epsilon,
      "K2 Model A -> C transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 2, m) - st) < epsilon,
      "K2 Model A -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(0, 3, m) - st) < epsilon,
      "K2 Model A -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 1, m) - rt) < epsilon,
      "K2 Model C -> C transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 2, m) - st) < epsilon,
      "K2 Model C -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(1, 3, m) - st) < epsilon,
      "K2 Model C -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(2, 2, m) - rt) < epsilon,
      "K2 Model G -> G transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(2, 3, m) - st) < epsilon,
      "K2 Model G -> T transition prob. incorrect at time %3.1f", t);
    fail_unless(fabs(get_matrix_cell(3, 3, m) - rt) < epsilon,
      "K2 Model T -> T transition prob. incorrect at time %3.1f", t);
    free_matrix(m);
  }
  free_model(k2_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the JC evolutionary model,
 * In this test we take the exponential of the instantaneous transition
 * rate matrix to calculate the transition probability matrix and compare.
 * to the model_prob_matrix which should represent the analytical result
 * for the model. This tests both our calculation of the instantaneous 
 * transition matrix and matrix exponentiation.
 ********************************************************************/
START_TEST(test_jc_rate_matrix) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* jc_model = make_jc_model(1.0, equil_freqs);
  free_array(equil_freqs);
  double t;
  for (t = 0.0; t < 2.0; t += 0.2) {
    MATRIX_T* m = get_model_rate_matrix(jc_model);
    MATRIX_T* r = matrix_exponential(t, m);
    MATRIX_T* p = get_model_prob_matrix(alph, t, jc_model);
    check_matrix_row_sums(p, "JC");
    check_matrix_equality(r, p, t, "JC");
    free_matrix(m);
    free_matrix(r);
    free_matrix(p);
  }
  free_model(jc_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the K2 evolutionary model,
 * In this test we take the exponential of the instantaneous transition
 * rate matrix to calculate the transition probability matrix and compare.
 * to the model_prob_matrix which should represent the analytical result
 * for the model. This tests both our calculation of the instantaneous 
 * transition matrix and matrix exponentiation.
 ********************************************************************/
START_TEST(test_k2_rate_matrix) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  double transition_transversion_ratio = 1.5;
  EVOMODEL_T* k2_model = make_k2_model(
    1.0, 
    equil_freqs,
    transition_transversion_ratio
  );
  free_array(equil_freqs);
  double t;
  for (t = 0.0; t < 2.0; t += 0.1) {
    MATRIX_T* m = get_model_rate_matrix(k2_model);
    MATRIX_T* r = matrix_exponential(t, m);
    MATRIX_T* p = get_model_prob_matrix(alph, t, k2_model);
    check_matrix_row_sums(p, "K2");
    check_matrix_equality(r, p, t, "K2");
    free_matrix(m);
    free_matrix(r);
    free_matrix(p);
  }
  free_model(k2_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the F81 evolutionary model,
 * In this test we take the exponential of the instantaneous transition
 * rate matrix to calculate the transition probability matrix and compare.
 * to the model_prob_matrix which should represent the analytical result
 * for the model. This tests both our calculation of the instantaneous 
 * transition matrix and matrix exponentiation.
 ********************************************************************/
START_TEST(test_f81_rate_matrix) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.35, equil_freqs);
  set_array_item(1, 0.30, equil_freqs);
  set_array_item(2, 0.15, equil_freqs);
  set_array_item(3, 0.20, equil_freqs);
  EVOMODEL_T* f81_model = make_f81_model(
    1.0, 
    equil_freqs
  );
  free_array(equil_freqs);
  double t;
  for (t = 0.0; t < 2.0; t += 0.1) {
    MATRIX_T* m = get_model_rate_matrix(f81_model);
    MATRIX_T* r = matrix_exponential(t, m);
    MATRIX_T* p = get_model_prob_matrix(alph, t, f81_model);
    check_matrix_row_sums(p, "F81");
    check_matrix_equality(r, p, t, "F81");
    free_matrix(m);
    free_matrix(r);
    free_matrix(p);
  }
  free_model(f81_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the HKY evolutionary model,
 * In this test we take the exponential of the instantaneous transition
 * rate matrix to calculate the transition probability matrix and compare.
 * to the model_prob_matrix which should represent the analytical result
 * for the model. This tests both our calculation of the instantaneous 
 * transition matrix and matrix exponentiation.
 ********************************************************************/
START_TEST(test_hky_rate_matrix) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  double transition_transversion_ratio = 1.5;
  EVOMODEL_T* hky_model = make_hky_model(
    1.0, 
    equil_freqs, 
    transition_transversion_ratio
  );
  free_array(equil_freqs);
  double t;
  for (t = 0.0; t < 2.0; t += 0.1) {
    MATRIX_T* m = get_model_rate_matrix(hky_model);
    MATRIX_T* r = matrix_exponential(t, m);
    MATRIX_T* p = get_model_prob_matrix(alph, t, hky_model);
    check_matrix_row_sums(p, "HKY");
    check_matrix_equality(r, p, t, "HKY");
    free_matrix(m);
    free_matrix(r);
    free_matrix(p);
  }
  free_model(hky_model);
}
END_TEST

/*******************************************************************
 * This function tests our implementation of the F84 evolutionary model,
 * In this test we take the exponential of the instantaneous transition
 * rate matrix to calculate the transition probability matrix and compare.
 * to the model_prob_matrix which should represent the analytical result
 * for the model. This tests both our calculation of the instantaneous 
 * transition matrix and matrix exponentiation.
 ********************************************************************/
START_TEST(test_f84_rate_matrix) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  double transition_transversion_ratio = 1.5;
  EVOMODEL_T* f84_model = make_f84_model(
    1.0, 
    equil_freqs, 
    transition_transversion_ratio
  );
  free_array(equil_freqs);
  double t;
  for (t = 0.0; t < 2.0; t += 0.1) {
    MATRIX_T* m = get_model_rate_matrix(f84_model);
    MATRIX_T* r = matrix_exponential(t, m);
    MATRIX_T* p = get_model_prob_matrix(alph, t, f84_model);
    check_matrix_row_sums(p, "F84");
    check_matrix_equality(r, p, t, "F84");
    free_matrix(m);
    free_matrix(r);
    free_matrix(p);
  }
  free_model(f84_model);
}
END_TEST

/*******************************************************************
 * This function tests compares the results of our implemenation 
 * of the transition probability matrix for the JC and K2 models.
 * These models should be the same for a transition/transversion
 * ratio of 0.5.
 ********************************************************************/
START_TEST(test_jc_k2_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  double transition_transversion = 0.5;
  EVOMODEL_T* jc_model = make_jc_model(1.0, equil_freqs);
  EVOMODEL_T* k2_model = 
    make_k2_model(1.0, equil_freqs, transition_transversion);
  free_array(equil_freqs);
  compare_prob_matrices_for_models(jc_model, k2_model);
  free_model(jc_model);
  free_model(k2_model);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the JC and F81 models. These models should be the same 
 * if the equilibrium freqs are all equal (0.25).
 ********************************************************************/
START_TEST(test_jc_f81_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* jc_model = make_jc_model(1.0, equil_freqs);
  EVOMODEL_T* f81_model = make_f81_model(1.0, equil_freqs);
  compare_prob_matrices_for_models(jc_model, f81_model);
  free_array(equil_freqs);
  free_model(jc_model);
  free_model(f81_model);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the K2 and F81 models. These models should be the same 
 * if the equilibrium freqs are all equal (0.25), and the transition
 * transverion ratio is 0.5.
 ********************************************************************/
START_TEST(test_k2_f81_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* k2_model = make_k2_model(1.0, equil_freqs, 0.5);
  EVOMODEL_T* f81_model = make_f81_model(1.0, equil_freqs);
  compare_prob_matrices_for_models(k2_model, f81_model);
  free_array(equil_freqs);
  free_model(k2_model);
  free_model(f81_model);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the K2 and HKY models. These models should be the same 
 * for any value of the transtion/transversion ratio if the equilibrium 
 * freqs are all equal (0.25)
 ********************************************************************/
START_TEST(test_k2_hky_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  EVOMODEL_T* k2_model = make_k2_model(1.0, equil_freqs, 2.25);
  EVOMODEL_T* hky_model = make_hky_model(1.0, equil_freqs, 2.25);
  compare_prob_matrices_for_models(k2_model, hky_model);
  free_array(equil_freqs);
  free_model(k2_model);
  free_model(hky_model);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the F84 and HKY models. These models should be the same 
 * for any value of the transtion/transversion ratio if the 
 * equil. freqs for pyrimidines and purines are equal.
 ********************************************************************/
START_TEST(test_hky_f84_model) {
  ARRAY_T* equil_freqs = allocate_array(4);
  set_array_item(0, 0.35, equil_freqs);
  set_array_item(1, 0.35, equil_freqs);
  set_array_item(2, 0.15, equil_freqs);
  set_array_item(3, 0.15, equil_freqs);
  EVOMODEL_T* f84_model = make_f84_model(1.0, equil_freqs, 2.25);
  EVOMODEL_T* hky_model = make_hky_model(1.0, equil_freqs, 2.25);
  compare_prob_matrices_for_models(f84_model, hky_model);
  free_array(equil_freqs);
  free_model(f84_model);
  free_model(hky_model);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the F81 HKY models. The sum of a row in the rate matrix
 * should be 0. The sum of a row in the transition probability matrix
 * should be 1.
 ********************************************************************/
START_TEST(test_hbf81_model) {
  double const epsilon = 1e-6;
  ARRAY_T* equil_freqs = allocate_array(4);
  ARRAY_T* site_specific_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  set_array_item(0, 0.25, site_specific_freqs);
  set_array_item(1, 0.25, site_specific_freqs);
  set_array_item(2, 0.25, site_specific_freqs);
  set_array_item(3, 0.25, site_specific_freqs);
  EVOMODEL_T* f81_model = make_f81_model(1.0, equil_freqs);
  EVOMODEL_T* hbf81_model = make_f81_model(1.0, equil_freqs);
  make_halpern_bruno_model(hbf81_model, site_specific_freqs);
  // Check the rate matrix
  MATRIX_T* f81_rate_matrix = get_model_rate_matrix(f81_model);
  MATRIX_T* hbf81_rate_matrix = get_model_rate_matrix(hbf81_model);
  MATRIX_T* f81_prob_matrix = get_model_prob_matrix(alph, 1.0, f81_model);
  MATRIX_T* hbf81_prob_matrix = get_model_prob_matrix(alph, 1.0, hbf81_model);
  int i, j;
  for(i = 0; i < 4; i++) {
    double hbf81_rate_sum = 0.0;
    double hbf81_prob_sum = 0.0;
    for(j = 0; j < 4; j++) {
      double f81_rate = get_matrix_cell(i, j, f81_rate_matrix);
      double f81_prob = get_matrix_cell(i, j, f81_prob_matrix);
      double hbf81_rate = get_matrix_cell(i, j, hbf81_rate_matrix);
      double hbf81_prob = get_matrix_cell(i, j, hbf81_prob_matrix);
      double diff = f81_rate - hbf81_rate;
      hbf81_rate_sum += hbf81_rate;
      hbf81_prob_sum += hbf81_prob;
      fail_unless(
        fabs(diff) < epsilon,
        "f81 %d -> %d rate != hbf81 rate: f81 rate = %f, hbf81 rate = %f\n", 
         i, j, f81_rate, hbf81_rate
      );
      fail_unless(
        fabs(f81_prob - hbf81_prob) < epsilon,
        "f81 %d -> %d prob != hbf81 prob: f81 prob = %f, hbf81 rate = %f\n", 
         i, j, f81_prob, hbf81_prob
      );
    }
    // Rates should sum to 0
    fail_unless(
      fabs(hbf81_rate_sum) < epsilon,
      "hbf81 rate sum failed: sum = %f\n", 
      hbf81_rate_sum
    );
    // Probabilities should sum to 1
    fail_unless(
      fabs(1.0 - hbf81_prob_sum) < epsilon,
      "hbf81 probability sum failed: sum = %f\n", 
      hbf81_prob_sum
    );
  }
  free_array(equil_freqs);
  free_array(site_specific_freqs);
  free_model(f81_model);
  free_model(hbf81_model);
  free_matrix(f81_rate_matrix);
  free_matrix(hbf81_rate_matrix);
  free_matrix(f81_prob_matrix);
  free_matrix(hbf81_prob_matrix);
}
END_TEST

/*******************************************************************
 * This function tests our implemenation of the transition probability 
 * matrices for the HB HKY models. The sum of a row in the rate matrix
 * should be 0. The sum of a row in the transition probability matrix
 * should be 1.
 ********************************************************************/
START_TEST(test_hbhky_model) {
  double const epsilon = 1e-6;
  ARRAY_T* equil_freqs = allocate_array(4);
  ARRAY_T* site_specific_freqs = allocate_array(4);
  set_array_item(0, 0.25, equil_freqs);
  set_array_item(1, 0.25, equil_freqs);
  set_array_item(2, 0.25, equil_freqs);
  set_array_item(3, 0.25, equil_freqs);
  set_array_item(0, 0.25, site_specific_freqs);
  set_array_item(1, 0.25, site_specific_freqs);
  set_array_item(2, 0.25, site_specific_freqs);
  set_array_item(3, 0.25, site_specific_freqs);
  EVOMODEL_T* hky_model = make_hky_model(1.0, equil_freqs, 2.0);
  make_halpern_bruno_model(hky_model, site_specific_freqs);
  // Check the rate matrix
  MATRIX_T* rate_matrix = get_model_rate_matrix(hky_model);
  MATRIX_T* prob_matrix = get_model_prob_matrix(alph, 1.0, hky_model);
  int i, j;
  for(i = 0; i < 4; i++) {
    double rate_sum = 0.0;
    double prob_sum = 0.0;
    for(j = 0; j < 4; j++) {
      double rate_value = get_matrix_cell(i, j, rate_matrix);
      double prob_value = get_matrix_cell(i, j, prob_matrix);
      rate_sum += rate_value;
      prob_sum += prob_value;
    }
    fail_unless(
      fabs(rate_sum) < epsilon,
      "Rate sum failed: sum = %f\n", 
      rate_sum
    );
    fail_unless(
      fabs(1.0 - prob_sum) < epsilon,
      "Probability sum failed: sum = %f\n", 
      prob_sum
    );
  }
  free_matrix(prob_matrix);
  free_matrix(rate_matrix);
  free_array(equil_freqs);
  free_array(site_specific_freqs);
  free_model(hky_model);
}
END_TEST

static void setup (void) {
  alph = alph_dna();
}

static void teardown (void) {
  alph_release(alph);
  alph = NULL;
}

Suite *make_evomodel_suite (void) {
  Suite *s = suite_create("\nUnits tests for Evolutionary models\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_jc_model);
  tcase_add_test(standard, test_jc_rate_matrix);
  tcase_add_test(standard, test_k2_rate_matrix);
  tcase_add_test(standard, test_f81_rate_matrix);
  tcase_add_test(standard, test_hky_rate_matrix);
  tcase_add_test(standard, test_f84_rate_matrix);
  tcase_add_test(standard, test_k2_model);
  tcase_add_test(standard, test_jc_k2_model);
  tcase_add_test(standard, test_jc_f81_model);
  tcase_add_test(standard, test_k2_f81_model);
  tcase_add_test(standard, test_k2_hky_model);
  tcase_add_test(standard, test_hky_f84_model);
  tcase_add_test(standard, test_hbf81_model);
  tcase_add_test(standard, test_hbhky_model);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
