#include <check.h>
#include <math.h>
#include <stdio.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include "../utils.h"       // Generic utilities.
#include "../mhmm-state.h"  // HMM.
#include "../matrix.h"      // Routines for floating point matrices.
#include "../array.h"       // Routines for floating point arrays.
#include "../alphabet.h"    // The alphabet.
#include "../fasta-io.h"
#include "../motif.h"       // Needed for complement_dna_freqs.
#include "../meme-io.h"
#include "../simple-getopt.h"
#include "../pssm.h"
#include "../tomtom.h"
#include "../fitevd.h"
#include "../fisher2.h"

int unit_motif(double n, MOTIF_T* a_motif, int dist) {
  set_motif_id("test", a_motif);
  a_motif->length = 1;
  a_motif->alph_size = 4;
  if (dist >= a_motif->alph_size){
    a_motif->num_sites = n * a_motif->alph_size;    
  } else {
    a_motif->num_sites = n; 
  }
  
  a_motif->evalue = 0;
  double PSEUDOCOUNT;
  PSEUDOCOUNT = 1 / (float) a_motif->alph_size;
  
  int i, j;
  for (i = 0; i < a_motif->length; i++) {
    for (j = 0; j < a_motif->alph_size; j++) {
      if (dist >= a_motif->alph_size) {
	set_matrix_cell(i, j, 
			(((float) (n + PSEUDOCOUNT)) / 
			 ((float) ((a_motif->alph_size * n) + 1))), 
			a_motif->freqs);
      } else if (dist == j){
	set_matrix_cell(i, j, 
			(n + PSEUDOCOUNT) / (n+1), 
			a_motif->freqs);
      } else {
	set_matrix_cell(i, j, PSEUDOCOUNT / (n+1), a_motif->freqs);
      }
    }
  }
  return 0;
}

int new_motif(MOTIF_T* a_motif, char * id, int length,
	      int alph_size, double num_sites, double evalue, 
	      double a_freq, double c_freq, double g_freq, 
	      double t_freq) {
  set_motif_id(id, a_motif);
  a_motif->length = length;
  a_motif->alph_size = alph_size;
  a_motif->num_sites = num_sites; 
  a_motif->evalue = evalue;
  a_motif->freqs = allocate_matrix(1, 4);

  set_matrix_cell(0, 0, a_freq, a_motif->freqs);
  set_matrix_cell(0, 1, c_freq, a_motif->freqs);
  set_matrix_cell(0, 2, g_freq, a_motif->freqs);
  set_matrix_cell(0, 3, t_freq, a_motif->freqs);
  return 0;
}

int test_allr(MOTIF_T* a_motif,
	      MOTIF_T* b_motif,
	      ARRAY_T* bg_freqs,
	      double analytic_score) {
  /* Initialize the score matrix */
  MATRIX_T* scores;
  scores = allocate_matrix(a_motif->length,
			   b_motif->length);
  allr_scores(
	      a_motif,
	      b_motif,
	      bg_freqs,
	      &scores,
	      "normal"
	      );

  double epsilon = 0.001;
  fail_unless(fabs(analytic_score - 
		   get_matrix_cell(0, 0, scores)) < epsilon, 
	      "Failure in ALLR");
  
  free_matrix(scores);
  return 0;
}

int test_pearson(MOTIF_T* a_motif,
		 MOTIF_T* b_motif,
		 ARRAY_T* bg_freqs,
		 double analytic_score) {
  /* Initialize the score matrix */
  MATRIX_T* scores;
  scores = allocate_matrix(a_motif->length,
			   b_motif->length);
  pearson_scores(
		 a_motif,
		 b_motif,
		 bg_freqs,
		 &scores,
		 "normal"
		 );

  double epsilon = 0.001;
  fail_unless(fabs(analytic_score - 
		   get_matrix_cell(0, 0, scores)) < epsilon, 
	      "Failure in Pearson correlation coefficient");
  free_matrix(scores);
  return 0;
}

int test_chi(MOTIF_T* a_motif,
	     MOTIF_T* b_motif,
	     ARRAY_T* bg_freqs,
	     double analytic_score) {
  /* Initialize the score matrix */
  MATRIX_T* scores;
  scores = allocate_matrix(a_motif->length,
			   b_motif->length);
  chi_square_scores(
		    a_motif,
		    b_motif,
		    bg_freqs,
		    &scores,
		    "normal"
		    );

  double epsilon = .0001;
  fail_unless(fabs(analytic_score - 
		   get_matrix_cell(0, 0, scores)) < epsilon, 
	      "Failure in Chi Square");
  free_matrix(scores);
  return 0;
}

int test_fish(MOTIF_T* a_motif,
	      MOTIF_T* b_motif,
	      ARRAY_T* bg_freqs,
	      double analytic_score) {
  /* Initialize the score matrix */
  MATRIX_T* scores;
  scores = allocate_matrix(a_motif->length,
			   b_motif->length);
  fisher_irvin_scores(
		      a_motif,
		      b_motif,
		      bg_freqs,
		      &scores,
		      "normal"
		      );

  double epsilon = 0.001;
  fail_unless(fabs(analytic_score - 
		   get_matrix_cell(0, 0, scores)) < epsilon, 
	      "Failure in Fisher-Irwin");
  free_matrix(scores);
  return 0;
}

void define_motifs(ARRAY_T* array_allr,
		   ARRAY_T*  array_pearson,
		   ARRAY_T* array_chi,
		   ARRAY_T* array_fish) {
  
  /* First test motif */
  set_array_item(0, 0, array_allr);
  set_array_item(0, 1, array_pearson);
  set_array_item(0, 1, array_chi);
  set_array_item(0, 1, array_fish);

  /* Second test motif */;
  set_array_item(1, 0, array_allr);
  set_array_item(1, 1, array_pearson);
  set_array_item(1, 1, array_chi);
  set_array_item(1, 1, array_fish);

  /* Third test motif */
  set_array_item(2, 0, array_allr);
  set_array_item(2, 1, array_pearson);
  set_array_item(2, 1, array_chi);
  set_array_item(2, 1, array_fish);

  /* Fourth test motif */
  set_array_item(3, -0.202, array_allr);
  set_array_item(3, 0.695, array_pearson);
  set_array_item(3, 4.7e-05, array_chi);
  set_array_item(3, 8.3e-5, array_fish);

  /* Fifth test motif */
  set_array_item(4, -3.550, array_allr);
  set_array_item(4, 0.038, array_pearson);
  set_array_item(4, 6.8e-38, array_chi);
  set_array_item(4, 1.7e-6, array_fish);

  /* Sixth test motif */
  set_array_item(5, -0.032, array_allr);
  set_array_item(5, 0.784, array_pearson);
  set_array_item(5, 0.013, array_chi);
  set_array_item(5, 0.007, array_fish);

  /* Seventh test motif */
  set_array_item(6, -0.253, array_allr);
  set_array_item(6, 0.794, array_pearson);
  set_array_item(6, 0.0026, array_chi);
  set_array_item(6, 0.0002, array_fish);

  /* Eighth test motif */
  set_array_item(7, -2.669, array_allr);
  set_array_item(7, 0.066, array_pearson);
  set_array_item(7, 1.5e-26, array_chi);
  set_array_item(7, 1.2e-6, array_fish);

  /* Ninth test motif */
  set_array_item(8, -4.200, array_allr);
  set_array_item(8, 0.007, array_pearson);
  set_array_item(8, 1.2e-31, array_chi);
  set_array_item(8, 1.3e-6, array_fish);

  /* Tenth test motif */
  set_array_item(9, -0.614, array_allr);
  set_array_item(9, 0.468, array_pearson);
  set_array_item(9, 5.6e-18, array_chi);
  set_array_item(9, 6.5e-17, array_fish);
}

/****************************************************************************
 *
 * The calculated scores for different methods is compared to 
 + manually precomputed values for certain motifs.
 *
 ****************************************************************************/
START_TEST(test_scores_distance_measures) {
  
  /* Define 10 motifs */
  ARRAY_T* array_allr;
  ARRAY_T*  array_pearson;
  ARRAY_T* array_chi;
  ARRAY_T* array_fish;
  array_allr = allocate_array(10);
  array_pearson = allocate_array(10);
  array_chi = allocate_array(10);
  array_fish = allocate_array(10);

  define_motifs(array_allr,
		array_pearson,
		array_chi,
		array_fish);

  MOTIF_T q_motif;
  MOTIF_T t_motif;

  /* Initialize the query and target motif */
  MOTIF_T* a_motif;
  a_motif = &(q_motif);
  MOTIF_T* b_motif;
  b_motif = &(t_motif);

  /* Background frequencies */
  ARRAY_T* bg_freqs;
  bg_freqs = allocate_array(4);
  init_array(0.25, bg_freqs);

  int index = 0;
  for (index = 0; index < 10; index++) {
    if (index == 0) {
      new_motif(a_motif, "test_1a", 1, 4,
		5, 0, 0.25, 0.25, 0.25, 0.25);
      new_motif(b_motif, "test_1b", 1, 4,
		5, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 1) {
      new_motif(a_motif, "test_2a", 1, 4,
		100, 0, 0.25, 0.25, 0.25, 0.25);
      new_motif(b_motif, "test_2b", 1, 4,
		100, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 2) {
      new_motif(a_motif, "test_3a", 1, 4,
		5, 0, 0.25, 0.25, 0.25, 0.25);
      new_motif(b_motif, "test_3b", 1, 4,
		100, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 3) {
      new_motif(a_motif, "test_4a", 1, 4,
		100, 0, 0.329, 0.151, 0.507, 0.012);
      new_motif(b_motif, "test_4b", 1, 4,
		23, 0, 0.250, 0.410, 0.170, 0.170);
    } else if (index == 4) {
      new_motif(a_motif, "test_5a", 1, 4,
		100, 0, 0.002, 0.062, 0.002, 0.933);
      new_motif(b_motif, "test_5b", 1, 4,
		100, 0, 0.329, 0.151, 0.507, 0.012);
    } else if (index == 5) {
      new_motif(a_motif, "test_6a", 1, 4,
		23, 0, 0.250, 0.410, 0.170, 0.170);
      new_motif(b_motif, "test_6b", 1, 4,
		50, 0, 0.613, 0.279, 0.083, 0.025);
    } else if (index == 6) {
      new_motif(a_motif, "test_7a", 1, 4,
		23, 0, 0.050, 0.930, 0.010, 0.010);
      new_motif(b_motif, "test_7b", 1, 4,
		23, 0, 0.250, 0.410, 0.170, 0.170);
    } else if (index == 7) {
      new_motif(a_motif, "test_8a", 1, 4,
		50, 0, 0.613, 0.279, 0.083, 0.025);
      new_motif(b_motif, "test_8b", 1, 4,
		100, 0, 0.002, 0.062, 0.002, 0.933);
    } else if (index == 8) {
      new_motif(a_motif, "test_9a", 1, 4,
		50, 0, 0.005, 0.005, 0.985, 0.005);
      new_motif(b_motif, "test_9b", 1, 4,
		100, 0, 0.993, 0.002, 0.002, 0.002);
    } else {
      new_motif(a_motif, "test_10a", 1, 4,
		100, 0, 0.993, 0.002, 0.002, 0.002);
      new_motif(b_motif, "test_10b", 1, 4,
		23, 0, 0.250, 0.410, 0.170, 0.170);
    }

    test_allr(a_motif, b_motif, bg_freqs,
	      get_array_item(index, array_allr));
    
    test_pearson(a_motif, b_motif, bg_freqs,
		 get_array_item(index, array_pearson));
    
    test_chi(a_motif, b_motif, bg_freqs,
	     get_array_item(index, array_chi));
    
    test_fish(a_motif, b_motif,  bg_freqs,
	      get_array_item(index, array_fish));

  }
  
  /* Free motif definition arrays */
  free_array(bg_freqs);
  free_motif(a_motif);
  free_motif(b_motif);
  free_array(array_allr);
  free_array(array_pearson);
  free_array(array_chi);
  free_array(array_fish);
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_tomtom_suite (void) {
  Suite *s = suite_create("Running suite: tomtom");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_scores_distance_measures);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
