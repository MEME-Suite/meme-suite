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
#include "../motif-spec.h"
#include "../simple-getopt.h"
#include "../pssm.h"
#include "../fitevd.h"

static ALPH_T* DNA_ALPH = NULL;

int unit_motif(double n, MOTIF_T* a_motif, int dist) {
  int asize;
  asize = 4;
  set_motif_id("test", 4, a_motif);
  set_motif_strand('+', a_motif);
  a_motif->length = 1;
  a_motif->alph = DNA_ALPH;
  if (dist >= asize){
    a_motif->num_sites = n * asize;    
  } else {
    a_motif->num_sites = n; 
  }
  
  a_motif->evalue = 0;
  double PSEUDOCOUNT;
  PSEUDOCOUNT = 1 / (float) asize;
  
  int i, j;
  for (i = 0; i < a_motif->length; i++) {
    for (j = 0; j < asize; j++) {
      if (dist >= asize) {
        set_matrix_cell(i, j, (((float) (n + PSEUDOCOUNT)) / ((float) ((asize * n) + 1))), a_motif->freqs);
      } else if (dist == j){
        set_matrix_cell(i, j, (n + PSEUDOCOUNT) / (n+1), a_motif->freqs);
      } else {
        set_matrix_cell(i, j, PSEUDOCOUNT / (n+1), a_motif->freqs);
      }
    }
  }
  return 0;
}

int new_tomtom_motif(MOTIF_T* a_motif, char * id, double num_sites, 
    double evalue, double a_freq, double c_freq, double g_freq, 
    double t_freq) {
  set_motif_id(id, strlen(id), a_motif);
  set_motif_strand('+', a_motif);
  a_motif->alph = DNA_ALPH;
  a_motif->length = 1;
  a_motif->num_sites = num_sites; 
  a_motif->evalue = evalue;
  a_motif->log_evalue = log10(evalue);
  // Free any existing freq. matrix.
  free_matrix(a_motif->freqs);
  a_motif->freqs = allocate_matrix(1, 4);
  set_matrix_cell(0, 0, a_freq, a_motif->freqs);
  set_matrix_cell(0, 1, c_freq, a_motif->freqs);
  set_matrix_cell(0, 2, g_freq, a_motif->freqs);
  set_matrix_cell(0, 3, t_freq, a_motif->freqs);

  a_motif->scores = NULL;
  a_motif->url = NULL;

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
  int offset = 0;
  allr_scores(
	      a_motif,
	      b_motif,
	      bg_freqs,
              offset,
	      &scores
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
  int offset = 0;
  pearson_scores(
		 a_motif,
		 b_motif,
		 bg_freqs,
                 offset,
		 &scores
		 );

  double epsilon = 0.001;
  fail_unless(fabs(analytic_score - 
		   get_matrix_cell(0, 0, scores)) < epsilon, 
	      "Failure in Pearson correlation coefficient");
  free_matrix(scores);
  return 0;
}

void define_motifs(ARRAY_T*  array_pearson,
		   ARRAY_T* array_fish) {
  
  /* First test motif */
  set_array_item(0, 0, array_pearson);
  set_array_item(0, 1, array_fish);

  /* Second test motif */;
  set_array_item(1, 0, array_pearson);
  set_array_item(1, 1, array_fish);

  /* Third test motif */
  set_array_item(2, 0, array_pearson);
  set_array_item(2, 1, array_fish);

  /* Fourth test motif */
  set_array_item(3, -0.238, array_pearson);
  set_array_item(3, 8.3e-5, array_fish);

  /* Fifth test motif */
  set_array_item(4, -0.772, array_pearson);
  set_array_item(4, 1.7e-6, array_fish);

  /* Sixth test motif */
  set_array_item(5, 0.40, array_pearson);
  set_array_item(5, 0.007, array_fish);

  /* Seventh test motif */
  set_array_item(6, 0.956, array_pearson);
  set_array_item(6, 0.0002, array_fish);

  /* Eighth test motif */
  set_array_item(7, -0.572, array_pearson);
  set_array_item(7, 1.2e-6, array_fish);

  /* Ninth test motif */
  set_array_item(8, -0.333, array_pearson);
  set_array_item(8, 1.3e-6, array_fish);

  /* Tenth test motif */
  set_array_item(9, 0.0, array_pearson);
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
  ARRAY_T*  array_pearson;
  ARRAY_T* array_fish;
  array_pearson = allocate_array(10);
  array_fish = allocate_array(10);

  define_motifs(	array_pearson,
		array_fish);

  MOTIF_T q_motif;
  q_motif.freqs = NULL;
  MOTIF_T t_motif;
  t_motif.freqs = NULL;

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
      new_tomtom_motif(a_motif, "test_1a",
		5, 0, 0.25, 0.25, 0.25, 0.25);
      new_tomtom_motif(b_motif, "test_1b",
		5, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 1) {
      new_tomtom_motif(a_motif, "test_2a",
		100, 0, 0.25, 0.25, 0.25, 0.25);
      new_tomtom_motif(b_motif, "test_2b",
		100, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 2) {
      new_tomtom_motif(a_motif, "test_3a",
		5, 0, 0.25, 0.25, 0.25, 0.25);
      new_tomtom_motif(b_motif, "test_3b",
		100, 0, 0.25, 0.25, 0.25, 0.25);
    } else if (index == 3) {
      new_tomtom_motif(a_motif, "test_4a",
		100, 0, 0.329, 0.151, 0.507, 0.012);
      new_tomtom_motif(b_motif, "test_4b",
		23, 0, .250, 0.410, 0.170, 0.170);
    } else if (index == 4) {
      new_tomtom_motif(a_motif, "test_5a",
		100, 0, 0.002, 0.062, 0.002, 0.933);
      new_tomtom_motif(b_motif, "test_5b",
		100, 0, 0.329, 0.151, 0.507, 0.012);
    } else if (index == 5) {
      new_tomtom_motif(a_motif, "test_6a",
		23, 0, 0.250, 0.410, 0.170, 0.170);
      new_tomtom_motif(b_motif, "test_6b",
		50, 0, 0.613, 0.279, 0.083, 0.025);
    } else if (index == 6) {
      new_tomtom_motif(a_motif, "test_7a",
		23, 0, 0.050, 0.930, 0.010, 0.010);
      new_tomtom_motif(b_motif, "test_7b",
		23, 0, 0.250, 0.410, 0.170, 0.170);
    } else if (index == 7) {
      new_tomtom_motif(a_motif, "test_8a",
		50, 0, 0.613, 0.279, 0.083, 0.025);
      new_tomtom_motif(b_motif, "test_8b",
		100, 0, 0.002, 0.062, 0.002, 0.933);
    } else if (index == 8) {
      new_tomtom_motif(a_motif, "test_9a",
		50, 0, 0.005, 0.005, 0.985, 0.005);
      new_tomtom_motif(b_motif, "test_9b",
		100, 0, 0.993, 0.002, 0.002, 0.002);
    } else {
      new_tomtom_motif(a_motif, "test_10a",
		100, 0, 0.993, 0.002, 0.002, 0.002);
      new_tomtom_motif(b_motif, "test_10b",
		23, 0, 0.250, 0.410, 0.170, 0.170);
    }

    test_pearson(
      a_motif, 
      b_motif, 
      bg_freqs,
		  get_array_item(index, array_pearson)
    );
    

  }
  
  /* Free motif definition arrays */
  free_array(bg_freqs);
  free_array(array_pearson);
  free_array(array_fish);
}
END_TEST

static void setup (void) {
  DNA_ALPH = alph_dna();
}

static void teardown (void) {
  alph_release(DNA_ALPH);
  DNA_ALPH = NULL;
}

Suite *make_tomtom_suite (void) {
  Suite *s = suite_create("tomtom");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, test_scores_distance_measures);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
