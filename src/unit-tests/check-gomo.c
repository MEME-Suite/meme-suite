/****************************************************************************
 * FILE: check-gomo.c
 * AUTHOR: Fabian Buske
 * CREATE DATE: 07/07/2008
 * PROJECT: MEME
 * DESCRIPTION: Test gomo related code.
 * COPYRIGHT: 2008, UQ
 ****************************************************************************/
#include <math.h>
#include <stdio.h>
#include "check-gomo.h"
#include "../matrix.h"
#include "../zscore.h"
#include "../seq.h"
#include "../read_csv.h"
#include "../read_tamo.h"
#include "../string-list.h"
#include "../ranksum_test.h"

/*******************************************************************
 * This functions tests the functions related to the zscore calculation
 ********************************************************************/
START_TEST(check_zscore) {
  fprintf(stdout,"check z-score...");
  ZSCORE_T* z = NULL;
  double population[4] = {3,7,7,19};
  z = allocate_zscore(population,4);
  fail_if(z == NULL);

  double mean, sd;
  get_population_details(z, &mean, &sd);
  fail_if(mean != 9.0);
  fail_if(sd != 6.0);

  double x = 1.0;
  double zscore = get_zscore_z(z,x);
  fail_if(zscore != (x-mean)/sd);

  double zscore_ext = get_zscore(x, mean, sd);
  fail_if(zscore_ext != (x-mean)/sd);

  destroy_zscore(z);

  fprintf(stdout,"successful\n");
}
END_TEST

/*******************************************************************
 * This functions tests the Mann-Whitney ranksum test
 ********************************************************************/
START_TEST(ranksum_test) {
  fprintf(stdout,"check Mann-Whitney ranksum test ...\n");
  int sa = 11;
  int sb = 10;
  double* a = mm_malloc(sizeof(double)*sa);
  double* b = mm_malloc(sizeof(double)*sb);

  a[0] = 4.6;
  a[1] = 5.1;
  a[2] = 5.8;
  a[3] = 6.5;
  a[4] = 4.7;
  a[5] = 5.2;
  a[6] = 6.1;
  a[7] = 7.2;
  a[8] = 4.9;
  a[9] = 5.5;
  a[10] = 6.5;

  b[0] = 5.2;
  b[1] = 5.6;
  b[2] = 6.8;
  b[3] = 8.1;
  b[4] = 5.3;
  b[5] = 6.2;
  b[6] = 7.7;
  b[7] = 5.4;
  b[8] = 6.3;
  b[9] = 8.0;

  double epsilon = 0.001;
  double p = 0.0;
  RSR_T * rst1 = ranksum_from_sets(a, sa, b, sb);
  fprintf(stdout,"u-value %g\n",RSR_get_u(rst1));
  fail_unless(fabs(RSR_get_u(rst1) - 30.5) < epsilon, "Failure in u value");
  fprintf(stdout,"one tail %g\n",RSR_get_p_onetailed(rst1));
  fail_unless(fabs(RSR_get_p_onetailed(rst1) - 0.0455112) < epsilon, "Failure in one tail test");
  fprintf(stdout,"two tail %g\n",RSR_get_p_twotailed(rst1));
  fail_unless(fabs(RSR_get_p_twotailed(rst1) - 0.0910224) < epsilon, "Failure in two tail test");
  fprintf(stdout,"left %g\n",RSR_get_p_left(rst1));
  fail_unless(fabs(RSR_get_p_left(rst1) -  0.954489) < epsilon, "Failure in smaller tail test");
  fprintf(stdout,"right %g\n",RSR_get_p_right(rst1));
  fail_unless(fabs(RSR_get_p_right(rst1) - 0.0455112) < epsilon, "Failure in greater tail test");

  myfree(a);
  myfree(b);
  destroy_rsr(rst1);

  int num = 21;
  double* data = mm_malloc(sizeof(double)*num);
  BOOLEAN_T* group = mm_malloc(sizeof(BOOLEAN_T)*num);

  fprintf(stderr,"try different method call (2)\n");
  data[0] = 4.6; group[0] = TRUE;
  data[1] = 4.7; group[1] = TRUE;
  data[2] = 4.9; group[2] = TRUE;
  data[3] = 5.1; group[3] = TRUE;
  data[4] = 5.2; group[4] = TRUE;
  data[5] = 5.2; group[5] = FALSE;
  data[6] = 5.3; group[6] = FALSE;
  data[7] = 5.4; group[7] = FALSE;
  data[8] = 5.5; group[8] = TRUE;
  data[9] = 5.6; group[9] = FALSE;
  data[10] = 5.8;group[10] = TRUE;
  data[11] = 6.1;group[11] = TRUE;
  data[12] = 6.2;group[12] = FALSE;
  data[13] = 6.3;group[13] = FALSE;
  data[14] = 6.5;group[14] = TRUE;
  data[15] = 6.5;group[15] = TRUE;
  data[16] = 6.8;group[16] = FALSE;
  data[17] = 7.2;group[17] = TRUE;
  data[18] = 7.7;group[18] = FALSE;
  data[19] = 8.0;group[19] = FALSE;
  data[20] = 8.1;group[20] = FALSE;

  RSR_T * rst2 = ranksum_from_groups(data, group, num);
  fprintf(stdout,"u-value %g\n",RSR_get_u(rst2));
  fail_unless(fabs(RSR_get_u(rst2) - 30.5) < epsilon, "Failure in u value");
  fprintf(stdout,"one tail %g\n",RSR_get_p_onetailed(rst2));
  fail_unless(fabs(RSR_get_p_onetailed(rst2) - 0.0455112) < epsilon, "Failure in one tail test");
  fprintf(stdout,"two tail %g\n",RSR_get_p_twotailed(rst2));
  fail_unless(fabs(RSR_get_p_twotailed(rst2) - 0.0910224) < epsilon, "Failure in two tail test");
  fprintf(stdout,"left %g\n",RSR_get_p_left(rst2));
  fail_unless(fabs(RSR_get_p_left(rst2) -  0.954489) < epsilon, "Failure in smaller tail test");
  fprintf(stdout,"right %g\n",RSR_get_p_right(rst2));
  fail_unless(fabs(RSR_get_p_right(rst2) -  0.0455112) < epsilon, "Failure in greater tail test");
  destroy_rsr(rst2);

  fprintf(stdout,"try different method call (3) - with opposite ordering\n");
  RSD_T* ranksum_dataset = get_ranksum_dataset(data, group, num);
  /* allocate memory for result */
  RSR_T *rst3 = run_ranksum_test_on_ordered_dataset(ranksum_dataset);
  fprintf(stdout,"u-value %g\n",RSR_get_u(rst2));
  fail_unless(fabs(RSR_get_u(rst2) - 30.5) < epsilon, "Failure in u value");
  fprintf(stdout,"one tail %g\n",RSR_get_p_onetailed(rst3));
  fail_unless(fabs(RSR_get_p_onetailed(rst3) - 0.0455112) < epsilon, "Failure in one tail test");
  fprintf(stdout,"two tail %g\n",RSR_get_p_twotailed(rst3));
  fail_unless(fabs(RSR_get_p_twotailed(rst3) - 0.0910224) < epsilon, "Failure in two tail test");
  fprintf(stdout,"left %g\n",RSR_get_p_left(rst3));
  fail_unless(fabs(RSR_get_p_left(rst3) -  0.0455112) < epsilon, "Failure in smaller tail test");
  fprintf(stdout,"right %g\n",RSR_get_p_right(rst3));
  fail_unless(fabs(RSR_get_p_right(rst3) - 0.954489) < epsilon, "Failure in greater tail test");
  destroy_rsr(rst3);

  // change some groups
  group[0] = FALSE;
  group[20] = TRUE;
  set_ranksum_groups(ranksum_dataset,group);

  fprintf(stdout,"same dataset with different groups (4)\n");
  /* allocate memory for result */
  RSR_T *rst4 = run_ranksum_test_on_ordered_dataset(ranksum_dataset);
  fprintf(stdout,"one tail %g\n",RSR_get_p_onetailed(rst4));
  fail_unless(fabs(RSR_get_p_onetailed(rst4) - 0.389098) < epsilon, "Failure in one tail test");
  fprintf(stdout,"two tail %g\n",RSR_get_p_twotailed(rst4));
  fail_unless(fabs(RSR_get_p_twotailed(rst4) - 0.778195) < epsilon, "Failure in two tail test");
  fprintf(stdout,"left %g\n",RSR_get_p_left(rst4));
  fail_unless(fabs(RSR_get_p_left(rst4) - 0.389098) < epsilon, "Failure in smaller tail test");
  fprintf(stdout,"right %g\n",RSR_get_p_right(rst4));
  fail_unless(fabs(RSR_get_p_right(rst4) - 0.610902) < epsilon, "Failure in greater tail test");
  destroy_rsr(rst4);
  destroy_rsd(ranksum_dataset);

  int num2 = 16;
  double* data2 = mm_malloc(sizeof(double)*num2);
  BOOLEAN_T* group2 = mm_malloc(sizeof(BOOLEAN_T)*num2);

  fprintf(stderr,"Fisher exact test generalization\n");
  data2[0] = 1.0; group2[0] = TRUE;
  data2[1] = 1.0; group2[1] = TRUE;
  data2[2] = 1.0; group2[2] = TRUE;
  data2[3] = 1.0; group2[3] = TRUE;
  data2[4] = 1.0; group2[4] = TRUE;
  data2[5] = 1.0; group2[5] = TRUE;
  data2[6] = 1.0; group2[6] = TRUE;
  data2[7] = 1.0; group2[7] = FALSE;
  data2[8] = 2.0; group2[8] = TRUE;
  data2[9] = 2.0; group2[9] = FALSE;
  data2[10] = 2.0; group2[10] = FALSE;
  data2[11] = 2.0; group2[11] = FALSE;
  data2[12] = 2.0; group2[12] = FALSE;
  data2[13] = 2.0; group2[13] = FALSE;
  data2[14] = 2.0; group2[14] = FALSE;
  data2[15] = 2.0; group2[15] = FALSE;
  RSR_T * rst5 = ranksum_from_groups(data2, group2, num2);
  fprintf(stdout,"u-value %g\n",RSR_get_u(rst5));
  fail_unless(fabs(RSR_get_u(rst5) - 8) < epsilon, "Failure in u value");
  fprintf(stdout,"one tail %g\n",RSR_get_p_onetailed(rst5));
  fail_unless(fabs(RSR_get_p_onetailed(rst5) - 0.00679364) < epsilon, "Failure in one tail test");
  fprintf(stdout,"two tail %g\n",RSR_get_p_twotailed(rst5));
  fail_unless(fabs(RSR_get_p_twotailed(rst5) - 0.0135873) < epsilon, "Failure in two tail test");
  fprintf(stdout,"left %g\n",RSR_get_p_left(rst5));
  fail_unless(fabs(RSR_get_p_left(rst5) -  0.993206) < epsilon, "Failure in smaller tail test");
  fprintf(stdout,"right %g\n",RSR_get_p_right(rst5));
  fail_unless(fabs(RSR_get_p_right(rst5) -  0.00679364) < epsilon, "Failure in greater tail test");
  destroy_rsr(rst5);

  fprintf(stdout,"...successful\n");

  myfree(group);
  myfree(data);

  myfree(group2);
  myfree(data2);
}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the csv pattern
 * data structure.
 ********************************************************************/
START_TEST(read_csv_file) {
  fprintf(stdout,"check csv files...");
  STRING_LIST_T **content = NULL;
  int lines = 0;
  FILE *inputFilePtr = fopen("./go2sequence.csv", "r");  	/* Open in TEXT mode */
  BOOLEAN_T b = read_csv(inputFilePtr,'#',',',&content,&lines);
  fail_if(!b);
  fail_if(lines != 3);
  int i;
  for (i=0; i<=lines;++i){
	  if (i==0){
		  fail_if(get_num_strings(content[i])!=3);
		  fail_if(strcmp(get_nth_string(0,content[i]),"GO:0004866")!=0);
		  fail_if(strcmp(get_nth_string(1,content[i]),"YNL015W")!=0);
		  fail_if(strcmp(get_nth_string(2,content[i]),"YMR174C")!=0);
	  } else if (i==1){
		  fail_if(get_num_strings(content[i])!=4);
		  fail_if(strcmp(get_nth_string(0,content[i]),"GO:0005979")!=0);
		  fail_if(strcmp(get_nth_string(1,content[i]),"YGL134W")!=0);
		  fail_if(strcmp(get_nth_string(2,content[i]),"YIL050W")!=0);
		  fail_if(strcmp(get_nth_string(3,content[i]),"YPL219W")!=0);
	  } else if (i==2){
		  fail_if(get_num_strings(content[i])!=3);
		  fail_if(strcmp(get_nth_string(0,content[i]),"GO:0030120")!=0);
		  fail_if(strcmp(get_nth_string(1,content[i]),"YGR057C")!=0);
		  fail_if(strcmp(get_nth_string(2,content[i]),"YKL176C")!=0);
	  }
  }
  fprintf(stdout,"successful\n");
}
END_TEST

/*******************************************************************
 * This functions tests the shuffle sequence functionality
 ********************************************************************/
START_TEST(shuffle_sequence_test){
	fprintf(stdout,"check sequence shuffling ...\n");
	SEQ_T* shuffled_s =  NULL;
	char* s = "AAAAATTTTCCCGG";
	SEQ_T* sequence = allocate_seq("Origin","sample from",0,s);
	shuffle_sequence(sequence,0,&shuffled_s);

	fail_if(get_seq_length(sequence) != get_seq_length(shuffled_s));
	int i;
	int* counts1 = (int *)mm_malloc(sizeof(int) * 4);
	int* counts2 = (int *)mm_malloc(sizeof(int) * 4);
	for (i=0;i<4;++i){
		counts1[i] = 0;
		counts2[i] = 0;
	}
	for (i=0;i<get_seq_length(sequence);++i){
		if (get_seq_char(i,sequence)=='A')
			++counts1[0];
		else if (get_seq_char(i,sequence)=='T')
			++counts1[1];
		else if (get_seq_char(i,sequence)=='C')
			++counts1[2];
		else if (get_seq_char(i,sequence)=='G')
			++counts1[3];

		if (get_seq_char(i,shuffled_s)=='A')
			++counts2[0];
		else if (get_seq_char(i,shuffled_s)=='T')
			++counts2[1];
		else if (get_seq_char(i,shuffled_s)=='C')
			++counts2[2];
		else if (get_seq_char(i,shuffled_s)=='G')
			++counts2[3];
	}
	fprintf(stdout,"Origin  : %s A:%d T:%d C:%d G:%d\n",get_raw_sequence(sequence),counts1[0],counts1[1],counts1[2],counts1[3]);
	fprintf(stdout,"Shuffled: %s A:%d T:%d C:%d G:%d\n",get_raw_sequence(shuffled_s),counts2[0],counts2[1],counts2[2],counts2[3]);
	fail_if(counts1[0] != counts2[0]);
	fail_if(counts1[1] != counts2[1]);
	fail_if(counts1[2] != counts2[2]);
	fail_if(counts1[3] != counts2[3]);

	fail_if(strcmp(get_raw_sequence(sequence),get_raw_sequence(shuffled_s)) == 0);

	myfree(counts1);
	myfree(counts2);
	free_seq(sequence);
	free_seq(shuffled_s);
	fprintf(stdout,"...successful\n");
}
END_TEST

/*******************************************************************
 * Reads in a tamo file
 ********************************************************************/
START_TEST(read_tamo_test) {
  fprintf(stdout,"check tamo file reader...\n");
  STRING_LIST_T **content = NULL;
  int lines = 0;
  double pseudocount = 0.01;
  int num_motifs;
  MOTIF_T *motif = NULL;
  BOOLEAN_T b = read_tamo("./HSF1.tamo",pseudocount,&num_motifs,&motif);
  fail_if(!b);
  fail_if(num_motifs != 1);
  fail_if(motif->length != 14);
  fail_if(motif->freqs->num_cols != 15);
  fail_if(motif->freqs->num_rows != 14);

  double epsilon = 0.001;
  // first column
  fail_unless(fabs(get_matrix_cell(0, 0, motif->freqs) - 0.3997) < epsilon,
  	      "Failure in A");
  fail_unless(fabs(get_matrix_cell(0, 1, motif->freqs) - 0.1003) < epsilon,
  	      "Failure in C");
  fail_unless(fabs(get_matrix_cell(0, 2, motif->freqs) - 0.4997) < epsilon,
  	      "Failure in G");
  fail_unless(fabs(get_matrix_cell(0, 3, motif->freqs) - 0.0005) < epsilon,
  	      "Failure in T");
  // last column
  fail_unless(fabs(get_matrix_cell(motif->freqs->num_rows-1, 0, motif->freqs) - 0.9486) < epsilon,
		  "Failure in A");
  fail_unless(fabs(get_matrix_cell(motif->freqs->num_rows-1, 1, motif->freqs) - 0.0504) < epsilon,
		  "Failure in C");
  fail_unless(fabs(get_matrix_cell(motif->freqs->num_rows-1, 2, motif->freqs) - 0.0005) < epsilon,
		  "Failure in G");
  fail_unless(fabs(get_matrix_cell(motif->freqs->num_rows-1, 3, motif->freqs) - 0.0005) < epsilon,
		  "Failure in T");


  fprintf(stdout,"...successful\n");
}
END_TEST

static void setup (void) {
}

static void teardown (void) {
}

Suite *make_gomo_suite (void) {
  Suite *s = suite_create("\nUnit tests for gomo\n");
  TCase *standard = tcase_create("standard");
  suite_add_tcase(s, standard);
  tcase_add_test(standard, read_csv_file);
  tcase_add_test(standard, check_zscore);
  tcase_add_test(standard, shuffle_sequence_test);
  tcase_add_test(standard, read_tamo_test);
  tcase_add_test(standard, ranksum_test);
  tcase_add_checked_fixture(standard, setup, teardown);
  return s;
}
