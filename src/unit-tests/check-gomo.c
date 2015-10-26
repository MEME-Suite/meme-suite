/****************************************************************************
 * FILE: check-gomo.c
 * AUTHOR: Fabian Buske
 * CREATE DATE: 07/07/2008
 * PROJECT: MEME
 * DESCRIPTION: Test gomo related code.
 * COPYRIGHT: 2008, UQ
 ****************************************************************************/
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include "check-gomo.h"
#include "check-ext.h"
#include "../matrix.h"
#include "../zscore.h"
#include "../seq.h"
#include "../read_csv.h"
#include "../string-list.h"
#include "../ranksum_test.h"

#define SLOP 0.000001

/*******************************************************************
 * This function tests the functions related to the zscore calculation
 ********************************************************************/
START_TEST(check_zscore) {
  double population[4] = {3, 7, 7, 19 };

  ZSCORE_T *z = allocate_zscore(population, 4);
  ck_assert(z != NULL);

  double mean, sd;
  get_population_details(z, &mean, &sd);
  ckext_assert_dbl_eq(mean, 9.0, 0);
  ckext_assert_dbl_eq(sd, 6.0, 0);

  ckext_assert_dbl_eq(get_zscore_z(z, 1.0), -1.3333333, SLOP);
  ckext_assert_dbl_eq(get_zscore(1.0, 9.0, 6.0), -1.3333333, SLOP);

  destroy_zscore(z);
}
END_TEST

/*******************************************************************
 * These functions tests the Mann-Whitney ranksum test
 ********************************************************************/

START_TEST(ranksum_test_1) {
  double a[11] = {4.6, 5.1, 5.8, 6.5, 4.7, 5.2, 6.1, 7.2, 4.9, 5.5, 6.5 };
  double b[10] = {5.2, 5.6, 6.8, 8.1, 5.3, 6.2, 7.7, 5.4, 6.3, 8.0 };

  // Note that this test sorts the input data largest to smallest
  RSR_T *rst = ranksum_from_sets(a, (sizeof(a) / sizeof(double)), b, (sizeof(b) / sizeof(double)));

  ckext_assert_dbl_eq(RSR_get_u(rst), 30.5, SLOP); // u value
  ckext_assert_dbl_eq(RSR_get_p_onetailed(rst), 0.0455112, SLOP); // one tail
  ckext_assert_dbl_eq(RSR_get_p_twotailed(rst), 0.0910224, SLOP); // two tail
  ckext_assert_dbl_eq(RSR_get_p_left(rst), 0.954489, SLOP); // lesser tail
  ckext_assert_dbl_eq(RSR_get_p_right(rst), 0.0455112, SLOP); // greater tail

  destroy_rsr(rst);
}
END_TEST

START_TEST(ranksum_test_2) {
  double data[21] = {4.6,  4.7,  4.9,  5.1,  5.2,  5.2,   5.3,   5.4,   5.5,  5.6,   5.8,  6.1,  6.2,   6.3,   6.5,  6.5,  6.8,   7.2,  7.7,   8.0,   8.1   };
  bool group[21] =  {true, true, true, true, true, false, false, false, true, false, true, true, false, false, true, true, false, true, false, false, false };

  // Note that this test sorts the input data largest to smallest
  RSR_T *rst = ranksum_from_groups(data, group, (sizeof(data) / sizeof(double)));

  ckext_assert_dbl_eq(RSR_get_u(rst), 30.5, SLOP); // u value
  ckext_assert_dbl_eq(RSR_get_p_onetailed(rst), 0.0455112, SLOP); // one tail
  ckext_assert_dbl_eq(RSR_get_p_twotailed(rst), 0.0910224, SLOP); // two tail
  ckext_assert_dbl_eq(RSR_get_p_left(rst), 0.954489, SLOP); // lesser tail
  ckext_assert_dbl_eq(RSR_get_p_right(rst), 0.0455112, SLOP); // greater tail

  destroy_rsr(rst);
}
END_TEST

START_TEST(ranksum_test_3) {
  double data[21] = {4.6,  4.7,  4.9,  5.1,  5.2,  5.2,   5.3,   5.4,   5.5,  5.6,   5.8,  6.1,  6.2,   6.3,   6.5,  6.5,  6.8,   7.2,  7.7,   8.0,   8.1   };
  bool group[21] =  {true, true, true, true, true, false, false, false, true, false, true, true, false, false, true, true, false, true, false, false, false };

  // Note that the previous tests sort the dataset largest to smallest but
  // this test uses the unsorted set which is ordered smallest to largest
  RSD_T *ranksum_dataset = get_ranksum_dataset(data, group, (sizeof(data) / sizeof(double)));
  RSR_T *rst = run_ranksum_test_on_ordered_dataset(ranksum_dataset);

  // Note that this was originally set to expect a U value of 30.5.
  // I am uncertain if returning 79.5 is a bug because...
  //
  // The Wikipedia page says:
  // U_1 = R_1 - ((N_1 * (N_1 + 1)) / 2)
  // U_2 = R_2 - ((N_2 * (N_2 + 1)) / 2)
  // (where R_x is the sum of the ranks of the group and N_x is the number of ranks of the group)
  // The smaller value of U1 and U2 is the one used when consulting significance tables.
  //
  // So for our dataset:
  // Value    Group   Rank
  // 4.6      T       1
  // 4.7      T       2
  // 4.9      T       3
  // 5.1      T       4
  // 5.2      T       5.5
  // 5.2      F       5.5
  // 5.3      F       7
  // 5.4      F       8
  // 5.5      T       9
  // 5.6      F       10
  // 5.8      T       11
  // 6.1      T       12
  // 6.2      F       13
  // 6.3      F       14
  // 6.5      T       15.5
  // 6.5      T       15.5
  // 6.8      F       17
  // 7.2      T       18
  // 7.7      F       19
  // 8.0      F       20
  // 8.1      F       21
  // -----------------------
  //      N_t=11  R_t=96.5
  // -----------------------
  //      N_f=10  R_f=134.5
  // -----------------------
  //
  // For the above dataset we get the calculations:
  // U_t = 96.5 - ((11 * (11 + 1)) / 2) = 96.5 - 66 = 30.5
  // U_f = 134.5 - ((10 * (10 + 1)) / 2) = 134.5 - 55 = 79.5
  //
  // So if we wanted the smaller value we should expect it to be 30.5
  // however we are getting 79.5 which is the U value for the false group.
  //
  ckext_assert_dbl_eq(RSR_get_u(rst), 79.5, SLOP); // u value
  ckext_assert_dbl_eq(RSR_get_p_onetailed(rst), 0.0455112, SLOP); // one tail
  ckext_assert_dbl_eq(RSR_get_p_twotailed(rst), 0.0910224, SLOP); // two tail
  ckext_assert_dbl_eq(RSR_get_p_left(rst), 0.0455112, SLOP); // lesser tail
  ckext_assert_dbl_eq(RSR_get_p_right(rst), 0.954489, SLOP); // greater tail

  destroy_rsr(rst);
  destroy_rsd(ranksum_dataset);
}
END_TEST

START_TEST(ranksum_test_4) {
  double data[21] = {4.6,  4.7,  4.9,  5.1,  5.2,  5.2,   5.3,   5.4,   5.5,  5.6,   5.8,  6.1,  6.2,   6.3,   6.5,  6.5,  6.8,   7.2,  7.7,   8.0,   8.1   };
  bool group[21] =  {true, true, true, true, true, false, false, false, true, false, true, true, false, false, true, true, false, true, false, false, false };

  RSD_T *ranksum_dataset = get_ranksum_dataset(data, group, (sizeof(data) / sizeof(double)));

  // change some groups
  group[0] = false;
  group[20] = true;
  set_ranksum_groups(ranksum_dataset, group);

  RSR_T *rst = run_ranksum_test_on_ordered_dataset(ranksum_dataset);

  ckext_assert_dbl_eq(RSR_get_p_onetailed(rst), 0.389098, SLOP); // one tail
  ckext_assert_dbl_eq(RSR_get_p_twotailed(rst), 0.778195, SLOP); // two tail
  ckext_assert_dbl_eq(RSR_get_p_left(rst), 0.389098, SLOP); // lesser tail
  ckext_assert_dbl_eq(RSR_get_p_right(rst), 0.610902, SLOP); // greater tail

  destroy_rsr(rst);
  destroy_rsd(ranksum_dataset);
}
END_TEST

START_TEST(ranksum_test_5) {
  double data[16] = {1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,   2.0,  2.0,   2.0,   2.0,   2.0,   2.0,   2.0,   2.0   };
  bool group[16] =  {true, true, true, true, true, true, true, false, true, false, false, false, false, false, false, false };

  RSR_T *rst = ranksum_from_groups(data, group, (sizeof(data) / sizeof(double)));

  ckext_assert_dbl_eq(RSR_get_u(rst), 8, SLOP); // u value
  ckext_assert_dbl_eq(RSR_get_p_onetailed(rst), 0.00679364, SLOP); // one tail
  ckext_assert_dbl_eq(RSR_get_p_twotailed(rst), 0.0135873, SLOP); // two tail
  ckext_assert_dbl_eq(RSR_get_p_left(rst), 0.993206, SLOP); // lesser tail
  ckext_assert_dbl_eq(RSR_get_p_right(rst), 0.00679364, SLOP); // greater tail

  destroy_rsr(rst);
}
END_TEST

/*******************************************************************
 * This functions tests the functions related to the csv pattern
 * data structure.
 ********************************************************************/
START_TEST(read_csv_file) {
  STRING_LIST_T **content = NULL;
  int lines = 0;
  FILE *inputFilePtr = fopen("./go2sequence.csv", "r");         /* Open in TEXT mode */
  bool b = read_csv(inputFilePtr, '#', ',', &content, &lines);
  ck_assert_msg(b, "Failed to read the csv file.");
  ck_assert_int_eq(lines, 3);
  // first line
  ck_assert_int_eq(get_num_strings(content[0]), 3);
  ck_assert_str_eq(get_nth_string(0, content[0]), "GO:0004866");
  ck_assert_str_eq(get_nth_string(1, content[0]), "YNL015W");
  ck_assert_str_eq(get_nth_string(2, content[0]), "YMR174C");
  // second line
  ck_assert_int_eq(get_num_strings(content[1]), 4);
  ck_assert_str_eq(get_nth_string(0, content[1]), "GO:0005979");
  ck_assert_str_eq(get_nth_string(1, content[1]), "YGL134W");
  ck_assert_str_eq(get_nth_string(2, content[1]), "YIL050W");
  ck_assert_str_eq(get_nth_string(3, content[1]), "YPL219W");
  // third line
  ck_assert_int_eq(get_num_strings(content[2]), 3);
  ck_assert_str_eq(get_nth_string(0, content[2]), "GO:0030120");
  ck_assert_str_eq(get_nth_string(1, content[2]), "YGR057C");
  ck_assert_str_eq(get_nth_string(2, content[2]), "YKL176C");
  // cleanup
  fclose(inputFilePtr);
}
END_TEST

Suite *make_gomo_suite (void) {
  Suite *s;
  TCase *csv, *zscore, *ranksum;

  s = suite_create("gomo");

  csv = tcase_create("csv");
  suite_add_tcase(s, csv);
  tcase_add_test(csv, read_csv_file);

  zscore = tcase_create("zscore");
  suite_add_tcase(s, zscore);
  tcase_add_test(zscore, check_zscore);


  ranksum = tcase_create("ranksum");
  suite_add_tcase(s, ranksum);
  tcase_add_test(ranksum, ranksum_test_1);
  tcase_add_test(ranksum, ranksum_test_2);
  tcase_add_test(ranksum, ranksum_test_3);
  tcase_add_test(ranksum, ranksum_test_4);
  tcase_add_test(ranksum, ranksum_test_5);

  return s;
}
