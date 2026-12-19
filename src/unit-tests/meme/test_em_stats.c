/* Part em_stats: em.c oops.c tcm.c likelihood.c llr.c pssm-distr.c log_erfc.c
 * fisher_exact.c binomial.c ranksum_test.c bates.c logodds.c */
/* gnu99 would emit external definitions of the mtwist.h inline functions */
#define MT_GENERATE_CODE_IN_HEADER 0
#include <stdlib.h>
#include <string.h>
#include "meme-ut.h"
#include "meme.h"
#include "em.h"
#include "log_erfc.h"
#include "fisher_exact.h"
#include "binomial.h"
#include "bates.h"
#include "llr.h"
#include "pssm-distr.h"
#include "ranksum_test.h"
#include "logodds.h"
#include "logs.h"
#include "alphabet.h"
#include "array.h"

/* Not declared in any header. */
extern double log_fact(int N);
extern double log_binomial_coeff(int N, int k);
extern int int_compare(const void *v1, const void *v2);
extern RSR_T *allocate_ranksum_result();
extern double *llr_distr(int A, ARRAY_T *dd, int N, int desired_range,
	double frac, double *alpha, int *offset, int *range);
extern double *sum_distr(double *d1, int r1, double *d2, int r2, int *r_sum);

#define LN2 0.69314718055994530942

/* create_model leaves pal (and other fields) uninitialized. */
static MODEL *ut_new_model(MOTYPE mtype, bool invcomp, int w, ALPH_T *alph) {
	MODEL *m = create_model(mtype, invcomp, w, alph, Classic);
	m->pal = false;
	m->w = w;
	m->lambda = 0.5;
	m->psites = 2;
	return m;
}


/* ------------------------------------------------------------------ */
/* log_erfc                                                            */
/* ------------------------------------------------------------------ */

/* erfc(0) = 1, so log_erfc(0) = 0; log_erfc is strictly decreasing. */
START_TEST(test_log_erfc_at_zero) {
	MEME_UT_ASSERT_NEAR(log_erfc(0.0), 0.0, 1e-15);
	ck_assert(log_erfc(1.0) < log_erfc(0.5));
	ck_assert(log_erfc(9.0) < log_erfc(7.0));
}
END_TEST

/* Asymptotic series erfc(x) ~ exp(-x^2)/(x sqrt(pi)) (1 - 1/(2x^2)), x = 10:
 * ln = -100 - ln(10 sqrt(pi)) + ln(0.995) = -102.8803... by hand. */
START_TEST(test_log_erfc_large_x) {
	double want = -100.0 - log(10.0 * sqrt(M_PI)) + log(1.0 - 0.005);
	MEME_UT_ASSERT_NEAR(log_erfc(10.0), want, 1e-3);
}
END_TEST

/* Tabulated erfc values: erfc(1) = 1 - erf(1) with erf(1) = 0.8427007929497149,
 * erfc(-1) = 1 + erf(1); erfc(10) = 2.0884875837625447e-45 and
 * erfc(20) = 5.395865611607901e-176 take the x > 8 branch. */
START_TEST(test_log_erfc_known_values) {
	MEME_UT_ASSERT_NEAR(log_erfc(1.0), log(1.0 - 0.8427007929497149), 1e-12);
	MEME_UT_ASSERT_NEAR(log_erfc(-1.0), log(1.0 + 0.8427007929497149), 1e-12);
	MEME_UT_ASSERT_NEAR(log_erfc(10.0), log(2.0884875837625447e-45), 1e-9);
	MEME_UT_ASSERT_NEAR(log_erfc(20.0), log(5.395865611607901e-176), 1e-9);
}
END_TEST

/* The two branches (libm erfc below, rational approximation above) must agree
 * across the switch at x = 8. */
START_TEST(test_log_erfc_branch_continuity) {
	double below = log_erfc(8.0);
	double above = log_erfc(8.0 + 1e-6);
	/* d/dx ln erfc(x) ~ -2x - 1/x, so the step is about 16.1 * 1e-6 */
	MEME_UT_ASSERT_NEAR(below - above, (2.0 * 8.0 + 1.0 / 8.0) * 1e-6, 1e-8);
}
END_TEST

/* ------------------------------------------------------------------ */
/* bates                                                               */
/* ------------------------------------------------------------------ */

/* w=2, slen=10: w+slen even so a=0; b=int(4.5)=4; mu=2.
 * dtc = mu gives z = 0 and Pr = 0.5. */
START_TEST(test_dtc_log_pv_at_mean) {
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(2.0, 12.0, 2, 10), log(0.5), 1e-12);
}
END_TEST

/* wN=12: sd = sqrt(16/144) = 1/3, so dtc = mu + sd is z = 1 and the
 * probability is the normal CDF at 1, 0.8413447460685429. */
START_TEST(test_dtc_log_pv_one_sd) {
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(2.0 + 1.0 / 3.0, 12.0, 2, 10),
		log(0.8413447460685429), 1e-10);
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(2.0 - 1.0 / 3.0, 12.0, 2, 10),
		log(0.15865525393145707), 1e-10);
}
END_TEST

/* w=3, slen=10: odd sum so a=1, b=int(4.0)=4, mu=2.5; wN=3: sd=sqrt(9/36)=0.5. */
START_TEST(test_dtc_log_pv_odd_parity) {
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(3.0, 3.0, 3, 10),
		log(0.8413447460685429), 1e-10);
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(2.5, 3.0, 3, 10), log(0.5), 1e-12);
}
END_TEST

/* wN = 0 uses sd = 100: dtc = mu - 100 is z = -1. */
START_TEST(test_dtc_log_pv_zero_weight) {
	MEME_UT_ASSERT_NEAR(get_dtc_log_pv(2.0 - 100.0, 0.0, 2, 10),
		log(0.15865525393145707), 1e-10);
}
END_TEST

/* ------------------------------------------------------------------ */
/* binomial                                                            */
/* ------------------------------------------------------------------ */

/* I_x(1,1) = x, I_x(2,1) = x^2, I_x(1,2) = 1 - (1-x)^2, I_x(1,b) = 1-(1-x)^b.
 * x values on both sides of the (a+1)/(a+b+2) switch. betacf stops at
 * relative change 3e-7, hence the tolerance. */
START_TEST(test_log_betai_closed_forms) {
	MEME_UT_ASSERT_NEAR(log_betai(1, 1, 0.3), log(0.3), 1e-5);
	MEME_UT_ASSERT_NEAR(log_betai(1, 1, 0.7), log(0.7), 1e-5);
	MEME_UT_ASSERT_NEAR(log_betai(2, 1, 0.3), log(0.09), 1e-5);
	MEME_UT_ASSERT_NEAR(log_betai(2, 1, 0.9), log(0.81), 1e-5);
	MEME_UT_ASSERT_NEAR(log_betai(1, 2, 0.2), log(1.0 - 0.8 * 0.8), 1e-5);
	MEME_UT_ASSERT_NEAR(log_betai(1, 3, 0.8), log(1.0 - 0.2 * 0.2 * 0.2), 1e-5);
}
END_TEST

/* Symmetry I_x(a,b) = 1 - I_{1-x}(b,a) and a value from the binomial tail:
 * Pr(Bin(4, 0.5) >= 3) = I_{0.5}(3, 2) = 5/16. */
START_TEST(test_log_betai_symmetry_and_binomial_tail) {
	double x = 0.35, a = 2.5, b = 4.0;
	double lhs = exp(log_betai(a, b, x));
	double rhs = 1.0 - exp(log_betai(b, a, 1.0 - x));
	MEME_UT_ASSERT_NEAR(lhs, rhs, 1e-5);
	MEME_UT_ASSERT_NEAR(exp(log_betai(3, 2, 0.5)), 5.0 / 16.0, 1e-5);
}
END_TEST

/* ------------------------------------------------------------------ */
/* fisher_exact                                                        */
/* ------------------------------------------------------------------ */

START_TEST(test_log_fact_small_and_cached) {
	MEME_UT_ASSERT_NEAR(log_fact(0), 0.0, 1e-15);
	MEME_UT_ASSERT_NEAR(log_fact(1), 0.0, 1e-15);
	MEME_UT_ASSERT_NEAR(log_fact(5), log(120.0), 1e-12);
	/* second call takes the cached path */
	MEME_UT_ASSERT_NEAR(log_fact(5), log(120.0), 1e-12);
	MEME_UT_ASSERT_NEAR(log_fact(10), log(3628800.0), 1e-12);
}
END_TEST

/* ln(100!) = 363.73937555556347 (tabulated). 2000000 is above the
 * 1000000-entry cache: Stirling gives ln(n!) = n ln n - n + 0.5 ln(2 pi n) + 1/(12 n). */
START_TEST(test_log_fact_large) {
	double n = 2000000.0;
	MEME_UT_ASSERT_NEAR(log_fact(100), 363.73937555556347, 1e-9);
	MEME_UT_ASSERT_NEAR(log_fact(2000000),
		n * log(n) - n + 0.5 * log(2.0 * M_PI * n) + 1.0 / (12.0 * n), 1e-6);
}
END_TEST

START_TEST(test_log_binomial_coeff_values) {
	MEME_UT_ASSERT_NEAR(log_binomial_coeff(10, 3), log(120.0), 1e-12);
	MEME_UT_ASSERT_NEAR(log_binomial_coeff(52, 5), log(2598960.0), 1e-10);
	MEME_UT_ASSERT_NEAR(log_binomial_coeff(7, 0), 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(log_binomial_coeff(7, 7), 0.0, 1e-12);
}
END_TEST

/* Hypergeometric upper tails, population 6 (3 positive, 3 negative), 3 draws:
 * Pr(X>=3) = 1/20, Pr(X>=2) = (9+1)/20, Pr(X>=1) = 19/20, Pr(X>=0) = 1. */
START_TEST(test_fet_pvalue_small_table) {
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(3, 3, 0, 3, false), log(1.0 / 20.0), 1e-12);
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(2, 3, 1, 3, false), log(10.0 / 20.0), 1e-12);
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(1, 3, 2, 3, false), log(19.0 / 20.0), 1e-12);
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(0, 3, 3, 3, false), 0.0, 1e-12);
}
END_TEST

/* Population 10 (5/5), 5 draws, Pr(X>=4) = (5*5 + 1)/252. */
START_TEST(test_fet_pvalue_larger_table) {
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(4, 5, 1, 5, false), log(26.0 / 252.0), 1e-12);
}
END_TEST

/* fast=true returns log(1) when p*N < n*P (enrichment below expectation). */
START_TEST(test_fet_pvalue_fast_shortcut) {
	/* p=1,n=2,P=3,N=3: 1*3 < 2*3, so the shortcut gives p-value 1 */
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(1, 3, 2, 3, true), 0.0, 1e-15);
	/* the exact p-value is 19/20, so the shortcut differs from fast=false */
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(1, 3, 2, 3, false), log(19.0 / 20.0), 1e-12);
	/* no shortcut when p*N >= n*P: same answer as fast=false */
	MEME_UT_ASSERT_NEAR(getLogFETPvalue(2, 3, 1, 3, true), log(10.0 / 20.0), 1e-12);
}
END_TEST

/* ------------------------------------------------------------------ */
/* ranksum                                                             */
/* ------------------------------------------------------------------ */

START_TEST(test_allocate_ranksum_result_defaults) {
	RSR_T *r = allocate_ranksum_result();
	MEME_UT_ASSERT_NEAR(RSR_get_u(r), 0.0, 0);
	ck_assert(isinf(RSR_get_log_p_left(r)) && RSR_get_log_p_left(r) < 0);
	ck_assert(isinf(RSR_get_log_p_right(r)) && RSR_get_log_p_right(r) < 0);
	ck_assert(isinf(RSR_get_log_p_twotailed(r)) && RSR_get_log_p_twotailed(r) < 0);
	destroy_rsr(r);
}
END_TEST

/* n=6, na=3, positives hold the best ranks (sum 6+5+4 = 15 in this
 * convention): U = ta_max - ta_obs = 15 - 15 = 0, ta_null = 10.5,
 * sd = sqrt(3*3*7/12), z = (4.5 - 0.5)/sd with continuity correction.
 * The right tail is 1 - Phi(z), computed here with libm erfc. */
START_TEST(test_ranksum_from_stats_positives_on_top) {
	double sd = sqrt(3.0 * 3.0 * 7.0 / 12.0);
	double z = (15.0 - 10.5 - 0.5) / sd;
	double pr = 0.5 * erfc(z / sqrt(2.0));
	RSR_T *r = ranksum_from_stats(6, 3, 15.0);
	MEME_UT_ASSERT_NEAR(RSR_get_u(r), 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_right(r), log(pr), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_left(r), log(1.0 - pr), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_onetailed(r), log(pr), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_twotailed(r), log(2.0 * pr), 1e-9);
	destroy_rsr(r);
}
END_TEST

/* Mirror image: positives hold ranks 1+2+3 = 6, U = 15 - 6 = 9, left tail small. */
START_TEST(test_ranksum_from_stats_positives_at_bottom) {
	double sd = sqrt(3.0 * 3.0 * 7.0 / 12.0);
	double z = (15.0 - 10.5 - 0.5) / sd;
	double pl = 0.5 * erfc(z / sqrt(2.0));
	RSR_T *r = ranksum_from_stats(6, 3, 6.0);
	MEME_UT_ASSERT_NEAR(RSR_get_u(r), 9.0, 1e-12);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_left(r), log(pl), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_right(r), log(1.0 - pl), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_twotailed(r), log(2.0 * pl), 1e-9);
	destroy_rsr(r);
}
END_TEST

/* Rank sum equal to its null mean (n=10, na=4: ta_null = 22): U = ta_max - ta_null
 * = 34 - 22 = 12 (ta_max = 4*6 + 10). Only the continuity correction moves
 * z off zero: z = 0.5/sd with sd = sqrt(4*6*11/12), on both sides. The two
 * sides tie, so the left tail is the small one and the right is its complement. */
START_TEST(test_ranksum_from_stats_null_case) {
	double sd = sqrt(4.0 * 6.0 * 11.0 / 12.0);
	double pl = 0.5 * erfc((0.5 / sd) / sqrt(2.0));
	RSR_T *r = ranksum_from_stats(10, 4, 22.0);
	MEME_UT_ASSERT_NEAR(RSR_get_u(r), 12.0, 1e-12);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_left(r), log(pl), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_right(r), log(1.0 - pl), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_onetailed(r), log(pl), 1e-9);
	MEME_UT_ASSERT_NEAR(RSR_get_log_p_twotailed(r), log(2.0 * pl), 1e-9);
	destroy_rsr(r);
}
END_TEST

/* ------------------------------------------------------------------ */
/* logodds                                                             */
/* ------------------------------------------------------------------ */

/* Fill an LO with a w x alen matrix; only the fields these functions use. */
static LO *ut_make_lo(int w, int alen, const double *vals) {
	LO *lo = (LO *) calloc(1, sizeof(LO));
	int i, j;
	lo->w = w;
	lo->alen = alen;
	lo->logodds = (double **) malloc(w * sizeof(double *));
	for (i = 0; i < w; i++) {
		lo->logodds[i] = (double *) malloc(alen * sizeof(double));
		for (j = 0; j < alen; j++) lo->logodds[i][j] = vals[i * alen + j];
	}
	return lo;
}

static void ut_free_lo(LO *lo, int nrows2) {
	int i;
	for (i = 0; i < lo->w; i++) free(lo->logodds[i]);
	free(lo->logodds);
	if (lo->logodds2) {
		for (i = 0; i < nrows2; i++) free(lo->logodds2[i]);
		free(lo->logodds2);
	}
	free(lo);
}

/* w=3 (odd), alen=2: rows (w+1)/2 = 2, columns (alen+1)^2+1 = 10, entry for the
 * letter pair (j,k) at j*(alen+1)+k, with k = alen the blank character.
 * Row 0 pairs motif columns 0 and 1; row 1 holds column 2 alone. */
START_TEST(test_make_double_lo_odd_width) {
	const double v[6] = {1.0, 2.0, 10.0, 20.0, 100.0, 200.0};
	LO *lo = ut_make_lo(3, 2, v);
	LO *los[1];
	los[0] = lo;
	make_double_lo(los, 1);
	ck_assert(lo->logodds2 != NULL);
	/* pair (A,A): col0[A] + col1[A] = 1 + 10 */
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][0 * 3 + 0], 11.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][0 * 3 + 1], 21.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][1 * 3 + 0], 12.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][1 * 3 + 1], 22.0, 1e-12);
	/* blank second letter: only the first column counts */
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][0 * 3 + 2], 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[0][1 * 3 + 2], 2.0, 1e-12);
	/* last (unpaired) motif column: its own score whatever the next letter is */
	MEME_UT_ASSERT_NEAR(lo->logodds2[1][0 * 3 + 0], 100.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[1][0 * 3 + 1], 100.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[1][0 * 3 + 2], 100.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds2[1][1 * 3 + 1], 200.0, 1e-12);
	ut_free_lo(lo, 2);
}
END_TEST

START_TEST(test_make_double_lo_even_width_two_motifs) {
	const double v1[4] = {1.0, 2.0, 3.0, 4.0};
	const double v2[2] = {5.0, 7.0};
	LO *los[2];
	los[0] = ut_make_lo(2, 2, v1);
	los[1] = ut_make_lo(1, 2, v2);
	make_double_lo(los, 2);
	/* w=2: one row, pair (1,0) = col0[1] + col1[0] = 2 + 3 */
	MEME_UT_ASSERT_NEAR(los[0]->logodds2[0][1 * 3 + 0], 5.0, 1e-12);
	MEME_UT_ASSERT_NEAR(los[0]->logodds2[0][1 * 3 + 1], 6.0, 1e-12);
	/* w=1: the single column is the last one: score alone */
	MEME_UT_ASSERT_NEAR(los[1]->logodds2[0][1 * 3 + 0], 7.0, 1e-12);
	MEME_UT_ASSERT_NEAR(los[1]->logodds2[0][0 * 3 + 1], 5.0, 1e-12);
	ut_free_lo(los[0], 1);
	ut_free_lo(los[1], 1);
}
END_TEST

/* min -1, max 3, range 100: scale = 100/4 = 25, offset = -1, entries become
 * NINT((x + 1) * 25): -1 -> 0, 0 -> 25, 1 -> 50, 3 -> 100. */
START_TEST(test_scale_lo_basic) {
	const double v[4] = {-1.0, 3.0, 0.0, 1.0};
	LO *lo = ut_make_lo(2, 2, v);
	LO *los[1];
	los[0] = lo;
	scale_lo(los, 1, 100);
	MEME_UT_ASSERT_NEAR(lo->scale, 25.0, 1e-9);
	MEME_UT_ASSERT_NEAR(lo->offset, -1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo->logodds[0][0], 0.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[0][1], 100.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[1][0], 25.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[1][1], 50.0, 0);
	/* the bit score is recovered by scaled/scale + w*offset */
	MEME_UT_ASSERT_NEAR(scaled_to_bit(lo->logodds[1][1], 1, lo->scale, lo->offset), 1.0, 1e-9);
	ut_free_lo(lo, 0);
}
END_TEST

/* Rounding is to the nearest integer: min -1, max 2, range 10, scale 10/3. */
START_TEST(test_scale_lo_rounds_to_nearest) {
	const double v[3] = {-1.0, 0.0, 2.0};
	LO *lo = ut_make_lo(1, 3, v);
	LO *los[1];
	los[0] = lo;
	scale_lo(los, 1, 10);
	/* 0 -> (0+1)*10/3 = 3.33 -> 3 ; 2 -> 10 ; -1 -> 0 */
	MEME_UT_ASSERT_NEAR(lo->logodds[0][0], 0.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[0][1], 3.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[0][2], 10.0, 0);
	ut_free_lo(lo, 0);
}
END_TEST

/* A matrix with no information (all entries equal) gets scale 0 and is left alone. */
START_TEST(test_scale_lo_constant_matrix) {
	const double v[4] = {0.5, 0.5, 0.5, 0.5};
	LO *lo = ut_make_lo(2, 2, v);
	LO *los[1];
	los[0] = lo;
	scale_lo(los, 1, 100);
	MEME_UT_ASSERT_NEAR(lo->scale, 0.0, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[0][0], 0.5, 0);
	MEME_UT_ASSERT_NEAR(lo->logodds[1][1], 0.5, 0);
	ut_free_lo(lo, 0);
}
END_TEST

/* ------------------------------------------------------------------ */
/* pssm-distr                                                          */
/* ------------------------------------------------------------------ */

static ARRAY_T *ut_array(int n, const double *v) {
	int i;
	ARRAY_T *a = allocate_array(n);
	for (i = 0; i < n; i++) set_array_item(i, v[i], a);
	return a;
}

/* w=2, alen=2, range=2, Pr = (0.3, 0.7); column 0 scores (0, 2), column 1
 * scores (1, 0). Score 0 = (A,B): .3*.7 ... enumerated by hand:
 *   (A,A)=0+1=1: .09   (A,B)=0+0=0: .21
 *   (B,A)=2+1=3: .21   (B,B)=2+0=2: .49 */
START_TEST(test_calc_pssm_pdf_by_hand) {
	double r0[2] = {0, 2}, r1[2] = {1, 0};
	double *pssm[2];
	double bgv[2] = {0.3, 0.7};
	ARRAY_T *bg = ut_array(2, bgv);
	double *pdf;
	pssm[0] = r0; pssm[1] = r1;
	pdf = calc_pssm_pdf(2, 2, 2, pssm, bg);
	ck_assert(pdf != NULL);
	MEME_UT_ASSERT_NEAR(pdf[0], 0.21, 1e-12);
	MEME_UT_ASSERT_NEAR(pdf[1], 0.09, 1e-12);
	MEME_UT_ASSERT_NEAR(pdf[2], 0.49, 1e-12);
	MEME_UT_ASSERT_NEAR(pdf[3], 0.21, 1e-12);
	MEME_UT_ASSERT_NEAR(pdf[4], 0.0, 1e-12);
	free(pdf);
	free_array(bg);
}
END_TEST

/* Same matrix: Pr(score >= x) = 1, .79, .70, .21, 0 for x = 0..4. */
START_TEST(test_calc_pssm_cdf_by_hand) {
	double r0[2] = {0, 2}, r1[2] = {1, 0};
	double *pssm[2];
	double bgv[2] = {0.3, 0.7};
	ARRAY_T *bg = ut_array(2, bgv);
	double *cdf;
	pssm[0] = r0; pssm[1] = r1;
	cdf = calc_pssm_cdf(2, 2, 2, pssm, bg);
	ck_assert(cdf != NULL);
	MEME_UT_ASSERT_NEAR(cdf[0], 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(cdf[1], 0.79, 1e-12);
	MEME_UT_ASSERT_NEAR(cdf[2], 0.70, 1e-12);
	MEME_UT_ASSERT_NEAR(cdf[3], 0.21, 1e-12);
	MEME_UT_ASSERT_NEAR(cdf[4], 0.0, 1e-12);
	free(cdf);
	free_array(bg);
}
END_TEST

/* A 4-letter column with scores 0..3 under a uniform background and w=3:
 * the pdf is the 3-fold convolution of the uniform distribution on {0,1,2,3},
 * summing to 1, mean 4.5 and variance 3*1.25. */
START_TEST(test_calc_pssm_pdf_uniform_convolution) {
	double r[4] = {0, 1, 2, 3};
	double *pssm[3];
	double bgv[4] = {0.25, 0.25, 0.25, 0.25};
	ARRAY_T *bg = ut_array(4, bgv);
	double *pdf;
	double total = 0, mean = 0, var = 0;
	int s;
	pssm[0] = r; pssm[1] = r; pssm[2] = r;
	pdf = calc_pssm_pdf(3, 4, 3, pssm, bg);
	ck_assert(pdf != NULL);
	for (s = 0; s <= 9; s++) { total += pdf[s]; mean += s * pdf[s]; }
	for (s = 0; s <= 9; s++) var += (s - mean) * (s - mean) * pdf[s];
	MEME_UT_ASSERT_NEAR(total, 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(mean, 4.5, 1e-12);
	MEME_UT_ASSERT_NEAR(var, 3.75, 1e-12);
	MEME_UT_ASSERT_NEAR(pdf[0], 1.0 / 64.0, 1e-15);
	MEME_UT_ASSERT_NEAR(pdf[3], 10.0 / 64.0, 1e-15);
	free(pdf);
	free_array(bg);
}
END_TEST

/* ------------------------------------------------------------------ */
/* likelihood                                                          */
/* ------------------------------------------------------------------ */

START_TEST(test_log_comb_values) {
	MEME_UT_ASSERT_NEAR(log_comb(5, 2), log(10.0), 1e-12);
	MEME_UT_ASSERT_NEAR(log_comb(6, 3), log(20.0), 1e-12);
	/* n > m - n exercises the swapped big/little branch */
	MEME_UT_ASSERT_NEAR(log_comb(10, 7), log(120.0), 1e-12);
	MEME_UT_ASSERT_NEAR(log_comb(10, 3), log(120.0), 1e-12);
	MEME_UT_ASSERT_NEAR(log_comb(10, 0), 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(log_comb(10, 10), 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(log_comb(30, 15), log(155117520.0), 1e-9);
}
END_TEST

/* Product of n uniforms U: Pr(prod <= k) = k * sum_{i<n} (-ln k)^i / i!.
 * n=1: k; n=2: k(1 - ln k); n=3: k(1 - ln k + (ln k)^2 / 2). */
START_TEST(test_log_qfast_closed_forms) {
	double logk = log(0.5);
	MEME_UT_ASSERT_NEAR(log_qfast(0, logk), 0.0, 0);
	MEME_UT_ASSERT_NEAR(log_qfast(1, logk), logk, 1e-12);
	MEME_UT_ASSERT_NEAR(log_qfast(2, logk), log(0.5 * (1.0 - logk)), 1e-12);
	MEME_UT_ASSERT_NEAR(log_qfast(3, logk),
		log(0.5 * (1.0 - logk + logk * logk / 2.0)), 1e-12);
	/* k = 1 (logk = 0) is certain for every n */
	MEME_UT_ASSERT_NEAR(log_qfast(4, 0.0), 0.0, 1e-12);
}
END_TEST

START_TEST(test_int_compare_orders_decreasing) {
	int a = 3, b = 7, c = 3;
	int arr[5] = {2, 9, 4, 9, 1};
	int i;
	ck_assert(int_compare(&a, &b) > 0);
	ck_assert(int_compare(&b, &a) < 0);
	ck_assert(int_compare(&a, &c) == 0);
	qsort(arr, 5, sizeof(int), int_compare);
	for (i = 1; i < 5; i++) ck_assert(arr[i - 1] >= arr[i]);
	ck_assert_int_eq(arr[0], 9);
	ck_assert_int_eq(arr[4], 1);
}
END_TEST

/* ------------------------------------------------------------------ */
/* dataset / model fixtures (DNA)                                      */
/* ------------------------------------------------------------------ */

/* get_log_nalign caches the sorted sequence lengths in a static the first time
 * it is called, so every test that reaches it must use these three lengths. */
static const int UT_LENS[3] = {6, 10, 8};

static DATASET *ut_len_dataset(void) {
	DATASET *d = (DATASET *) calloc(1, sizeof(DATASET));
	int i;
	d->alph = alph_dna();
	d->n_samples = 3;
	d->n_group[0] = 3;
	d->samples = (SAMPLE **) calloc(3, sizeof(SAMPLE *));
	for (i = 0; i < 3; i++) {
		d->samples[i] = (SAMPLE *) calloc(1, sizeof(SAMPLE));
		d->samples[i]->length = UT_LENS[i];
	}
	d->back = allocate_array(5);
	for (i = 0; i < 4; i++) set_array_item(i, 0.25, d->back);
	set_array_item(4, 1.0, d->back);
	d->objfun = Classic;
	return d;
}

static void ut_free_len_dataset(DATASET *d) {
	int i;
	for (i = 0; i < 3; i++) free(d->samples[i]);
	free(d->samples);
	free_array(d->back);
	alph_release(d->alph);
	free(d);
}

/* Sorted lengths are 10, 8, 6. w=3: windows 8, 6, 4.
 * Oops/Zoops, N=2 of 3 sequences: 8 * 6 * C(3,2) = 144. */
START_TEST(test_get_log_nalign_oops_zoops) {
	DATASET *d = ut_len_dataset();
	MEME_UT_ASSERT_NEAR(get_log_nalign(Oops, 3, 2, false, d), log(144.0), 1e-12);
	MEME_UT_ASSERT_NEAR(get_log_nalign(Zoops, 3, 2, false, d), log(144.0), 1e-12);
	/* both strands double each of the N sites: 2^2 more */
	MEME_UT_ASSERT_NEAR(get_log_nalign(Oops, 3, 2, true, d), log(576.0), 1e-12);
	/* N = number of sequences: no combination term, 8 * 6 * 4 */
	MEME_UT_ASSERT_NEAR(get_log_nalign(Oops, 3, 3, false, d), log(192.0), 1e-12);
	/* N=1 */
	MEME_UT_ASSERT_NEAR(get_log_nalign(Zoops, 3, 1, false, d), log(8.0 * 3.0), 1e-12);
	ut_free_len_dataset(d);
}
END_TEST

/* w longer than the N-th longest sequence cannot be aligned. */
START_TEST(test_get_log_nalign_impossible_width) {
	DATASET *d = ut_len_dataset();
	double v = get_log_nalign(Oops, 7, 3, false, d);
	ck_assert(isinf(v) && v > 0);
	/* the same width is fine for the two longest sequences (10 and 8) */
	MEME_UT_ASSERT_NEAR(get_log_nalign(Oops, 7, 2, false, d),
		log(4.0 * 2.0 * 3.0), 1e-12);
	ut_free_len_dataset(d);
}
END_TEST

/* TCM: t = number of starts = sum(len - w + 1). With w=2, t = 9+7+5 = 21; the
 * count for N sites is the number of N-subsets of the starts, C(21, N):
 * N=1 gives 21 and N=2 gives 210. The function truncates (t-i)*f/(i+1) with
 * integer division, which is exact only when i+1 divides it, as here (t=21);
 * other t give a smaller count than C(t,N), see bugs-em_stats.md bug 2. */
START_TEST(test_get_log_nalign_tcm) {
	DATASET *d = ut_len_dataset();
	MEME_UT_ASSERT_NEAR(get_log_nalign(Tcm, 2, 1, false, d), log(21.0), 1e-12);
	MEME_UT_ASSERT_NEAR(get_log_nalign(Tcm, 2, 2, false, d), log(210.0), 1e-12);
	/* more sites than starts: impossible */
	ck_assert(isinf(get_log_nalign(Tcm, 2, 22, false, d)));
	ut_free_len_dataset(d);
}
END_TEST

START_TEST(test_get_log_sig_classic) {
	DATASET *d = ut_len_dataset();
	double score = 2.0;
	/* N = 0: p-value only; w=3: ln(q) = -2 + ln(1 + 2 + 2) */
	double pv = -score + log(1.0 + score + score * score / 2.0);
	MEME_UT_ASSERT_NEAR(get_log_sig(score, Oops, 3, 2.0, 0, false, false, d), pv, 1e-12);
	/* N = 2: E-value adds the number of alignments, 144 */
	MEME_UT_ASSERT_NEAR(get_log_sig(score, Oops, 3, 2.0, 2, false, false, d),
		pv + log(144.0), 1e-12);
	/* inverted complement strand doubles the sites unless the motif is palindromic */
	MEME_UT_ASSERT_NEAR(get_log_sig(score, Oops, 3, 2.0, 2, true, false, d),
		pv + log(576.0), 1e-12);
	MEME_UT_ASSERT_NEAR(get_log_sig(score, Oops, 3, 2.0, 2, true, true, d),
		pv + log(144.0), 1e-12);
	ut_free_len_dataset(d);
}
END_TEST

/* Objective functions other than Classic and NC use -score as the log p-value
 * and never add the number of alignments. */
START_TEST(test_get_log_sig_other_objfun) {
	DATASET *d = ut_len_dataset();
	d->objfun = DE;
	MEME_UT_ASSERT_NEAR(get_log_sig(7.5, Oops, 3, 2.0, 2, false, false, d), -7.5, 1e-12);
	d->objfun = NZ;
	MEME_UT_ASSERT_NEAR(get_log_sig(1.25, Zoops, 3, 2.0, 0, false, false, d), -1.25, 1e-12);
	ut_free_len_dataset(d);
}
END_TEST

/* NC with fewer than 2 (weighted) sites: p-value 1, so log p = 0. */
START_TEST(test_get_log_sig_nc_single_site) {
	DATASET *d = ut_len_dataset();
	d->objfun = NC;
	MEME_UT_ASSERT_NEAR(get_log_sig(4.0, Oops, 3, 1.0, 0, false, false, d), 0.0, 1e-12);
	ut_free_len_dataset(d);
}
END_TEST

/* Columns: (1,0,0,0) and (.5,.5,0,0) under a uniform background, N = 10.
 * Relative entropy per column in bits: log2(4) = 2 and log2(2) = 1.
 * LLR = N (ln 4 + ln 2) = 10 ln 8; mean relative entropy 1.5;
 * IC = (2 - H) per column with H = 0 and 1, so 3. */
START_TEST(test_calc_entropy_uniform_background) {
	DATASET *d = ut_len_dataset();
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	m->nsites_dis = 10;
	m->obs[0][0] = 1.0; m->obs[0][1] = 0.0; m->obs[0][2] = 0.0; m->obs[0][3] = 0.0;
	m->obs[1][0] = 0.5; m->obs[1][1] = 0.5; m->obs[1][2] = 0.0; m->obs[1][3] = 0.0;
	calc_entropy(m, d);
	MEME_UT_ASSERT_NEAR(m->rentropy[0], 2.0, 1e-9);
	MEME_UT_ASSERT_NEAR(m->rentropy[1], 1.0, 1e-9);
	MEME_UT_ASSERT_NEAR(m->llr, 10.0 * log(8.0), 1e-9);
	MEME_UT_ASSERT_NEAR(m->rel, 1.5, 1e-9);
	MEME_UT_ASSERT_NEAR(m->ic, 3.0, 1e-9);
	free_2array(m->theta, 3);
	free_2array(m->logtheta, 3);
	free_2array(m->logtheta_rc, 3);
	free_2array(m->obs, 3);
	free(m);
	ut_free_len_dataset(d);
}
END_TEST

/* Background (.4,.1,.1,.4), column (0,.5,.5,0): sum f ln(f/p) = ln(5) nats,
 * log2(5) bits; IC does not depend on the background: 2 - 1 = 1. */
START_TEST(test_calc_entropy_skewed_background) {
	DATASET *d = ut_len_dataset();
	MODEL *m = ut_new_model(Oops, false, 1, d->alph);
	m->nsites_dis = 4;
	set_array_item(0, 0.4, d->back); set_array_item(1, 0.1, d->back);
	set_array_item(2, 0.1, d->back); set_array_item(3, 0.4, d->back);
	m->obs[0][0] = 0.0; m->obs[0][1] = 0.5; m->obs[0][2] = 0.5; m->obs[0][3] = 0.0;
	calc_entropy(m, d);
	MEME_UT_ASSERT_NEAR(m->rentropy[0], log(5.0) / LN2, 1e-9);
	MEME_UT_ASSERT_NEAR(m->llr, 4.0 * log(5.0), 1e-9);
	MEME_UT_ASSERT_NEAR(m->rel, log(5.0) / LN2, 1e-9);
	MEME_UT_ASSERT_NEAR(m->ic, 1.0, 1e-9);
	free_2array(m->theta, 2);
	free_2array(m->logtheta, 2);
	free_2array(m->logtheta_rc, 2);
	free_2array(m->obs, 2);
	free(m);
	ut_free_len_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* llr                                                                 */
/* ------------------------------------------------------------------ */

/* Exact distribution of the scaled LLR by enumerating all count vectors:
 * for counts n_i of letter i in N draws, I = sum_i NINT(alpha n_i ln(n_i/(N p_i)))
 * with probability N!/prod n_i! prod p_i^n_i. ref[] is indexed by I - lo. */
typedef struct {
	int A, N, lo;
	double alpha;
	const double *p;
	double *ref;
	int size;
	int counts[8];
} UT_BRUTE;

static void ut_brute_rec(UT_BRUTE *b, int i, int left) {
	int k;
	if (i == b->A - 1) {
		b->counts[i] = left;
		double lp = lgamma(b->N + 1.0);
		int I = 0, a;
		for (a = 0; a < b->A; a++) {
			int n = b->counts[a];
			lp += n * log(b->p[a]) - lgamma(n + 1.0);
			if (n) I += NINT(b->alpha * n * log(n / (b->N * b->p[a])));
		}
		b->ref[I - b->lo] += exp(lp);
		return;
	}
	for (k = 0; k <= left; k++) {
		b->counts[i] = k;
		ut_brute_rec(b, i + 1, left - k);
	}
}

static void ut_check_llr_distr(int A, const double *pv, int N, int range) {
	ARRAY_T *dd = ut_array(A, pv);
	double alpha;
	int offset, rng, i;
	double *prob;
	UT_BRUTE b;
	double min_p = 1.0, total = 0, sum_ref = 0;
	double maxv;
	init_log(); init_exp();
	for (i = 0; i < A; i++) if (pv[i] < min_p) min_p = pv[i];
	maxv = NINT(-N * log(min_p));
	b.A = A; b.N = N; b.p = pv; b.alpha = range / maxv;
	b.lo = -2 * range * N; b.size = 4 * range * N + 1;
	b.ref = (double *) calloc(b.size, sizeof(double));
	ut_brute_rec(&b, 0, N);
	prob = llr_distr(A, dd, N, range, 1.0, &alpha, &offset, &rng);
	MEME_UT_ASSERT_NEAR(alpha, b.alpha, 1e-12);
	for (i = 0; i <= rng; i++) {
		double want = b.ref[offset + i - b.lo];
		double got = prob[i] <= LOGZERO ? 0.0 : exp(prob[i]);
		MEME_UT_ASSERT_NEAR(got, want, 1e-6);
		total += got;
	}
	for (i = 0; i < b.size; i++) sum_ref += b.ref[i];
	MEME_UT_ASSERT_NEAR(total, 1.0, 1e-6);
	MEME_UT_ASSERT_NEAR(sum_ref, 1.0, 1e-9);
	/* the range runs from the smallest to the largest reachable value */
	ck_assert(b.ref[offset - b.lo] > 0.0);
	ck_assert(b.ref[offset + rng - b.lo] > 0.0);
	free(b.ref);
	free(prob);
	free_array(dd);
}

/* N=2 draws from (.5,.5): the outcomes (1,1) (prob .5, LLR 0) and (2,0),(0,2)
 * (prob .5, LLR 2 ln 2 = 1.386); max = NINT(2 ln 2) = 1 so alpha = 100 and the
 * scaled value of the second outcome is NINT(100 * 2 ln 2) = 139. */
START_TEST(test_llr_distr_two_letters_by_hand) {
	double pv[2] = {0.5, 0.5};
	ARRAY_T *dd = ut_array(2, pv);
	double alpha;
	int offset, range, i;
	double *prob;
	init_log(); init_exp();
	prob = llr_distr(2, dd, 2, 100, 1.0, &alpha, &offset, &range);
	MEME_UT_ASSERT_NEAR(alpha, 100.0, 1e-12);
	ck_assert_int_eq(offset, 0);
	ck_assert_int_eq(range, 139);
	MEME_UT_ASSERT_NEAR(exp(prob[0]), 0.5, 1e-6);
	MEME_UT_ASSERT_NEAR(exp(prob[139]), 0.5, 1e-6);
	for (i = 1; i < 139; i++) ck_assert(prob[i] <= LOGZERO);
	free(prob);
	free_array(dd);
}
END_TEST

START_TEST(test_llr_distr_matches_enumeration_three_letters) {
	double pv[3] = {0.5, 0.3, 0.2};
	ut_check_llr_distr(3, pv, 4, 100);
}
END_TEST

START_TEST(test_llr_distr_matches_enumeration_dna) {
	double pv[4] = {0.3, 0.2, 0.2, 0.3};
	ut_check_llr_distr(4, pv, 5, 60);
}
END_TEST

START_TEST(test_llr_distr_matches_enumeration_larger_n) {
	double pv[2] = {0.7, 0.3};
	ut_check_llr_distr(2, pv, 9, 80);
}
END_TEST

/* Log distributions of two independent variables with values {0,1} (each
 * prob .5): the sum is {0,1,2} with probabilities .25, .5, .25. */
START_TEST(test_sum_distr_two_bernoulli) {
	double d1[2], d2[2];
	int r;
	double *s;
	init_log(); init_exp();
	d1[0] = d1[1] = d2[0] = d2[1] = log(0.5);
	s = sum_distr(d1, 1, d2, 1, &r);
	ck_assert_int_eq(r, 2);
	MEME_UT_ASSERT_NEAR(exp(s[0]), 0.25, 1e-6);
	MEME_UT_ASSERT_NEAR(exp(s[1]), 0.5, 1e-6);
	MEME_UT_ASSERT_NEAR(exp(s[2]), 0.25, 1e-6);
	free(s);
}
END_TEST

/* A trailing zero-probability value in the second distribution shrinks the
 * reported range of the sum. */
START_TEST(test_sum_distr_trims_range) {
	double d1[3], d2[2];
	int r;
	double *s;
	init_log(); init_exp();
	d1[0] = log(0.2); d1[1] = log(0.3); d1[2] = log(0.5);
	d2[0] = log(1.0); d2[1] = LOGZERO;
	s = sum_distr(d1, 2, d2, 1, &r);
	ck_assert_int_eq(r, 2);
	MEME_UT_ASSERT_NEAR(exp(s[0]), 0.2, 1e-6);
	MEME_UT_ASSERT_NEAR(exp(s[1]), 0.3, 1e-6);
	MEME_UT_ASSERT_NEAR(exp(s[2]), 0.5, 1e-6);
	ck_assert(s[3] <= LOGZERO);
	free(s);
}
END_TEST

/* A 3-point distribution convolved with a 2-point one, checked entry by entry. */
START_TEST(test_sum_distr_convolution) {
	double d1[3], d2[2];
	double p1[3] = {0.1, 0.6, 0.3}, p2[2] = {0.4, 0.6};
	double want[4];
	int r, i, j;
	double *s;
	init_log(); init_exp();
	for (i = 0; i < 3; i++) d1[i] = log(p1[i]);
	for (i = 0; i < 2; i++) d2[i] = log(p2[i]);
	for (i = 0; i < 4; i++) want[i] = 0;
	for (i = 0; i < 3; i++) for (j = 0; j < 2; j++) want[i + j] += p1[i] * p2[j];
	s = sum_distr(d1, 2, d2, 1, &r);
	ck_assert_int_eq(r, 3);
	for (i = 0; i <= 3; i++) MEME_UT_ASSERT_NEAR(exp(s[i]), want[i], 1e-6);
	free(s);
}
END_TEST

/* Uniform background over two letters, N=2, w=1: P(I=0) = P(I=139) = .5.
 * Between the two non-zero points the log 1-CDF is interpolated linearly:
 * cdf[k] = k/139 ln(.5). The lookup interpolates linearly again, so
 * log p(llr) = alpha*llr/139 * ln(.5) for 0 <= alpha*llr <= 139. */
static ARRAY_T *ut_uniform2(void) {
	double pv[2] = {0.5, 0.5};
	init_log(); init_exp();
	return ut_array(2, pv);
}

START_TEST(test_get_llr_pv_two_sites_one_column) {
	ARRAY_T *back = ut_uniform2();
	MEME_UT_ASSERT_NEAR(get_llr_pv(0.0, 2, 1, 100, 1.0, 2, back), 0.0, 1e-6);
	MEME_UT_ASSERT_NEAR(get_llr_pv(0.5, 2, 1, 100, 1.0, 2, back),
		50.0 / 139.0 * log(0.5), 1e-4);
	MEME_UT_ASSERT_NEAR(get_llr_pv(1.25, 2, 1, 100, 1.0, 2, back),
		125.0 / 139.0 * log(0.5), 1e-4);
	/* below the table: probability 1; above it: the largest value's tail, .5 */
	MEME_UT_ASSERT_NEAR(get_llr_pv(-3.0, 2, 1, 100, 1.0, 2, back), 0.0, 1e-6);
	MEME_UT_ASSERT_NEAR(get_llr_pv(5.0, 2, 1, 100, 1.0, 2, back), log(0.5), 1e-6);
	free_array(back);
}
END_TEST

/* Fewer than two sites: p-value 1. */
START_TEST(test_get_llr_pv_single_site) {
	ARRAY_T *back = ut_uniform2();
	MEME_UT_ASSERT_NEAR(get_llr_pv(3.0, 1, 4, 100, 1.0, 2, back), 0.0, 0);
	MEME_UT_ASSERT_NEAR(get_llr_pv(3.0, 0.5, 4, 100, 1.0, 2, back), 0.0, 0);
	free_array(back);
}
END_TEST

/* Width 2 is the sum of two independent width-1 values: I in {0, 139, 278}
 * with probabilities .25, .5, .25. 1-CDF at 139 is .75 and at 278 is .25. */
START_TEST(test_get_llr_pv_two_columns) {
	ARRAY_T *back = ut_uniform2();
	MEME_UT_ASSERT_NEAR(get_llr_pv(0.0, 2, 2, 100, 1.0, 2, back), 0.0, 1e-6);
	MEME_UT_ASSERT_NEAR(get_llr_pv(1.3899, 2, 2, 100, 1.0, 2, back),
		138.99 / 139.0 * log(0.75), 1e-4);
	MEME_UT_ASSERT_NEAR(get_llr_pv(9.0, 2, 2, 100, 1.0, 2, back), log(0.25), 1e-5);
	/* a smaller width asked afterwards still uses its own table */
	MEME_UT_ASSERT_NEAR(get_llr_pv(9.0, 2, 1, 100, 1.0, 2, back), log(0.5), 1e-6);
	free_array(back);
}
END_TEST

/* A non-integer number of sites is the weighted mean of the two neighbouring
 * integers' log p-values, with weights (n1-n) and (n-n0). */
START_TEST(test_get_llr_pv_fractional_sites) {
	ARRAY_T *back = ut_uniform2();
	double llr = 0.4;
	double at2 = get_llr_pv(llr, 2, 1, 100, 1.0, 2, back);
	double at3 = get_llr_pv(llr, 3, 1, 100, 1.0, 2, back);
	MEME_UT_ASSERT_NEAR(get_llr_pv(llr, 2.25, 1, 100, 1.0, 2, back),
		0.75 * at2 + 0.25 * at3, 1e-9);
	ck_assert(at3 != at2);
	free_array(back);
}
END_TEST

/* Mean LLR for w = 1 = sum p(I) I/alpha. N=2: .5 * 139/100 = 0.695.
 * N=3 draws from (.5,.5): outcomes (2,1)/(1,2) with prob .75 have scaled value
 * NINT(50*2 ln(4/3)) + NINT(50 ln(2/3)) = 29 - 20 = 9, outcomes (3,0)/(0,3)
 * prob .25 have NINT(50*3 ln 2) = 104 (alpha = 100/NINT(3 ln 2) = 50),
 * so the mean is (.75*9 + .25*104)/50 = 0.655. */
START_TEST(test_get_llr_mean_values) {
	ARRAY_T *back = ut_uniform2();
	(void) get_llr_pv(0.0, 2, 1, 100, 1.0, 2, back);
	MEME_UT_ASSERT_NEAR(get_llr_mean(2), 0.695, 1e-6);
	(void) get_llr_pv(0.0, 3, 1, 100, 1.0, 2, back);
	MEME_UT_ASSERT_NEAR(get_llr_mean(3), 0.655, 1e-6);
	free_array(back);
}
END_TEST

/* init_llr_pv_tables builds the tables with LLR_RANGE (200) resolution. These
 * tests use N=4, which no other test builds (a table, once built, keeps the range
 * it was built with). N=4 draws from (.5,.5): max = NINT(4 ln 2) = 3, alpha =
 * 200/3; outcomes (2,2) prob .375 at 0, (3,1) prob .5 at NINT(alpha 3 ln 1.5)
 * + NINT(alpha ln .5) = 81 - 46 = 35, (4,0) prob .125 at NINT(alpha 4 ln 2) = 185.
 * Mean = (.5*35 + .125*185)/alpha = 0.609375. The 1-CDF is .625 at 35 and
 * .125 at 185, interpolated linearly in log between the non-zero points. */
static void ut_check_n4_tables(ARRAY_T *back) {
	double alpha = 200.0 / 3.0;
	double llr = 1.0;
	double I = alpha * llr;
	double want = log(0.625) + (I - 35.0) / 150.0 * (log(0.125) - log(0.625));
	MEME_UT_ASSERT_NEAR(get_llr_mean(4), 0.609375, 1e-6);
	MEME_UT_ASSERT_NEAR(get_llr_pv(llr, 4, 1, LLR_RANGE, 1.0, 2, back), want, 1e-4);
	MEME_UT_ASSERT_NEAR(get_llr_pv(9.0, 4, 1, LLR_RANGE, 1.0, 2, back), log(0.125), 1e-5);
}

START_TEST(test_init_llr_pv_tables_builds_tables) {
	ARRAY_T *back = ut_uniform2();
	NO_STATUS = true;
	init_llr_pv_tables(4, 4, 2, back, false);
	ut_check_n4_tables(back);
	free_array(back);
}
END_TEST

/* Palindromic sites count twice: min and max are doubled and the table is
 * filled in steps of two, so N=4 is built from (min,max) = (2,2). */
START_TEST(test_init_llr_pv_tables_palindrome) {
	ARRAY_T *back = ut_uniform2();
	NO_STATUS = true;
	init_llr_pv_tables(2, 2, 2, back, true);
	ut_check_n4_tables(back);
	free_array(back);
}
END_TEST

/* Exact mean of the LLR of N draws from (.5,.5): sum over k of C(N,k)/2^N
 * (k ln(k/(N/2)) + (N-k) ln((N-k)/(N/2))). The table's mean is of the scaled,
 * rounded values, within about 0.5/alpha of it. */
static double ut_exact_mean_llr(int N) {
	double mean = 0, h = N / 2.0;
	int k;
	for (k = 0; k <= N; k++) {
		double t = 0;
		if (k > 0) t += k * log(k / h);
		if (N - k > 0) t += (N - k) * log((N - k) / h);
		mean += exp(log_binomial_coeff(N, k) - N * LN2) * t;
	}
	return mean;
}

/* With pal, (min,max) = (2,4) become (4,8) and nsites advances by 2: tables
 * exist for N = 4, 6, 8 and not for 3, 5 or 7 (an unbuilt entry below the largest
 * N has mean 0). */
START_TEST(test_init_llr_pv_tables_palindrome_steps_by_two) {
	ARRAY_T *back = ut_uniform2();
	int N;
	NO_STATUS = true;
	init_llr_pv_tables(2, 4, 2, back, true);
	for (N = 4; N <= 8; N += 2)
		MEME_UT_ASSERT_NEAR(get_llr_mean(N), ut_exact_mean_llr(N), 0.02);
	MEME_UT_ASSERT_NEAR(get_llr_mean(5), 0.0, 0);
	MEME_UT_ASSERT_NEAR(get_llr_mean(7), 0.0, 0);
	MEME_UT_ASSERT_NEAR(get_llr_mean(3), 0.0, 0);
	free_array(back);
}
END_TEST

/* ------------------------------------------------------------------ */
/* DNA datasets for the EM steps                                       */
/* ------------------------------------------------------------------ */

static DATASET *ut_em_dataset(int n, const char **seqs, bool invcomp, double lambda_unused) {
	DATASET *d = (DATASET *) calloc(1, sizeof(DATASET));
	int i, p, maxlen = 0, total = 0;
	(void) lambda_unused;
	d->alph = alph_dna();
	d->n_samples = n;
	d->samples = (SAMPLE **) calloc(n, sizeof(SAMPLE *));
	d->back = allocate_array(5);
	for (i = 0; i < 4; i++) set_array_item(i, 0.25, d->back);
	set_array_item(4, 1.0, d->back);
	for (i = 0; i < n; i++) {
		SAMPLE *s = (SAMPLE *) calloc(1, sizeof(SAMPLE));
		int len = (int) strlen(seqs[i]);
		s->length = len;
		s->seq = strdup(seqs[i]);
		s->sw = 1.0;
		s->res = (uint8_t *) malloc(len);
		s->resic = (uint8_t *) malloc(len);
		s->weights = (WEIGHTS_T *) malloc(len * sizeof(WEIGHTS_T));
		s->not_o = (double *) malloc(len * sizeof(double));
		s->log_not_o = (int *) malloc(len * sizeof(int));
		s->z_buf = (Z_T *) calloc(2 * len + 1, sizeof(Z_T));
		s->z = s->z_buf + len;
		s->logcumback = (LCB_T *) malloc((len + 1) * sizeof(LCB_T));
		create_2array(s->pY, int, 3, len);
		s->pYic = (char *) malloc(len);
		s->group = 0;
		s->log_psp = NULL;
		s->logcumback[0] = 0;
		for (p = 0; p < len; p++) {
			int e = alph_encodec(d->alph, seqs[i][p]);
			s->res[p] = e;
			s->weights[p] = 1.0;
			s->logcumback[p + 1] = s->logcumback[p] + (LCB_T) log(0.25);
		}
		for (p = 0; p < len; p++) s->resic[len - p - 1] = alph_complement(d->alph, s->res[p]);
		d->samples[i] = s;
		total += len;
		if (len > maxlen) maxlen = len;
	}
	d->total_res = total;
	d->wgt_total_res = total;
	d->max_slength = maxlen;
	d->min_slength = maxlen;
	d->n_group[0] = n;
	d->group_last_idx[0] = n - 1;
	d->include_group[0] = true;
	d->n_included = n;
	d->n_region[0] = maxlen;
	d->region_last_pos[0] = d->region_last_pos[1] = d->region_last_pos[2] = maxlen;
	d->include_region[0] = d->include_region[1] = d->include_region[2] = true;
	d->invcomp = invcomp;
	d->objfun = Classic;
	d->priors = (PRIORS *) calloc(1, sizeof(PRIORS));
	d->priors->ptype = Dirichlet;
	/* parameters read by em() and discretize() */
	d->min_nsites = 2;
	d->max_nsites = n;
	d->classic_max_nsites = n;
	d->wnsites = 0.0;
	d->maxiter = 50;
	d->distance = 1e-3;
	d->ma_adj = false;
	d->primary_groups.nsites[0] = true;
	d->primary_groups.em[0] = true;
	return d;
}

static void ut_free_em_dataset(DATASET *d) {
	int i;
	for (i = 0; i < d->n_samples; i++) {
		SAMPLE *s = d->samples[i];
		free(s->seq); free(s->res); free(s->resic); free(s->weights);
		free(s->not_o); free(s->log_not_o); free(s->z_buf); free(s->logcumback);
		free_2array(s->pY, 3); free(s->pYic);
		free(s);
	}
	free(d->samples);
	free_array(d->back);
	free(d->priors);
	alph_release(d->alph);
	free(d);
}

static void ut_free_model(MODEL *m, int max_w) {
	free_2array(m->theta, max_w + 1);
	free_2array(m->logtheta, max_w + 1);
	free_2array(m->logtheta_rc, max_w + 1);
	free_2array(m->obs, max_w + 1);
	free(m->maxima);
	free(m);
}

/* Column probabilities used by the E-step tests (A,C,G,T):
 * column 0 = (.7,.1,.1,.1), column 1 = (.1,.6,.2,.1). */
static void ut_set_theta(MODEL *m) {
	static const double c0[4] = {0.7, 0.1, 0.1, 0.1};
	static const double c1[4] = {0.1, 0.6, 0.2, 0.1};
	int j;
	for (j = 0; j < 4; j++) { m->theta[0][j] = c0[j]; m->theta[1][j] = c1[j]; }
	m->theta[0][4] = 1.0; m->theta[1][4] = 1.0;
}

/* convert_theta_to_log: logtheta = log(theta); the reverse-complement table holds
 * logtheta1_rc[w-1-i][comp(j)] = logtheta[i][j]; the wildcard column holds log(back). */
START_TEST(test_convert_theta_to_log_both_strands) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, true, 0);
	MODEL *m = ut_new_model(Oops, true, 2, d->alph);
	int j, i;
	init_log(); init_exp();
	m->w = 2;
	ut_set_theta(m);
	convert_theta_to_log(m, d);
	for (i = 0; i < 2; i++) {
		for (j = 0; j < 4; j++) {
			MEME_UT_ASSERT_NEAR(m->logtheta[i][j], log(m->theta[i][j]), 1e-4);
		}
		MEME_UT_ASSERT_NEAR(m->logtheta[i][4], 0.0, 1e-4); /* log back[wild] = log 1 */
	}
	/* A<->T (0<->3), C<->G (1<->2): rc column 1 holds column 0 */
	MEME_UT_ASSERT_NEAR(m->logtheta_rc[1][3], log(0.7), 1e-4);
	MEME_UT_ASSERT_NEAR(m->logtheta_rc[1][2], log(0.1), 1e-4);
	MEME_UT_ASSERT_NEAR(m->logtheta_rc[0][1], log(0.2), 1e-4); /* col 1, G -> C */
	MEME_UT_ASSERT_NEAR(m->logtheta_rc[0][2], log(0.6), 1e-4); /* col 1, C -> G */
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* OOPS, one strand, one sequence ACC, w=2, uniform background:
 * site 1 (AC): .7*.6 = .42, site 2 (CC): .1*.6 = .06.
 * Posterior z = .42/.48, .06/.48; Pr(X) = (1/m) * (.25) * (.42 + .06) = 0.06
 * (one base outside the site at .25), returned as log2. */
START_TEST(test_e_step_oops_one_strand) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	double ll;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = 1.0;
	ut_set_theta(m);
	get_not_o(d, 2);
	ll = e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], 0.42 / 0.48, 1e-5);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[2], 0.06 / 0.48, 1e-5);
	MEME_UT_ASSERT_NEAR(ll, log(0.06) / LN2, 1e-3);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Both strands: a minus-strand site starting at k reads the reverse complement,
 * so its probability is prod_ii theta[w-1-ii][comp(res[k+ii])].
 * site 1 (AC): theta[1][T] * theta[0][G] = .1*.1 = .01
 * site 2 (CC): theta[1][G] * theta[0][G] = .2*.1 = .02
 * Total = .48 + .03 = .51; Pr(X) = .25 * .51 / 4 (four candidate sites). */
START_TEST(test_e_step_oops_both_strands) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, true, 0);
	MODEL *m = ut_new_model(Oops, true, 2, d->alph);
	double ll;
	SAMPLE *s;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = 1.0;
	ut_set_theta(m);
	get_not_o(d, 2);
	ll = e_step(m, d);
	s = d->samples[0];
	MEME_UT_ASSERT_NEAR(s->z[1], 0.42 / 0.51, 1e-5);
	MEME_UT_ASSERT_NEAR(s->z[2], 0.06 / 0.51, 1e-5);
	MEME_UT_ASSERT_NEAR(s->z[-1], 0.01 / 0.51, 1e-5);
	MEME_UT_ASSERT_NEAR(s->z[-2], 0.02 / 0.51, 1e-5);
	MEME_UT_ASSERT_NEAR(ll, log(0.25 * 0.51 / 4.0) / LN2, 1e-3);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Erased positions: not_o = 0 for the second start removes it, so the first
 * start takes all the posterior mass and the second gets none. */
START_TEST(test_e_step_oops_erased_site) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	init_log(); init_exp();
	m->w = 2;
	m->lambda = 1.0;
	ut_set_theta(m);
	get_not_o(d, 2);
	d->samples[0]->not_o[1] = 0.0;
	e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], 1.0, 1e-6);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[2], 0.0, 1e-6);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* ZOOPS: gamma = min(1, lambda * wps/n_included). One sequence of length 3, w=2:
 * wps = 3 - (w-1) = 2, so lambda = .25 gives gamma = .5.
 * Pr(X) = bg(ACC) (1-gamma) + gamma/m * .25 * (.42 + .06)
 *       = .015625*.5 + .5*.5*.25*.48 = 0.0378125.
 * z_j = gamma/m * .25 * prod(theta) / Pr(X). */
START_TEST(test_e_step_zoops) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, false, 0);
	MODEL *m = ut_new_model(Zoops, false, 2, d->alph);
	double ll, px = 0.015625 * 0.5 + 0.5 * 0.5 * 0.25 * 0.48;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = 0.25;
	ut_set_theta(m);
	get_not_o(d, 2);
	ll = e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], 0.5 * 0.5 * 0.25 * 0.42 / px, 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[2], 0.5 * 0.5 * 0.25 * 0.06 / px, 1e-4);
	MEME_UT_ASSERT_NEAR(ll, log(px) / LN2, 1e-3);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Sequences shorter than the motif are skipped and their z is left alone. */
START_TEST(test_e_step_skips_short_sequence) {
	const char *seqs[2] = {"ACC", "A"};
	DATASET *d = ut_em_dataset(2, seqs, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	double ll;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = 1.0;
	ut_set_theta(m);
	get_not_o(d, 2);
	d->samples[1]->z[0] = -7.0;
	ll = e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[1]->z[0], -7.0, 0);
	MEME_UT_ASSERT_NEAR(ll, log(0.06) / LN2, 1e-3);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* m_step                                                              */
/* ------------------------------------------------------------------ */

/* Two sequences ACG and TCG, w=2 (two possible sites each), one strand.
 * z: seq 1 = (.75, .25), seq 2 = (.5, .5); these sum to 1 per sequence, Q = 2.
 * Column 0 counts: A .75 (site 1 of seq 1), C .25 + .5 (seq 1 site 2, seq 2
 * site 2), T .5 (seq 2 site 1): A .75 C .75 G 0 T .5.
 * Column 1: C .75 + .5, G .25 + .5. Total per column 2. */
static void ut_set_z(DATASET *d) {
	d->samples[0]->z[1] = 0.75; d->samples[0]->z[2] = 0.25;
	d->samples[1]->z[1] = 0.5;  d->samples[1]->z[2] = 0.5;
}

START_TEST(test_m_step_counts_no_prior) {
	const char *seqs[2] = {"ACG", "TCG"};
	DATASET *d = ut_em_dataset(2, seqs, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	m->psites = 4;
	ut_set_z(d);
	m_step(m, d, d->priors, 0.0);
	MEME_UT_ASSERT_NEAR(m->obs[0][0], 0.375, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[0][1], 0.375, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[0][2], 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[0][3], 0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[1][1], 0.625, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[1][2], 0.375, 1e-12);
	/* no pseudo-counts: theta = observed frequencies */
	MEME_UT_ASSERT_NEAR(m->theta[0][0], 0.375, 1e-12);
	MEME_UT_ASSERT_NEAR(m->theta[1][2], 0.375, 1e-12);
	/* Q = 2; total positions wps = 6 - 2*(2-1) = 4, so lambda_obs = .5 */
	MEME_UT_ASSERT_NEAR(m->nsites_obs, 2.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->lambda_obs, 0.5, 1e-12);
	/* wnsites = 0: the estimate is the observed value */
	MEME_UT_ASSERT_NEAR(m->nsites, 2.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->lambda, 0.5, 1e-12);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Same z with pseudo-counts 0.1 per letter: theta = (count + .1)/(2 + .4).
 * Observed frequencies stay unregularized. wnsites = .5 and psites = 4 give
 * nsites = .5*2 + .5*4 = 3 and lambda = 3/4. */
START_TEST(test_m_step_prior_counts_and_wnsites) {
	const char *seqs[2] = {"ACG", "TCG"};
	DATASET *d = ut_em_dataset(2, seqs, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	int j;
	m->w = 2;
	m->psites = 4;
	for (j = 0; j < 4; j++) d->priors->prior_count[j] = 0.1;
	ut_set_z(d);
	m_step(m, d, d->priors, 0.5);
	MEME_UT_ASSERT_NEAR(m->obs[0][0], 0.375, 1e-12);
	MEME_UT_ASSERT_NEAR(m->theta[0][0], (0.75 + 0.1) / 2.4, 1e-12);
	MEME_UT_ASSERT_NEAR(m->theta[0][2], 0.1 / 2.4, 1e-12);
	MEME_UT_ASSERT_NEAR(m->theta[1][1], (1.25 + 0.1) / 2.4, 1e-12);
	MEME_UT_ASSERT_NEAR(m->nsites, 3.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->lambda, 0.75, 1e-12);
	for (j = 0; j < 2; j++) {
		double s = m->theta[j][0] + m->theta[j][1] + m->theta[j][2] + m->theta[j][3];
		MEME_UT_ASSERT_NEAR(s, 1.0, 1e-12);
	}
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Log-likelihoods of the sites: under the background, sum z * log Pr(site) =
 * Q * 2 ln(.25) (the float cumulative table has ~1e-7 relative error);
 * under the motif, Q * sum f ln f over both columns. */
START_TEST(test_m_step_log_likelihoods) {
	const char *seqs[2] = {"ACG", "TCG"};
	DATASET *d = ut_em_dataset(2, seqs, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	double h0, h1;
	m->w = 2;
	m->psites = 4;
	ut_set_z(d);
	m_step(m, d, d->priors, 0.0);
	MEME_UT_ASSERT_NEAR(m->mll_0, 2.0 * 2.0 * log(0.25), 1e-5);
	h0 = 2 * 0.375 * log(0.375) + 0.25 * log(0.25);
	h1 = 0.625 * log(0.625) + 0.375 * log(0.375);
	MEME_UT_ASSERT_NEAR(m->mll_1, 2.0 * (h0 + h1), 1e-9);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Reverse strand: with only z[-1] = 1 on ACG the site is the first two bases
 * read on the other strand: reverse complement of AC = GT. */
START_TEST(test_m_step_reverse_strand) {
	const char *seqs[1] = {"ACG"};
	DATASET *d = ut_em_dataset(1, seqs, true, 0);
	MODEL *m = ut_new_model(Oops, true, 2, d->alph);
	m->psites = 2;
	d->samples[0]->z[1] = 0; d->samples[0]->z[2] = 0;
	d->samples[0]->z[-1] = 1.0; d->samples[0]->z[-2] = 0;
	m_step(m, d, d->priors, 0.0);
	MEME_UT_ASSERT_NEAR(m->obs[0][2], 1.0, 1e-12); /* G */
	MEME_UT_ASSERT_NEAR(m->obs[1][3], 1.0, 1e-12); /* T */
	MEME_UT_ASSERT_NEAR(m->obs[0][0] + m->obs[0][1] + m->obs[0][3], 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->nsites_obs, 1.0, 1e-12);
	/* second minus-strand start (z[-2]) reads the reverse complement of CG = CG */
	d->samples[0]->z[-1] = 0; d->samples[0]->z[-2] = 1.0;
	m_step(m, d, d->priors, 0.0);
	MEME_UT_ASSERT_NEAR(m->obs[0][1], 1.0, 1e-12); /* C */
	MEME_UT_ASSERT_NEAR(m->obs[1][2], 1.0, 1e-12); /* G */
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* lambda is capped at 1 and sequence weights scale the counts. */
START_TEST(test_m_step_sequence_weight_and_lambda_cap) {
	const char *seqs[1] = {"AC"};
	DATASET *d = ut_em_dataset(1, seqs, false, 0);
	MODEL *m = ut_new_model(Oops, false, 2, d->alph);
	m->psites = 10;
	d->samples[0]->sw = 3.0;
	d->samples[0]->z[1] = 1.0;
	m_step(m, d, d->priors, 1.0);
	/* weighted Q = 3; with wnsites = 1 the estimate is psites = 10; the maximum
	 * lambda is 1 (wps = max(2 - 2*... , 2)) */
	MEME_UT_ASSERT_NEAR(m->nsites_obs, 3.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->nsites, 10.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->lambda, 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->lambda_obs, 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[0][0], 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[1][1], 1.0, 1e-12);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* tcm                                                                 */
/* ------------------------------------------------------------------ */

/* TCM, one strand, w=2, lambda=.1, sequence ACC (two starts).
 * z_j = lambda P_j / ((1-lambda) B + lambda P_j) with B = .25^2, P = theta product:
 * P_1 = .42, P_2 = .06. The two z sum to < 1 so smoothing leaves them as is. */
START_TEST(test_tcm_e_step_no_smoothing_needed) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, false, 0);
	MODEL *m = ut_new_model(Tcm, false, 2, d->alph);
	double B = 0.0625, lam = 0.1;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = lam;
	ut_set_theta(m);
	get_not_o(d, 2);
	tcm_e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], lam * 0.42 / ((1 - lam) * B + lam * 0.42), 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[2], lam * 0.06 / ((1 - lam) * B + lam * 0.06), 1e-4);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* lambda=.5: z_1 = .5*.42/(.5*.0625+.5*.42) = .8705, z_2 = .5*.06/(.5*.0625+.5*.06)
 * = .4898; the sum is above 1 so smoothing keeps the larger value and scales the
 * other so that the window sums to exactly 1. */
START_TEST(test_tcm_e_step_smooths_window) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"ACC"}, false, 0);
	MODEL *m = ut_new_model(Tcm, false, 2, d->alph);
	double B = 0.0625, lam = 0.5;
	double z1 = lam * 0.42 / ((1 - lam) * B + lam * 0.42);
	init_log(); init_exp();
	m->w = 2;
	m->lambda = lam;
	ut_set_theta(m);
	get_not_o(d, 2);
	tcm_e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], z1, 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[2], 1.0 - z1, 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1] + d->samples[0]->z[2], 1.0, 1e-4);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Both strands, sequence AC (one start), sigma = .5 per strand:
 * the likelihood of the start is (1-lam) B + .5 lam (P+ + P-) with
 * P+ = .7*.6 = .42 and P- = theta[1][T] theta[0][G] = .01, and
 * z(+) = .5 lam P+ / that, z(-) = .5 lam P- / that. */
START_TEST(test_tcm_e_step_both_strands) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"AC"}, true, 0);
	MODEL *m = ut_new_model(Tcm, true, 2, d->alph);
	double B = 0.0625, lam = 0.1;
	double den = (1 - lam) * B + 0.5 * lam * (0.42 + 0.01);
	init_log(); init_exp();
	m->w = 2;
	m->lambda = lam;
	ut_set_theta(m);
	get_not_o(d, 2);
	tcm_e_step(m, d);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[1], 0.5 * lam * 0.42 / den, 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[-1], 0.5 * lam * 0.01 / den, 1e-4);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Sequence ACCA has 3 starts (AC, CC, CA), lambda = .1, B = .25^2: with
 * P = theta products .42, .06, .01 each z_j = lam P_j / ((1-lam) B + lam P_j)
 * and neighbouring windows sum to below 1, so smoothing leaves them alone.
 * The z beyond the last start is zeroed and the 1-long sequence is skipped. */
START_TEST(test_tcm_e_step_tail_and_short_sequence) {
	const char *seqs[2] = {"ACCA", "C"};
	DATASET *d = ut_em_dataset(2, seqs, false, 0);
	MODEL *m = ut_new_model(Tcm, false, 2, d->alph);
	double B = 0.0625, lam = 0.1;
	static const double P[3] = {0.42, 0.06, 0.01};
	int j;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = lam;
	ut_set_theta(m);
	get_not_o(d, 2);
	for (j = 0; j <= 4; j++) d->samples[0]->z[j] = 5.0;
	d->samples[1]->z[0] = -3.0;
	tcm_e_step(m, d);
	for (j = 0; j < 3; j++)
		MEME_UT_ASSERT_NEAR(d->samples[0]->z[j + 1], lam * P[j] / ((1 - lam) * B + lam * P[j]), 1e-4);
	MEME_UT_ASSERT_NEAR(d->samples[0]->z[4], 0.0, 0);
	MEME_UT_ASSERT_NEAR(d->samples[1]->z[0], -3.0, 0);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* Single start (sequence length = w): the return value is log2 of the
 * single-start likelihood sigma((1-lam)B + lam P), here lam=.2, P(AC)=.42. */
START_TEST(test_tcm_e_step_return_single_start) {
	DATASET *d = ut_em_dataset(1, (const char *[]){"AC"}, false, 0);
	MODEL *m = ut_new_model(Tcm, false, 2, d->alph);
	double ll, lam = 0.2;
	init_log(); init_exp();
	m->w = 2;
	m->lambda = lam;
	ut_set_theta(m);
	get_not_o(d, 2);
	ll = tcm_e_step(m, d);
	MEME_UT_ASSERT_NEAR(ll, log((1 - lam) * 0.0625 + lam * 0.42) / LN2, 1e-3);
	ut_free_model(m, 2);
	ut_free_em_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* em                                                                  */
/* ------------------------------------------------------------------ */

/* Six sequences of length 10 each carrying ACGTAC once (ends and middle) among
 * flanks that differ between sequences; the only conserved 6-mer is the planted
 * one, so EM started at a smoothed ACGTAC must keep it as consensus. */
static const char *UT_PLANTED[6] = {
	"ACGTACGGTT", "TTACGTACGA", "GTACGTACTC",
	"CCACGTACAG", "TGCACGTACT", "AGTTACGTAC"
};

static void ut_start_perturbed(MODEL *m, ALPH_T *alph) {
	static const char cons[7] = "ACGTAC";
	int i, j;
	for (i = 0; i < 6; i++) {
		int c = alph_encodec(alph, cons[i]);
		for (j = 0; j < 4; j++) m->theta[i][j] = (j == c) ? 0.4 : (j == (c + 1) % 4) ? 0.3 : 0.15;
		m->theta[i][4] = 1.0;
	}
}

static void ut_start_at_planted(MODEL *m, ALPH_T *alph) {
	static const char cons[7] = "ACGTAC";
	int i, j;
	for (i = 0; i < 6; i++) {
		for (j = 0; j < 4; j++) m->theta[i][j] = (alph_encodec(alph, cons[i]) == j) ? 0.7 : 0.1;
		m->theta[i][4] = 1.0;
	}
}

/* Start from a perturbed motif (consensus letter .4, a decoy letter .3). All six
 * sequences carry ACGTAC once and nothing else is conserved, so the planted copy
 * is where EM puts every site. */
START_TEST(test_em_oops_recovers_planted_motif) {
	DATASET *d = ut_em_dataset(6, UT_PLANTED, false, 0);
	MODEL *m = ut_new_model(Oops, false, 6, d->alph);
	char cons[8];
	init_log(); init_exp();
	NO_STATUS = true;
	d->objfun = Classic;
	m->min_w = 6;
	m->max_w = 6;
	m->lambda = 1.0;
	m->psites = 6;
	m->iter = 0;
	ut_start_perturbed(m, d->alph);
	em(m, d, NULL, NULL);
	strncpy(cons, m->cons, 7);
	cons[7] = 0;
	ck_assert_str_eq(cons, "ACGTAC");
	ck_assert_int_eq(m->w, 6);
	ck_assert_int_eq(m->nsites_dis, 6);
	/* converged well before the cap */
	ck_assert(m->iter >= 1 && m->iter < d->maxiter);
	{
		int i, j, k;
		for (i = 0; i < 6; i++) {
			double best = 0;
			for (k = 1; k <= 5; k++) if (d->samples[i]->z[k] > best) best = d->samples[i]->z[k];
			ck_assert_msg(best > 0.9, "z=%g", best);
		}
		/* the final theta is the observed frequency: no priors, six sites */
		for (i = 0; i < 6; i++) {
			int c = alph_encodec(d->alph, "ACGTAC"[i]);
			for (j = 0; j < 4; j++)
				ck_assert_msg(fabs(m->theta[i][j] - (j == c ? 1.0 : 0.0)) < 1e-9, "theta[%d][%d]=%g", i, j, m->theta[i][j]);
		}
	}
	free(m->maxima);
	m->maxima = NULL;
	ut_free_model(m, 6);
	ut_free_em_dataset(d);
}
END_TEST

/* maxiter = 3: with distance = 0 the change in theta can never be below the
 * radius, so EM runs to the cap and the iteration count is 3. */
START_TEST(test_em_iteration_limit_and_convergence_radius) {
	DATASET *d = ut_em_dataset(6, UT_PLANTED, false, 0);
	MODEL *m = ut_new_model(Oops, false, 6, d->alph);
	init_log(); init_exp();
	NO_STATUS = true;
	m->min_w = 6; m->max_w = 6; m->lambda = 1.0; m->psites = 6; m->iter = 0;
	ut_start_at_planted(m, d->alph);
	d->maxiter = 3;
	d->distance = 0.0;
	em(m, d, NULL, NULL);
	ck_assert_int_eq(m->iter, 3);
	free(m->maxima); m->maxima = NULL;
	ut_free_model(m, 6);
	ut_free_em_dataset(d);
}
END_TEST

/* A huge convergence radius: converged after the first iteration. */
START_TEST(test_em_converges_at_first_iteration_with_large_radius) {
	DATASET *d = ut_em_dataset(6, UT_PLANTED, false, 0);
	MODEL *m = ut_new_model(Oops, false, 6, d->alph);
	init_log(); init_exp();
	NO_STATUS = true;
	m->min_w = 6; m->max_w = 6; m->lambda = 1.0; m->psites = 6; m->iter = 0;
	ut_start_at_planted(m, d->alph);
	d->maxiter = 20;
	d->distance = 100.0;
	em(m, d, NULL, NULL);
	ck_assert_int_eq(m->iter, 1);
	free(m->maxima); m->maxima = NULL;
	ut_free_model(m, 6);
	ut_free_em_dataset(d);
}
END_TEST

/* TCM model on the same data, from the perturbed start: the motif found is the
 * planted one, and in every sequence the planted start has the largest z. */
START_TEST(test_em_tcm_recovers_planted_motif) {
	DATASET *d = ut_em_dataset(6, UT_PLANTED, false, 0);
	MODEL *m = ut_new_model(Tcm, false, 6, d->alph);
	char cons[8];
	int i, k;
	init_log(); init_exp();
	NO_STATUS = true;
	m->min_w = 6; m->max_w = 6; m->lambda = 0.1; m->psites = 6; m->iter = 0;
	d->classic_max_nsites = 6;
	ut_start_perturbed(m, d->alph);
	em(m, d, NULL, NULL);
	strncpy(cons, m->cons, 7);
	cons[7] = 0;
	ck_assert_str_eq(cons, "ACGTAC");
	ck_assert_int_eq(m->w, 6);
	for (i = 0; i < 6; i++) {
		int plant = (int) (strstr(UT_PLANTED[i], "ACGTAC") - UT_PLANTED[i]);
		int nstarts = (int) strlen(UT_PLANTED[i]) - 6 + 1;
		for (k = 0; k < nstarts; k++)
			if (k != plant)
				ck_assert_msg(d->samples[i]->z[plant + 1] > d->samples[i]->z[k + 1], "seq %d z[%d]=%g z[%d]=%g", i, plant + 1, d->samples[i]->z[plant + 1], k + 1, d->samples[i]->z[k + 1]);
	}
	free(m->maxima); m->maxima = NULL;
	ut_free_model(m, 6);
	ut_free_em_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_em_stats_suite(void) {
	Suite *s = suite_create("em_stats");
	TCase *tc;

	tc = tcase_create("log_erfc");
	tcase_add_test(tc, test_log_erfc_at_zero);
	tcase_add_test(tc, test_log_erfc_large_x);
	tcase_add_test(tc, test_log_erfc_known_values);
	tcase_add_test(tc, test_log_erfc_branch_continuity);
	suite_add_tcase(s, tc);

	tc = tcase_create("bates");
	tcase_add_test(tc, test_dtc_log_pv_at_mean);
	tcase_add_test(tc, test_dtc_log_pv_one_sd);
	tcase_add_test(tc, test_dtc_log_pv_odd_parity);
	tcase_add_test(tc, test_dtc_log_pv_zero_weight);
	suite_add_tcase(s, tc);

	tc = tcase_create("binomial");
	tcase_add_test(tc, test_log_betai_closed_forms);
	tcase_add_test(tc, test_log_betai_symmetry_and_binomial_tail);
	suite_add_tcase(s, tc);

	tc = tcase_create("fisher_exact");
	tcase_add_test(tc, test_log_fact_small_and_cached);
	tcase_add_test(tc, test_log_fact_large);
	tcase_add_test(tc, test_log_binomial_coeff_values);
	tcase_add_test(tc, test_fet_pvalue_small_table);
	tcase_add_test(tc, test_fet_pvalue_larger_table);
	tcase_add_test(tc, test_fet_pvalue_fast_shortcut);
	suite_add_tcase(s, tc);

	tc = tcase_create("ranksum");
	tcase_add_test(tc, test_allocate_ranksum_result_defaults);
	tcase_add_test(tc, test_ranksum_from_stats_positives_on_top);
	tcase_add_test(tc, test_ranksum_from_stats_positives_at_bottom);
	tcase_add_test(tc, test_ranksum_from_stats_null_case);
	suite_add_tcase(s, tc);

	tc = tcase_create("logodds");
	tcase_add_test(tc, test_make_double_lo_odd_width);
	tcase_add_test(tc, test_make_double_lo_even_width_two_motifs);
	tcase_add_test(tc, test_scale_lo_basic);
	tcase_add_test(tc, test_scale_lo_rounds_to_nearest);
	tcase_add_test(tc, test_scale_lo_constant_matrix);
	suite_add_tcase(s, tc);

	tc = tcase_create("pssm_distr");
	tcase_add_test(tc, test_calc_pssm_pdf_by_hand);
	tcase_add_test(tc, test_calc_pssm_cdf_by_hand);
	tcase_add_test(tc, test_calc_pssm_pdf_uniform_convolution);
	suite_add_tcase(s, tc);

	tc = tcase_create("likelihood");
	tcase_add_test(tc, test_log_comb_values);
	tcase_add_test(tc, test_log_qfast_closed_forms);
	tcase_add_test(tc, test_int_compare_orders_decreasing);
	tcase_add_test(tc, test_get_log_nalign_oops_zoops);
	tcase_add_test(tc, test_get_log_nalign_impossible_width);
	tcase_add_test(tc, test_get_log_nalign_tcm);
	tcase_add_test(tc, test_get_log_sig_classic);
	tcase_add_test(tc, test_get_log_sig_other_objfun);
	tcase_add_test(tc, test_get_log_sig_nc_single_site);
	tcase_add_test(tc, test_calc_entropy_uniform_background);
	tcase_add_test(tc, test_calc_entropy_skewed_background);
	suite_add_tcase(s, tc);

	tc = tcase_create("llr");
	tcase_add_test(tc, test_llr_distr_two_letters_by_hand);
	tcase_add_test(tc, test_llr_distr_matches_enumeration_three_letters);
	tcase_add_test(tc, test_llr_distr_matches_enumeration_dna);
	tcase_add_test(tc, test_llr_distr_matches_enumeration_larger_n);
	tcase_add_test(tc, test_sum_distr_two_bernoulli);
	tcase_add_test(tc, test_sum_distr_trims_range);
	tcase_add_test(tc, test_sum_distr_convolution);
	tcase_add_test(tc, test_get_llr_pv_two_sites_one_column);
	tcase_add_test(tc, test_get_llr_pv_single_site);
	tcase_add_test(tc, test_get_llr_pv_two_columns);
	tcase_add_test(tc, test_get_llr_pv_fractional_sites);
	tcase_add_test(tc, test_get_llr_mean_values);
	tcase_add_test(tc, test_init_llr_pv_tables_builds_tables);
	tcase_add_test(tc, test_init_llr_pv_tables_palindrome);
	tcase_add_test(tc, test_init_llr_pv_tables_palindrome_steps_by_two);
	suite_add_tcase(s, tc);

	tc = tcase_create("oops");
	tcase_add_test(tc, test_convert_theta_to_log_both_strands);
	tcase_add_test(tc, test_e_step_oops_one_strand);
	tcase_add_test(tc, test_e_step_oops_both_strands);
	tcase_add_test(tc, test_e_step_oops_erased_site);
	tcase_add_test(tc, test_e_step_zoops);
	tcase_add_test(tc, test_e_step_skips_short_sequence);
	tcase_add_test(tc, test_m_step_counts_no_prior);
	tcase_add_test(tc, test_m_step_prior_counts_and_wnsites);
	tcase_add_test(tc, test_m_step_log_likelihoods);
	tcase_add_test(tc, test_m_step_reverse_strand);
	tcase_add_test(tc, test_m_step_sequence_weight_and_lambda_cap);
	suite_add_tcase(s, tc);

	tc = tcase_create("tcm");
	tcase_add_test(tc, test_tcm_e_step_no_smoothing_needed);
	tcase_add_test(tc, test_tcm_e_step_smooths_window);
	tcase_add_test(tc, test_tcm_e_step_both_strands);
	tcase_add_test(tc, test_tcm_e_step_tail_and_short_sequence);
	tcase_add_test(tc, test_tcm_e_step_return_single_start);
	suite_add_tcase(s, tc);

	tc = tcase_create("em");
	tcase_add_test(tc, test_em_oops_recovers_planted_motif);
	tcase_add_test(tc, test_em_iteration_limit_and_convergence_radius);
	tcase_add_test(tc, test_em_converges_at_first_iteration_with_large_radius);
	tcase_add_test(tc, test_em_tcm_recovers_planted_motif);
	suite_add_tcase(s, tc);

	return s;
}

/* get_llr_pv and get_log_nalign keep static tables built by their first call (for
 * one alphabet size, one range), so every test runs in its own process even when
 * CK_FORK=no is set in the environment. */
int main(void) {
	SRunner *sr = srunner_create(make_em_stats_suite());
	int nfail;
	srunner_set_fork_status(sr, CK_FORK);
	srunner_run_all(sr, CK_NORMAL);
	nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	return nfail ? 1 : 0;
}
