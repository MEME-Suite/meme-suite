/* Part discretize_objfun: discretize.c
 *
 * Two kinds of tests:
 *  - hand-built MODEL/DATASET/maxima structs for set_z, get_column_re_list
 *    and get_best_nsites, checked against short reference computations;
 *  - the real pipeline (init_meme, get_starts, init_model, em) on a small
 *    FASTA with a planted motif, checked against the planted positions.
 */
/* gnu99 would emit external copies of the inline mtwist.h functions: use libcommon's */
#define MT_GENERATE_CODE_IN_HEADER 0
#include "meme-ut.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <unistd.h>
#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include "meme.h"

/* Exit tests: the child must exit with status 1 and have printed `want` on
 * stdout or stderr. Both are redirected to a file in a private directory; an atexit
 * handler checks it, removes the directories, and replaces the exit status
 * with 2 when the message is not the expected one. */
static char exit_dir[300], exit_file[340], exit_want[100];
static char tmpdir_path[256];
static void rmrf(const char *path);

static void exit_check_handler(void) {
	char buf[2048];
	size_t n = 0;
	FILE *f;
	fflush(stdout);
	fflush(stderr);
	f = fopen(exit_file, "r");
	if (f) { n = fread(buf, 1, sizeof(buf) - 1, f); fclose(f); }
	buf[n] = '\0';
	rmrf(tmpdir_path);
	rmrf(exit_dir);
	_exit(strstr(buf, exit_want) ? 1 : 2);
}

static void expect_exit_message(const char *want) {
	snprintf(exit_dir, sizeof(exit_dir), "%s/memeut-exit-XXXXXX", getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp");
	if (!mkdtemp(exit_dir)) ck_abort_msg("mkdtemp failed");
	snprintf(exit_file, sizeof(exit_file), "%s/stderr.txt", exit_dir);
	snprintf(exit_want, sizeof(exit_want), "%s", want);
	{
		int fd = open(exit_file, O_WRONLY | O_CREAT | O_TRUNC, 0600);
		if (fd < 0 || dup2(fd, 1) < 0 || dup2(fd, 2) < 0) ck_abort_msg("redirect failed");
		close(fd);
	}
	atexit(exit_check_handler);
}

/* ------------------------------------------------------------------ */
/* Hand-built structures                                               */
/* ------------------------------------------------------------------ */

static DATASET *mk_dataset(OBJTYPE objfun, TESTTYPE test, long min_slength, int ce_max_dist) {
	DATASET *d = calloc(1, sizeof(DATASET));
	d->objfun = objfun;
	d->test = test;
	d->min_slength = min_slength;
	d->ce_max_dist = ce_max_dist;
	return d;
}

static MODEL *mk_model(MOTYPE mtype, bool invcomp, int n_maxima) {
	MODEL *m = calloc(1, sizeof(MODEL));
	m->mtype = mtype;
	m->invcomp = invcomp;
	m->maxima = calloc(n_maxima, sizeof(p_prob));
	return m;
}

static void free_hand_model(MODEL *m) {
	free(m->maxima);
	free(m);
}

/* A sample of length len whose z array is indexed from -len to +len. */
static SAMPLE *mk_sample(int len) {
	SAMPLE *s = calloc(1, sizeof(SAMPLE));
	s->length = len;
	s->z_buf = calloc(2 * len + 1, sizeof(Z_T));
	s->z = s->z_buf + len;
	return s;
}

static void free_samples(DATASET *d) {
	for (int i = 0; i < d->n_samples; i++) {
		free(d->samples[i]->z_buf);
		free(d->samples[i]);
	}
	free(d->samples);
}

/* ------------------------------------------------------------------ */
/* set_z                                                               */
/* ------------------------------------------------------------------ */

static DATASET *two_sample_dataset(void) {
	DATASET *d = mk_dataset(Classic, No_testtype, 0, 0);
	d->n_samples = 2;
	d->samples = calloc(2, sizeof(SAMPLE *));
	d->samples[0] = mk_sample(5);
	d->samples[1] = mk_sample(4);
	return d;
}

static int count_nonzero_z(SAMPLE *s) {
	int n = 0;
	for (int j = -s->length; j <= s->length; j++) if (s->z[j] != 0) n++;
	return n;
}

/* A site at 0-based position y of the + strand sets z[y+1] = 1 and nothing else. */
START_TEST(test_set_z_forward_strand) {
	DATASET *d = two_sample_dataset();
	MODEL *m = mk_model(Oops, false, 2);
	m->nsites_dis = 2;
	m->maxima[0].x = 0; m->maxima[0].y = 2;
	m->maxima[1].x = 1; m->maxima[1].y = 0;
	set_z(m, d);
	ck_assert(d->samples[0]->z[3] == 1.0);
	ck_assert(d->samples[1]->z[1] == 1.0);
	ck_assert_int_eq(count_nonzero_z(d->samples[0]), 1);
	ck_assert_int_eq(count_nonzero_z(d->samples[1]), 1);
	free_hand_model(m);
	free_samples(d);
	free(d);
}
END_TEST

/* A site on the reverse strand (ic) at y sets z[-(y+1)]. */
START_TEST(test_set_z_reverse_strand) {
	DATASET *d = two_sample_dataset();
	MODEL *m = mk_model(Zoops, true, 2);
	m->nsites_dis = 2;
	m->maxima[0].x = 0; m->maxima[0].y = 1; m->maxima[0].ic = true;
	m->maxima[1].x = 1; m->maxima[1].y = 2; m->maxima[1].ic = false;
	set_z(m, d);
	ck_assert(d->samples[0]->z[-2] == 1.0);
	ck_assert(d->samples[0]->z[2] == 0.0);
	ck_assert(d->samples[1]->z[3] == 1.0);
	ck_assert(d->samples[1]->z[-3] == 0.0);
	ck_assert_int_eq(count_nonzero_z(d->samples[0]), 1);
	ck_assert_int_eq(count_nonzero_z(d->samples[1]), 1);
	free_hand_model(m);
	free_samples(d);
	free(d);
}
END_TEST

/* Old z values are cleared; only the first nsites_dis maxima are used. */
START_TEST(test_set_z_clears_and_limits) {
	DATASET *d = two_sample_dataset();
	MODEL *m = mk_model(Zoops, true, 3);
	for (int j = -5; j <= 5; j++) d->samples[0]->z[j] = 0.37;
	for (int j = -4; j <= 4; j++) d->samples[1]->z[j] = 0.81;
	m->nsites_dis = 1;
	m->maxima[0].x = 1; m->maxima[0].y = 3;
	m->maxima[1].x = 0; m->maxima[1].y = 0;
	m->maxima[2].x = 0; m->maxima[2].y = 4;
	set_z(m, d);
	ck_assert_int_eq(count_nonzero_z(d->samples[0]), 0);
	ck_assert_int_eq(count_nonzero_z(d->samples[1]), 1);
	ck_assert(d->samples[1]->z[4] == 1.0);
	free_hand_model(m);
	free_samples(d);
	free(d);
}
END_TEST

/* Without reverse complement only z[0..len] is cleared; z[<0] is left alone. */
START_TEST(test_set_z_clear_range_forward_only) {
	DATASET *d = two_sample_dataset();
	MODEL *m = mk_model(Oops, false, 1);
	d->samples[0]->z[-1] = 0.5;
	d->samples[0]->z[2] = 0.5;
	m->nsites_dis = 0;
	set_z(m, d);
	ck_assert(d->samples[0]->z[-1] == 0.5);
	ck_assert(d->samples[0]->z[2] == 0.0);
	free_hand_model(m);
	free_samples(d);
	free(d);
}
END_TEST

/* A control (negative) maxima among the sites is a fatal error. */
START_TEST(test_set_z_negative_site_exits) {
	DATASET *d = two_sample_dataset();
	MODEL *m = mk_model(Oops, false, 1);
	m->nsites_dis = 1;
	m->maxima[0].x = 0; m->maxima[0].y = 0; m->maxima[0].negative = true;
	expect_exit_message("is a negative");
	set_z(m, d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* get_column_re_list                                                  */
/* ------------------------------------------------------------------ */

typedef struct { int ind; double re; } PAIR_T;
extern PAIR_T *get_column_re_list(MODEL *model, DATASET *dataset);

/* Relative entropy of column (f) against background p, in bits. */
static double ref_re_bits(const double *f, const double *p) {
	double re = 0;
	for (int j = 0; j < 4; j++) if (f[j] > 0) re += f[j] * log2(f[j] / p[j]);
	return re;
}

START_TEST(test_get_column_re_list_sorted_ascending) {
	double bg[4] = {0.4, 0.1, 0.1, 0.4};
	double cols[5][4] = {
		{1, 0, 0, 0},			/* log2(1/0.4) */
		{0.4, 0.1, 0.1, 0.4},		/* equals background: 0 */
		{0, 0, 0, 1},			/* ties column 0 */
		{0, 1, 0, 0},			/* log2(1/0.1) */
		{0.5, 0, 0, 0.5},		/* log2(0.5/0.4) */
	};
	int want_order[5] = {1, 4, 0, 2, 3};
	DATASET *d = mk_dataset(Classic, No_testtype, 0, 0);
	d->alph = alph_dna();
	d->back = allocate_array(4);
	for (int j = 0; j < 4; j++) set_array_item(j, bg[j], d->back);
	MODEL *m = mk_model(Oops, false, 1);
	m->w = 5;
	m->nsites_dis = 10;
	create_2array(m->obs, double, 5, 4);
	for (int i = 0; i < 5; i++) for (int j = 0; j < 4; j++) m->obs[i][j] = cols[i][j];
	PAIR_T *pairs = get_column_re_list(m, d);
	for (int k = 0; k < 5; k++) {
		int c = want_order[k];
		ck_assert_int_eq(pairs[k].ind, c);
		MEME_UT_ASSERT_NEAR(pairs[k].re, ref_re_bits(cols[c], bg), 1e-9);
	}
	MEME_UT_ASSERT_NEAR(pairs[4].re, log2(10.0), 1e-9);
	/* the tie between columns 0 and 2 is broken by column index */
	ck_assert(pairs[2].re == pairs[3].re);
	free(pairs);
	free_2array(m->obs, 5);
	free_hand_model(m);
	free_array(d->back);
	free(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* get_best_nsites on hand-built maxima                                */
/* ------------------------------------------------------------------ */

/* log of Prob(X >= k) for X hypergeometric: K successes in population N, n draws. */
static double ref_log_hyper_tail(int N, int K, int n, int k) {
	double total = 0;
	for (int i = k; i <= n && i <= K; i++) {
		if (n - i > N - K) continue;
		total += exp(lgamma(K + 1.0) - lgamma(i + 1.0) - lgamma(K - i + 1.0)
			+ lgamma(N - K + 1.0) - lgamma(n - i + 1.0) - lgamma(N - K - (n - i) + 1.0)
			- lgamma(N + 1.0) + lgamma(n + 1.0) + lgamma(N - n + 1.0));
	}
	return log(total);
}

/* log of Prob(X >= k) for X binomial(n, p). */
static double ref_log_binom_tail(int n, int k, double p) {
	double total = 0;
	for (int i = k; i <= n; i++)
		total += exp(lgamma(n + 1.0) - lgamma(i + 1.0) - lgamma(n - i + 1.0)
			+ i * log(p) + (n - i) * log(1 - p));
	return log(total);
}

typedef struct { int nsites; double wN, pv, ev, llr, thr; } BEST;

static BEST run_best(MODEL *m, DATASET *d, int min_n, int max_n, int w, int npos, int nneg) {
	BEST b;
	double col_scores[MAXSITE];
	b.nsites = get_best_nsites(m, d, min_n, max_n, w, npos, nneg, m->maxima, col_scores,
		&b.wN, &b.pv, &b.ev, &b.llr, &b.thr);
	return b;
}

/* Combined ranking P P N P N P N: positives have ranks 1,2,4,6 of 7. */
static MODEL *ranked_model(MOTYPE mtype) {
	int ranks[4] = {1, 2, 4, 6};
	MODEL *m = mk_model(mtype, false, 4);
	double rs = 0;
	for (int i = 0; i < 4; i++) {
		m->maxima[i].rank = ranks[i];
		rs += ranks[i];
		m->maxima[i].ranksum = rs;
		m->maxima[i].wN = i + 1;
		m->maxima[i].prob = 10.0 - i;
	}
	return m;
}

/* Candidate nsites 2, 3, 4 are scored (nsites 1 is followed by rank 2, so it
 * is not the end of a run of positives). */
START_TEST(test_get_best_nsites_mhg) {
	DATASET *d = mk_dataset(DE, mHG, 20, 0);
	MODEL *m = ranked_model(Zoops);
	BEST b = run_best(m, d, 1, 4, 8, 4, 3);
	double best = 0;
	int best_n = 0;
	int cand[3] = {2, 3, 4};
	for (int c = 0; c < 3; c++) {
		int N = cand[c];
		double lp = ref_log_hyper_tail(7, 4, m->maxima[N - 1].rank, N);
		if (best_n == 0 || lp < best) { best = lp; best_n = N; }
	}
	ck_assert_int_eq(b.nsites, best_n);
	MEME_UT_ASSERT_NEAR(b.pv, best, 1e-9);
	MEME_UT_ASSERT_NEAR(b.ev, best, 1e-9);
	MEME_UT_ASSERT_NEAR(b.wN, best_n, 0);
	MEME_UT_ASSERT_NEAR(b.thr, 10.0 - (best_n - 1), 0);
	free_hand_model(m);
	free(d);
}
END_TEST

/* All 3 positives are ranked 1-3 of 6: the only candidate is nsites 3 with
 * p = 1 / C(6,3) = 1/20. */
START_TEST(test_get_best_nsites_mhg_perfect_split) {
	DATASET *d = mk_dataset(DE, mHG, 20, 0);
	MODEL *m = mk_model(Zoops, false, 3);
	for (int i = 0; i < 3; i++) { m->maxima[i].rank = i + 1; m->maxima[i].wN = 0.5 * (i + 1); m->maxima[i].prob = 3 - i; }
	BEST b = run_best(m, d, 1, 3, 8, 3, 3);
	ck_assert_int_eq(b.nsites, 3);
	MEME_UT_ASSERT_NEAR(b.pv, log(1.0 / 20.0), 1e-9);
	MEME_UT_ASSERT_NEAR(b.wN, 1.5, 0);
	MEME_UT_ASSERT_NEAR(b.thr, 1.0, 0);
	free_hand_model(m);
	free(d);
}
END_TEST

/* Equal p-values (3/15 for nsites 2 and 3 of P P N P N N) are tied; the
 * documented rule takes the larger nsites. */
START_TEST(test_get_best_nsites_tie_takes_larger_nsites) {
	DATASET *d = mk_dataset(DE, mHG, 20, 0);
	MODEL *m = mk_model(Zoops, false, 3);
	int ranks[3] = {1, 2, 4};
	for (int i = 0; i < 3; i++) { m->maxima[i].rank = ranks[i]; m->maxima[i].wN = i + 1; m->maxima[i].prob = 3 - i; }
	/* P(X>=2 | 2 draws) = C(3,2)/C(6,2) = 3/15; P(X>=3 | 4 draws) = C(3,3)C(3,1)/C(6,4) = 3/15 */
	BEST b = run_best(m, d, 1, 3, 8, 3, 3);
	MEME_UT_ASSERT_NEAR(b.pv, log(0.2), 1e-9);
	ck_assert_int_eq(b.nsites, 3);
	free_hand_model(m);
	free(d);
}
END_TEST

START_TEST(test_get_best_nsites_mbn) {
	DATASET *d = mk_dataset(DE, mBN, 20, 0);
	MODEL *m = ranked_model(Zoops);
	BEST b = run_best(m, d, 1, 4, 8, 4, 3);
	double p = 4.0 / 7.0, best = 0;
	int best_n = 0, cand[3] = {2, 3, 4};
	for (int c = 0; c < 3; c++) {
		int N = cand[c];
		double lp = ref_log_binom_tail(m->maxima[N - 1].rank, N, p);
		if (best_n == 0 || lp < best) { best = lp; best_n = N; }
	}
	ck_assert_int_eq(b.nsites, best_n);
	MEME_UT_ASSERT_NEAR(b.pv, best, 1e-9);
	free_hand_model(m);
	free(d);
}
END_TEST

/* Rank-sum test: normal approximation of P(T <= observed sum of positive
 * ranks) with a continuity correction of 0.5. */
static double ref_log_ranksum_left(int n, int na, double ta_obs) {
	double nb = n - na;
	double mean = na * (n + 1.0) / 2.0;
	double sd = sqrt(na * nb * (n + 1.0) / 12.0);
	double z = (ta_obs - mean + 0.5) / sd;
	return log(0.5 * erfc(-z / sqrt(2.0)));
}

static void check_ranksum(MOTYPE mtype, TESTTYPE test) {
	DATASET *d = mk_dataset(DE, test, 20, 0);
	MODEL *m = ranked_model(mtype);
	BEST b = run_best(m, d, 1, 4, 8, 4, 3);
	double best = 0;
	int best_n = 0, cand[3] = {2, 3, 4};
	for (int c = 0; c < 3; c++) {
		int N = cand[c];
		double lp = ref_log_ranksum_left(7, N, m->maxima[N - 1].ranksum);
		if (best_n == 0 || lp < best) { best = lp; best_n = N; }
	}
	ck_assert_int_eq(b.nsites, best_n);
	MEME_UT_ASSERT_NEAR(b.pv, best, 1e-6);
	free_hand_model(m);
	free(d);
}

START_TEST(test_get_best_nsites_ranksum_test) { check_ranksum(Zoops, mRS); }
END_TEST

/* The OOPS model always uses the rank-sum test, whatever the test type. */
START_TEST(test_get_best_nsites_oops_uses_ranksum) { check_ranksum(Oops, mHG); }
END_TEST

/* nsites is capped at the number of positive maxima. */
START_TEST(test_get_best_nsites_caps_max_nsites) {
	DATASET *d = mk_dataset(DE, mHG, 20, 0);
	MODEL *m = mk_model(Zoops, false, 3);
	for (int i = 0; i < 3; i++) { m->maxima[i].rank = i + 1; m->maxima[i].wN = i + 1; m->maxima[i].prob = 3 - i; }
	BEST b = run_best(m, d, 1, 100, 8, 3, 3);
	ck_assert_int_eq(b.nsites, 3);
	free_hand_model(m);
	free(d);
}
END_TEST

/* min_nsites above the number of positive maxima: p-value 1 (log p = 0), e-value
 * and LLR zero. The returned nsites (min_nsites unchanged) is incidental. */
START_TEST(test_get_best_nsites_min_too_large) {
	DATASET *d = mk_dataset(DE, mHG, 20, 0);
	MODEL *m = mk_model(Zoops, false, 3);
	BEST b = run_best(m, d, 5, 9, 8, 3, 3);
	ck_assert(b.pv == 0 && b.ev == 0 && b.llr == 0);
	free_hand_model(m);
	free(d);
}
END_TEST

/* Central enrichment: len 21, w 8 (len+w odd), ce_max_dist 3: p = 2*3/(21-8+1) = 3/7.
 * nsites 1 has the same success fraction as nsites 2 and is skipped.
 * Only len+w odd is tested: for len+w even the code drops the extra centred
 * position (bugs-discretize_objfun.md, CE), so no value is asserted there. */
START_TEST(test_get_best_nsites_ce) {
	DATASET *d = mk_dataset(CE, mBN, 21, 3);
	MODEL *m = mk_model(Zoops, false, 4);
	double wN[4] = {1, 2, 3, 4}, in_region[4] = {1, 2, 2, 3};
	for (int i = 0; i < 4; i++) { m->maxima[i].rank = -1; m->maxima[i].wN = wN[i]; m->maxima[i].in_region = in_region[i]; m->maxima[i].prob = 4 - i; }
	BEST b = run_best(m, d, 1, 4, 8, 4, 0);
	double p = 3.0 / 7.0;
	double lp2 = ref_log_binom_tail(2, 2, p);
	double lp4 = ref_log_binom_tail(4, 3, p);
	double best = lp2 < lp4 ? lp2 : lp4;
	ck_assert_int_eq(b.nsites, lp2 < lp4 ? 2 : 4);
	MEME_UT_ASSERT_NEAR(b.pv, best, 1e-9);
	free_hand_model(m);
	free(d);
}
END_TEST

/* Central distance: Bates distribution of the mean distance. For len 21, w 8
 * the distance ranges over 1..7 (mean 4, variance 36/12 per site), so the
 * p-value is the normal tail at (dtc - 4) / sqrt(3 / wN). */
START_TEST(test_get_best_nsites_cd) {
	DATASET *d = mk_dataset(CD, mBN, 21, 3);
	MODEL *m = mk_model(Zoops, false, 3);
	double wN[3] = {1, 2, 3}, dist[3] = {2.0, 2.5, 3.5};
	for (int i = 0; i < 3; i++) { m->maxima[i].rank = -1; m->maxima[i].wN = wN[i]; m->maxima[i].dist = dist[i]; m->maxima[i].prob = 3 - i; }
	BEST b = run_best(m, d, 1, 3, 8, 3, 0);
	double best = 0;
	int best_n = 0;
	for (int i = 0; i < 3; i++) {
		double z = (dist[i] - 4.0) / sqrt(3.0 / wN[i]);
		double lp = log(0.5 * erfc(-z / sqrt(2.0)));
		if (best_n == 0 || lp < best) { best = lp; best_n = i + 1; }
	}
	ck_assert_int_eq(best_n, 2);
	ck_assert_int_eq(b.nsites, best_n);
	MEME_UT_ASSERT_NEAR(b.pv, best, 1e-6);
	free_hand_model(m);
	free(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* Pipeline fixtures: a FASTA with a planted motif                      */
/* ------------------------------------------------------------------ */

#define NSEQ 12
#define SLEN 40
#define PLEN 8
#define MOTIF "GATTACAG"
#define PAL_MOTIF "GCATATGC"	/* its own reverse complement */
#define RC_MOTIF "CTGTAATC"	/* reverse complement of MOTIF */

static int plant_pos[NSEQ];
static int plant_ic[NSEQ];
static const char *plant_motif = MOTIF;
static int plant_rc;	/* plant the reverse complement in odd sequences */
static unsigned lcg_state;

/* Deterministic background: a linear congruential generator. */
static int lcg_next(void) {
	lcg_state = lcg_state * 1103515245u + 12345u;
	return (lcg_state >> 16) & 0x7fff;
}

static void rmrf(const char *path) {
	struct stat st;
	if (lstat(path, &st) != 0) return;
	if (S_ISDIR(st.st_mode)) {
		DIR *dir = opendir(path);
		struct dirent *e;
		while (dir && (e = readdir(dir))) {
			char child[600];
			if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, "..")) continue;
			snprintf(child, sizeof(child), "%s/%s", path, e->d_name);
			rmrf(child);
		}
		if (dir) closedir(dir);
		rmdir(path);
	} else {
		unlink(path);
	}
}

/* nplant sequences carry the motif (at the centre if centered); the rest are random. */
static void write_fasta(char *path, size_t n, int nplant, int centered) {
	snprintf(path, n, "%s/in.fa", tmpdir_path);
	FILE *f = fopen(path, "w");
	ck_assert(f != NULL);
	const char *acgt = "ACGT";
	lcg_state = 12345;
	for (int i = 0; i < NSEQ; i++) {
		char seq[SLEN + 1];
		for (int j = 0; j < SLEN; j++) seq[j] = acgt[lcg_next() % 4];
		seq[SLEN] = '\0';
		plant_pos[i] = -1;
		if (i < nplant) {
			plant_pos[i] = centered ? (SLEN - PLEN) / 2 : 3 + (i * 7) % (SLEN - PLEN - 6);
			plant_ic[i] = plant_rc && (i % 2);
			memcpy(seq + plant_pos[i], plant_ic[i] ? RC_MOTIF : plant_motif, PLEN);
		}
		fprintf(f, ">s%02d\n%s\n", i, seq);
	}
	fclose(f);
}

typedef struct {
	MODEL *model, *best_model, *neg_model;
	DATASET *dataset, *neg_dataset;
	char *outdir;
	FILE *text;
	S_POINT *starts;
	int n_starts;
	double (*e_step)(MODEL *, DATASET *);
} FIX;

static void fix_init(FIX *fx, const char *objfun, const char *mod, int nplant, int centered, const char *extra) {
	plant_motif = (extra && strstr(extra, "-pal")) ? PAL_MOTIF : MOTIF;
	plant_rc = extra && strstr(extra, "-revcomp") && !strstr(extra, "-pal");
	char fa[300], out[300], *argv[41], *orig[41];
	int argc = 0;
	snprintf(tmpdir_path, sizeof(tmpdir_path), "%s/memeut-XXXXXX", getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp");
	if (!mkdtemp(tmpdir_path)) ck_abort_msg("mkdtemp failed");
	write_fasta(fa, sizeof(fa), nplant, centered);
	snprintf(out, sizeof(out), "%s/out", tmpdir_path);
	char *e = extra ? strdup(extra) : NULL;
	argv[argc++] = strdup("meme");
	argv[argc++] = strdup(fa);
	argv[argc++] = strdup("-dna");
	argv[argc++] = strdup("-mod"); argv[argc++] = strdup(mod);
	argv[argc++] = strdup("-objfun"); argv[argc++] = strdup(objfun);
	argv[argc++] = strdup("-nmotifs"); argv[argc++] = strdup("1");
	argv[argc++] = strdup("-w"); argv[argc++] = strdup("8");
	argv[argc++] = strdup("-norand");
	argv[argc++] = strdup("-nostatus");
	argv[argc++] = strdup("-seed"); argv[argc++] = strdup("1");
	argv[argc++] = strdup("-oc"); argv[argc++] = strdup(out);
	if (e) for (char *t = strtok(e, " "); t; t = strtok(NULL, " ")) argv[argc++] = strdup(t);
	argv[argc] = NULL;
	memcpy(orig, argv, sizeof(argv));
	memset(fx, 0, sizeof(*fx));
	init_meme(argc, argv, &fx->model, &fx->best_model, &fx->neg_model,
		&fx->dataset, &fx->neg_dataset, "meme.txt", &fx->outdir, &fx->text, NULL, 0, false);
	for (int i = 0; i < argc; i++) free(orig[i]);	/* init_meme overwrites argv[0] */
	free(e);
	fx->e_step = (fx->model->mtype == Tcm) ? tcm_e_step : e_step;
}

/* Initialize the model from the best-scoring start (no EM). */
static void fix_start(FIX *fx) {
	fx->starts = get_starts(fx->dataset, fx->neg_dataset, fx->model, NULL, &fx->n_starts);
	ck_assert_int_gt(fx->n_starts, 0);
	int best = 0;
	for (int i = 1; i < fx->n_starts; i++) if (fx->starts[i].score > fx->starts[best].score) best = i;
	ck_assert(init_model(fx->starts + best, fx->model, fx->dataset, 1));
}

/* Starting point, EM and (inside em) discretize. */
static void fix_run(FIX *fx) {
	fix_start(fx);
	em(fx->model, fx->dataset, fx->neg_dataset, NULL);
}

/* As fix_run, with a start of width 12 that discretize may trim down to 6
 * (-w pins min_w to w, so lower it after the starts are made). */
static void fix_run_trim(FIX *fx) {
	fix_start(fx);
	ck_assert_int_eq(fx->model->w, 12);
	fx->model->min_w = 6;
	em(fx->model, fx->dataset, fx->neg_dataset, NULL);
}

static void fix_done(FIX *fx) {
	if (fx->text) fclose(fx->text);
	rmrf(tmpdir_path);
}

/* Number of sites with y within slack of the planted position of their sequence. */
static int n_sites_at_plant(FIX *fx, int nsites, int slack) {
	int n = 0;
	for (int k = 0; k < nsites; k++) {
		int x = fx->model->maxima[k].x, y = fx->model->maxima[k].y;
		if (plant_pos[x] >= 0 && abs(y - plant_pos[x]) <= slack) n++;
	}
	return n;
}

/* Offset y - planted position of every site must be the same, and equal to
 * `want` when want is not UNSET: a single site off by one fails. Returns the common offset. */
#define UNSET 1000
static int common_offset(FIX *fx, int nsites, int want) {
	int off = UNSET;
	for (int k = 0; k < nsites; k++) {
		int x = fx->model->maxima[k].x, y = fx->model->maxima[k].y;
		ck_assert_int_ge(plant_pos[x], 0);
		if (off == UNSET) off = y - plant_pos[x];
		ck_assert_msg(y - plant_pos[x] == off, "site %d (seq %d) offset %d, others %d", k, x, y - plant_pos[x], off);
	}
	if (want != UNSET) ck_assert_int_eq(off, want);
	return off;
}

/* Each site is in a different sequence. */
static int n_distinct_sequences(FIX *fx, int nsites) {
	int seen[NSEQ] = {0}, n = 0;
	for (int k = 0; k < nsites; k++) {
		int x = fx->model->maxima[k].x;
		if (!seen[x]) { seen[x] = 1; n++; }
	}
	return n;
}

/* After set_z, z is 1 at every selected site and nowhere else. */
static void check_z_matches_sites(FIX *fx) {
	DATASET *d = fx->dataset;
	MODEL *m = fx->model;
	int total = 0;
	for (int i = 0; i < d->n_samples; i++) {
		SAMPLE *s = d->samples[i];
		for (int j = m->invcomp ? -s->length : 0; j <= s->length; j++) {
			if (s->z[j] != 0) {
				ck_assert_msg(s->z[j] == 1.0, "seq %d z[%d] = %g", i, j, s->z[j]);
				total++;
			}
		}
	}
	ck_assert_int_eq(total, m->nsites_dis);
	for (int k = 0; k < m->nsites_dis; k++) {
		SAMPLE *s = d->samples[m->maxima[k].x];
		int j = m->maxima[k].ic ? -(m->maxima[k].y + 1) : m->maxima[k].y + 1;
		ck_assert(s->z[j] == 1.0);
	}
}

/* ------------------------------------------------------------------ */
/* discretize: Classic                                                 */
/* ------------------------------------------------------------------ */

/* OOPS: every sequence carries the motif, so all 12 are sites at the planted positions. */
START_TEST(test_discretize_classic_oops_recovers_planted_sites) {
	FIX fx;
	fix_init(&fx, "classic", "oops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	ck_assert_int_eq(n_distinct_sequences(&fx, NSEQ), NSEQ);
	ck_assert_str_eq(fx.model->cons, MOTIF);
	ck_assert(fx.model->logev < -20);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

/* ZOOPS: only 8 of 12 sequences carry the motif; the number of sites found is 8. */
START_TEST(test_discretize_classic_zoops_counts_planted_sites) {
	FIX fx;
	fix_init(&fx, "classic", "zoops", 8, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, 8);
	ck_assert_int_eq(n_sites_at_plant(&fx, 8, 0), 8);
	ck_assert_int_eq(n_distinct_sequences(&fx, 8), 8);
	ck_assert(fx.model->logev < -10);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

/* From a 12-wide start (minimum 6) Classic trims the 4 flanking columns: the
 * columns outside the planted 8-mer are random, so the window left is the motif. */
START_TEST(test_discretize_classic_trims_to_planted_width) {
	FIX fx;
	fix_init(&fx, "classic", "oops", NSEQ, 0, "-w 12");
	fix_run_trim(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_str_eq(fx.model->cons, MOTIF);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	fix_done(&fx);
}
END_TEST

/* With -nomatrim the multiple-alignment trimming step is skipped. */
START_TEST(test_discretize_classic_nomatrim) {
	FIX fx;
	fix_init(&fx, "classic", "oops", NSEQ, 0, "-nomatrim");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	fix_done(&fx);
}
END_TEST

/* -searchsize holds sequences out of EM; discretize then re-selects nsites on all sequences. */
START_TEST(test_discretize_classic_searchsize_holdout) {
	FIX fx;
	fix_init(&fx, "classic", "zoops", NSEQ, 0, "-searchsize 200");
	ck_assert_int_gt(fx.dataset->n_group[1], 0);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

/* TCM (any number of repetitions) model. */
START_TEST(test_discretize_classic_anr) {
	FIX fx;
	fix_init(&fx, "classic", "anr", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_ge(fx.model->nsites_dis, NSEQ);
	ck_assert_int_ge(n_sites_at_plant(&fx, NSEQ, 0), NSEQ - 1);
	fix_done(&fx);
}
END_TEST

/* ------------------------------------------------------------------ */
/* discretize: discriminative, centrality and non-zero objectives       */
/* ------------------------------------------------------------------ */

/* These objectives keep the alignment of the start word the discriminative
 * start search picks, which here sits one base left of the planted motif
 * (window CGATTACA for GATTACAG; see bugs-discretize_objfun.md). Every site
 * must share one offset, and it must be 0 or -1: all sites hold seven planted columns. */
static void check_planted_recovered(FIX *fx, int min_sites) {
	int n = fx->model->nsites_dis;
	int off;
	ck_assert_int_ge(n, min_sites);
	off = common_offset(fx, n, UNSET);
	ck_assert_msg(off == 0 || off == -1, "common offset %d", off);
	ck_assert_int_eq(n_distinct_sequences(fx, n), n);
	ck_assert(fx->model->logpv < 0);
	ck_assert(fx->model->logev < 0);
	check_z_matches_sites(fx);
}

START_TEST(test_discretize_de_mhg) {
	FIX fx;
	fix_init(&fx, "de", "zoops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_de_mrs) {
	FIX fx;
	fix_init(&fx, "de", "zoops", NSEQ, 0, "-test mrs");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_de_mbn) {
	FIX fx;
	fix_init(&fx, "de", "zoops", NSEQ, 0, "-test mbn");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST

/* OOPS uses the rank-sum test whatever the requested test. */
START_TEST(test_discretize_de_oops) {
	FIX fx;
	fix_init(&fx, "de", "oops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_distinct_sequences(&fx, NSEQ), NSEQ);
	ck_assert(fx.model->logpv < 0);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_se) {
	FIX fx;
	fix_init(&fx, "se", "zoops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST

/* -hsfrac 0 with SE: no unbiased p-value is computed after trimming. */
START_TEST(test_discretize_se_no_holdout) {
	FIX fx;
	fix_init(&fx, "se", "zoops", NSEQ, 0, "-hsfrac 0");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_ge(fx.model->nsites_dis, 2);
	{
		int off = common_offset(&fx, fx.model->nsites_dis, UNSET);
		ck_assert_msg(off == 0 || off == -1, "common offset %d", off);
	}
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_nz) {
	FIX fx;
	fix_init(&fx, "nz", "zoops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert(fx.model->logev < 0);
	ck_assert_int_ge(fx.model->nsites_dis, 2);
	{
		int off = common_offset(&fx, fx.model->nsites_dis, UNSET);
		ck_assert_msg(off == 0 || off == -1, "common offset %d", off);
	}
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_ce) {
	FIX fx;
	fix_init(&fx, "ce", "zoops", NSEQ, 1, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST

START_TEST(test_discretize_cd) {
	FIX fx;
	fix_init(&fx, "cd", "zoops", NSEQ, 1, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	fix_done(&fx);
}
END_TEST


/* Both strands: the odd sequences carry the reverse complement of the motif,
 * so their sites are reported on the reverse strand and z is set at -(y+1). */
START_TEST(test_discretize_classic_revcomp) {
	FIX fx;
	fix_init(&fx, "classic", "zoops", NSEQ, 0, "-revcomp");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	for (int k = 0; k < NSEQ; k++) ck_assert_int_eq(fx.model->maxima[k].ic != 0, plant_ic[fx.model->maxima[k].x]);
	check_z_matches_sites(&fx);
	for (int i = 1; i < NSEQ; i += 2) {
		SAMPLE *s = fx.dataset->samples[i];
		ck_assert(s->z[-(plant_pos[i] + 1)] == 1.0);
		ck_assert(s->z[plant_pos[i] + 1] == 0.0);
	}
	fix_done(&fx);
}
END_TEST

/* NC is scored like Classic: same planted sites, and the e-value is at least as
 * significant as the Classic OOPS run's threshold. A smoke test, nothing here is
 * specific to NC beyond the objective being accepted. */
START_TEST(test_discretize_nc) {
	FIX fx;
	fix_init(&fx, "nc", "oops", NSEQ, 0, NULL);
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert(fx.model->logev < -20);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	fix_done(&fx);
}
END_TEST

/* Fewer maxima than min_nsites: no sites. */
START_TEST(test_discretize_classic_too_few_sites) {
	FIX fx;
	fix_init(&fx, "classic", "zoops", NSEQ, 0, NULL);
	fix_start(&fx);
	/* z is uninitialized until the first E-step; em() runs it before discretize() */
	fx.e_step(fx.model, fx.dataset);
	fx.dataset->n_group[0] = 3 * NSEQ;
	fx.dataset->min_nsites = 2 * NSEQ;
	discretize(fx.model, fx.dataset, fx.neg_dataset, fx.e_step);
	ck_assert_int_eq(fx.model->nsites_dis, 0);
	fix_done(&fx);
}
END_TEST

/* SE from a 12-wide start with minimum width 6: the trimmed window is the planted
 * 8-mer at every site. */
START_TEST(test_discretize_se_trims_wide_start) {
	FIX fx;
	fix_init(&fx, "se", "zoops", NSEQ, 0, "-w 12");
	fix_run_trim(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_str_eq(fx.model->cons, MOTIF);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST

/* DE from a 12-wide start: the window is trimmed (w < 12) to between min_w and
 * the planted width, and at every site lies inside the planted 8-mer at one
 * common offset, so that the consensus is a substring of the motif. */
START_TEST(test_discretize_de_trims_wide_start) {
	FIX fx;
	fix_init(&fx, "de", "zoops", NSEQ, 0, "-w 12");
	fix_run_trim(&fx);
	int w = fx.model->w;
	ck_assert_int_ge(w, 6);
	ck_assert_int_le(w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	int off = common_offset(&fx, NSEQ, UNSET);
	ck_assert_int_ge(off, 0);
	ck_assert_int_le(off + w, PLEN);
	ck_assert_int_eq(strncmp(fx.model->cons, &MOTIF[off], w), 0);
	check_z_matches_sites(&fx);
	fix_done(&fx);
}
END_TEST


/* A palindromic motif with -pal: both strands score the same, all sites found. */
START_TEST(test_discretize_classic_palindrome) {
	FIX fx;
	fix_init(&fx, "classic", "zoops", NSEQ, 0, "-revcomp -pal");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	ck_assert_int_eq(n_sites_at_plant(&fx, NSEQ, 0), NSEQ);
	ck_assert_str_eq(fx.model->cons, PAL_MOTIF);
	fix_done(&fx);
}
END_TEST

/* Non-Classic objectives rank sites by the LLR of the better strand. */
START_TEST(test_discretize_de_revcomp) {
	FIX fx;
	fix_init(&fx, "de", "zoops", NSEQ, 0, "-revcomp");
	fix_run(&fx);
	ck_assert_int_eq(fx.model->w, PLEN);
	check_planted_recovered(&fx, NSEQ);
	for (int k = 0; k < fx.model->nsites_dis; k++) ck_assert_int_eq(fx.model->maxima[k].ic != 0, plant_ic[fx.model->maxima[k].x]);
	fix_done(&fx);
}
END_TEST

extern int int_cmp(const void *a, const void *b);

/* int_cmp orders ints ascending for qsort. */
START_TEST(test_int_cmp) {
	int a = 3, b = 7;
	ck_assert_int_lt(int_cmp(&a, &b), 0);
	ck_assert_int_gt(int_cmp(&b, &a), 0);
	ck_assert_int_eq(int_cmp(&a, &a), 0);
	int v[5] = {9, -2, 5, 0, 5};
	qsort(v, 5, sizeof(int), int_cmp);
	int want[5] = {-2, 0, 5, 5, 9};
	for (int i = 0; i < 5; i++) ck_assert_int_eq(v[i], want[i]);
}
END_TEST

/* An objective function value outside the enum is fatal. */
START_TEST(test_discretize_unknown_objfun_exits) {
	FIX fx;
	fix_init(&fx, "classic", "oops", NSEQ, 0, NULL);
	fix_start(&fx);
	fx.dataset->objfun = (OBJTYPE) 99;
	expect_exit_message("Unknown type of objective function");
	discretize(fx.model, fx.dataset, fx.neg_dataset, fx.e_step);
}
END_TEST

/* ------------------------------------------------------------------ */
/* estep_maxima_nsites                                                 */
/* ------------------------------------------------------------------ */

static const bool ALL_GROUPS[3] = {true, true, true};

/* Classic scores maxima by z; after the call they are sorted by it, and the
 * highest-scoring ones are the planted sites. */
START_TEST(test_estep_maxima_nsites_classic_sorts_maxima) {
	FIX fx;
	double log_pv = 0, llr = 0, thr = 0;
	bool g[3] = {true, true, true};
	fix_init(&fx, "classic", "zoops", 8, 0, NULL);
	fix_run(&fx);
	/* the return value (0 without a threshold) is not asserted */
	(void) estep_maxima_nsites(fx.model, fx.dataset, NULL, fx.e_step, g, g, 2, NSEQ, -BIG, &log_pv, &llr, &thr);
	for (int i = 1; i < NSEQ; i++) ck_assert(fx.model->maxima[i - 1].prob >= fx.model->maxima[i].prob);
	ck_assert_int_eq(n_sites_at_plant(&fx, 8, 0), 8);
	/* arbitrary margins: the 8 planted sites are near 1, the rest near 0 */
	ck_assert(fx.model->maxima[7].prob > 0.9);
	ck_assert(fx.model->maxima[8].prob < 0.1);
	fix_done(&fx);
}
END_TEST

/* A site-probability threshold selects the maxima with prob >= threshold. */
START_TEST(test_estep_maxima_nsites_classic_threshold) {
	FIX fx;
	double log_pv = 0, llr = 0, thr = 0;
	bool g[3] = {true, true, true};
	fix_init(&fx, "classic", "zoops", 8, 0, NULL);
	fix_run(&fx);
	int n = estep_maxima_nsites(fx.model, fx.dataset, NULL, fx.e_step, g, g, 2, NSEQ, 0.5, &log_pv, &llr, &thr);
	int want = 0;
	for (int i = 0; i < NSEQ; i++) if (fx.model->maxima[i].prob >= 0.5) want++;
	ck_assert_int_eq(want, 8);
	ck_assert_int_eq(n, want);
	fix_done(&fx);
}
END_TEST

/* The OOPS model ignores the threshold: nsites is min_nsites. */
START_TEST(test_estep_maxima_nsites_oops_uses_min_nsites) {
	FIX fx;
	double log_pv = 0, llr = 0, thr = 0;
	bool g[3] = {true, true, true};
	fix_init(&fx, "classic", "oops", NSEQ, 0, NULL);
	fix_run(&fx);
	int n = estep_maxima_nsites(fx.model, fx.dataset, NULL, fx.e_step, g, g, 5, NSEQ, 0.5, &log_pv, &llr, &thr);
	ck_assert_int_eq(n, 5);
	fix_done(&fx);
}
END_TEST

/* DE: primary maxima are ranked among all (primary and control) maxima, the
 * control maxima are removed, and nsites/p-value come from the Fisher exact
 * test; check them against a reference over every candidate nsites. */
START_TEST(test_estep_maxima_nsites_de_matches_reference) {
	FIX fx;
	double log_pv = 0, llr = 0, thr = 0;
	fix_init(&fx, "de", "zoops", NSEQ, 0, NULL);
	fix_run(&fx);
	int npos = fx.dataset->n_samples, nneg = fx.neg_dataset->n_samples;
	int n = estep_maxima_nsites(fx.model, fx.dataset, fx.neg_dataset, fx.e_step,
		(bool *) ALL_GROUPS, (bool *) ALL_GROUPS, 2, npos, -BIG, &log_pv, &llr, &thr);
	double best = 0;
	int best_n = 0;
	for (int N = 2; N <= npos; N++) {
		int rank = fx.model->maxima[N - 1].rank;
		double lp = ref_log_hyper_tail(npos + nneg, npos, rank, N);
		/* ties go to the larger nsites */
		if (best_n == 0 || lp <= best + 1e-9) { if (best_n == 0 || lp < best) best = lp; best_n = N; }
	}
	ck_assert_int_eq(n, best_n);
	MEME_UT_ASSERT_NEAR(log_pv, best, 1e-9);
	/* ranks of the kept positives increase and none is a control site */
	for (int i = 1; i < npos; i++) ck_assert_int_gt(fx.model->maxima[i].rank, fx.model->maxima[i - 1].rank);
	for (int i = 0; i < npos; i++) ck_assert(!fx.model->maxima[i].negative);
	/* the ranksum field is the running sum of the positive ranks */
	double rs = 0;
	for (int i = 0; i < npos; i++) {
		rs += fx.model->maxima[i].rank;
		MEME_UT_ASSERT_NEAR(fx.model->maxima[i].ranksum, rs, 0);
	}
	fix_done(&fx);
}
END_TEST

/* A DE threshold fixes nsites to the number of sites at or above it. */
START_TEST(test_estep_maxima_nsites_de_threshold) {
	FIX fx;
	double log_pv = 0, llr = 0, thr = 0;
	fix_init(&fx, "de", "zoops", NSEQ, 0, NULL);
	fix_run(&fx);
	int npos = fx.dataset->n_samples;
	/* find the planted-site probability scale first */
	estep_maxima_nsites(fx.model, fx.dataset, fx.neg_dataset, fx.e_step,
		(bool *) ALL_GROUPS, (bool *) ALL_GROUPS, 2, npos, -BIG, &log_pv, &llr, &thr);
	double cut = fx.model->maxima[5].prob;
	int want = 0;
	for (int i = 0; i < npos; i++) if (fx.model->maxima[i].prob >= cut) want++;
	int n = estep_maxima_nsites(fx.model, fx.dataset, fx.neg_dataset, fx.e_step,
		(bool *) ALL_GROUPS, (bool *) ALL_GROUPS, 2, npos, cut, &log_pv, &llr, &thr);
	ck_assert_int_eq(n, want);
	fix_done(&fx);
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_discretize_objfun_suite(void) {
	Suite *s = suite_create("discretize_objfun");
	TCase *tc;

	tc = tcase_create("set_z");
	tcase_add_test(tc, test_set_z_forward_strand);
	tcase_add_test(tc, test_set_z_reverse_strand);
	tcase_add_test(tc, test_set_z_clears_and_limits);
	tcase_add_test(tc, test_set_z_clear_range_forward_only);
	tcase_add_exit_test(tc, test_set_z_negative_site_exits, 1);
	suite_add_tcase(s, tc);

	tc = tcase_create("int_cmp");
	tcase_add_test(tc, test_int_cmp);
	suite_add_tcase(s, tc);

	tc = tcase_create("column_re");
	tcase_add_test(tc, test_get_column_re_list_sorted_ascending);
	suite_add_tcase(s, tc);

	tc = tcase_create("get_best_nsites");
	tcase_add_test(tc, test_get_best_nsites_mhg);
	tcase_add_test(tc, test_get_best_nsites_mhg_perfect_split);
	tcase_add_test(tc, test_get_best_nsites_tie_takes_larger_nsites);
	tcase_add_test(tc, test_get_best_nsites_mbn);
	tcase_add_test(tc, test_get_best_nsites_ranksum_test);
	tcase_add_test(tc, test_get_best_nsites_oops_uses_ranksum);
	tcase_add_test(tc, test_get_best_nsites_caps_max_nsites);
	tcase_add_test(tc, test_get_best_nsites_min_too_large);
	tcase_add_test(tc, test_get_best_nsites_ce);
	tcase_add_test(tc, test_get_best_nsites_cd);
	suite_add_tcase(s, tc);

	tc = tcase_create("discretize");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_discretize_classic_oops_recovers_planted_sites);
	tcase_add_test(tc, test_discretize_classic_zoops_counts_planted_sites);
	tcase_add_test(tc, test_discretize_classic_trims_to_planted_width);
	tcase_add_test(tc, test_discretize_classic_nomatrim);
	tcase_add_test(tc, test_discretize_classic_searchsize_holdout);
	tcase_add_test(tc, test_discretize_classic_anr);
	tcase_add_test(tc, test_discretize_de_mhg);
	tcase_add_test(tc, test_discretize_de_mrs);
	tcase_add_test(tc, test_discretize_de_mbn);
	tcase_add_test(tc, test_discretize_de_oops);
	tcase_add_test(tc, test_discretize_se);
	tcase_add_test(tc, test_discretize_se_no_holdout);
	tcase_add_test(tc, test_discretize_nz);
	tcase_add_test(tc, test_discretize_ce);
	tcase_add_test(tc, test_discretize_cd);
	tcase_add_test(tc, test_discretize_classic_revcomp);
	tcase_add_test(tc, test_discretize_classic_palindrome);
	tcase_add_test(tc, test_discretize_de_revcomp);
	tcase_add_test(tc, test_discretize_nc);
	tcase_add_test(tc, test_discretize_classic_too_few_sites);
	tcase_add_test(tc, test_discretize_se_trims_wide_start);
	tcase_add_test(tc, test_discretize_de_trims_wide_start);
	tcase_add_exit_test(tc, test_discretize_unknown_objfun_exits, 1);
	suite_add_tcase(s, tc);

	tc = tcase_create("estep_maxima_nsites");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_estep_maxima_nsites_classic_sorts_maxima);
	tcase_add_test(tc, test_estep_maxima_nsites_classic_threshold);
	tcase_add_test(tc, test_estep_maxima_nsites_oops_uses_min_nsites);
	tcase_add_test(tc, test_estep_maxima_nsites_de_matches_reference);
	tcase_add_test(tc, test_estep_maxima_nsites_de_threshold);
	suite_add_tcase(s, tc);

	return s;
}

/* init_meme keeps global state and the exit tests terminate the process, so every
 * test runs in its own process even when CK_FORK=no is set in the environment. */
int main(void) {
	SRunner *sr = srunner_create(make_discretize_objfun_suite());
	srunner_set_fork_status(sr, CK_FORK);
	srunner_run_all(sr, CK_NORMAL);
	int nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	return nfail ? 1 : 0;
}
