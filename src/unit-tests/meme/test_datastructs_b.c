/* Part datastructs_b: motif.c meme_util.c seed.c seed_diffs.c sp_matrix.c partition.c */
/* The C99 build of the tests must not emit the inline copies in mtwist.h. */
#define MT_GENERATE_CODE_IN_HEADER 0
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#include <math.h>
#include "meme-ut.h"
#include "meme.h"
#include "motif.h"
#include "motif-spec.h"
#include "matrix.h"
#include "array.h"
#include "heap.h"
#include "seed.h"
#include "seed_diffs.h"
#include "sp_matrix.h"
#include "partition.h"
#include "string-builder.h"
#include "alphabet.h"

/* Not declared in any header. */
extern int ap_cmp(const void *p1, const void *p2);
extern int idx_cmp(const void *p1, const void *p2);

/* Same layout as the file-local AP_T of motif.c. */
typedef struct {
	uint8_t idx;
	double prob;
} UT_AP;

/* Every test that writes files uses its own directory under TMPDIR (default /tmp), made by
 * ut_setup before the test and removed by ut_teardown (and at exit, for failed tests). */
static char ut_dir[1024];
static char fixture_path[1100], plib_path[1100], bg_path[1100], bgseq_path[1100];

static void ut_teardown(void) {
	if (ut_dir[0] == '\0') return;
	remove(fixture_path);
	remove(plib_path);
	remove(bg_path);
	remove(bgseq_path);
	rmdir(ut_dir);
	ut_dir[0] = '\0';
}

static void ut_setup(void) {
	const char *tmp = getenv("TMPDIR");
	snprintf(ut_dir, sizeof(ut_dir), "%s/ut_dsb_XXXXXX", (tmp != NULL && *tmp) ? tmp : "/tmp");
	if (mkdtemp(ut_dir) == NULL) {
		ut_dir[0] = '\0';
		ck_abort_msg("mkdtemp failed");
	}
	snprintf(fixture_path, sizeof(fixture_path), "%s/fixture.fa", ut_dir);
	snprintf(plib_path, sizeof(plib_path), "%s/plib.txt", ut_dir);
	snprintf(bg_path, sizeof(bg_path), "%s/bg.txt", ut_dir);
	snprintf(bgseq_path, sizeof(bgseq_path), "%s/bgseq.fa", ut_dir);
	atexit(ut_teardown);
}

/* ------------------------------------------------------------------ */
/* Fixtures                                                            */
/* ------------------------------------------------------------------ */

/* Deterministic pseudo-random DNA of length len with motif planted at off (off < 0: none). */
static void make_seq(char *out, int len, unsigned seed, const char *motif, int off) {
	unsigned x = seed * 2654435761u + 12345u;
	int i;
	for (i = 0; i < len; i++) {
		x = x * 1103515245u + 12345u;
		out[i] = "ACGT"[(x >> 16) & 3];
	}
	out[len] = '\0';
	if (off >= 0) memcpy(out + off, motif, strlen(motif));
}

#define MOTIF "ACCGTAGG"
#define NPLANT 6
static char plant_buf[NPLANT][64];
static const char *plant_seqs[NPLANT];
static const int plant_offs[NPLANT] = {3, 10, 0, 14, 7, 11};

static void make_plant(void) {
	int i;
	for (i = 0; i < NPLANT; i++) {
		make_seq(plant_buf[i], 24, 100 + i, MOTIF, plant_offs[i]);
		plant_seqs[i] = plant_buf[i];
	}
}

/* Build a dataset and model with init_meme (it keeps global option state, so one build per
 * test). The sequences stay in fixture_path until the test removes it. */
static DATASET *build(const char **seqs, int n, MODEL **model_p, const char *opts) {
	FILE *f = fopen(fixture_path, "w");
	char buf[512];
	char *argv[64];
	int argc = 0, i;
	ck_assert(f != NULL);
	for (i = 0; i < n; i++) fprintf(f, ">s%d\n%s\n", i, seqs[i]);
	fclose(f);
	argv[argc++] = strdup("meme");
	argv[argc++] = strdup(fixture_path);
	snprintf(buf, sizeof(buf), "-text -nostatus -nmotifs 1 %s", opts);
	for (char *t = strtok(buf, " "); t != NULL; t = strtok(NULL, " ")) argv[argc++] = strdup(t);
	argv[argc] = NULL;
	MODEL *model, *best, *neg;
	DATASET *ds, *cds;
	char *od;
	FILE *to;
	init_meme(argc, argv, &model, &best, &neg, &ds, &cds, "meme.txt", &od, &to, NULL, 0, false);
	if (model_p) *model_p = model;
	return ds;
}

/* A DNA dataset with the fields the hand-driven functions read. */
static DATASET *hand_dataset(int main_hs, double hs_decrease, bool w_branch) {
	DATASET *d = calloc(1, sizeof(DATASET));
	d->alph = alph_dna();
	d->objfun = DE;	/* get_log_sig returns -score for every objective function except classic and nc */
	d->main_hs = main_hs;
	d->hs_decrease = hs_decrease;
	d->branch_params = calloc(1, sizeof(BRANCH_PARAMS));
	d->branch_params->w_branch = w_branch;
	return d;
}

static void free_hand_dataset(DATASET *d) {
	alph_release(d->alph);
	free(d->branch_params);
	free(d);
}

/* A sample of the given length with all weights w0 and room for not_o. */
static SAMPLE *hand_sample(int len, float w0) {
	SAMPLE *s = calloc(1, sizeof(SAMPLE));
	int j;
	s->length = len;
	s->weights = calloc(len, sizeof(WEIGHTS_T));
	for (j = 0; j < len; j++) s->weights[j] = w0;
	s->not_o = calloc(len, sizeof(double));
	s->log_not_o = calloc(len, sizeof(int));
	s->z_buf = calloc(2 * len + 1, sizeof(Z_T));
	s->z = s->z_buf + len;
	return s;
}

static void free_hand_sample(SAMPLE *s) {
	free(s->weights);
	free(s->not_o);
	free(s->log_not_o);
	free(s->z_buf);
	free(s);
}

static int code(char c) {
	switch (c) {
	case 'A': return 0;
	case 'C': return 1;
	case 'G': return 2;
	default: return 3;
	}
}

/* Reads a whole temporary file into a malloc'd string. */
static char *slurp(FILE *f) {
	long n;
	char *buf;
	fflush(f);
	fseek(f, 0, SEEK_END);
	n = ftell(f);
	rewind(f);
	buf = calloc(n + 1, 1);
	ck_assert_int_eq((long) fread(buf, 1, n, f), n);
	return buf;
}

static MODEL *hand_model(MOTYPE mtype, bool invcomp, int w, int n_maxima) {
	MODEL *m = calloc(1, sizeof(MODEL));
	m->mtype = mtype;
	m->invcomp = invcomp;
	m->w = w;
	m->nsites_dis = n_maxima;
	m->maxima = calloc(n_maxima ? n_maxima : 1, sizeof(p_prob));
	return m;
}

static void free_hand_model(MODEL *m) {
	free(m->maxima);
	free(m);
}


/* ------------------------------------------------------------------ */
/* partition.c                                                         */
/* ------------------------------------------------------------------ */

START_TEST(test_new_partition) {
	PARTITION *p = new_partition(3, 9, 6, 2, 8, 5);
	ck_assert_int_eq(p->min_w, 3);
	ck_assert_int_eq(p->max_w, 9);
	ck_assert_int_eq(p->central_w, 6);
	ck_assert_int_eq(p->min_n, 2);
	ck_assert_int_eq(p->max_n, 8);
	ck_assert_int_eq(p->central_n, 5);
	free(p);
}
END_TEST

START_TEST(test_new_partition_distinct_objects) {
	PARTITION *a = new_partition(1, 2, 1, 3, 4, 3);
	PARTITION *b = new_partition(5, 6, 5, 7, 8, 7);
	ck_assert(a != b);
	ck_assert_int_eq(a->min_w, 1);
	ck_assert_int_eq(b->min_w, 5);
	free(a);
	free(b);
}
END_TEST

/* Pins the current output. */
START_TEST(test_print_partition) {
	PARTITION *p = new_partition(3, 9, 6, 2, 8, 5);
	FILE *f = tmpfile();
	print_partition(p, f);
	char *got = slurp(f);
	ck_assert_str_eq(got,
		"-------------PARTITION OBJECT-------------\n"
		"min_w = 3, max_w = 9. min_n = 2, max_n = 8.\n"
		"-----------END PARTITION OBJECT-----------\n");
	free(got);
	fclose(f);
	free(p);
}
END_TEST

/* ------------------------------------------------------------------ */
/* seed.c                                                              */
/* ------------------------------------------------------------------ */

START_TEST(test_new_seed_fields_and_string_copy) {
	char buf[8] = "ACGT";
	SEED *s = new_seed(buf, 1.5, 3, 7, 5);
	buf[0] = 'T';	/* the seed owns a copy */
	ck_assert_str_eq(get_str_seed(s), "ACGT");
	MEME_UT_ASSERT_NEAR(get_seed_score(s), 1.5, 0);
	ck_assert_int_eq(s->iseq, 3);
	ck_assert_int_eq(s->ipos, 7);
	ck_assert_int_eq(s->nsites0, 5);
	ck_assert_int_eq(get_width(s), 4);
	free_seed(s);
}
END_TEST

START_TEST(test_get_width_is_string_length) {
	SEED *s = new_seed("A", 0.0, 0, 0, 0);
	SEED *t = new_seed("ACGTACGTAC", 0.0, 0, 0, 0);
	ck_assert_int_eq(get_width(s), 1);
	ck_assert_int_eq(get_width(t), 10);
	free_seed(s);
	free_seed(t);
}
END_TEST

START_TEST(test_set_seed_overwrites_fields) {
	SEED *s = new_seed("AAAA", 1.0, 1, 1, 1);
	set_seed(s, "GGTT", 5, 9.25, 4, 6, 8);
	ck_assert_str_eq(get_str_seed(s), "GGTT");
	MEME_UT_ASSERT_NEAR(get_seed_score(s), 9.25, 0);
	ck_assert_int_eq(s->iseq, 4);
	ck_assert_int_eq(s->ipos, 6);
	ck_assert_int_eq(s->nsites0, 8);
	free_seed(s);
}
END_TEST

/* compare_seed orders by score, then smaller iseq, smaller ipos, smaller nsites0 and
 * lexicographically smaller string first (each returns 1 when s1 comes "first"). */
START_TEST(test_compare_seed_score) {
	SEED *hi = new_seed("AAAA", 2.0, 5, 5, 5);
	SEED *lo = new_seed("AAAA", 1.0, 0, 0, 0);
	ck_assert_int_eq(compare_seed(hi, lo), 1);
	ck_assert_int_eq(compare_seed(lo, hi), -1);
	free_seed(hi);
	free_seed(lo);
}
END_TEST

START_TEST(test_compare_seed_tiebreaks) {
	SEED *a = new_seed("CCCC", 1.0, 2, 4, 6);
	SEED *iseq = new_seed("CCCC", 1.0, 3, 4, 6);
	SEED *ipos = new_seed("CCCC", 1.0, 2, 5, 6);
	SEED *ns = new_seed("CCCC", 1.0, 2, 4, 7);
	SEED *str = new_seed("CCCG", 1.0, 2, 4, 6);
	ck_assert_int_eq(compare_seed(a, iseq), 1);
	ck_assert_int_eq(compare_seed(iseq, a), -1);
	ck_assert_int_eq(compare_seed(a, ipos), 1);
	ck_assert_int_eq(compare_seed(ipos, a), -1);
	ck_assert_int_eq(compare_seed(a, ns), 1);
	ck_assert_int_eq(compare_seed(ns, a), -1);
	ck_assert_int_eq(compare_seed(a, str), 1);
	ck_assert_int_eq(compare_seed(str, a), -1);
	free_seed(a);
	free_seed(iseq);
	free_seed(ipos);
	free_seed(ns);
	free_seed(str);
}
END_TEST

START_TEST(test_compare_seed_equal) {
	SEED *a = new_seed("CCCC", 1.0, 2, 4, 6);
	SEED *b = new_seed("CCCC", 1.0, 2, 4, 6);
	ck_assert_int_eq(compare_seed(a, b), 0);
	ck_assert_int_eq(compare_seed(a, a), 0);
	free_seed(a);
	free_seed(b);
}
END_TEST

START_TEST(test_copy_seed) {
	SEED *a = new_seed("GATTACA", -3.5, 8, 2, 11);
	SEED *b = copy_seed(a);
	ck_assert(a != b);
	ck_assert(a->str_seed != b->str_seed);
	ck_assert_int_eq(compare_seed(a, b), 0);
	ck_assert_str_eq(get_str_seed(b), "GATTACA");
	MEME_UT_ASSERT_NEAR(get_seed_score(b), -3.5, 0);
	ck_assert_int_eq(b->iseq, 8);
	ck_assert_int_eq(b->ipos, 2);
	ck_assert_int_eq(b->nsites0, 11);
	b->str_seed[0] = 'T';	/* the copy is deep */
	ck_assert_str_eq(get_str_seed(a), "GATTACA");
	free_seed(a);
	free_seed(b);
}
END_TEST

/* A=0 C=1 G=2 T=3 in the DNA alphabet. */
START_TEST(test_get_e_seed) {
	ALPH_T *alph = alph_dna();
	SEED *s = new_seed("ACGTTGCA", 0.0, 0, 0, 0);
	uint8_t *e = get_e_seed(alph, s);
	static const uint8_t want[8] = {0, 1, 2, 3, 3, 2, 1, 0};
	ck_assert_int_eq(memcmp(e, want, 8), 0);
	free(e);
	free_seed(s);
	alph_release(alph);
}
END_TEST

START_TEST(test_to_e_seed) {
	ALPH_T *alph = alph_dna();
	int len = -1;
	uint8_t *e = to_e_seed(alph, "TTAC", &len);
	ck_assert_int_eq(len, 4);
	ck_assert_int_eq(e[0], 3);
	ck_assert_int_eq(e[1], 3);
	ck_assert_int_eq(e[2], 0);
	ck_assert_int_eq(e[3], 1);
	free(e);
	alph_release(alph);
}
END_TEST

START_TEST(test_to_str_seed) {
	ALPH_T *alph = alph_dna();
	uint8_t e[4] = {3, 2, 1, 0};
	char *s = to_str_seed(alph, e, 4);
	ck_assert_str_eq(s, "TGCA");
	free(s);
	s = to_str_seed(alph, e, 2);	/* the width argument truncates */
	ck_assert_str_eq(s, "TG");
	free(s);
	alph_release(alph);
}
END_TEST

START_TEST(test_to_e_seed_protein_roundtrip) {
	ALPH_T *alph = alph_protein();
	int len;
	/* ACDEFGHIKLMNPQRSTVWY: the letter at index i encodes to i */
	uint8_t *e = to_e_seed(alph, "ACDWY", &len);
	ck_assert_int_eq(len, 5);
	ck_assert_int_eq(e[0], 0);
	ck_assert_int_eq(e[1], 1);
	ck_assert_int_eq(e[2], 2);
	ck_assert_int_eq(e[3], 18);
	ck_assert_int_eq(e[4], 19);
	char *s = to_str_seed(alph, e, len);
	ck_assert_str_eq(s, "ACDWY");
	free(s);
	free(e);
	alph_release(alph);
}
END_TEST

/* Pins the current output. */
START_TEST(test_print_seed) {
	SEED *s = new_seed("ACGT", 1.5, 3, 7, 5);
	FILE *f = tmpfile();
	char stars[64], dashes[64];
	char want[512];
	memset(dashes, '-', 50);
	dashes[50] = '\0';
	memset(stars, '*', 50);
	stars[50] = '\0';
	print_seed(f, s);
	char *got = slurp(f);
	snprintf(want, sizeof(want),
		"%s\nSEED:\nstr_seed: ACGT\nscore: 1.500000\niseq: 3\nipos: 7\nnsites0: 5\n%s\n\n\n", dashes, stars);
	ck_assert_str_eq(got, want);
	free(got);
	fclose(f);
	free_seed(s);
}
END_TEST

/* Pins the current output for the NULL cases. */
START_TEST(test_print_seed_null_and_null_string) {
	FILE *f = tmpfile();
	SEED s;
	print_seed(f, NULL);
	char *got = slurp(f);
	ck_assert(strstr(got, "SEED:\nNULL\n") != NULL);
	free(got);
	fclose(f);
	f = tmpfile();
	s.str_seed = NULL;
	s.score = 0;
	s.iseq = 1;
	s.ipos = 2;
	s.nsites0 = 3;
	print_seed(f, &s);
	got = slurp(f);
	ck_assert(strstr(got, "str_seed: NULL\nscore: 0.000000\niseq: 1\nipos: 2\nnsites0: 3\n") != NULL);
	free(got);
	fclose(f);
}
END_TEST

/* ------------------------------------------------------------------ */
/* seed_diffs.c and get_n_strdiffs / vector_subtract                    */
/* ------------------------------------------------------------------ */

static int ut_lmap[MAXALPH][MAXALPH];

/* Every entry distinct so a wrong row or column shows up. */
static int lmap_val(int a, int b) {
	return 31 * a * a + 17 * a + 5 * a * b + b;
}

static void fill_lmap(void) {
	int a, b;
	for (a = 0; a < MAXALPH; a++) for (b = 0; b < MAXALPH; b++) ut_lmap[a][b] = lmap_val(a, b);
}

/* The difference column of one position: lmap[new letter] - lmap[old letter], where a
 * letter missing from one seed counts as an all-zero column. */
static void check_col(int *col, int new_letter, int old_letter) {
	int k;
	for (k = 0; k < MAXALPH; k++) {
		int n = new_letter < 0 ? 0 : lmap_val(new_letter, k);
		int o = old_letter < 0 ? 0 : lmap_val(old_letter, k);
		ck_assert_int_eq(col[k], n - o);
	}
}

START_TEST(test_seed_diffs_substitution) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGT", "ACCT", ut_lmap);
	int lo, ln;
	ck_assert_int_eq(get_n_diffs(sd), 1);
	ck_assert_int_eq(get_seed_shift(sd), 0);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 2);
	check_col(get_diff_cols(sd)[0], code('C'), code('G'));
	get_seed_lengths(sd, &lo, &ln);
	ck_assert_int_eq(lo, 4);
	ck_assert_int_eq(ln, 4);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

START_TEST(test_seed_diffs_identical_seeds) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGTA", "ACGTA", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 0);
	ck_assert_int_eq(get_seed_shift(sd), 0);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

START_TEST(test_seed_diffs_two_substitutions) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "AAAA", "ACGA", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 2);
	ck_assert_int_eq(get_seed_shift(sd), 0);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 1);
	ck_assert_int_eq(get_diff_idxs(sd)[1], 2);
	check_col(get_diff_cols(sd)[0], code('C'), code('A'));
	check_col(get_diff_cols(sd)[1], code('G'), code('A'));
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* The new seed has one more letter at its right end. */
START_TEST(test_seed_diffs_new_seed_longer_right) {
	ALPH_T *alph = alph_dna();
	int lo, ln;
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACG", "ACGT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 1);
	ck_assert_int_eq(get_seed_shift(sd), 0);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 3);
	check_col(get_diff_cols(sd)[0], code('T'), -1);
	get_seed_lengths(sd, &lo, &ln);
	ck_assert_int_eq(lo, 3);
	ck_assert_int_eq(ln, 4);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* The new seed lacks the old seed's first letter: it starts one to the right of the old
 * one, and the old letter sits at index -1 relative to the new start. */
START_TEST(test_seed_diffs_new_seed_shorter_left) {
	ALPH_T *alph = alph_dna();
	int lo, ln;
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGT", "CGT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 1);
	ck_assert_int_eq(get_seed_shift(sd), 1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], -1);
	check_col(get_diff_cols(sd)[0], -1, code('A'));
	get_seed_lengths(sd, &lo, &ln);
	ck_assert_int_eq(lo, 4);
	ck_assert_int_eq(ln, 3);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* The new seed has an extra first letter: it starts one to the left of the old one. */
START_TEST(test_seed_diffs_new_seed_longer_left) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "CGT", "ACGT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 1);
	ck_assert_int_eq(get_seed_shift(sd), -1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 0);
	check_col(get_diff_cols(sd)[0], code('A'), -1);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* The new seed lacks the old seed's last letter. */
START_TEST(test_seed_diffs_new_seed_shorter_right) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGT", "ACG", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 1);
	ck_assert_int_eq(get_seed_shift(sd), 0);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 3);
	check_col(get_diff_cols(sd)[0], -1, code('T'));
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* Equal-length seeds that are the same text shifted by one position: two overhangs. */
START_TEST(test_seed_diffs_equal_length_shifted_right) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	/* new[0..3] = CGTA = old[1..4], so new starts one to the right of old */
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGTA", "CGTAC", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 2);
	ck_assert_int_eq(get_seed_shift(sd), 1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], -1);
	ck_assert_int_eq(get_diff_idxs(sd)[1], 4);
	check_col(get_diff_cols(sd)[0], -1, code('A'));
	check_col(get_diff_cols(sd)[1], code('C'), -1);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

START_TEST(test_seed_diffs_equal_length_shifted_left) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	/* new = CACGT, old = ACGTT: old[0..3] = ACGT = new[1..4], so new starts one to the left */
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGTT", "CACGT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 2);
	ck_assert_int_eq(get_seed_shift(sd), -1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 0);
	ck_assert_int_eq(get_diff_idxs(sd)[1], 5);	/* old[4] sits at new index 4 + 1 */
	check_col(get_diff_cols(sd)[0], code('C'), -1);
	check_col(get_diff_cols(sd)[1], -1, code('T'));
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* A substitution inside a shifted overlap. The index of the substituted position is left out
 * (bug B2 in bugs-datastructs_b.md); the shift, the overhang index and every column are checked. */
START_TEST(test_seed_diffs_shifted_new_seed_with_substitution) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	/* new CAT lies one to the right of old ACGT: old A overhangs at -1 and new A replaces G */
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGT", "CAT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 2);
	ck_assert_int_eq(get_seed_shift(sd), 1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], -1);
	check_col(get_diff_cols(sd)[0], -1, code('A'));
	check_col(get_diff_cols(sd)[1], code('A'), code('G'));
	free_seed_diffs(sd);
	/* new ACGT lies one to the left of old CGA: new A overhangs at 0 and new T replaces A */
	sd = get_seed_diffs(alph, "CGA", "ACGT", ut_lmap);
	ck_assert_int_eq(get_n_diffs(sd), 2);
	ck_assert_int_eq(get_seed_shift(sd), -1);
	ck_assert_int_eq(get_diff_idxs(sd)[0], 0);
	check_col(get_diff_cols(sd)[0], code('A'), -1);
	check_col(get_diff_cols(sd)[1], code('T'), code('A'));
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

/* Pins the current output. */
START_TEST(test_print_seed_diffs) {
	ALPH_T *alph = alph_dna();
	fill_lmap();
	SEED_DIFFS *sd = get_seed_diffs(alph, "ACGT", "ACCT", ut_lmap);
	char want[2048], *w = want;
	int k;
	w += sprintf(w, "----------SEED DIFFS OBJECT INSTANCE:---------\n"
		"diffs->old_new_shift = 0\ndiffs->n_diffs = 1\ndiffs->length_old = 4\n"
		"diffs->length_new = 4\ndiffs->diff_idxs: 2\ndiffs->diff_cols (as rows):\ncol 0:");
	for (k = 0; k < MAXALPH; k++) w += sprintf(w, " %d", lmap_val(1, k) - lmap_val(2, k));
	sprintf(w, "\n----------------------------------------------\n");
	FILE *f = tmpfile();
	print_seed_diffs(sd, f);
	char *got = slurp(f);
	ck_assert_str_eq(got, want);
	free(got);
	fclose(f);
	free_seed_diffs(sd);
	alph_release(alph);
}
END_TEST

START_TEST(test_get_n_strdiffs_same_alignment) {
	ck_assert_int_eq(get_n_strdiffs("ACGT", "ACGT", 0), 0);
	ck_assert_int_eq(get_n_strdiffs("ACGT", "AGGT", 0), 1);
	ck_assert_int_eq(get_n_strdiffs("ACGT", "TGCA", 0), 4);
	ck_assert_int_eq(get_n_strdiffs("ACG", "ACGT", 0), 1);	/* overhang counts once */
	ck_assert_int_eq(get_n_strdiffs("ACGTT", "ACG", 0), 2);
}
END_TEST

/* A positive offset shifts str1 right: ACGT over CGT agrees on three columns when str1
 * is shifted left (offset -1) and the A overhangs. */
START_TEST(test_get_n_strdiffs_offsets) {
	ck_assert_int_eq(get_n_strdiffs("CGT", "ACGT", 1), 1);
	ck_assert_int_eq(get_n_strdiffs("ACGT", "CGT", -1), 1);
	ck_assert_int_eq(get_n_strdiffs("ACGT", "ACGT", 2), 6);
	ck_assert_int_eq(get_n_strdiffs("ACGT", "ACGT", -2), 6);
	/* CCC over AAACCC shifted by 3: the three A overhang, the rest match */
	ck_assert_int_eq(get_n_strdiffs("CCC", "AAACCC", 3), 3);
	ck_assert_int_eq(get_n_strdiffs("AAACCC", "CCC", -3), 3);
}
END_TEST

START_TEST(test_vector_subtract) {
	int a[5] = {10, 20, 30, 40, 50};
	int b[5] = {1, 22, -3, 40, 0};
	int d[5] = {0, 0, 0, 0, 0};
	vector_subtract(a, b, d, 5);
	ck_assert_int_eq(d[0], 9);
	ck_assert_int_eq(d[1], -2);
	ck_assert_int_eq(d[2], 33);
	ck_assert_int_eq(d[3], 0);
	ck_assert_int_eq(d[4], 50);
	d[2] = d[3] = d[4] = 77;
	vector_subtract(a, b, d, 2);	/* only the first col_len entries are written */
	ck_assert_int_eq(d[0], 9);
	ck_assert_int_eq(d[1], -2);
	ck_assert_int_eq(d[2], 77);
	ck_assert_int_eq(d[4], 77);
}
END_TEST

/* ------------------------------------------------------------------ */
/* meme_util.c: small functions                                         */
/* ------------------------------------------------------------------ */

/* 3 -> 4 (4.5) -> 6 -> 9 -> 13 (13.5) -> 19 (19.5) -> 28 (28.5) -> 42 stops; 30 is appended. */
START_TEST(test_make_geometric_prog) {
	int n;
	int *p = make_geometric_prog(3, 30, 1.5, &n);
	static const int want[8] = {3, 4, 6, 9, 13, 19, 28, 30};
	ck_assert_int_eq(n, 8);
	ck_assert_int_eq(memcmp(p, want, sizeof(want)), 0);
	free(p);
}
END_TEST

START_TEST(test_make_geometric_prog_doubling) {
	int n;
	int *p = make_geometric_prog(2, 20, 2.0, &n);
	static const int want[5] = {2, 4, 8, 16, 20};
	ck_assert_int_eq(n, 5);
	ck_assert_int_eq(memcmp(p, want, sizeof(want)), 0);
	free(p);
}
END_TEST

START_TEST(test_make_geometric_prog_min_not_below_max) {
	int n;
	int *p = make_geometric_prog(10, 10, 2.0, &n);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(p[0], 10);
	free(p);
	p = make_geometric_prog(12, 10, 2.0, &n);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(p[0], 10);
	free(p);
}
END_TEST

START_TEST(test_copy_theta) {
	double **s, **d;
	int i, j;
	create_2array(s, double, 3, 5);
	create_2array(d, double, 3, 5);
	for (i = 0; i < 3; i++) for (j = 0; j < 5; j++) {
		s[i][j] = 10 * i + j + 0.5;
		d[i][j] = -1.0;
	}
	copy_theta(s, d, 2, 4);	/* rows 0..1, columns 0..3 */
	for (i = 0; i < 3; i++) for (j = 0; j < 5; j++) {
		double want = (i < 2 && j < 4) ? 10 * i + j + 0.5 : -1.0;
		MEME_UT_ASSERT_NEAR(d[i][j], want, 0);
	}
	free_2array(s, 3);
	free_2array(d, 3);
}
END_TEST

/* Window minima of the weights: not_o[j] = min(weights[j..j+w-1]) for j <= lseq-w, and 1
 * (log 0) beyond the last possible start. */
START_TEST(test_get_not_o) {
	DATASET *d = calloc(1, sizeof(DATASET));
	float ws[5] = {1.0f, 0.5f, 1.0f, 0.25f, 1.0f};
	int j;
	d->n_samples = 1;
	d->samples = calloc(1, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(5, 1.0f);
	for (j = 0; j < 5; j++) d->samples[0]->weights[j] = ws[j];
	d->include_group[0] = true;
	get_not_o(d, 2);
	SAMPLE *s = d->samples[0];
	static const double want[5] = {0.5, 0.5, 0.25, 0.25, 1.0};
	/* 1e6 * ln(p) truncated toward zero: ln .5 = -0.693147..., ln .25 = -1.386294... */
	static const int want_log[5] = {-693147, -693147, -1386294, -1386294, 0};
	for (j = 0; j < 5; j++) {
		MEME_UT_ASSERT_NEAR(s->not_o[j], want[j], 0);
		ck_assert_int_eq(s->log_not_o[j], want_log[j]);
	}
	get_not_o(d, 5);	/* one window covering everything */
	MEME_UT_ASSERT_NEAR(s->not_o[0], 0.25, 0);
	for (j = 1; j < 5; j++) MEME_UT_ASSERT_NEAR(s->not_o[j], 1.0, 0);
	free_hand_sample(s);
	free(d->samples);
	free(d);
}
END_TEST

/* A sequence shorter than the motif is skipped and keeps its old values; a sequence in an
 * excluded group is skipped too. */
START_TEST(test_get_not_o_skips_short_and_excluded) {
	DATASET *d = calloc(1, sizeof(DATASET));
	int j;
	d->n_samples = 3;
	d->samples = calloc(3, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(1, 0.5f);	/* shorter than w = 2 */
	d->samples[1] = hand_sample(4, 0.5f);	/* group 1, excluded */
	d->samples[2] = hand_sample(4, 0.5f);
	d->samples[1]->group = 1;
	d->include_group[0] = true;
	d->include_group[1] = false;
	d->group_last_idx[1] = 1;
	for (j = 0; j < 4; j++) {
		d->samples[1]->not_o[j] = -7.0;
		d->samples[2]->not_o[j] = -7.0;
	}
	d->samples[0]->not_o[0] = -7.0;
	get_not_o(d, 2);
	MEME_UT_ASSERT_NEAR(d->samples[0]->not_o[0], -7.0, 0);
	for (j = 0; j < 4; j++) MEME_UT_ASSERT_NEAR(d->samples[1]->not_o[j], -7.0, 0);
	for (j = 0; j < 3; j++) MEME_UT_ASSERT_NEAR(d->samples[2]->not_o[j], 0.5, 0);
	MEME_UT_ASSERT_NEAR(d->samples[2]->not_o[3], 1.0, 0);
	for (j = 0; j < 3; j++) free_hand_sample(d->samples[j]);
	free(d->samples);
	free(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* meme_util.c: models                                                  */
/* ------------------------------------------------------------------ */

START_TEST(test_create_model_fields) {
	ALPH_T *alph = alph_dna();
	MODEL *m = create_model(Zoops, true, 7, alph, DE);
	int i, j;
	ck_assert_int_eq(m->mtype, Zoops);
	ck_assert(m->invcomp);
	ck_assert_int_eq(m->alength, 4);
	ck_assert_int_eq(m->max_w, 7);
	ck_assert_int_eq(m->w, 0);
	ck_assert(m->maxima == NULL);
	ck_assert_int_eq(m->cons[0], 0);
	ck_assert_int_eq(m->cons0[0], 0);
	ck_assert_int_eq(m->nsites_dis, MINSITES);
	ck_assert_int_eq(m->iter, 0);
	ck_assert_int_eq(m->objfun, DE);
	/* max_w + 1 rows (one extra for palindromes); theta rows hold core + wildcard */
	for (i = 0; i <= 7; i++) for (j = 0; j < 5; j++) {
		m->theta[i][j] = i + 0.1 * j;
		m->logtheta[i][j] = -i;
		m->logtheta_rc[i][j] = i;
	}
	for (i = 0; i <= 7; i++) for (j = 0; j < 4; j++) m->obs[i][j] = 2.0 * i + j;
	MEME_UT_ASSERT_NEAR(m->theta[7][4], 7.4, 1e-12);
	MEME_UT_ASSERT_NEAR(m->obs[7][3], 17.0, 0);
	free_model(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_create_model_protein_widths) {
	ALPH_T *alph = alph_protein();
	MODEL *m = create_model(Oops, false, 3, alph, Classic);
	ck_assert_int_eq(m->alength, 20);
	ck_assert(!m->invcomp);
	m->theta[3][20] = 0.5;	/* wildcard column of the extra row */
	MEME_UT_ASSERT_NEAR(m->theta[3][20], 0.5, 0);
	free_model(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_free_model_null) {
	free_model(NULL);
}
END_TEST

/* The obs matrix is allocated with core-alphabet columns but copy_model copies
 * alph_size_wild columns from it, one past the end of each row (bug B1 in
 * bugs-datastructs_b.md), so the test gives both models wild-width obs rows first. */
static void widen_obs(MODEL *m, int rows, int cols) {
	free_2array(m->obs, rows);
	create_2array(m->obs, double, rows, cols);
}

START_TEST(test_copy_model) {
	ALPH_T *alph = alph_dna();
	MODEL *a = create_model(Zoops, true, 4, alph, SE);
	MODEL *b = create_model(Oops, false, 4, alph, Classic);
	int i, j;
	widen_obs(a, 5, 5);
	widen_obs(b, 5, 5);
	a->all_widths = true;
	a->min_w = 2;
	a->pw = 3.5;
	a->psites = 6.25;
	a->pal = true;
	a->imotif = 4;
	a->w = 3;
	a->lambda = 0.125;
	a->lambda_obs = 0.25;
	a->nsites = 9.5;
	a->nsites_obs = 8.5;
	a->nsites_dis = 7;
	strcpy(a->cons, "ACG");
	strcpy(a->cons0, "ACT");
	for (i = 0; i < 3; i++) a->rentropy[i] = 0.5 + i;
	a->rel = 1.5;
	a->ic = 2.5;
	a->ll = -3.5;
	a->mll_0 = -4.5;
	a->mll_1 = -5.5;
	a->logpv = -6.5;
	a->logev = -7.5;
	a->llr = 8.5;
	a->site_threshold = 9.5;
	a->ID = 3;
	a->iter = 11;
	a->iseq = 12;
	a->ioff = 13;
	for (i = 0; i < 3; i++) for (j = 0; j < 5; j++) {
		a->theta[i][j] = 0.01 * (5 * i + j);
		a->obs[i][j] = 100 + 5 * i + j;
		b->theta[i][j] = -1;
		b->obs[i][j] = -1;
	}
	copy_model(a, b, alph);
	ck_assert_int_eq(b->all_widths, true);
	ck_assert_int_eq(b->mtype, Zoops);
	ck_assert_int_eq(b->min_w, 2);
	ck_assert_int_eq(b->max_w, 4);
	MEME_UT_ASSERT_NEAR(b->pw, 3.5, 0);
	MEME_UT_ASSERT_NEAR(b->psites, 6.25, 0);
	ck_assert(b->maxima == NULL);
	ck_assert(b->pal);
	ck_assert(b->invcomp);
	ck_assert_int_eq(b->imotif, 4);
	ck_assert_int_eq(b->w, 3);
	MEME_UT_ASSERT_NEAR(b->lambda, 0.125, 0);
	MEME_UT_ASSERT_NEAR(b->lambda_obs, 0.25, 0);
	MEME_UT_ASSERT_NEAR(b->nsites, 9.5, 0);
	MEME_UT_ASSERT_NEAR(b->nsites_obs, 8.5, 0);
	ck_assert_int_eq(b->nsites_dis, 7);
	ck_assert_str_eq(b->cons, "ACG");
	ck_assert_str_eq(b->cons0, "ACT");
	for (i = 0; i < 3; i++) MEME_UT_ASSERT_NEAR(b->rentropy[i], 0.5 + i, 0);
	MEME_UT_ASSERT_NEAR(b->rel, 1.5, 0);
	MEME_UT_ASSERT_NEAR(b->ic, 2.5, 0);
	MEME_UT_ASSERT_NEAR(b->ll, -3.5, 0);
	MEME_UT_ASSERT_NEAR(b->mll_0, -4.5, 0);
	MEME_UT_ASSERT_NEAR(b->mll_1, -5.5, 0);
	MEME_UT_ASSERT_NEAR(b->logpv, -6.5, 0);
	MEME_UT_ASSERT_NEAR(b->logev, -7.5, 0);
	MEME_UT_ASSERT_NEAR(b->llr, 8.5, 0);
	MEME_UT_ASSERT_NEAR(b->site_threshold, 9.5, 0);
	ck_assert_int_eq(b->ID, 3);
	ck_assert_int_eq(b->iter, 11);
	ck_assert_int_eq(b->iseq, 12);
	ck_assert_int_eq(b->ioff, 13);
	ck_assert_int_eq(b->objfun, SE);
	/* theta and obs: the first w rows, all 5 columns */
	for (i = 0; i < 3; i++) for (j = 0; j < 5; j++) {
		MEME_UT_ASSERT_NEAR(b->theta[i][j], 0.01 * (5 * i + j), 0);
		MEME_UT_ASSERT_NEAR(b->obs[i][j], 100 + 5 * i + j, 0);
	}
	free_model(a);
	free_model(b);
	alph_release(alph);
}
END_TEST

/* The maxima list holds nsites_dis entries and is copied into a new array. */
START_TEST(test_copy_model_maxima) {
	ALPH_T *alph = alph_dna();
	MODEL *a = create_model(Oops, false, 2, alph, Classic);
	MODEL *b = create_model(Oops, false, 2, alph, Classic);
	widen_obs(a, 3, 5);
	widen_obs(b, 3, 5);
	/* create_model leaves these unset and copy_model reads them */
	a->all_widths = false;
	a->pal = false;
	a->w = 1;
	a->nsites_dis = 3;
	a->maxima = calloc(4, sizeof(p_prob));
	a->maxima[0].x = 5;
	a->maxima[0].y = 6;
	a->maxima[1].x = 7;
	a->maxima[1].y = 8;
	a->maxima[2].x = 9;
	a->maxima[2].y = 10;
	a->maxima[2].ic = true;
	copy_model(a, b, alph);
	ck_assert(b->maxima != NULL);
	ck_assert(b->maxima != a->maxima);
	ck_assert_int_eq(b->maxima[0].x, 5);
	ck_assert_int_eq(b->maxima[1].y, 8);
	ck_assert_int_eq(b->maxima[2].x, 9);
	ck_assert(b->maxima[2].ic);
	a->maxima[0].x = 99;	/* independent storage */
	ck_assert_int_eq(b->maxima[0].x, 5);
	free_model(a);
	free_model(b);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* get_first_siteloc and get_sites                                      */
/* ------------------------------------------------------------------ */

START_TEST(test_get_first_siteloc) {
	ck_assert_int_eq(get_first_siteloc("12,45,99"), 12);
	ck_assert_int_eq(get_first_siteloc("7"), 7);
	ck_assert_int_eq(get_first_siteloc(",5"), -1);
	ck_assert_int_eq(get_first_siteloc(""), -1);
}
END_TEST

/* OOPS keeps the best z in each sequence as long as it is nonzero. Z_i = j + 1 for a site
 * starting at 0-based position j. */
START_TEST(test_get_sites_oops_best_per_sequence) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Oops, false, 2, 0);
	int n = -1, best = -1;
	d->n_samples = 3;
	d->samples = calloc(3, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(5, 1.0f);
	d->samples[1] = hand_sample(5, 1.0f);	/* no z: no site */
	d->samples[2] = hand_sample(5, 1.0f);
	d->samples[0]->z[2] = 0.9;		/* position 1 */
	d->samples[0]->z[4] = 0.3;
	d->samples[2]->z[1] = 0.4;		/* position 0 */
	SITE *sites = get_sites(d, m, &n, &best);
	ck_assert_int_eq(n, 2);
	ck_assert_int_eq(sites[0].seqno, 0);
	ck_assert_int_eq(sites[0].pos, 1);
	MEME_UT_ASSERT_NEAR(sites[0].zij, 0.9, 0);
	ck_assert(!sites[0].invcomp);
	ck_assert_int_eq(sites[1].seqno, 2);
	ck_assert_int_eq(sites[1].pos, 0);
	MEME_UT_ASSERT_NEAR(sites[1].zij, 0.4, 0);
	ck_assert_int_eq(best, 0);
	free(sites);
	free_hand_model(m);
	free_hand_sample(d->samples[0]);
	free_hand_sample(d->samples[1]);
	free_hand_sample(d->samples[2]);
	free(d->samples);
	free(d);
}
END_TEST

/* ZOOPS needs z > 0.5; the reverse strand adds Z_-j and Z_j (at most 1) and sets invcomp
 * when the minus-strand value is larger. */
START_TEST(test_get_sites_zoops_threshold_and_strand) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Zoops, true, 2, 0);
	int n = -1, best = -1;
	d->n_samples = 2;
	d->samples = calloc(2, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(5, 1.0f);
	d->samples[1] = hand_sample(5, 1.0f);
	d->samples[0]->z[-3] = 0.7;	/* position 2 on the minus strand ... */
	d->samples[0]->z[3] = 0.2;	/* ... plus 0.2 on the plus strand: 0.9 */
	d->samples[1]->z[1] = 0.3;	/* 0.3 + 0.1 = 0.4: below the threshold */
	d->samples[1]->z[-1] = 0.1;
	SITE *sites = get_sites(d, m, &n, &best);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(sites[0].seqno, 0);
	ck_assert_int_eq(sites[0].pos, 2);
	MEME_UT_ASSERT_NEAR(sites[0].zij, 0.9, 1e-12);
	ck_assert(sites[0].invcomp);
	ck_assert_int_eq(best, 0);
	free(sites);
	free_hand_model(m);
	free_hand_sample(d->samples[0]);
	free_hand_sample(d->samples[1]);
	free(d->samples);
	free(d);
}
END_TEST

/* TCM lists every position with z > 0.5 and the index of the largest z. */
START_TEST(test_get_sites_tcm_all_above_half) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Tcm, false, 2, 0);
	int n = -1, best = -1;
	d->n_samples = 2;
	d->samples = calloc(2, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(6, 1.0f);
	d->samples[1] = hand_sample(6, 1.0f);
	d->samples[0]->z[1] = 0.6;	/* position 0 */
	d->samples[0]->z[4] = 0.5;	/* exactly 0.5: not above */
	d->samples[0]->z[5] = 0.8;	/* position 4 */
	d->samples[1]->z[3] = 0.95;	/* position 2 */
	SITE *sites = get_sites(d, m, &n, &best);
	ck_assert_int_eq(n, 3);
	ck_assert_int_eq(sites[0].seqno, 0);
	ck_assert_int_eq(sites[0].pos, 0);
	ck_assert_int_eq(sites[1].seqno, 0);
	ck_assert_int_eq(sites[1].pos, 4);
	ck_assert_int_eq(sites[2].seqno, 1);
	ck_assert_int_eq(sites[2].pos, 2);
	ck_assert_int_eq(best, 2);
	free(sites);
	free_hand_model(m);
	free_hand_sample(d->samples[0]);
	free_hand_sample(d->samples[1]);
	free(d->samples);
	free(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* make_log_odds                                                        */
/* ------------------------------------------------------------------ */

static double **theta_row(const double *v, int n) {
	double **t;
	int j;
	create_2array(t, double, 1, n);
	for (j = 0; j < n; j++) t[0][j] = v[j];
	return t;
}

/* Uniform background 0.25: log2(p / 0.25) = log2(4p) = 1, 0, -1, -1 for p = .5 .25 .125 .125;
 * the X column is sum_j b_j * lo_j = 0.25 * (1 + 0 - 1 - 1) = -0.25. */
START_TEST(test_make_log_odds_background) {
	static const double p[4] = {0.5, 0.25, 0.125, 0.125};
	double **t1 = theta_row(p, 4);
	ARRAY_T *back = allocate_array(4);
	int j;
	for (j = 0; j < 4; j++) set_array_item(j, 0.25, back);
	double **lo = make_log_odds(t1, NULL, back, 0.0, 1, 4);
	MEME_UT_ASSERT_NEAR(lo[0][0], 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][1], 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][2], -1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][3], -1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][4], -0.25, 1e-12);
	free(lo[0]);
	free(lo);
	free_2array(t1, 1);
	free_array(back);
}
END_TEST

/* A negative motif and no background: n = theta0. p = (.5 .5 0 0), n = (.25 .25 .25 .25)
 * gives 1 1 -inf-guard: p/n = 0 gives log2(0 + EPSILON), so use p > 0 there; a zero n gives 0. */
START_TEST(test_make_log_odds_negative_motif) {
	static const double p[4] = {0.4, 0.3, 0.2, 0.1};
	static const double n[4] = {0.2, 0.3, 0.0, 0.5};
	double **t1 = theta_row(p, 4);
	double **t0 = theta_row(n, 4);
	double **lo = make_log_odds(t1, t0, NULL, 0.0, 1, 4);
	MEME_UT_ASSERT_NEAR(lo[0][0], 1.0, 1e-12);	/* log2(.4/.2) */
	MEME_UT_ASSERT_NEAR(lo[0][1], 0.0, 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][2], 0.0, 0);	/* n == 0 is scored 0 */
	MEME_UT_ASSERT_NEAR(lo[0][3], log2(0.1 / 0.5), 1e-12);
	/* X = sum_j n_j lo_j = .2*1 + .3*0 + 0 + .5*log2(.2) */
	MEME_UT_ASSERT_NEAR(lo[0][4], 0.2 + 0.5 * log2(0.2), 1e-12);
	free(lo[0]);
	free(lo);
	free_2array(t1, 1);
	free_2array(t0, 1);
}
END_TEST

/* Negative motif and background: n = q*theta0 + (1-q)*back. q = 0.5, theta0 = (.4 .4 .1 .1),
 * back = (.1 .1 .4 .4) gives n = .25 everywhere, so lo = log2(4p). */
START_TEST(test_make_log_odds_blend_and_two_columns) {
	static const double p[4] = {0.7, 0.1, 0.1, 0.1};
	static const double n0[4] = {0.4, 0.4, 0.1, 0.1};
	double **t1, **t0;
	ARRAY_T *back = allocate_array(4);
	int j;
	create_2array(t1, double, 2, 4);
	create_2array(t0, double, 2, 4);
	for (j = 0; j < 4; j++) {
		t1[0][j] = p[j];
		t1[1][j] = 0.25;
		t0[0][j] = n0[j];
		t0[1][j] = n0[j];
		set_array_item(j, j < 2 ? 0.1 : 0.4, back);
	}
	double **lo = make_log_odds(t1, t0, back, 0.5, 2, 4);
	MEME_UT_ASSERT_NEAR(lo[0][0], log2(0.7 / 0.25), 1e-12);
	MEME_UT_ASSERT_NEAR(lo[0][1], log2(0.1 / 0.25), 1e-12);
	MEME_UT_ASSERT_NEAR(lo[1][0], 0.0, 1e-12);	/* second column: p = n */
	MEME_UT_ASSERT_NEAR(lo[1][4], 0.0, 1e-12);
	/* X of column 0 = .25 * (sum_j lo_j) */
	MEME_UT_ASSERT_NEAR(lo[0][4], 0.25 * (log2(2.8) + 3 * log2(0.4)), 1e-12);
	free(lo[0]);
	free(lo[1]);
	free(lo);
	free_2array(t1, 2);
	free_2array(t0, 2);
	free_array(back);
}
END_TEST

/* ------------------------------------------------------------------ */
/* erase                                                                */
/* ------------------------------------------------------------------ */


/* A site of width 2 at 0-based position 1 covers positions 1 and 2, so those weights
 * go to w * (1 - 1) = 0 and the others stay at 0.75. */
START_TEST(test_erase_forward_site) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Oops, false, 2, 1);
	int j;
	d->n_samples = 1;
	d->samples = calloc(1, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(5, 0.75f);
	m->maxima[0].x = 0;
	m->maxima[0].y = 1;
	erase(d, m);
	static const float want[5] = {0.75f, 0.0f, 0.0f, 0.75f, 0.75f};
	for (j = 0; j < 5; j++) MEME_UT_ASSERT_NEAR(d->samples[0]->weights[j], want[j], 1e-6);
	free_hand_sample(d->samples[0]);
	free(d->samples);
	free(d);
	free_hand_model(m);
}
END_TEST

/* A reverse-strand site at y = 2 (z index -3) covers positions 2 and 3. */
START_TEST(test_erase_reverse_site_and_short_sequence) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Zoops, true, 2, 1);
	int j;
	d->n_samples = 2;
	d->samples = calloc(2, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(5, 1.0f);
	d->samples[1] = hand_sample(1, 0.5f);	/* shorter than w: untouched */
	m->maxima[0].x = 0;
	m->maxima[0].y = 2;
	m->maxima[0].ic = true;
	erase(d, m);
	static const float want[5] = {1.0f, 1.0f, 0.0f, 0.0f, 1.0f};
	for (j = 0; j < 5; j++) MEME_UT_ASSERT_NEAR(d->samples[0]->weights[j], want[j], 1e-6);
	MEME_UT_ASSERT_NEAR(d->samples[1]->weights[0], 0.5, 1e-6);
	free_hand_sample(d->samples[0]);
	free_hand_sample(d->samples[1]);
	free(d->samples);
	free(d);
	free_hand_model(m);
}
END_TEST

/* Two overlapping sites erase their union; erasing again multiplies by (1 - max z) again,
 * so already-zero weights stay zero and the rest are untouched when no site covers them. */
START_TEST(test_erase_two_sites_union) {
	DATASET *d = calloc(1, sizeof(DATASET));
	MODEL *m = hand_model(Oops, false, 3, 2);
	int j;
	d->n_samples = 1;
	d->samples = calloc(1, sizeof(SAMPLE *));
	d->samples[0] = hand_sample(8, 1.0f);
	m->maxima[0].x = 0;
	m->maxima[0].y = 0;	/* positions 0-2 */
	m->maxima[1].x = 0;
	m->maxima[1].y = 2;	/* positions 2-4 */
	erase(d, m);
	for (j = 0; j < 8; j++) MEME_UT_ASSERT_NEAR(d->samples[0]->weights[j], j < 5 ? 0.0 : 1.0, 1e-6);
	free_hand_sample(d->samples[0]);
	free(d->samples);
	free(d);
	free_hand_model(m);
}
END_TEST

/* ------------------------------------------------------------------ */
/* create_priors                                                        */
/* ------------------------------------------------------------------ */

START_TEST(test_create_priors_addone) {
	DATASET *d = hand_dataset(1, 2.0, false);
	PRIORS *p = create_priors(Addone, 0.0, d, NULL);
	int i;
	ck_assert_int_eq(p->ptype, Addone);
	for (i = 0; i < 4; i++) MEME_UT_ASSERT_NEAR(p->prior_count[i], 1.0, 0);
	MEME_UT_ASSERT_NEAR(p->prior_count[4], 0.0, 0);
	ck_assert(p->plib == NULL);
	ck_assert(p->plib0 == NULL);
	free(p);
	free_hand_dataset(d);
}
END_TEST

START_TEST(test_create_priors_dirichlet) {
	DATASET *d = hand_dataset(1, 2.0, false);
	PRIORS *p;
	int i;
	d->back = allocate_array(4);
	for (i = 0; i < 4; i++) set_array_item(i, 0.1 * (i + 1), d->back);
	p = create_priors(Dirichlet, 5.0, d, NULL);
	ck_assert_int_eq(p->ptype, Dirichlet);
	for (i = 0; i < 4; i++) MEME_UT_ASSERT_NEAR(p->prior_count[i], 5.0 * 0.1 * (i + 1), 1e-12);
	MEME_UT_ASSERT_NEAR(p->prior_count[4], 0.0, 0);
	free(p);
	free_array(d->back);
	free_hand_dataset(d);
}
END_TEST


/* One component, mixture 1, strength B = 2, alpha = (.1 .2 .3 .4) times B. */
static void write_plib(void) {
	FILE *f = fopen(plib_path, "w");
	ck_assert(f != NULL);
	fprintf(f, "Alphabet= ACGT\nNumDistr= 1\nNumber= 0\nMixture= 1.0\nB= 2.0\n"
		"Alpha= 0.1 0.2 0.3 0.4\nFullUpdate= 1\nQUpdate= 0\nStructID= foo\nComment= bar\n");
	fclose(f);
}

/* With a desired beta of 4 the library is scaled by 4 / (Mix * B) = 2:
 * Distr[0] = (B*2, alpha_j*B*2) = (4, .4 .8 1.2 1.6). */
START_TEST(test_create_priors_dmix) {
	DATASET *d = hand_dataset(1, 2.0, false);
	PRIORS *p;
	static const double want[5] = {4.0, 0.4, 0.8, 1.2, 1.6};
	int j;
	write_plib();
	p = create_priors(Dmix, 4.0, d, plib_path);
	remove(plib_path);
	ck_assert_int_eq(p->ptype, Dmix);
	ck_assert(p->plib != NULL);
	ck_assert(p->plib0 == NULL);
	ck_assert_int_eq(p->plib->L, 1);
	MEME_UT_ASSERT_NEAR(p->plib->Mix[0], 1.0, 0);
	MEME_UT_ASSERT_NEAR(p->plib->B[0], 2.0, 0);
	for (j = 0; j < 5; j++) MEME_UT_ASSERT_NEAR(p->plib->Distr[0][j], want[j], 1e-12);
	ck_assert_int_eq(p->plib->FullUpdate[0], 1);
	ck_assert_int_eq(p->plib->QUpdate[0], 0);
	free_PriorLib(p->plib);
	free(p);
	free_hand_dataset(d);
}
END_TEST

/* Mega and MegaP also read the unscaled b = 0 library: Distr[0] = (2, .2 .4 .6 .8). */
START_TEST(test_create_priors_mega_reads_unscaled_library) {
	DATASET *d = hand_dataset(1, 2.0, false);
	static const double scaled[5] = {4.0, 0.4, 0.8, 1.2, 1.6};
	static const double raw[5] = {2.0, 0.2, 0.4, 0.6, 0.8};
	PTYPE types[2] = {Mega, MegaP};
	int t, j;
	for (t = 0; t < 2; t++) {
		write_plib();
		PRIORS *p = create_priors(types[t], 4.0, d, plib_path);
		remove(plib_path);
		ck_assert_int_eq(p->ptype, types[t]);
		ck_assert(p->plib != NULL);
		ck_assert(p->plib0 != NULL);
		for (j = 0; j < 5; j++) {
			MEME_UT_ASSERT_NEAR(p->plib->Distr[0][j], scaled[j], 1e-12);
			MEME_UT_ASSERT_NEAR(p->plib0->Distr[0][j], raw[j], 1e-12);
		}
		free_PriorLib(p->plib);
		free_PriorLib(p->plib0);
		free(p);
	}
	free_hand_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* init_meme_background                                                 */
/* ------------------------------------------------------------------ */

static void count_letters(const char **seqs, int n, int counts[4], int *total) {
	int i, k;
	memset(counts, 0, 4 * sizeof(int));
	*total = 0;
	for (i = 0; i < n; i++) for (k = 0; seqs[i][k]; k++) {
		counts[code(seqs[i][k])]++;
		(*total)++;
	}
}

/* Order 0 from the data: (count + 1) / (N + 4) per letter, X = 1. */
START_TEST(test_init_meme_background_addone) {
	DATASET *d;
	int counts[4], total, i;
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	count_letters(plant_seqs, NPLANT, counts, &total);
	init_meme_background(NULL, false, d, NULL, Dna, -1, fixture_path, false);
	ck_assert_int_eq(get_array_length(d->back), 5);
	ck_assert_int_eq(d->back_order, 0);
	double log_total = 0;
	for (i = 0; i < 4; i++) {
		double want = (counts[i] + 1.0) / (total + 4.0);
		MEME_UT_ASSERT_NEAR(get_array_item(i, d->back), want, 1e-7);
		log_total += counts[i] * log(want);
	}
	MEME_UT_ASSERT_NEAR(get_array_item(4, d->back), 1.0, 0);
	/* total log probability of the data under the model (stored as floats) */
	MEME_UT_ASSERT_NEAR(d->log_total_prob, log_total, 1e-2);
	free_array(d->back);
}
END_TEST

/* Reverse complements averaged: A and T share (a + t) / 2, C and G share (c + g) / 2. */
START_TEST(test_init_meme_background_rc_average) {
	DATASET *d;
	int counts[4], total;
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	count_letters(plant_seqs, NPLANT, counts, &total);
	init_meme_background(NULL, true, d, NULL, Dna, -1, fixture_path, false);
	double a = (counts[0] + 1.0) / (total + 4.0), c = (counts[1] + 1.0) / (total + 4.0);
	double g = (counts[2] + 1.0) / (total + 4.0), t = (counts[3] + 1.0) / (total + 4.0);
	MEME_UT_ASSERT_NEAR(get_array_item(0, d->back), (a + t) / 2, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(3, d->back), (a + t) / 2, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(1, d->back), (c + g) / 2, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(2, d->back), (c + g) / 2, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(4, d->back), 1.0, 0);
	free_array(d->back);
}
END_TEST

START_TEST(test_init_meme_background_bfile) {
	DATASET *d;
	FILE *f;
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	f = fopen(bg_path, "w");
	ck_assert(f != NULL);
	fprintf(f, "C .4\nG .5\nT .05\nA .05\n");
	fclose(f);
	init_meme_background(bg_path, false, d, NULL, Dna, -1, fixture_path, false);
	ck_assert_int_eq(d->back_order, 0);
	ck_assert_int_eq(get_array_length(d->back), 5);
	MEME_UT_ASSERT_NEAR(get_array_item(0, d->back), 0.05, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(1, d->back), 0.40, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(2, d->back), 0.50, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(3, d->back), 0.05, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(4, d->back), 1.0, 0);
	/* the stored total log probability is sum_j count_j * ln(p_j) */
	int counts[4], total, i;
	static const double p[4] = {0.05, 0.4, 0.5, 0.05};
	double want = 0;
	count_letters(plant_seqs, NPLANT, counts, &total);
	for (i = 0; i < 4; i++) want += counts[i] * log(p[i]);
	MEME_UT_ASSERT_NEAR(d->log_total_prob, want, 1e-2);
	remove(bg_path);
	free_array(d->back);
}
END_TEST

START_TEST(test_init_meme_background_bfile_rc) {
	DATASET *d;
	FILE *f;
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	f = fopen(bg_path, "w");
	ck_assert(f != NULL);
	fprintf(f, "C .4\nG .5\nT .05\nA .05\n");
	fclose(f);
	init_meme_background(bg_path, true, d, NULL, Dna, -1, fixture_path, false);
	MEME_UT_ASSERT_NEAR(get_array_item(0, d->back), 0.05, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(3, d->back), 0.05, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(1, d->back), 0.45, 1e-7);
	MEME_UT_ASSERT_NEAR(get_array_item(2, d->back), 0.45, 1e-7);
	remove(bg_path);
	free_array(d->back);
}
END_TEST

/* The file holds only order 0: asking for order 1 loads order 0 (a warning goes to stderr). */
START_TEST(test_init_meme_background_bfile_lower_order_than_requested) {
	DATASET *d;
	FILE *f;
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	f = fopen(bg_path, "w");
	ck_assert(f != NULL);
	fprintf(f, "C .4\nG .5\nT .05\nA .05\n");
	fclose(f);
	init_meme_background(bg_path, false, d, NULL, Dna, 1, fixture_path, false);
	remove(bg_path);
	ck_assert_int_eq(d->back_order, 0);
	ck_assert_int_eq(get_array_length(d->back), 5);
	MEME_UT_ASSERT_NEAR(get_array_item(2, d->back), 0.5, 1e-7);
	free_array(d->back);
}
END_TEST

/* -markov_order 1 on the single sequence AAACGTAC (A 4, C 2, G 1, T 1; dinucleotides AA 2,
 * AC 2, CG 1, GT 1, TA 1). fasta-get-markov writes joint tuple probabilities with a
 * pseudocount of 0.1 spread evenly over the tuples; each block is then normalized per
 * prefix, which gives order 0: (n_a + 0.025) / 8.1 and order 1: (n_ab + 0.00625) / (n_a. + 0.025).
 * The layout is 5 + 4 * 5 + 5 entries (core letters then the wildcard, order 0 first, then
 * one block per prefix A C G T and the wildcard). The tuple file prints 4 significant digits. */
START_TEST(test_init_meme_background_markov_order) {
	DATASET *d;
	FILE *f;
	int b, i, j;
	static const int n0[4] = {4, 2, 1, 1};
	static const int n1[4][4] = {{2, 2, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 0, 0, 0}};
	make_plant();
	d = build(plant_seqs, NPLANT, NULL, "-dna -mod oops -minw 6 -maxw 10 -norand");
	f = fopen(bgseq_path, "w");
	ck_assert_ptr_nonnull(f);
	fprintf(f, ">s\nAAACGTAC\n");
	fclose(f);
	init_meme_background(NULL, false, d, NULL, Dna, 1, bgseq_path, false);
	ck_assert_int_eq(d->back_order, 1);
	ck_assert_int_eq(get_array_length(d->back), 30);
	for (i = 0; i < 4; i++) {
		double want = (n0[i] + 0.025) / 8.1;
		MEME_UT_ASSERT_NEAR(get_array_item(i, d->back), want, 2e-3 * want);
	}
	for (b = 0; b < 4; b++) {
		int tot = 0;
		for (j = 0; j < 4; j++) tot += n1[b][j];
		for (j = 0; j < 4; j++) {
			double want = (n1[b][j] + 0.00625) / (tot + 0.025);
			MEME_UT_ASSERT_NEAR(get_array_item(5 * (b + 1) + j, d->back), want, 2e-3 * want);
		}
	}
	for (b = 0; b < 30; b += 5) MEME_UT_ASSERT_NEAR(get_array_item(b + 4, d->back), 1.0, 0);
	free_array(d->back);
}
END_TEST

/* ------------------------------------------------------------------ */
/* init_model and get_pred_sites                                        */
/* ------------------------------------------------------------------ */

static S_POINT *make_motif_spoint(double score) {
	S_POINT *sp = calloc(1, sizeof(S_POINT));
	int k;
	sp->score = score;
	sp->iseq = 2;
	sp->ioff = 3;
	sp->w0 = 8;
	sp->nsites0 = 5;
	sp->e_cons0 = calloc(8, sizeof(uint8_t));
	for (k = 0; k < 8; k++) sp->e_cons0[k] = code(MOTIF[k]);
	sp->cons0 = strdup(MOTIF);
	return sp;
}

START_TEST(test_init_model_sets_fields) {
	MODEL *m;
	DATASET *d;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	S_POINT *sp = make_motif_spoint(10.0);
	ck_assert_int_eq(d->n_samples, NPLANT);
	ck_assert_int_eq(d->total_res, NPLANT * 24);
	ck_assert(init_model(sp, m, d, 3));
	ck_assert_int_eq(m->w, 8);
	MEME_UT_ASSERT_NEAR(m->pw, 8, 0);
	ck_assert_str_eq(m->cons0, MOTIF);
	ck_assert_int_eq(m->imotif, 3);
	ck_assert_int_eq(m->iseq, 2);
	ck_assert_int_eq(m->ioff, 3);
	MEME_UT_ASSERT_NEAR(m->psites, 5.0, 0);
	ck_assert(!m->pal);
	/* lambda = nsites0 / (total letters - n_samples * (w - 1)) = 5 / (144 - 6 * 7) */
	MEME_UT_ASSERT_NEAR(m->lambda, 5.0 / 102.0, 1e-12);
	free(sp->e_cons0);
	free(sp->cons0);
	free(sp);
}
END_TEST

/* Each theta column copies the map column of its consensus letter; it is a distribution
 * whose largest entry is that letter. */
START_TEST(test_init_model_theta_follows_consensus) {
	MODEL *m;
	DATASET *d;
	int k, j;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	S_POINT *sp = make_motif_spoint(10.0);
	ck_assert(init_model(sp, m, d, 1));
	for (k = 0; k < 8; k++) {
		double sum = 0;
		for (j = 0; j < 4; j++) {
			sum += m->theta[k][j];
			if (j != code(MOTIF[k])) ck_assert(m->theta[k][code(MOTIF[k])] > m->theta[k][j]);
		}
		MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-9);
		/* init_theta copies the map column of each consensus letter */
		for (j = 0; j < 5; j++)
			MEME_UT_ASSERT_NEAR(m->theta[k][j], d->map[code(MOTIF[k])][j], 0);
	}
	free(sp->e_cons0);
	free(sp->cons0);
	free(sp);
}
END_TEST

/* A starting point with score LITTLE (never evaluated) is rejected and leaves the model alone. */
START_TEST(test_init_model_rejects_unscored_start) {
	MODEL *m;
	DATASET *d;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	S_POINT *sp = make_motif_spoint(LITTLE);
	int w_before = m->w;
	ck_assert(!init_model(sp, m, d, 1));
	ck_assert_int_eq(m->w, w_before);
	free(sp->e_cons0);
	free(sp->cons0);
	free(sp);
}
END_TEST

/* The six planted copies of the seed are its best site in each sequence. */
START_TEST(test_get_pred_sites_finds_planted_motif) {
	MODEL *m;
	DATASET *d;
	int lmap[MAXALPH][MAXALPH];
	int *lmotif[MAXSITE];
	int seen[NPLANT], i, n;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	convert_to_lmap(d->map, lmap, d->alph);
	get_not_o(d, 8);	/* the search expects log_not_o set for this width */
	P_PROB sites = calloc(NPLANT, sizeof(p_prob));
	n = get_pred_sites(sites, Oops, 8, MOTIF, lmotif, lmap, d, false);
	ck_assert_int_eq(n, NPLANT);
	for (i = 0; i < NPLANT; i++) seen[i] = -1;
	for (i = 0; i < n; i++) seen[sites[i].x] = sites[i].y;
	for (i = 0; i < NPLANT; i++) ck_assert_int_eq(seen[i], plant_offs[i]);
	/* sorted: pY_compare orders the maxima by decreasing score, which here is equal */
	free(sites);
}
END_TEST

/* With the reverse strand also searched the forward copies still win and are reported on + */
START_TEST(test_get_pred_sites_both_strands) {
	MODEL *m;
	DATASET *d;
	int lmap[MAXALPH][MAXALPH];
	int *lmotif[MAXSITE];
	int seen[NPLANT], i, n;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	convert_to_lmap(d->map, lmap, d->alph);
	get_not_o(d, 8);	/* the search expects log_not_o set for this width */
	P_PROB sites = calloc(NPLANT, sizeof(p_prob));
	n = get_pred_sites(sites, Oops, 8, MOTIF, lmotif, lmap, d, true);
	ck_assert_int_eq(n, NPLANT);
	for (i = 0; i < NPLANT; i++) seen[i] = -1;
	for (i = 0; i < n; i++) {
		seen[sites[i].x] = sites[i].y;
		ck_assert(!sites[i].ic);
	}
	for (i = 0; i < NPLANT; i++) ck_assert_int_eq(seen[i], plant_offs[i]);
	free(sites);
}
END_TEST

/* ------------------------------------------------------------------ */
/* print_site_array                                                     */
/* ------------------------------------------------------------------ */

/* Pins the current output. The site rows and the closing line are written to stdout whatever
 * the outfile argument is (bug B3 in bugs-datastructs_b.md), so the test passes stdout as the
 * file and captures it. */
START_TEST(test_print_site_array) {
	MODEL *m;
	DATASET *d;
	make_plant();
	d = build(plant_seqs, NPLANT, &m, "-dna -mod oops -minw 6 -maxw 10 -norand");
	remove(fixture_path);
	p_prob sites[2];
	memset(sites, 0, sizeof(sites));
	sites[0].x = 0;
	sites[0].y = 3;
	sites[1].x = 2;
	sites[1].y = 0;
	fflush(stdout);
	int saved = dup(1);
	FILE *cap = tmpfile();
	ck_assert(saved >= 0 && cap != NULL);
	dup2(fileno(cap), 1);
	print_site_array(sites, 2, stdout, 8, d);
	fflush(stdout);
	dup2(saved, 1);
	close(saved);
	char *got = slurp(cap);
	ck_assert_str_eq(got,
		"###########################\n"
		"     s0    3 " MOTIF "\n"
		"     s2    0 " MOTIF "\n"
		"---------------------------\n");
	free(got);
	fclose(cap);
}
END_TEST

/* ------------------------------------------------------------------ */
/* sp_matrix.c                                                          */
/* ------------------------------------------------------------------ */

static int cw[2] = {6, 8};
static int cn[2] = {2, 5};

/* Rows are widths 6..8 and columns are nsites 2..5. */
static SP_MATRIX *std_matrix(DATASET *d) {
	return create_spoint_matrix(cw, 2, cn, 2, d);
}

START_TEST(test_sp_matrix_dimensions_and_accessors) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	ck_assert_int_eq(sp_get_num_rows(m), 3);
	ck_assert_int_eq(sp_get_num_cols(m), 4);
	ck_assert_int_eq(get_min_width(m), 6);
	ck_assert_int_eq(get_max_width(m), 8);
	ck_assert_int_eq(get_min_nsites(m), 2);
	ck_assert_int_eq(get_max_nsites(m), 5);
	ck_assert_int_eq(get_num_central_widths(m), 2);
	ck_assert_int_eq(get_num_central_nsites(m), 2);
	ck_assert_ptr_eq(get_central_ws(m), cw);
	ck_assert_ptr_eq(get_central_ns(m), cn);
	ck_assert_ptr_eq(get_sp_matrix(m), m->matrix);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

START_TEST(test_sp_matrix_cells_hold_width_and_nsites) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	int r, c;
	for (r = 0; r < 3; r++) for (c = 0; c < 4; c++) {
		S_POINT *sp = get_spoint(m, r, c);
		ck_assert_int_eq(sp->w0, 6 + r);
		MEME_UT_ASSERT_NEAR(sp->nsites0, 2 + c, 0);
		ck_assert(sp->score == LITTLE);
		ck_assert(sp->sig == BIG);
		ck_assert_int_eq(sp->iseq, 0);
		ck_assert_int_eq(sp->ioff, 0);
		MEME_UT_ASSERT_NEAR(sp->wgt_nsites, 0, 0);
		ck_assert(sp->e_cons0 == NULL);
		ck_assert_str_eq(sp->cons0, "");
		ck_assert_int_eq(get_num_nodes(sp->seed_heap), 0);
		ck_assert_ptr_eq(get_s_point(m, 6 + r, 2 + c), sp);
	}
	ck_assert_ptr_eq(get_sp_arr(m, 6), m->matrix[0]);
	ck_assert_ptr_eq(get_sp_arr(m, 7), m->matrix[1]);
	ck_assert_ptr_eq(get_sp_arr(m, 8), m->matrix[2]);
	ck_assert_int_eq(get_s_point(m, 8, 3)->w0, 8);
	MEME_UT_ASSERT_NEAR(get_s_point(m, 8, 3)->nsites0, 3, 0);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* Heap size = (int) (main_hs / hs_decrease ^ d), at least 1, where d is the Manhattan
 * distance to the nearest central width and nsites. With main_hs = 10 and factor 2:
 * d = 0 -> 10, 1 -> 5, 2 -> 2 (2.5), 3 -> 1 (1.25). */
START_TEST(test_sp_matrix_heap_sizes) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	/* central widths 6 and 8, central nsites 2 and 5 */
	static const int dist[3][4] = {
		{0, 1, 1, 0},	/* w = 6 */
		{1, 2, 2, 1},	/* w = 7: width distance 1 */
		{0, 1, 1, 0}	/* w = 8 */
	};
	static const int want[4] = {10, 5, 2, 1};
	int r, c;
	for (r = 0; r < 3; r++) for (c = 0; c < 4; c++) {
		ck_assert_int_eq(get_max_size(get_spoint(m, r, c)->seed_heap), want[dist[r][c]]);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

START_TEST(test_sp_matrix_heap_size_floor_of_one) {
	DATASET *d = hand_dataset(3, 4.0, false);	/* 3 / 4^d < 1 for d >= 1 */
	SP_MATRIX *m = std_matrix(d);
	ck_assert_int_eq(get_max_size(get_spoint(m, 0, 0)->seed_heap), 3);
	ck_assert_int_eq(get_max_size(get_spoint(m, 0, 1)->seed_heap), 1);
	ck_assert_int_eq(get_max_size(get_spoint(m, 1, 1)->seed_heap), 1);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* Only central cells are evaluated unless width branching is on. */
START_TEST(test_sp_matrix_evaluate_flags) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	int r, c;
	for (r = 0; r < 3; r++) for (c = 0; c < 4; c++) {
		bool central = (r == 0 || r == 2) && (c == 0 || c == 3);
		ck_assert_int_eq(get_spoint(m, r, c)->evaluate, central);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* With width branching every width is evaluated at the central nsites columns. */
START_TEST(test_sp_matrix_evaluate_flags_w_branch) {
	DATASET *d = hand_dataset(10, 2.0, true);
	SP_MATRIX *m = std_matrix(d);
	int r, c;
	for (r = 0; r < 3; r++) for (c = 0; c < 4; c++) {
		bool want = (c == 0 || c == 3);
		ck_assert_int_eq(get_spoint(m, r, c)->evaluate, want);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

START_TEST(test_create_spoint_row) {
	DATASET *d = hand_dataset(10, 2.0, false);
	S_POINT *row = create_spoint_row(7, cw, 2, cn, 2, d);
	int c;
	for (c = 0; c < 4; c++) {
		ck_assert_int_eq(row[c].w0, 7);
		MEME_UT_ASSERT_NEAR(row[c].nsites0, 2 + c, 0);
		ck_assert_int_eq(row[c].evaluate, false);
		ck_assert_str_eq(row[c].cons0, "");
		free_s_point(&row[c]);
	}
	free(row);
	free_hand_dataset(d);
}
END_TEST

/* A single central width and nsites: one cell, one partition covering it. */
START_TEST(test_sp_matrix_single_cell) {
	DATASET *d = hand_dataset(4, 2.0, false);
	int w1[1] = {9}, n1[1] = {3};
	SP_MATRIX *m = create_spoint_matrix(w1, 1, n1, 1, d);
	ck_assert_int_eq(sp_get_num_rows(m), 1);
	ck_assert_int_eq(sp_get_num_cols(m), 1);
	ck_assert_int_eq(m->n_parts, 1);
	ck_assert_int_eq(m->partitions[0]->min_w, 9);
	ck_assert_int_eq(m->partitions[0]->max_w, 9);
	ck_assert_int_eq(m->partitions[0]->min_n, 3);
	ck_assert_int_eq(m->partitions[0]->max_n, 3);
	ck_assert_int_eq(get_max_size(get_spoint(m, 0, 0)->seed_heap), 4);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* Boundaries lie half way between adjacent central values: widths 6|8 split at 7 (the
 * partition holding 6 stops below 7, the one holding 8 starts at 7); nsites 2|5 split at
 * 3.5 (2..3 and 4..5). The outermost boundaries are the central values themselves. */
START_TEST(test_sp_matrix_partitions) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	/* order: (w=6,n=2) (w=6,n=5) (w=8,n=2) (w=8,n=5), each w_min w_max n_min n_max cw cn */
	static const int want[4][6] = {
		{6, 6, 2, 3, 6, 2},
		{6, 6, 4, 5, 6, 5},
		{7, 8, 2, 3, 8, 2},
		{7, 8, 4, 5, 8, 5}
	};
	int i;
	ck_assert_int_eq(m->n_parts, 4);
	for (i = 0; i < 4; i++) {
		PARTITION *p = m->partitions[i];
		ck_assert_int_eq(p->min_w, want[i][0]);
		ck_assert_int_eq(p->max_w, want[i][1]);
		ck_assert_int_eq(p->min_n, want[i][2]);
		ck_assert_int_eq(p->max_n, want[i][3]);
		ck_assert_int_eq(p->central_w, want[i][4]);
		ck_assert_int_eq(p->central_n, want[i][5]);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* Three central widths 4, 9, 10: boundaries 6.5 and 9.5 give 4..6, 7..9, 10..10 and every
 * integer width of the matrix is in exactly one partition. */
START_TEST(test_sp_matrix_partitions_cover_every_cell) {
	DATASET *d = hand_dataset(10, 2.0, false);
	int ws[3] = {4, 9, 10}, ns[3] = {2, 3, 7};
	SP_MATRIX *m = create_spoint_matrix(ws, 3, ns, 3, d);
	int w, n, p, hits;
	ck_assert_int_eq(m->n_parts, 9);
	ck_assert_int_eq(m->partitions[0]->min_w, 4);
	ck_assert_int_eq(m->partitions[0]->max_w, 6);
	ck_assert_int_eq(m->partitions[3]->min_w, 7);
	ck_assert_int_eq(m->partitions[3]->max_w, 9);
	ck_assert_int_eq(m->partitions[6]->min_w, 10);
	ck_assert_int_eq(m->partitions[6]->max_w, 10);
	/* nsites 2|3 split at 2.5: 2..2, 3..4 (boundary 5 excluded), 5..7 */
	ck_assert_int_eq(m->partitions[0]->min_n, 2);
	ck_assert_int_eq(m->partitions[0]->max_n, 2);
	ck_assert_int_eq(m->partitions[1]->min_n, 3);
	ck_assert_int_eq(m->partitions[1]->max_n, 4);
	ck_assert_int_eq(m->partitions[2]->min_n, 5);
	ck_assert_int_eq(m->partitions[2]->max_n, 7);
	for (w = 4; w <= 10; w++) for (n = 2; n <= 7; n++) {
		hits = 0;
		for (p = 0; p < m->n_parts; p++) {
			PARTITION *q = m->partitions[p];
			if (w >= q->min_w && w <= q->max_w && n >= q->min_n && n <= q->max_n) hits++;
		}
		ck_assert_int_eq(hits, 1);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* Row of s_points with preset scores and the seed positions each one reports. */
static void set_row_scores(S_POINT *row, const double *scores, int n, int iseq0) {
	int i;
	for (i = 0; i < n; i++) {
		row[i].score = scores[i];
		row[i].iseq = iseq0 + i;
		row[i].ioff = 10 + i;
	}
}

START_TEST(test_update_s_point_heaps_skips_unscored) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	S_POINT *row = get_sp_arr(m, 6);
	static const double scores[4] = {LITTLE, 1.5, 2.5, 0.5};
	set_row_scores(row, scores, 4, 20);
	update_s_point_heaps(row, "ACGTAC", 4);
	ck_assert_int_eq(get_num_nodes(row[0].seed_heap), 0);
	int c;
	for (c = 1; c < 4; c++) {
		ck_assert_int_eq(get_num_nodes(row[c].seed_heap), 1);
		SEED *s = (SEED *) get_node(row[c].seed_heap, 1);
		ck_assert_str_eq(get_str_seed(s), "ACGTAC");
		MEME_UT_ASSERT_NEAR(get_seed_score(s), scores[c], 0);
		ck_assert_int_eq(s->iseq, 20 + c);
		ck_assert_int_eq(s->ipos, 10 + c);
		ck_assert_int_eq(s->nsites0, 2 + c);
	}
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* A full heap of size 2 keeps the two best seeds; a duplicate string is not added twice. */
START_TEST(test_update_s_point_heaps_bumps_worst) {
	DATASET *d = hand_dataset(2, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	S_POINT *cell = get_s_point(m, 6, 2);	/* central, heap size 2 */
	ck_assert_int_eq(get_max_size(cell->seed_heap), 2);
	cell->score = 1.0;
	update_s_point_heaps(cell, "AAAA", 1);
	cell->score = 3.0;
	update_s_point_heaps(cell, "CCCC", 1);
	cell->score = 2.0;
	update_s_point_heaps(cell, "GGGG", 1);	/* bumps AAAA (1.0) */
	ck_assert_int_eq(get_num_nodes(cell->seed_heap), 2);
	cell->score = 0.5;
	update_s_point_heaps(cell, "TTTT", 1);	/* worse than the root: rejected */
	cell->score = 9.0;
	update_s_point_heaps(cell, "GGGG", 1);	/* same key as a stored seed: rejected */
	ck_assert_int_eq(get_num_nodes(cell->seed_heap), 2);
	SEED *a = (SEED *) get_node(cell->seed_heap, 1);
	SEED *b = (SEED *) get_node(cell->seed_heap, 2);
	ck_assert((!strcmp(a->str_seed, "GGGG") && !strcmp(b->str_seed, "CCCC"))
		|| (!strcmp(a->str_seed, "CCCC") && !strcmp(b->str_seed, "GGGG")));
	SEED *best = (SEED *) get_node(cell->seed_heap, get_best_node(cell->seed_heap));
	ck_assert_str_eq(best->str_seed, "CCCC");
	MEME_UT_ASSERT_NEAR(best->score, 3.0, 0);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* The best seed of each non-empty heap is copied into its s_point. */
START_TEST(test_transfer_final_scores) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	ALPH_T *alph = alph_dna();
	S_POINT *cell = get_s_point(m, 7, 3);	/* heap size 2 */
	cell->score = 1.0;
	cell->iseq = 4;
	cell->ioff = 5;
	update_s_point_heaps(cell, "ACGT", 1);
	cell->score = 6.5;
	cell->iseq = 8;
	cell->ioff = 9;
	update_s_point_heaps(cell, "TTGA", 1);
	/* the heap holds the values; clear the cell so only a transfer can restore them */
	cell->score = LITTLE;
	cell->iseq = 0;
	cell->ioff = 0;
	cell->nsites0 = 99;
	transfer_final_scores(alph, m);
	ck_assert_str_eq(cell->cons0, "TTGA");
	MEME_UT_ASSERT_NEAR(cell->score, 6.5, 0);
	ck_assert_int_eq(cell->iseq, 8);
	ck_assert_int_eq(cell->ioff, 9);
	MEME_UT_ASSERT_NEAR(cell->nsites0, 3, 0);
	ck_assert(cell->e_cons0 != NULL);
	ck_assert_int_eq(cell->e_cons0[0], 3);
	ck_assert_int_eq(cell->e_cons0[1], 3);
	ck_assert_int_eq(cell->e_cons0[2], 2);
	ck_assert_int_eq(cell->e_cons0[3], 0);
	/* an empty heap leaves the s_point alone */
	S_POINT *other = get_s_point(m, 6, 2);
	ck_assert(other->score == LITTLE);
	ck_assert_str_eq(other->cons0, "");
	ck_assert(other->e_cons0 == NULL);
	free_sp_matrix(m);
	free_hand_dataset(d);
	alph_release(alph);
}
END_TEST

static S_POINT *filled_spoint(void) {
	S_POINT *sp = calloc(1, sizeof(S_POINT));
	sp->score = 12.5;
	sp->iseq = 3;
	sp->ioff = 4;
	sp->w0 = 4;
	sp->nsites0 = 6;
	sp->wgt_nsites = 5.5;
	sp->evaluate = true;
	sp->sig = -9.25;
	sp->e_cons0 = calloc(4, sizeof(uint8_t));
	sp->e_cons0[0] = 0;
	sp->e_cons0[1] = 1;
	sp->e_cons0[2] = 2;
	sp->e_cons0[3] = 3;
	sp->cons0 = strdup("ACGT");
	sp->seed_heap = create_heap(3, (int (*)(void *, void *)) compare_seed, (void *) copy_seed,
		(void (*)(void *)) free_seed, (char *(*)(void *)) get_str_seed,
		(void (*)(FILE *, void *)) print_seed);
	add_node_heap(sp->seed_heap, new_seed("AAAC", 1.0, 0, 0, 2));
	add_node_heap(sp->seed_heap, new_seed("GGGT", 2.0, 1, 1, 3));
	return sp;
}

START_TEST(test_copy_s_point_deep) {
	S_POINT *a = filled_spoint();
	S_POINT b;
	memset(&b, 0, sizeof(b));
	copy_s_point(a, &b);
	MEME_UT_ASSERT_NEAR(b.score, 12.5, 0);
	ck_assert_int_eq(b.iseq, 3);
	ck_assert_int_eq(b.ioff, 4);
	ck_assert_int_eq(b.w0, 4);
	MEME_UT_ASSERT_NEAR(b.nsites0, 6, 0);
	MEME_UT_ASSERT_NEAR(b.wgt_nsites, 5.5, 0);
	ck_assert(b.evaluate);
	MEME_UT_ASSERT_NEAR(b.sig, -9.25, 0);
	ck_assert_str_eq(b.cons0, "ACGT");
	ck_assert(b.cons0 != a->cons0);
	ck_assert(b.e_cons0 != a->e_cons0);
	ck_assert_int_eq(memcmp(b.e_cons0, a->e_cons0, 4), 0);
	ck_assert(b.seed_heap != a->seed_heap);
	ck_assert_int_eq(get_max_size(b.seed_heap), 3);
	ck_assert_int_eq(get_num_nodes(b.seed_heap), 2);
	SEED *best = (SEED *) get_node(b.seed_heap, get_best_node(b.seed_heap));
	ck_assert_str_eq(best->str_seed, "GGGT");
	a->cons0[0] = 'T';
	a->e_cons0[0] = 3;
	ck_assert_str_eq(b.cons0, "ACGT");
	ck_assert_int_eq(b.e_cons0[0], 0);
	free_s_point(a);
	free(a);
	free_s_point(&b);
}
END_TEST

/* free_s_point releases the heap and strings and clears the struct. */
START_TEST(test_free_s_point_clears_struct) {
	S_POINT *a = filled_spoint();
	free_s_point(a);
	ck_assert(a->seed_heap == NULL);
	ck_assert(a->cons0 == NULL);
	ck_assert(a->e_cons0 == NULL);
	ck_assert_int_eq(a->w0, 0);
	MEME_UT_ASSERT_NEAR(a->score, 0, 0);
	free(a);
}
END_TEST

/* Pins the current output, except for the seed_heap->cur_size line (an allocation count). */
START_TEST(test_print_s_point) {
	S_POINT *a = filled_spoint();
	FILE *f = tmpfile();
	print_s_point(a, f);
	char *got = slurp(f);
	static const char head[] =
		"--------SPOINT OBJECT:--------\n"
		"SCORE = 12.500000\n"
		"iseq = 3\n"
		"ioff = 4\n"
		"w0 = 4\n"
		"nsites0 = 6.000000\n"
		"wgt_nsites = 5.500000\n"
		"cons0 = ACGT\n"
		"evaluate = 1\n"
		"significance = -9.250000\n"
		"seed_heap->max_size = 3\n";
	static const char tail[] = "------------------------------\n";
	size_t n = strlen(got);
	ck_assert_int_eq(strncmp(got, head, strlen(head)), 0);
	ck_assert_ptr_nonnull(strstr(got, "seed_heap->cur_size = "));
	ck_assert_int_ge((int) n, (int) strlen(tail));
	ck_assert_str_eq(got + n - strlen(tail), tail);
	free(got);
	fclose(f);
	free_s_point(a);
	free(a);
}
END_TEST

/* Sets the cells' cons0 and score so choose_em_starts will consider them. */
static void init_cell(SP_MATRIX *m, int w, int n, double score, int iseq, int ioff) {
	S_POINT *sp = get_s_point(m, w, n);
	sp->score = score;
	sp->iseq = iseq;
	sp->ioff = ioff;
	sp->wgt_nsites = n;
	memcpy(sp->cons0, "ACGTACGT", w);	/* cons0 holds width + 1 chars */
	sp->cons0[w] = '\0';
	sp->e_cons0 = calloc(w, sizeof(uint8_t));
}

/* With the DE objective the significance of a cell is -score, so each partition returns its
 * highest-scoring initialised cell. The partitions are (w 6, n 2..3), (6, 4..5), (7..8, 2..3)
 * and (7..8, 4..5). */
START_TEST(test_choose_em_starts_best_per_partition) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	MODEL *mo = hand_model(Oops, false, 8, 0);
	int n_starts = -1;
	init_cell(m, 6, 2, 5.0, 0, 0);
	init_cell(m, 6, 3, 7.0, 0, 0);	/* wins (w 6, n 2..3) */
	init_cell(m, 6, 5, 4.0, 0, 0);	/* only cell of (6, 4..5) */
	init_cell(m, 7, 3, 2.0, 0, 0);
	init_cell(m, 8, 2, 9.0, 0, 0);	/* wins (7..8, 2..3) */
	init_cell(m, 8, 4, 1.0, 0, 0);	/* only cell of (7..8, 4..5) */
	S_POINT *starts = choose_em_starts(m, d, mo, &n_starts);
	ck_assert_int_eq(n_starts, 4);
	ck_assert(starts != NULL);
	ck_assert_int_eq(starts[0].w0, 6);
	MEME_UT_ASSERT_NEAR(starts[0].score, 7.0, 0);
	MEME_UT_ASSERT_NEAR(starts[0].nsites0, 3, 0);
	ck_assert_int_eq(starts[1].w0, 6);
	MEME_UT_ASSERT_NEAR(starts[1].score, 4.0, 0);
	ck_assert_int_eq(starts[2].w0, 8);
	MEME_UT_ASSERT_NEAR(starts[2].score, 9.0, 0);
	MEME_UT_ASSERT_NEAR(starts[2].nsites0, 2, 0);
	ck_assert_int_eq(starts[3].w0, 8);
	MEME_UT_ASSERT_NEAR(starts[3].score, 1.0, 0);
	MEME_UT_ASSERT_NEAR(starts[3].nsites0, 4, 0);
	/* the chosen start is a copy, and sig was recorded in the matrix cells considered */
	ck_assert(starts[0].cons0 != get_s_point(m, 6, 3)->cons0);
	ck_assert_str_eq(starts[0].cons0, "ACGTAC");
	MEME_UT_ASSERT_NEAR(get_s_point(m, 6, 3)->sig, -7.0, 0);
	MEME_UT_ASSERT_NEAR(get_s_point(m, 6, 2)->sig, -5.0, 0);
	ck_assert(get_s_point(m, 7, 2)->sig == BIG);	/* uninitialised cells are never scored */
	int i;
	for (i = 0; i < n_starts; i++) free_s_point(&starts[i]);
	free(starts);
	free_sp_matrix(m);
	free_hand_model(mo);
	free_hand_dataset(d);
}
END_TEST

/* Equal significance: the smaller sequence index wins, then the smaller offset. */
START_TEST(test_choose_em_starts_ties) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	MODEL *mo = hand_model(Oops, false, 8, 0);
	int n_starts = -1;
	/* partition (7..8, 2..3): four cells with the same score */
	init_cell(m, 7, 2, 4.0, 5, 1);
	init_cell(m, 7, 3, 4.0, 3, 9);
	init_cell(m, 8, 2, 4.0, 3, 2);	/* iseq 3, ioff 2 beats iseq 3, ioff 9 */
	init_cell(m, 8, 3, 4.0, 4, 0);
	S_POINT *starts = choose_em_starts(m, d, mo, &n_starts);
	ck_assert_int_eq(n_starts, 1);
	ck_assert_int_eq(starts[0].w0, 8);
	MEME_UT_ASSERT_NEAR(starts[0].nsites0, 2, 0);
	ck_assert_int_eq(starts[0].iseq, 3);
	ck_assert_int_eq(starts[0].ioff, 2);
	free_s_point(&starts[0]);
	free(starts);
	free_sp_matrix(m);
	free_hand_model(mo);
	free_hand_dataset(d);
}
END_TEST

/* With the Classic objective the significance is an E-value: the p-value of the score plus
 * log(number of alignments). For OOPS with 3 sequences of length 20 and w = 6 that is
 * N ln(15) + ln C(3, N) (15 = 20 - 6 + 1) for N sites, so ln(15 * 15 * 15) for N = 3 and
 * ln(15 * 15 * 3) for N = 2. At equal score the 2-site cell is the more significant; under
 * a score-only rule the lower seed index of the 3-site cell would win. */
START_TEST(test_choose_em_starts_classic_uses_evalue) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	MODEL *mo = hand_model(Oops, false, 8, 0);
	int n_starts = -1, i;
	d->objfun = Classic;
	d->n_samples = 3;
	d->n_group[0] = 3;
	d->samples = calloc(3, sizeof(SAMPLE *));
	for (i = 0; i < 3; i++) {
		d->samples[i] = calloc(1, sizeof(SAMPLE));
		d->samples[i]->length = 20;
	}
	init_cell(m, 6, 2, 30.0, 4, 0);
	init_cell(m, 6, 3, 30.0, 1, 0);
	S_POINT *starts = choose_em_starts(m, d, mo, &n_starts);
	ck_assert_int_eq(n_starts, 1);
	ck_assert_int_eq(starts[0].w0, 6);
	MEME_UT_ASSERT_NEAR(starts[0].nsites0, 2, 0);
	/* equal p-values, so the sigs differ by exactly ln(15) - ln(3) = ln 5 */
	MEME_UT_ASSERT_NEAR(get_s_point(m, 6, 3)->sig - get_s_point(m, 6, 2)->sig, log(5.0), 1e-9);
	free_s_point(&starts[0]);
	free(starts);
	for (i = 0; i < 3; i++) free(d->samples[i]);
	free(d->samples);
	free_sp_matrix(m);
	free_hand_model(mo);
	free_hand_dataset(d);
}
END_TEST

/* Cells never scored (cons0 empty) are skipped: nothing to choose gives no starts. */
START_TEST(test_choose_em_starts_none) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	MODEL *mo = hand_model(Oops, false, 8, 0);
	int n_starts = -1;
	S_POINT *starts = choose_em_starts(m, d, mo, &n_starts);
	ck_assert_int_eq(n_starts, 0);
	ck_assert(starts == NULL);
	free_sp_matrix(m);
	free_hand_model(mo);
	free_hand_dataset(d);
}
END_TEST

/* A cell whose score is LITTLE is not chosen even when it holds a consensus. */
START_TEST(test_choose_em_starts_ignores_little_score) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	MODEL *mo = hand_model(Oops, false, 8, 0);
	int n_starts = -1;
	init_cell(m, 6, 2, LITTLE, 0, 0);
	S_POINT *starts = choose_em_starts(m, d, mo, &n_starts);
	ck_assert_int_eq(n_starts, 0);
	ck_assert(starts == NULL);
	free_sp_matrix(m);
	free_hand_model(mo);
	free_hand_dataset(d);
}
END_TEST

/* The mega heap holds a copy of every seed of every cell, and pops in increasing score order. */
START_TEST(test_create_heap_from_sp_matrix) {
	DATASET *d = hand_dataset(10, 2.0, false);
	SP_MATRIX *m = std_matrix(d);
	/* distinct strings (the heap keys); scores 1..6 */
	get_s_point(m, 6, 2)->score = 1.0;
	update_s_point_heaps(get_s_point(m, 6, 2), "AAAAAA", 1);
	get_s_point(m, 6, 2)->score = 6.0;
	update_s_point_heaps(get_s_point(m, 6, 2), "AAAAAC", 1);
	get_s_point(m, 7, 4)->score = 3.0;
	update_s_point_heaps(get_s_point(m, 7, 4), "CCCCCCC", 1);
	get_s_point(m, 8, 5)->score = 2.0;
	update_s_point_heaps(get_s_point(m, 8, 5), "GGGGGGGG", 1);
	get_s_point(m, 8, 5)->score = 5.0;
	update_s_point_heaps(get_s_point(m, 8, 5), "GGGGGGGT", 1);
	get_s_point(m, 8, 3)->score = 4.0;
	update_s_point_heaps(get_s_point(m, 8, 3), "TTTTTTTT", 1);
	HEAP *h = create_heap_from_sp_matrix(m);
	ck_assert_int_eq(get_num_nodes(h), 6);
	SEED *best = (SEED *) get_node(h, get_best_node(h));
	MEME_UT_ASSERT_NEAR(best->score, 6.0, 0);
	ck_assert_str_eq(best->str_seed, "AAAAAC");
	double prev = -1;
	int i;
	for (i = 0; i < 6; i++) {
		SEED *s = (SEED *) pop_heap_root(h);
		ck_assert(s->score > prev);
		MEME_UT_ASSERT_NEAR(s->score, i + 1.0, 0);
		prev = s->score;
		free_seed(s);
	}
	destroy_heap(h);
	/* the cell heaps are untouched */
	ck_assert_int_eq(get_num_nodes(get_s_point(m, 6, 2)->seed_heap), 2);
	ck_assert_int_eq(get_num_nodes(get_s_point(m, 8, 5)->seed_heap), 2);
	free_sp_matrix(m);
	free_hand_dataset(d);
}
END_TEST

/* ------------------------------------------------------------------ */
/* motif.c                                                              */
/* ------------------------------------------------------------------ */

static MATRIX_T *freq_matrix(int rows, int cols, const double *vals) {
	MATRIX_T *m = allocate_matrix(rows, cols);
	int i, j;
	for (i = 0; i < rows; i++) for (j = 0; j < cols; j++) set_matrix_cell(i, j, vals[i * cols + j], m);
	return m;
}

static const double dna_rows[6][4] = {
	{0.7, 0.1, 0.1, 0.1},		/* A */
	{0.5, 0.5, 0.0, 0.0},		/* A or C = M */
	{0.25, 0.25, 0.25, 0.25},	/* N */
	{0.4, 0.3, 0.2, 0.1},		/* 0.2 is not below half of 0.4: A C G = V */
	{0.45, 0.05, 0.05, 0.45},	/* A or T = W */
	{0.1, 0.4, 0.4, 0.1}		/* C or G = S */
};

START_TEST(test_allocate_motif_fields) {
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(6, 4, &dna_rows[0][0]);
	MOTIF_T *m = allocate_motif("MA0001", "alt-name", alph, fr, NULL);
	int i, j;
	ck_assert_str_eq(get_motif_id(m), "MA0001");
	ck_assert_str_eq(get_motif_id2(m), "alt-name");
	ck_assert_int_eq(get_motif_strand(m), '+');
	ck_assert_int_eq(get_motif_length(m), 6);
	ck_assert_ptr_eq(get_motif_alph(m), alph);
	ck_assert_int_eq(m->flags, 0);
	MEME_UT_ASSERT_NEAR(m->evalue, 0.0, 0);
	ck_assert(m->log_evalue < -1e300);
	MEME_UT_ASSERT_NEAR(m->num_sites, 0.0, 0);
	MEME_UT_ASSERT_NEAR(m->complexity, 0.0, 0);
	ck_assert(m->url == NULL);
	ck_assert_int_eq(m->trim_left, 0);
	ck_assert_int_eq(m->trim_right, 0);
	ck_assert(m->scores == NULL);
	ck_assert(m->freqs != fr);	/* the matrix is duplicated */
	for (i = 0; i < 6; i++) for (j = 0; j < 4; j++) {
		MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m->freqs), dna_rows[i][j], 0);
	}
	set_matrix_cell(0, 0, 0.0, fr);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m->freqs), 0.7, 0);
	free_matrix(fr);
	destroy_motif(m);
	alph_release(alph);
}
END_TEST

/* Rows with a 0.5-of-best cutoff: A, M (A C), N (all four), V (A C G), W (A T), S (C G). */
START_TEST(test_allocate_motif_consensus_dna) {
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(6, 4, &dna_rows[0][0]);
	MOTIF_T *m = allocate_motif("m", "m", alph, fr, NULL);
	ck_assert_str_eq(get_motif_consensus(m), "AMNVWS");
	free_matrix(fr);
	destroy_motif(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_allocate_motif_scores_duplicated) {
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(6, 4, &dna_rows[0][0]);
	MATRIX_T *sc = freq_matrix(6, 4, &dna_rows[0][0]);
	MOTIF_T *m = allocate_motif("m", "m", alph, fr, sc);
	ck_assert(m->scores != NULL);
	ck_assert(m->scores != sc);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(3, 2, m->scores), 0.2, 0);
	free_matrix(fr);
	free_matrix(sc);
	destroy_motif(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_set_motif_id_strand_marker) {
	MOTIF_T m;
	memset(&m, 0, sizeof(m));
	set_motif_id("abc", 3, &m);	/* an unset strand becomes '?' */
	ck_assert_int_eq(get_motif_strand(&m), '?');
	ck_assert_str_eq(get_motif_id(&m), "abc");
	set_motif_strand('-', &m);
	set_motif_id("zz", 2, &m);	/* a set strand is kept */
	ck_assert_int_eq(get_motif_strand(&m), '-');
	ck_assert_str_eq(get_motif_id(&m), "zz");
	set_motif_id("abcdef", 3, &m);	/* only len characters are used */
	ck_assert_str_eq(get_motif_id(&m), "abc");
}
END_TEST

START_TEST(test_set_motif_id_truncates_long_ids) {
	MOTIF_T m;
	char longid[301];
	memset(&m, 0, sizeof(m));
	memset(longid, 'x', 300);
	longid[300] = '\0';
	set_motif_id(longid, 300, &m);
	ck_assert_int_eq((int) strlen(get_motif_id(&m)), MAX_MOTIF_ID_LENGTH);
	set_motif_id2(longid, 300, &m);
	ck_assert_int_eq((int) strlen(get_motif_id2(&m)), MAX_MOTIF_ID_LENGTH);
}
END_TEST

START_TEST(test_set_motif_id2) {
	MOTIF_T m;
	memset(&m, 0, sizeof(m));
	set_motif_id2("second", 6, &m);
	ck_assert_str_eq(get_motif_id2(&m), "second");
	set_motif_id2("secondary", 3, &m);
	ck_assert_str_eq(get_motif_id2(&m), "sec");
}
END_TEST

START_TEST(test_set_motif_strand_values) {
	MOTIF_T m;
	memset(&m, 0, sizeof(m));
	set_motif_strand('+', &m);
	ck_assert_int_eq(get_motif_strand(&m), '+');
	set_motif_strand('-', &m);
	ck_assert_int_eq(get_motif_strand(&m), '-');
	set_motif_strand('?', &m);
	ck_assert_int_eq(get_motif_strand(&m), '?');
}
END_TEST

/* rc[i][b] = original[L-1-i][complement(b)]: A<->T and C<->G swap and the row order flips. */
START_TEST(test_reverse_complement_motif_freqs_and_scores) {
	static const double rows[3][4] = {
		{0.1, 0.2, 0.3, 0.4},
		{0.4, 0.3, 0.2, 0.1},
		{0.7, 0.1, 0.1, 0.1}
	};
	static const double want[3][4] = {
		{0.1, 0.1, 0.1, 0.7},
		{0.1, 0.2, 0.3, 0.4},
		{0.4, 0.3, 0.2, 0.1}
	};
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(3, 4, &rows[0][0]);
	MATRIX_T *sc = freq_matrix(3, 4, &rows[0][0]);
	MOTIF_T *m = allocate_motif("m", "m", alph, fr, sc);
	int i, j;
	m->trim_left = 1;
	m->trim_right = 2;
	reverse_complement_motif(m);
	for (i = 0; i < 3; i++) for (j = 0; j < 4; j++) {
		MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m->freqs), want[i][j], 1e-15);
		MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m->scores), want[i][j], 1e-15);
	}
	ck_assert_int_eq(m->trim_left, 2);
	ck_assert_int_eq(m->trim_right, 1);
	ck_assert_int_eq(get_motif_strand(m), '-');
	reverse_complement_motif(m);	/* an involution */
	for (i = 0; i < 3; i++) for (j = 0; j < 4; j++) {
		MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m->freqs), rows[i][j], 1e-15);
		MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m->scores), rows[i][j], 1e-15);
	}
	ck_assert_int_eq(m->trim_left, 1);
	ck_assert_int_eq(m->trim_right, 2);
	ck_assert_int_eq(get_motif_strand(m), '+');
	free_matrix(fr);
	free_matrix(sc);
	destroy_motif(m);
	alph_release(alph);
}
END_TEST

/* Even length: no middle row to complement in place. */
START_TEST(test_reverse_complement_motif_even_length) {
	static const double rows[2][4] = {
		{0.5, 0.2, 0.2, 0.1},
		{0.1, 0.6, 0.1, 0.2}
	};
	/* new row 0 = complement of old row 1: A=old T .2, C=old G .1, G=old C .6, T=old A .1 */
	static const double want0[4] = {0.2, 0.1, 0.6, 0.1};
	/* new row 1 = complement of old row 0: A=.1, C=.2, G=.2, T=.5 */
	static const double want1[4] = {0.1, 0.2, 0.2, 0.5};
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(2, 4, &rows[0][0]);
	MOTIF_T *m = allocate_motif("m", "m", alph, fr, NULL);
	int j;
	set_motif_strand('?', m);
	reverse_complement_motif(m);
	for (j = 0; j < 4; j++) {
		MEME_UT_ASSERT_NEAR(get_matrix_cell(0, j, m->freqs), want0[j], 1e-15);
		MEME_UT_ASSERT_NEAR(get_matrix_cell(1, j, m->freqs), want1[j], 1e-15);
	}
	ck_assert_int_eq(get_motif_strand(m), '-');	/* '?' counts as '+' */
	free_matrix(fr);
	destroy_motif(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_free_motif_clears_struct) {
	ALPH_T *alph = alph_dna();
	MATRIX_T *fr = freq_matrix(2, 4, &dna_rows[0][0]);
	MOTIF_T *m = allocate_motif("m", "m", alph, fr, NULL);
	free_motif(m);
	ck_assert(m->freqs == NULL);
	ck_assert(m->consensus == NULL);
	ck_assert(m->alph == NULL);
	ck_assert_int_eq(m->length, 0);
	free(m);
	free_motif(NULL);
	free_matrix(fr);
	alph_release(alph);
}
END_TEST

START_TEST(test_ap_cmp_orders_by_probability_then_index) {
	UT_AP a = {3, 0.5}, b = {1, 0.3}, c = {2, 0.5}, d = {2, 0.5};
	ck_assert_int_eq(ap_cmp(&a, &b), -1);	/* larger probability first */
	ck_assert_int_eq(ap_cmp(&b, &a), 1);
	ck_assert_int_eq(ap_cmp(&a, &c), 1);	/* equal probability: smaller index first */
	ck_assert_int_eq(ap_cmp(&c, &a), -1);
	ck_assert_int_eq(ap_cmp(&c, &d), 0);
}
END_TEST

START_TEST(test_idx_cmp) {
	uint8_t a = 3, b = 7, c = 3;
	ck_assert_int_eq(idx_cmp(&a, &b), -1);
	ck_assert_int_eq(idx_cmp(&b, &a), 1);
	ck_assert_int_eq(idx_cmp(&a, &c), 0);
	a = 200;	/* unsigned comparison */
	b = 100;
	ck_assert_int_eq(idx_cmp(&a, &b), 1);
}
END_TEST

static MOTIF_T *protein_motif(const double rows[][20], int n) {
	ALPH_T *alph = alph_protein();
	MATRIX_T *fr = freq_matrix(n, 20, &rows[0][0]);
	MOTIF_T *m = allocate_motif("p", "p", alph, fr, NULL);
	free_matrix(fr);
	alph_release(alph);
	return m;
}

/* Protein letters ACDEFGHIKLMNPQRSTVWY: A=0 C=1 D=2 E=3 I=7 L=9 N=11 Q=13. Ambiguity codes
 * B = D/N, Z = E/Q, J = I/L, X = anything. */
START_TEST(test_motif2consensus_protein_ambiguity_codes) {
	static double rows[5][20];
	MOTIF_T *m;
	STR_T *buf = str_create(16);
	int i;
	memset(rows, 0, sizeof(rows));
	rows[0][0] = 1.0;			/* A */
	rows[1][2] = rows[1][11] = 0.5;		/* D N -> B */
	rows[2][3] = rows[2][13] = 0.5;		/* E Q -> Z */
	rows[3][7] = rows[3][9] = 0.5;		/* I L -> J */
	for (i = 0; i < 20; i++) rows[4][i] = 0.05;	/* all letters -> X */
	m = protein_motif(rows, 5);
	str_clear(buf);
	motif2consensus(m, buf, true);
	ck_assert_str_eq(str_internal(buf), "ABZJX");
	char *s = str_destroy(buf, 1);
	free(s);
	destroy_motif(m);
}
END_TEST

/* Three or four letters with no matching ambiguity code: the single-letter form prints the
 * most frequent (lowest index on a tie), the long form lists up to three in brackets. */
START_TEST(test_motif2consensus_unmatched_sets) {
	static double rows[3][20];
	MOTIF_T *m;
	STR_T *buf = str_create(16);
	memset(rows, 0, sizeof(rows));
	rows[0][0] = rows[0][1] = rows[0][2] = 1.0 / 3;		/* A C D */
	rows[1][0] = rows[1][1] = rows[1][2] = rows[1][3] = 0.25;	/* A C D E */
	rows[2][4] = 0.6;
	rows[2][5] = 0.3;					/* F G: 0.3 >= 0.3, two letters */
	m = protein_motif(rows, 3);
	str_clear(buf);
	motif2consensus(m, buf, true);
	ck_assert_str_eq(str_internal(buf), "AAF");
	str_clear(buf);
	motif2consensus(m, buf, false);
	ck_assert_str_eq(str_internal(buf), "[ACD][ACD][FG]");
	char *s = str_destroy(buf, 1);
	free(s);
	destroy_motif(m);
}
END_TEST

/* When a strict minority letter falls below half of the best it is left out. */
START_TEST(test_motif2consensus_cutoff_is_half_of_best) {
	static double rows[2][20];
	MOTIF_T *m;
	STR_T *buf = str_create(16);
	memset(rows, 0, sizeof(rows));
	rows[0][0] = 0.6;
	rows[0][1] = 0.29;	/* below 0.3: dropped, so only A */
	rows[0][2] = 0.11;
	rows[1][0] = 0.6;
	rows[1][11] = 0.31;	/* above 0.3 */
	rows[1][2] = 0.09;
	m = protein_motif(rows, 2);
	str_clear(buf);
	motif2consensus(m, buf, false);
	ck_assert_str_eq(str_internal(buf), "A[AN]");
	char *s = str_destroy(buf, 1);
	free(s);
	destroy_motif(m);
}
END_TEST

/* ------------------------------------------------------------------ */
/* Suite                                                                */
/* ------------------------------------------------------------------ */

static Suite *make_datastructs_b_suite(void) {
	Suite *s = suite_create("datastructs_b");
	TCase *tc = tcase_create("core");
	tcase_set_timeout(tc, 60);
	tcase_add_checked_fixture(tc, ut_setup, ut_teardown);
	tcase_add_test(tc, test_new_partition);
	tcase_add_test(tc, test_new_partition_distinct_objects);
	tcase_add_test(tc, test_print_partition);

	tcase_add_test(tc, test_new_seed_fields_and_string_copy);
	tcase_add_test(tc, test_get_width_is_string_length);
	tcase_add_test(tc, test_set_seed_overwrites_fields);
	tcase_add_test(tc, test_compare_seed_score);
	tcase_add_test(tc, test_compare_seed_tiebreaks);
	tcase_add_test(tc, test_compare_seed_equal);
	tcase_add_test(tc, test_copy_seed);
	tcase_add_test(tc, test_get_e_seed);
	tcase_add_test(tc, test_to_e_seed);
	tcase_add_test(tc, test_to_str_seed);
	tcase_add_test(tc, test_to_e_seed_protein_roundtrip);
	tcase_add_test(tc, test_print_seed);
	tcase_add_test(tc, test_print_seed_null_and_null_string);

	tcase_add_test(tc, test_seed_diffs_substitution);
	tcase_add_test(tc, test_seed_diffs_identical_seeds);
	tcase_add_test(tc, test_seed_diffs_two_substitutions);
	tcase_add_test(tc, test_seed_diffs_new_seed_longer_right);
	tcase_add_test(tc, test_seed_diffs_new_seed_shorter_left);
	tcase_add_test(tc, test_seed_diffs_new_seed_longer_left);
	tcase_add_test(tc, test_seed_diffs_new_seed_shorter_right);
	tcase_add_test(tc, test_seed_diffs_equal_length_shifted_right);
	tcase_add_test(tc, test_seed_diffs_equal_length_shifted_left);
	tcase_add_test(tc, test_seed_diffs_shifted_new_seed_with_substitution);
	tcase_add_test(tc, test_print_seed_diffs);
	tcase_add_test(tc, test_get_n_strdiffs_same_alignment);
	tcase_add_test(tc, test_get_n_strdiffs_offsets);
	tcase_add_test(tc, test_vector_subtract);

	tcase_add_test(tc, test_make_geometric_prog);
	tcase_add_test(tc, test_make_geometric_prog_doubling);
	tcase_add_test(tc, test_make_geometric_prog_min_not_below_max);
	tcase_add_test(tc, test_copy_theta);
	tcase_add_test(tc, test_get_not_o);
	tcase_add_test(tc, test_get_not_o_skips_short_and_excluded);
	tcase_add_test(tc, test_create_model_fields);
	tcase_add_test(tc, test_create_model_protein_widths);
	tcase_add_test(tc, test_free_model_null);
	tcase_add_test(tc, test_copy_model);
	tcase_add_test(tc, test_copy_model_maxima);
	tcase_add_test(tc, test_get_first_siteloc);
	tcase_add_test(tc, test_get_sites_oops_best_per_sequence);
	tcase_add_test(tc, test_get_sites_zoops_threshold_and_strand);
	tcase_add_test(tc, test_get_sites_tcm_all_above_half);
	tcase_add_test(tc, test_make_log_odds_background);
	tcase_add_test(tc, test_make_log_odds_negative_motif);
	tcase_add_test(tc, test_make_log_odds_blend_and_two_columns);
	tcase_add_test(tc, test_erase_forward_site);
	tcase_add_test(tc, test_erase_reverse_site_and_short_sequence);
	tcase_add_test(tc, test_erase_two_sites_union);
	tcase_add_test(tc, test_create_priors_addone);
	tcase_add_test(tc, test_create_priors_dirichlet);
	tcase_add_test(tc, test_create_priors_dmix);
	tcase_add_test(tc, test_create_priors_mega_reads_unscaled_library);
	tcase_add_test(tc, test_init_meme_background_addone);
	tcase_add_test(tc, test_init_meme_background_rc_average);
	tcase_add_test(tc, test_init_meme_background_bfile);
	tcase_add_test(tc, test_init_meme_background_bfile_rc);
	tcase_add_test(tc, test_init_meme_background_bfile_lower_order_than_requested);
	tcase_add_test(tc, test_init_meme_background_markov_order);
	tcase_add_test(tc, test_init_model_sets_fields);
	tcase_add_test(tc, test_init_model_theta_follows_consensus);
	tcase_add_test(tc, test_init_model_rejects_unscored_start);
	tcase_add_test(tc, test_get_pred_sites_finds_planted_motif);
	tcase_add_test(tc, test_get_pred_sites_both_strands);
	tcase_add_test(tc, test_print_site_array);

	tcase_add_test(tc, test_sp_matrix_dimensions_and_accessors);
	tcase_add_test(tc, test_sp_matrix_cells_hold_width_and_nsites);
	tcase_add_test(tc, test_sp_matrix_heap_sizes);
	tcase_add_test(tc, test_sp_matrix_heap_size_floor_of_one);
	tcase_add_test(tc, test_sp_matrix_evaluate_flags);
	tcase_add_test(tc, test_sp_matrix_evaluate_flags_w_branch);
	tcase_add_test(tc, test_create_spoint_row);
	tcase_add_test(tc, test_sp_matrix_single_cell);
	tcase_add_test(tc, test_sp_matrix_partitions);
	tcase_add_test(tc, test_sp_matrix_partitions_cover_every_cell);
	tcase_add_test(tc, test_update_s_point_heaps_skips_unscored);
	tcase_add_test(tc, test_update_s_point_heaps_bumps_worst);
	tcase_add_test(tc, test_transfer_final_scores);
	tcase_add_test(tc, test_copy_s_point_deep);
	tcase_add_test(tc, test_free_s_point_clears_struct);
	tcase_add_test(tc, test_print_s_point);
	tcase_add_test(tc, test_choose_em_starts_best_per_partition);
	tcase_add_test(tc, test_choose_em_starts_ties);
	tcase_add_test(tc, test_choose_em_starts_classic_uses_evalue);
	tcase_add_test(tc, test_choose_em_starts_none);
	tcase_add_test(tc, test_choose_em_starts_ignores_little_score);
	tcase_add_test(tc, test_create_heap_from_sp_matrix);

	tcase_add_test(tc, test_allocate_motif_fields);
	tcase_add_test(tc, test_allocate_motif_consensus_dna);
	tcase_add_test(tc, test_allocate_motif_scores_duplicated);
	tcase_add_test(tc, test_set_motif_id_strand_marker);
	tcase_add_test(tc, test_set_motif_id_truncates_long_ids);
	tcase_add_test(tc, test_set_motif_id2);
	tcase_add_test(tc, test_set_motif_strand_values);
	tcase_add_test(tc, test_reverse_complement_motif_freqs_and_scores);
	tcase_add_test(tc, test_reverse_complement_motif_even_length);
	tcase_add_test(tc, test_free_motif_clears_struct);
	tcase_add_test(tc, test_ap_cmp_orders_by_probability_then_index);
	tcase_add_test(tc, test_idx_cmp);
	tcase_add_test(tc, test_motif2consensus_protein_ambiguity_codes);
	tcase_add_test(tc, test_motif2consensus_unmatched_sets);
	tcase_add_test(tc, test_motif2consensus_cutoff_is_half_of_best);
	suite_add_tcase(s, tc);
	return s;
}

MEME_UT_MAIN(make_datastructs_b_suite)
