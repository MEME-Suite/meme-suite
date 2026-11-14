/* Part startpoints: starts.c subseq7.c branching_search.c calculate_p_y.c dpalign.c seq2theta.c */
/* The C99 build of the tests must not emit the inline copies in mtwist.h. */
#define MT_GENERATE_CODE_IN_HEADER 0
#include "meme-ut.h"
#include "meme.h"
#include "seed.h"
#include "seed_diffs.h"
#include "sp_matrix.h"
#include "calculate_p_y.h"
#include "hash_table.h"
#include "heap.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>

/* A private directory under TMPDIR (default /tmp); the caller removes it. */
static void make_tmpdir(char *out, size_t n) {
	const char *t = getenv("TMPDIR");
	snprintf(out, n, "%s/meme-ut-sp-XXXXXX", (t != NULL && t[0] != '\0') ? t : "/tmp");
	ck_assert_msg(mkdtemp(out) != NULL, "mkdtemp failed for %s", out);
}

/* Build a dataset and model with init_meme from inline sequences and a
 * space-separated option string. init_meme prints its banner to stdout. */
static DATASET *build(const char **seqs, int n, MODEL **model_p, DATASET **control_p, const char *opts) {
	char dir[256], path[300];
	FILE *f;
	char buf[1024];
	char *argv[64];
	int argc = 0, i;
	make_tmpdir(dir, sizeof(dir));
	snprintf(path, sizeof(path), "%s/fixture.fa", dir);
	f = fopen(path, "w");
	ck_assert(f != NULL);
	for (i = 0; i < n; i++) fprintf(f, ">s%d\n%s\n", i, seqs[i]);
	fclose(f);
	snprintf(buf, sizeof(buf), "meme %s -text -nostatus -nmotifs 1 %s", path, opts);
	for (char *t = strtok(buf, " "); t != NULL; t = strtok(NULL, " ")) argv[argc++] = strdup(t);
	argv[argc] = NULL;
	MODEL *model, *best, *neg;
	DATASET *ds, *cds;
	char *od;
	FILE *to;
	init_meme(argc, argv, &model, &best, &neg, &ds, &cds, "meme.txt", &od, &to, NULL, 0, false);
	remove(path);
	rmdir(dir);
	if (model_p) *model_p = model;
	if (control_p) *control_p = cds;
	return ds;
}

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

#define NPLANT12 12
static char plant12_buf[NPLANT12][64];
static const char *plant12_seqs[NPLANT12];
static const int plant12_offs[NPLANT12] = {3, 10, 0, 14, 7, 11, 5, 9, 2, 12, 8, 1};

static double **alloc2(int rows, int cols) {
	double **m = calloc(rows, sizeof(double *));
	int i;
	for (i = 0; i < rows; i++) m[i] = calloc(cols, sizeof(double));
	return m;
}

static void free2(double **m, int rows) {
	int i;
	for (i = 0; i < rows; i++) free(m[i]);
	free(m);
}

/* ------------------------------------------------------------------ */
/* seq2theta.c                                                         */
/* ------------------------------------------------------------------ */

static ARRAY_T *dna_back(void) {
	ARRAY_T *back = allocate_array(4);
	set_array_item(0, 0.1, back);
	set_array_item(1, 0.2, back);
	set_array_item(2, 0.3, back);
	set_array_item(3, 0.4, back);
	return back;
}

/* Uni map with pseudo count n: main = (1+n)/(1+4n) = 0.4, other = n/(1+4n) = 0.2 for n = 1;
 * the wildcard row and column hold the background. */
START_TEST(test_init_map_uni_dna) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Uni, 1.0, alph, back, false);
	int i, j;
	for (i = 0; i < 4; i++) {
		for (j = 0; j < 4; j++) MEME_UT_ASSERT_NEAR(map[i][j], i == j ? 0.4 : 0.2, 1e-12);
		MEME_UT_ASSERT_NEAR(map[4][i], 0.1 * (i + 1), 1e-12);
		MEME_UT_ASSERT_NEAR(map[i][4], 0.1 * (i + 1), 1e-12);
	}
	MEME_UT_ASSERT_NEAR(map[4][4], 0.0, 1e-12);
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* Protein, n = 2: main = 3/41, other = 2/41; each column of the core block sums to 1. */
START_TEST(test_init_map_uni_protein) {
	ALPH_T *alph = alph_protein();
	ARRAY_T *back = allocate_array(20);
	int i, j;
	for (i = 0; i < 20; i++) set_array_item(i, 0.05, back);
	THETA map = init_map(Uni, 2.0, alph, back, false);
	for (j = 0; j < 20; j++) {
		double sum = 0;
		for (i = 0; i < 20; i++) sum += map[i][j];
		MEME_UT_ASSERT_NEAR(sum, 1.0, 1e-12);
	}
	MEME_UT_ASSERT_NEAR(map[3][3], 3.0 / 41.0, 1e-12);
	MEME_UT_ASSERT_NEAR(map[3][7], 2.0 / 41.0, 1e-12);
	MEME_UT_ASSERT_NEAR(map[20][5], 0.05, 1e-12);
	free2(map, 21);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* PAM distance 1 for DNA is the transition/transversion table divided by 10000. */
START_TEST(test_init_map_pam1_dna) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Pam, 1.0, alph, back, false);
	MEME_UT_ASSERT_NEAR(map[0][0], 0.99, 1e-12);
	MEME_UT_ASSERT_NEAR(map[0][1], 0.002, 1e-12);	/* A-C transversion */
	MEME_UT_ASSERT_NEAR(map[0][2], 0.006, 1e-12);	/* A-G transition */
	MEME_UT_ASSERT_NEAR(map[3][1], 0.006, 1e-12);	/* T-C transition */
	MEME_UT_ASSERT_NEAR(map[1][3], 0.006, 1e-12);
	MEME_UT_ASSERT_NEAR(map[4][2], 0.3, 1e-12);	/* wildcard row is the background */
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* PAM distance d is the PAM1 matrix to the power d: reference by repeated multiplication. */
static void check_pam_power_dna(int d) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	double one[4][4] = {
		{0.99, 0.002, 0.006, 0.002}, {0.002, 0.99, 0.002, 0.006},
		{0.006, 0.002, 0.99, 0.002}, {0.002, 0.006, 0.002, 0.99}};
	double pw[4][4], tmp[4][4];
	int i, j, k, p;
	memcpy(pw, one, sizeof(one));
	for (p = 1; p < d; p++) {
		for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
			tmp[i][j] = 0;
			for (k = 0; k < 4; k++) tmp[i][j] += pw[i][k] * one[k][j];
		}
		memcpy(pw, tmp, sizeof(tmp));
	}
	THETA map = init_map(Pam, (double)d, alph, back, false);
	for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) MEME_UT_ASSERT_NEAR(map[i][j], pw[i][j], 2e-8);
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}

START_TEST(test_init_map_pam2_dna) { check_pam_power_dna(2); }
END_TEST
START_TEST(test_init_map_pam5_dna) { check_pam_power_dna(5); }
END_TEST

/* The published Dayhoff PAM1 table, alphabet order ACDEFGHIKLMNPQRSTVWY. */
static const double dayhoff_ref[20][20] = {
	{9867, 3, 10, 17, 2, 21, 2, 6, 2, 4, 6, 9, 22, 8, 2, 35, 32, 18, 0, 2},
	{1, 9973, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 1, 5, 1, 2, 0, 3},
	{6, 0, 9859, 53, 0, 6, 4, 1, 3, 0, 0, 42, 1, 6, 0, 5, 3, 1, 0, 0},
	{10, 0, 56, 9865, 0, 4, 2, 3, 4, 1, 1, 7, 3, 35, 0, 4, 2, 2, 0, 1},
	{1, 0, 0, 0, 9946, 1, 2, 8, 0, 6, 4, 1, 0, 0, 1, 2, 1, 0, 3, 28},
	{21, 1, 11, 7, 1, 9935, 1, 0, 2, 1, 1, 12, 3, 3, 1, 21, 3, 5, 0, 0},
	{1, 1, 3, 1, 2, 0, 9912, 0, 1, 1, 0, 18, 3, 20, 8, 1, 1, 1, 1, 4},
	{2, 2, 1, 2, 7, 0, 0, 9872, 2, 9, 12, 3, 0, 1, 2, 1, 7, 33, 0, 1},
	{2, 0, 6, 7, 0, 2, 2, 4, 9926, 1, 20, 25, 3, 12, 37, 8, 11, 1, 0, 1},
	{3, 0, 0, 1, 13, 1, 4, 22, 2, 9947, 45, 3, 3, 6, 1, 1, 3, 15, 4, 2},
	{1, 0, 0, 0, 1, 0, 0, 5, 4, 8, 9874, 0, 0, 2, 1, 1, 2, 4, 0, 0},
	{4, 0, 36, 6, 1, 6, 21, 3, 13, 1, 0, 9822, 2, 4, 1, 20, 9, 1, 1, 4},
	{13, 1, 1, 3, 1, 2, 5, 1, 2, 2, 1, 2, 9926, 8, 5, 12, 4, 2, 0, 0},
	{3, 0, 5, 27, 0, 1, 23, 1, 6, 3, 4, 4, 6, 9876, 9, 2, 2, 1, 0, 0},
	{1, 1, 0, 0, 1, 0, 10, 3, 19, 1, 4, 1, 4, 10, 9913, 6, 1, 1, 8, 0},
	{28, 11, 7, 6, 3, 16, 2, 2, 7, 1, 4, 34, 17, 4, 11, 9840, 38, 2, 5, 2},
	{22, 1, 4, 2, 1, 2, 1, 11, 8, 2, 6, 13, 5, 3, 2, 32, 9871, 9, 0, 2},
	{13, 3, 1, 2, 1, 3, 3, 57, 1, 11, 17, 1, 3, 2, 2, 2, 10, 9901, 0, 2},
	{0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 0, 0, 9976, 1},
	{1, 3, 0, 1, 21, 0, 4, 1, 0, 1, 0, 3, 0, 0, 0, 1, 1, 1, 2, 9945},
};

/* Dayhoff PAM1 (10000 x Pr(j -> i)) and its d-th power by repeated multiplication. init_map rounds
 * to 8 digits after each of the d - 1 multiplications, an error of at most 5e-9 each. */
static void check_pam_protein(int d) {
	ALPH_T *alph = alph_protein();
	ARRAY_T *back = allocate_array(20);
	double one[20][20], pw[20][20], tmp[20][20];
	int i, j, k, p;
	for (i = 0; i < 20; i++) set_array_item(i, 0.05, back);
	for (i = 0; i < 20; i++) for (j = 0; j < 20; j++) one[i][j] = pw[i][j] = dayhoff_ref[i][j] / 10000;
	for (p = 1; p < d; p++) {
		for (i = 0; i < 20; i++) for (j = 0; j < 20; j++) {
			tmp[i][j] = 0;
			for (k = 0; k < 20; k++) tmp[i][j] += pw[i][k] * one[k][j];
		}
		memcpy(pw, tmp, sizeof(tmp));
	}
	THETA map = init_map(Pam, (double)d, alph, back, false);
	for (i = 0; i < 20; i++) for (j = 0; j < 20; j++) MEME_UT_ASSERT_NEAR(map[i][j], pw[i][j], (d - 1) * 5e-9 + 1e-12);
	free2(map, 21);
	free_array(back);
	alph_release(alph);
}

/* Every entry of the protein PAM matrix is the table entry over 10000 at d = 1, and the
 * matrix power at d = 30; the column sums are those of the table (not exactly 1). */
START_TEST(test_init_map_pam_protein_columns) {
	ALPH_T *alph = alph_protein();
	ARRAY_T *back = allocate_array(20);
	int i, j;
	for (i = 0; i < 20; i++) set_array_item(i, 0.05, back);
	THETA map = init_map(Pam, 1.0, alph, back, false);
	for (j = 0; j < 20; j++) {
		double sum = 0, want = 0;
		for (i = 0; i < 20; i++) {
			sum += map[i][j];
			want += dayhoff_ref[i][j];
			MEME_UT_ASSERT_NEAR(map[i][j], dayhoff_ref[i][j] / 10000, 1e-15);
		}
		MEME_UT_ASSERT_NEAR(sum, want / 10000, 1e-12);
	}
	free2(map, 21);
	free_array(back);
	alph_release(alph);
	check_pam_protein(30);
}
END_TEST

/* The PAM mapping is defined for the builtin DNA and protein alphabets only. */
static void pam_rna_body(void) {
	ALPH_T *alph = alph_rna();
	ARRAY_T *back = dna_back();
	init_map(Pam, 1.0, alph, back, false);
}

/* Runs body in a child process with stderr redirected to a file; the child must exit with
 * status want_status and write want_msg to stderr. */
static void check_exit_message(void (*body)(void), int want_status, const char *want_msg) {
	char dir[256], path[300], msg[1024];
	int status = -1;
	size_t got = 0;
	FILE *f;
	pid_t pid;
	make_tmpdir(dir, sizeof(dir));
	snprintf(path, sizeof(path), "%s/err.txt", dir);
	fflush(NULL);
	pid = fork();
	ck_assert(pid >= 0);
	if (pid == 0) {
		int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
		dup2(fd, 2);
		close(fd);
		body();
		_exit(99);	/* the body returned instead of exiting */
	}
	ck_assert(waitpid(pid, &status, 0) == pid);
	f = fopen(path, "r");
	if (f) {
		got = fread(msg, 1, sizeof(msg) - 1, f);
		fclose(f);
	}
	msg[got] = '\0';
	remove(path);
	rmdir(dir);
	ck_assert(WIFEXITED(status));
	ck_assert_int_eq(WEXITSTATUS(status), want_status);
	ck_assert_msg(strstr(msg, want_msg) != NULL, "stderr was \"%s\", expected \"%s\"", msg, want_msg);
}

START_TEST(test_init_map_pam_rna_exits) {
	check_exit_message(pam_rna_body, 1, "PAM mode only works with builtin alphabets.");
}
END_TEST

/* Log-odds PAM1 for DNA: entry = round(2 log2(p / 0.25)); by hand: 0.99 -> 4,
 * 0.006 -> -11, 0.002 -> -14; the wildcard entry is the rounded row mean: -35/4 -> -9. */
START_TEST(test_init_map_pam_logodds_dna) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Pam, 1.0, alph, back, true);
	int i, j;
	for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) {
		double want = (i == j) ? 4 : ((i + j) % 2 == 0) ? -11 : -14;	/* A-G and C-T are transitions */
		MEME_UT_ASSERT_NEAR(map[i][j], want, 1e-12);
	}
	for (i = 0; i < 4; i++) {
		MEME_UT_ASSERT_NEAR(map[4][i], -9, 1e-12);
		MEME_UT_ASSERT_NEAR(map[i][4], -9, 1e-12);
	}
	MEME_UT_ASSERT_NEAR(map[4][4], -9, 1e-12);
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* Protein log-odds uses the special PAM frequencies per row: with n = 1,
 * map(C,A) = 1/21 over 0.025 -> round(2 log2(1.905)) = 2, and it is symmetric. */
START_TEST(test_init_map_logodds_protein) {
	ALPH_T *alph = alph_protein();
	ARRAY_T *back = allocate_array(20);
	int i;
	for (i = 0; i < 20; i++) set_array_item(i, 0.05, back);
	THETA map = init_map(Uni, 1.0, alph, back, true);
	MEME_UT_ASSERT_NEAR(map[1][0], 2, 1e-12);
	MEME_UT_ASSERT_NEAR(map[0][1], 2, 1e-12);
	MEME_UT_ASSERT_NEAR(map[0][0], 0, 1e-12);	/* (2/21)/0.096 = 0.992 */
	free2(map, 21);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* A builtin alphabet that is neither DNA nor protein (RNA) gets uniform frequencies 1/alen:
 * main 0.4/0.25 -> round(2 log2 1.6) = 1; other 0.2/0.25 -> round(2 log2 0.8) = -1. */
START_TEST(test_init_map_logodds_uniform_alphabet) {
	ALPH_T *alph = alph_rna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Uni, 1.0, alph, back, true);
	int i, j;
	for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) MEME_UT_ASSERT_NEAR(map[i][j], i == j ? 1 : -1, 1e-12);
	/* row mean = (1 - 1 - 1 - 1)/4 = -0.5 -> rounds away from zero to -1 */
	MEME_UT_ASSERT_NEAR(map[4][0], -1, 1e-12);
	MEME_UT_ASSERT_NEAR(map[4][4], -1, 1e-12);
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* lmap[i][j] = INT_LOG(map[j][i]); INT_LOG(x) = (int)(1e6 ln x):
 * ln 0.4 = -0.9162907, ln 0.2 = -1.6094379, ln 0.25 = -1.3862944. */
START_TEST(test_convert_to_lmap) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Uni, 1.0, alph, back, false);
	int lmap[MAXALPH][MAXALPH];
	int i, j;
	convert_to_lmap(map, lmap, alph);
	for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) ck_assert_int_eq(lmap[i][j], i == j ? -916290 : -1609437);
	for (j = 0; j <= 4; j++) ck_assert_int_eq(lmap[4][j], -1386294);	/* wildcard row */
	for (i = 0; i < 4; i++) ck_assert_int_eq(lmap[i][4], -1386294);	/* wildcard column */
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* A non-symmetric map shows the transpose: lmap[i][j] comes from map[j][i]. */
START_TEST(test_convert_to_lmap_transposes) {
	ALPH_T *alph = alph_dna();
	THETA map = alloc2(5, 5);
	int lmap[MAXALPH][MAXALPH];
	map[2][1] = 0.5;	/* column 1, row 2 */
	map[1][2] = 0.25;
	convert_to_lmap(map, lmap, alph);
	ck_assert_int_eq(lmap[1][2], -693147);	/* INT_LOG(0.5) */
	ck_assert_int_eq(lmap[2][1], -1386294);	/* INT_LOG(0.25) */
	free2(map, 5);
	alph_release(alph);
}
END_TEST

/* Each theta column is the map row of the start letter; a NULL start uses the wildcard row. */
START_TEST(test_init_theta) {
	ALPH_T *alph = alph_dna();
	ARRAY_T *back = dna_back();
	THETA map = init_map(Uni, 1.0, alph, back, false);
	THETA theta = alloc2(3, 5);
	uint8_t start[3] = {2, 0, 3};
	int i, j;
	init_theta(theta, start, 3, map, alph);
	for (i = 0; i < 3; i++) for (j = 0; j < 5; j++) MEME_UT_ASSERT_NEAR(theta[i][j], map[start[i]][j], 1e-15);
	MEME_UT_ASSERT_NEAR(theta[0][2], 0.4, 1e-12);
	MEME_UT_ASSERT_NEAR(theta[0][0], 0.2, 1e-12);
	init_theta(theta, NULL, 2, map, alph);
	for (i = 0; i < 2; i++) for (j = 0; j < 4; j++) MEME_UT_ASSERT_NEAR(theta[i][j], 0.1 * (j + 1), 1e-12);
	free2(theta, 3);
	free2(map, 5);
	free_array(back);
	alph_release(alph);
}
END_TEST

/* convert_to_ltheta applies INT_LOG to every entry and writes the rows to stderr. */
START_TEST(test_convert_to_ltheta) {
	static double in[MAXSITE][MAXALPH];
	static int out[MAXSITE][MAXALPH];
	in[0][0] = 0.4; in[0][1] = 0.2; in[1][0] = 0.25; in[1][1] = 1.0;
	convert_to_ltheta(in, out, 2, 2);
	ck_assert_int_eq(out[0][0], -916290);
	ck_assert_int_eq(out[0][1], -1609437);
	ck_assert_int_eq(out[1][0], -1386294);
	ck_assert_int_eq(out[1][1], 0);
}
END_TEST

/* ------------------------------------------------------------------ */
/* calculate_p_y.c on a small hand-made dataset                         */
/* ------------------------------------------------------------------ */

static const char *tiny_seqs[3] = {"AACGTTGCAT", "GGATCCGTTA", "ACG"};

/* theta[k][c] = -(10k + 3c^2 + 1): chosen so that no two windows have the same sum */
static int theta_store[MAXSITE][MAXALPH];
static int *theta_rows[MAXSITE];
static void make_theta(int w) {
	int k, c;
	for (k = 0; k < w; k++) {
		for (c = 0; c < MAXALPH; c++) theta_store[k][c] = -(10 * k + 3 * c * c + 1);
		theta_rows[k] = theta_store[k];
	}
}

static int ref_window(SAMPLE *s, int j, int w, bool ic) {
	uint8_t *res = ic ? s->resic : s->res;
	int k, sum = 0;
	for (k = 0; k < w; k++) sum += theta_rows[k][res[j + k]];
	return sum;
}

static DATASET *tiny_dataset(MODEL **m) {
	return build(tiny_seqs, 3, m, NULL, "-dna -revcomp -mod oops -minw 3 -maxw 4 -norand");
}

/* Window sums of the integer log theta: A A C G (0 0 1 2) = -(1) -(11) -(24) -(43) = -79,
 * G T T G (2 3 3 2) = -(13+38+48+43) = -142; positions past lseq-w are 0; a sequence
 * shorter than w is left alone. */
START_TEST(test_get_pY) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	SAMPLE *s0 = d->samples[0], *s2 = d->samples[2];
	int j;
	make_theta(4);
	ck_assert_int_eq(s0->length, 10);
	for (j = 0; j < 10; j++) s0->pY[0][j] = 12345;
	for (j = 0; j < 3; j++) s2->pY[0][j] = 777;
	get_pY(d, theta_rows, 4, 0);
	ck_assert_int_eq(s0->pY[0][0], -79);
	ck_assert_int_eq(s0->pY[0][3], -142);
	for (j = 0; j <= 6; j++) ck_assert_int_eq(s0->pY[0][j], ref_window(s0, j, 4, false));
	for (j = 7; j < 10; j++) ck_assert_int_eq(s0->pY[0][j], 0);
	for (j = 0; j < 3; j++) ck_assert_int_eq(s2->pY[0][j], 777);
}
END_TEST

/* pYindex 1 scans res, pYindex 2 scans the reverse complement. */
START_TEST(test_get_pY_strands) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	SAMPLE *s = d->samples[0];
	int j;
	make_theta(4);
	get_pY(d, theta_rows, 4, 1);
	get_pY(d, theta_rows, 4, 2);
	for (j = 0; j <= 6; j++) {
		ck_assert_int_eq(s->pY[1][j], ref_window(s, j, 4, false));
		ck_assert_int_eq(s->pY[2][j], ref_window(s, j, 4, true));
	}
	/* AACGTTGCAT reverse complement: ATGCAACGTT; first window A T G C = 0 3 2 1 */
	ck_assert_int_eq(s->resic[0], 0);
	ck_assert_int_eq(s->pY[2][0], -(1) - (10 + 27 + 1) - (20 + 12 + 1) - (30 + 3 + 1));
}
END_TEST

/* Sequences of an excluded group are not scored. */
START_TEST(test_get_pY_skips_excluded_group) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	SAMPLE *s = d->samples[0];
	int j;
	make_theta(4);
	for (j = 0; j < 10; j++) s->pY[0][j] = 99;
	d->include_group[0] = false;
	get_pY(d, theta_rows, 4, 0);
	for (j = 0; j < 10; j++) ck_assert_int_eq(s->pY[0][j], 99);
}
END_TEST

/* Best of the two strands at each start: strand 2 is indexed from the other end. */
START_TEST(test_combine_strands) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	SAMPLE *s = d->samples[0];
	int w = 4, last = s->length - w, j;
	int p1[7] = {-5, -9, -3, -7, -2, -8, -6};
	int p2[7] = {-4, -9, -1, -9, -9, -1, -9};	/* p2[k] belongs to start last-k on the - strand */
	for (j = 0; j <= last; j++) {
		s->pY[1][j] = p1[j];
		s->pY[2][j] = p2[j];
	}
	combine_strands(d, w);
	/* start j compares p1[j] with p2[last-j]:
	 * j=0: -5 vs -9 (+); 1: -9 vs -1 (-); 2: -3 vs -9 (+); 3: -7 vs -9 (+);
	 * 4: -2 vs -1 (-); 5: -8 vs -9 (+); 6: -6 vs -4 (-) */
	int want[7] = {-5, -1, -3, -7, -1, -8, -4};
	int want_ic[7] = {0, 1, 0, 0, 1, 0, 1};
	for (j = 0; j <= last; j++) {
		ck_assert_int_eq(s->pY[0][j], want[j]);
		ck_assert_int_eq(s->pYic[j], want_ic[j]);
	}
}
END_TEST

/* A tie goes to the + strand. */
START_TEST(test_combine_strands_tie) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	SAMPLE *s = d->samples[1];
	int j;
	for (j = 0; j <= 6; j++) s->pY[1][j] = s->pY[2][j] = -3;
	combine_strands(d, 4);
	for (j = 0; j <= 6; j++) {
		ck_assert_int_eq(s->pY[0][j], -3);
		ck_assert_int_eq(s->pYic[j], 0);
	}
}
END_TEST

/* The lmotif of a seed points at the lmap row of each letter; X is the wildcard row. */
START_TEST(test_create_lmotif) {
	MODEL *m;
	DATASET *d = tiny_dataset(&m);
	int lmap[MAXALPH][MAXALPH];
	int *lmotif[MAXSITE];
	int w = 0, k;
	char seed[] = "GAXT";
	int codes[4] = {2, 0, 4, 3};
	convert_to_lmap(d->map, lmap, d->alph);
	create_lmotif(d->alph, seed, lmap, lmotif, &w);
	ck_assert_int_eq(w, 4);
	for (k = 0; k < 4; k++) ck_assert_ptr_eq(lmotif[k], lmap[codes[k]]);
}
END_TEST

START_TEST(test_init_lmotif) {
	int lmap[MAXALPH][MAXALPH];
	int *lmotif[MAXSITE];
	uint8_t res[3] = {3, 3, 1};
	int k;
	init_lmotif(3, res, lmotif, lmap);
	for (k = 0; k < 3; k++) ck_assert_ptr_eq(lmotif[k], lmap[res[k]]);
}
END_TEST

/* ------------------------------------------------------------------ */
/* next_pY_branching against a from-scratch evaluation                  */
/* ------------------------------------------------------------------ */

static int lmap_global[MAXALPH][MAXALPH];

/* Set pY[idx] for old_seed with get_pY, move to new_seed with next_pY_branching and
 * compare every valid start with the direct window sum of new_seed. */
static void check_dp_step(DATASET *d, const char *old_seed, const char *new_seed, int pYindex) {
	char old_s[MAXSITE + 1], new_s[MAXSITE + 1];
	int *lm_old[MAXSITE], *lm_new[MAXSITE];
	int w_old, w_new, i, j, k;
	strcpy(old_s, old_seed);
	strcpy(new_s, new_seed);
	convert_to_lmap(d->map, lmap_global, d->alph);
	create_lmotif(d->alph, old_s, lmap_global, lm_old, &w_old);
	create_lmotif(d->alph, new_s, lmap_global, lm_new, &w_new);
	get_pY(d, lm_old, w_old, pYindex);
	SEED_DIFFS *sd = get_seed_diffs(d->alph, old_s, new_s, lmap_global);
	next_pY_branching(lm_new, sd, d, pYindex);
	free_seed_diffs(sd);
	for (i = 0; i < d->n_samples; i++) {
		SAMPLE *s = d->samples[i];
		uint8_t *res = pYindex < 2 ? s->res : s->resic;
		for (j = 0; j <= s->length - w_new; j++) {
			int want = 0;
			for (k = 0; k < w_new; k++) want += lm_new[k][res[j + k]];
			ck_assert_msg(s->pY[pYindex][j] == want,
				"%s -> %s seq %d start %d: got %d want %d", old_seed, new_seed, i, j, s->pY[pYindex][j], want);
		}
	}
}

static DATASET *plant_dataset(MODEL **m, DATASET **c, const char *opts) {
	make_plant();
	return build(plant_seqs, NPLANT, m, c, opts);
}

START_TEST(test_next_pY_one_diff) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	check_dp_step(d, "ACCGTAGG", "ACCGTAGA", 0);
	check_dp_step(d, "ACCGTAGA", "TCCGTAGA", 0);
	check_dp_step(d, "TCCGTAGA", "TCCXTAGA", 0);
}
END_TEST

START_TEST(test_next_pY_two_diffs) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	check_dp_step(d, "ACCGTAGG", "TCCGTATG", 0);
	check_dp_step(d, "TCCGTATG", "TCAGTATC", 0);
}
END_TEST

/* A seed shifted to the right by one position. */
START_TEST(test_next_pY_shift_right) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	check_dp_step(d, "ACCGTAGG", "CCGTAGGT", 0);	/* shift by one, one new letter */
	check_dp_step(d, "ACCGTAGG", "CCGTAGG", 0);	/* delete first */
}
END_TEST

START_TEST(test_next_pY_width_changes) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	check_dp_step(d, "ACCGTAGG", "ACCGTAG", 0);	/* delete last */
	check_dp_step(d, "ACCGTAG", "ACCGTAGC", 0);	/* append */
	check_dp_step(d, "ACCGTAGC", "ACCGTAGCT", 0);
}
END_TEST

/* The strand arrays (index 1 on res, index 2 on resic) are updated the same way. */
START_TEST(test_next_pY_both_strands) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 6 -maxw 10 -norand");
	check_dp_step(d, "ACCGTAGG", "ACCGTAGA", 1);
	check_dp_step(d, "ACCGTAGG", "ACCGTAGA", 2);
	check_dp_step(d, "ACCGTAGG", "CCGTAGGT", 2);
	check_dp_step(d, "ACCGTAGG", "ACCGTAG", 2);
}
END_TEST

/* ------------------------------------------------------------------ */
/* dpalign.c                                                           */
/* ------------------------------------------------------------------ */

/* logodds(i, c) = +3 if c is the i-th letter of seq1, else -3 */
static double **make_match_matrix(ALPH_T *alph, const char *seq1) {
	int n = strlen(seq1), i, c;
	double **lo = alloc2(n, alph_size_wild(alph));
	for (i = 0; i < n; i++)
		for (c = 0; c < alph_size_wild(alph); c++) lo[i][c] = (alph_encode(alph, seq1[i]) == c) ? 3 : -3;
	return lo;
}

static void encode_seq(ALPH_T *alph, const char *s, uint8_t *out) {
	int i;
	for (i = 0; s[i]; i++) out[i] = alph_encode(alph, s[i]);
}

/* Returns two strings in one buffer: the aligned seq1, then the aligned sequence. */
static void check_dp_align(const char *seq1, const char *seq2, double wg, double ws, bool endgaps,
		const char *want1, const char *want2) {
	ALPH_T *alph = alph_dna();
	double **lo = make_match_matrix(alph, seq1);
	uint8_t e[64];
	char s1[64];
	strcpy(s1, seq1);
	encode_seq(alph, seq2, e);
	char *a = dp_align(alph, strlen(seq1), lo, s1, strlen(seq2), e, wg, ws, endgaps);
	char *b = a + strlen(a) + 1;
	ck_assert_str_eq(a, want1);
	ck_assert_str_eq(b, want2);
	free(a);
	free2(lo, strlen(seq1));
	alph_release(alph);
}

START_TEST(test_dp_align_identical) {
	check_dp_align("ACG", "ACG", 1, 1, false, "ACG", "ACG");
	check_dp_align("ACG", "ACG", 1, 1, true, "ACG", "ACG");
}
END_TEST

/* ACGT against ACT with match +3, mismatch -3, gap open 1 and extend 1 (a one-letter gap costs 2):
 * A-A, C-C, gap over G, T-T scores 3+3-2+3 = 7, better than any mismatch alignment. */
START_TEST(test_dp_align_internal_gap) {
	check_dp_align("ACGT", "ACT", 1, 1, false, "ACGT", "AC T");
	check_dp_align("ACGT", "ACT", 1, 1, true, "ACGT", "AC T");
}
END_TEST

/* Gap in the motif side: ACT against ACGT puts a space in the motif. */
START_TEST(test_dp_align_gap_in_motif) {
	check_dp_align("ACT", "ACGT", 1, 1, false, "AC T", "ACGT");
}
END_TEST

/* A gap of several letters is extended, not reopened: with end gaps penalized, ACGGGT against
 * ACT is A-A, C-C, a three-letter gap over GGG (cost 1 + 3 = 4) and T-T: 3+3-4+3 = 5, which beats
 * every other global alignment. The same alignment is found with the roles swapped. */
START_TEST(test_dp_align_long_gap) {
	check_dp_align("ACGGGT", "ACT", 1, 1, true, "ACGGGT", "AC   T");
	check_dp_align("ACT", "ACGGGT", 1, 1, true, "AC   T", "ACGGGT");
}
END_TEST

/* End gaps are free when not penalized: the overhanging G is left unaligned. */
START_TEST(test_dp_align_free_end_gaps) {
	check_dp_align("GACG", "ACG", 1, 1, false, "GACG", " ACG");
	check_dp_align("ACGG", "ACG", 1, 1, false, "ACGG", "ACG ");
	check_dp_align("ACG", "TACGA", 1, 1, false, " ACG ", "TACGA");
}
END_TEST

/* ------------------------------------------------------------------ */
/* g_align                                                             */
/* ------------------------------------------------------------------ */

/* Key sequence ACGTAC with the third sequence gapped in column 3. With no gaps allowed the
 * clean runs are columns 0-2 (3 wide) and 4-5 (2 wide), so the answer is the first run. */
START_TEST(test_g_align_no_gaps_allowed) {
	char r0[] = "ACGTAC", r1[] = "ACGTAC", r2[] = "ACG AC";
	char *ma[3] = {r0, r1, r2};
	int off = -1, w = -1;
	int g = g_align(ma, 3, 6, 0, 5, 2, &off, &w);
	ck_assert_int_eq(g, 0);
	ck_assert_int_eq(w, 3);
	ck_assert_int_eq(off, 0);
}
END_TEST

/* Needing width 3 forces g = 1 and the whole alignment. */
START_TEST(test_g_align_allows_one_gap) {
	char r0[] = "ACGTAC", r1[] = "ACGTAC", r2[] = "AC  AC";
	char *ma[3] = {r0, r1, r2};
	int off = -1, w = -1;
	int g = g_align(ma, 3, 6, 0, 5, 3, &off, &w);
	ck_assert_int_eq(g, 1);
	ck_assert_int_eq(w, 6);
	ck_assert_int_eq(off, 0);
}
END_TEST

/* The legal region starts at left = 2: the run must lie in columns 2-5 of the motif. */
START_TEST(test_g_align_left_bound) {
	char r0[] = "ACGTAC", r1[] = "ACGTAC", r2[] = "AC  AC";
	char *ma[3] = {r0, r1, r2};
	int off = -1, w = -1;
	int g = g_align(ma, 3, 6, 2, 5, 2, &off, &w);
	ck_assert_int_eq(g, 0);
	ck_assert_int_eq(w, 2);
	ck_assert_int_eq(off, 2);
}
END_TEST

/* Columns where the key sequence has a gap do not count against the alignment. */
START_TEST(test_g_align_key_gap) {
	char r0[] = "AC GT", r1[] = "AC GT", r2[] = "AC GT";
	char *ma[3] = {r0, r1, r2};
	int off = -1, w = -1;
	int g = g_align(ma, 3, 5, 0, 3, 4, &off, &w);
	ck_assert_int_eq(g, 0);
	ck_assert_int_eq(w, 4);
	ck_assert_int_eq(off, 0);
}
END_TEST

/* A single sequence cannot be refined: the window is returned unchanged. */
START_TEST(test_g_align_single_sequence) {
	char r0[] = "ACGTAC";
	char *ma[1] = {r0};
	int off = -1, w = -1;
	int g = g_align(ma, 1, 6, 1, 4, 2, &off, &w);
	ck_assert_int_eq(g, 0);
	ck_assert_int_eq(w, 4);
	ck_assert_int_eq(off, 0);
}
END_TEST

/* ------------------------------------------------------------------ */
/* dp_multi_align                                                      */
/* ------------------------------------------------------------------ */

static void free_rows(char **ma, int n) {
	int i;
	for (i = 0; i < n; i++) free(ma[i]);
	free(ma);
}

/* Three sites with the same 8 letters and no flank: every row of the alignment is the motif. */
START_TEST(test_dp_multi_align_identical_sites) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand -noendgaps");
	p_prob sites[3];
	int i;
	for (i = 0; i < 3; i++) {
		sites[i].x = i;
		sites[i].y = plant_offs[i];
		sites[i].ic = false;
	}
	char **ma = dp_multi_align(sites, 3, 8, 0, d);
	for (i = 0; i < 3; i++) ck_assert_str_eq(ma[i], MOTIF);
	free_rows(ma, 3);
}
END_TEST

/* With two flank columns the rows keep their flank letters; the site at the start of its
 * sequence has no left flank, which is a free end gap with -noendgaps (two blanks). */
START_TEST(test_dp_multi_align_flanks) {
	const char *seqs[3] = {"GGGGTTACCGTAGGTTGGGG", "CCCCTTACCGTAGGTTCCCC", "ACCGTAGGTTAAAAAAAAAA"};
	MODEL *m;
	DATASET *d = build(seqs, 3, &m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand -noendgaps");
	p_prob sites[3] = {{.x = 0, .y = 6}, {.x = 1, .y = 6}, {.x = 2, .y = 0}};
	char **ma = dp_multi_align(sites, 3, 8, 2, d);
	ck_assert_str_eq(ma[0], "TTACCGTAGGTT");
	ck_assert_str_eq(ma[1], "TTACCGTAGGTT");
	ck_assert_str_eq(ma[2], "  ACCGTAGGTT");
	free_rows(ma, 3);
}
END_TEST

/* A base inserted inside the motif in the second site puts a space in the first row; the
 * site text of the second sequence is one letter shorter on the right. */
START_TEST(test_dp_multi_align_insertion) {
	const char *seqs[2] = {"GATCACCGTAGGCTAGGGGG", "GATCACCGATAGGCTAGGGG"};
	MODEL *m;
	DATASET *d = build(seqs, 2, &m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand -noendgaps");
	p_prob sites[2] = {{.x = 0, .y = 4}, {.x = 1, .y = 4}};
	char **ma = dp_multi_align(sites, 2, 8, 4, d);
	/* site 0 text: GATC ACCGTAGG CTAG; site 1 text: GATC ACCGATAGG CTA (A inserted after ACCG) */
	ck_assert_str_eq(ma[0], "GATCACCG TAGGCTAG");
	ck_assert_str_eq(ma[1], "GATCACCGATAGGCTA ");
	free_rows(ma, 2);
}
END_TEST

/* A site on the reverse strand is read from the reverse complement sequence. */
START_TEST(test_dp_multi_align_reverse_site) {
	MODEL *m;
	char rc[] = "CCTACGGT";	/* reverse complement of ACCGTAGG */
	const char *seqs[2] = {"TTTTACCGTAGGTTTT", "GGGGCCTACGGTGGGG"};
	DATASET *d = build(seqs, 2, &m, NULL, "-dna -revcomp -mod oops -minw 8 -maxw 8 -norand -noendgaps");
	SAMPLE *s1 = d->samples[1];
	/* sequence 1 holds the reverse complement of the motif, so on the reverse strand
	 * (position y of resic: CCCCACCGTAGGCCCC) the motif starts at 4 */
	p_prob sites[2] = {{.x = 0, .y = 4}, {.x = 1, .y = 4, .ic = true}};
	ck_assert_int_eq(memcmp(seqs[1] + 4, rc, 8), 0);
	ck_assert_ptr_ne(s1->resic, NULL);
	char **ma = dp_multi_align(sites, 2, 8, 0, d);
	ck_assert_str_eq(ma[0], MOTIF);
	ck_assert_str_eq(ma[1], MOTIF);
	free_rows(ma, 2);
}
END_TEST

/* ------------------------------------------------------------------ */
/* subseq7.c: pY_compare, get_max, align_top_subsequences               */
/* ------------------------------------------------------------------ */

START_TEST(test_pY_compare_order) {
	p_prob a, b;
	memset(&a, 0, sizeof(a));
	memset(&b, 0, sizeof(b));
	a.prob = 5; b.prob = 3;
	ck_assert_int_lt(pY_compare(&a, &b), 0);	/* higher probability sorts first */
	ck_assert_int_gt(pY_compare(&b, &a), 0);
	a.prob = b.prob = 4;
	a.x = 1; b.x = 3;
	ck_assert_int_gt(pY_compare(&a, &b), 0);	/* equal prob: larger x first */
	ck_assert_int_lt(pY_compare(&b, &a), 0);
	b.x = 1;
	a.y = 2; b.y = 7;
	ck_assert_int_gt(pY_compare(&a, &b), 0);	/* then larger y first */
	b.y = 2;
	ck_assert_int_eq(pY_compare(&a, &b), 0);
}
END_TEST

/* qsort with pY_compare gives the descending (prob, x, y) order. */
START_TEST(test_pY_compare_qsort) {
	p_prob v[5];
	int i;
	double prob[5] = {1, 9, 9, 4, 9};
	int x[5] = {0, 1, 3, 2, 3};
	int y[5] = {0, 5, 2, 0, 8};
	memset(v, 0, sizeof(v));
	for (i = 0; i < 5; i++) { v[i].prob = prob[i]; v[i].x = x[i]; v[i].y = y[i]; }
	qsort(v, 5, sizeof(p_prob), pY_compare);
	int wx[5] = {3, 3, 1, 2, 0}, wy[5] = {8, 2, 5, 0, 0};
	for (i = 0; i < 5; i++) {
		ck_assert_int_eq(v[i].x, wx[i]);
		ck_assert_int_eq(v[i].y, wy[i]);
	}
}
END_TEST

static const int peak_pos[NPLANT] = {5, 0, 16, 9, 3, 16};

/* Zero pY everywhere with one peak of height 10+i in sequence i, and Pr(no overlap) = 1. */
static void set_peaks(DATASET *d) {
	int i, j;
	for (i = 0; i < d->n_samples; i++) {
		SAMPLE *s = d->samples[i];
		for (j = 0; j < s->length; j++) {
			s->pY[0][j] = 0;
			s->log_not_o[j] = 0;
			s->pYic[j] = 0;
		}
		s->pY[0][peak_pos[i]] = 10 + i;
	}
}

/* oops/zoops take the global maximum of each sequence. */
START_TEST(test_get_max_global) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 4 -maxw 8 -norand");
	p_prob mx[NPLANT];
	int i, n;
	set_peaks(d);
	n = get_max(Oops, d, false, 4, 0, mx, false, false);
	ck_assert_int_eq(n, NPLANT);
	for (i = 0; i < NPLANT; i++) {
		ck_assert_int_eq(mx[i].x, i);
		ck_assert_int_eq(mx[i].y, peak_pos[i]);
		ck_assert(!mx[i].ic);
		ck_assert(!mx[i].negative);
		ck_assert_int_eq(mx[i].rank, -1);
		MEME_UT_ASSERT_NEAR(mx[i].prob, 10 + i, 1e-12);
	}
	n = get_max(Zoops, d, false, 4, 0, mx, false, true);	/* sorted: highest first */
	ck_assert_int_eq(n, NPLANT);
	for (i = 0; i < NPLANT; i++) ck_assert_int_eq(mx[i].x, NPLANT - 1 - i);
}
END_TEST

/* The maximum is of pY plus log Pr(no overlap): a penalized peak loses to a lower, free one. */
START_TEST(test_get_max_uses_log_not_o) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 4 -maxw 8 -norand");
	p_prob mx[NPLANT];
	set_peaks(d);
	d->samples[2]->log_not_o[16] = -100;	/* peak 12 -> -88 */
	d->samples[2]->pY[0][7] = 5;
	get_max(Oops, d, false, 4, 0, mx, false, false);
	ck_assert_int_eq(mx[2].y, 7);
	MEME_UT_ASSERT_NEAR(mx[2].prob, 5, 1e-12);
}
END_TEST

/* The strand flag is read from pYic at the maximum, and only when ic is requested. */
START_TEST(test_get_max_strand_flag) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -revcomp -mod oops -minw 4 -maxw 8 -norand");
	p_prob mx[NPLANT];
	set_peaks(d);
	d->samples[1]->pYic[peak_pos[1]] = 1;
	d->samples[4]->pYic[peak_pos[4]] = 1;
	get_max(Oops, d, false, 4, 0, mx, true, false);
	ck_assert(!mx[0].ic);
	ck_assert(mx[1].ic);
	ck_assert(mx[4].ic);
	ck_assert(!mx[5].ic);
	get_max(Oops, d, false, 4, 0, mx, false, false);
	ck_assert(!mx[1].ic);
	ck_assert(!mx[4].ic);
}
END_TEST

/* Existing entries are kept and new maxima are appended; the control flag is recorded. */
START_TEST(test_get_max_appends_negative) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 4 -maxw 8 -norand");
	p_prob mx[NPLANT + 2];
	int i, n;
	set_peaks(d);
	memset(mx, 0, sizeof(mx));
	mx[0].x = 77; mx[1].x = 88;
	n = get_max(Oops, d, true, 4, 2, mx, false, false);
	ck_assert_int_eq(n, NPLANT + 2);
	ck_assert_int_eq(mx[0].x, 77);
	ck_assert_int_eq(mx[1].x, 88);
	for (i = 0; i < NPLANT; i++) {
		ck_assert_int_eq(mx[2 + i].x, i);
		ck_assert_int_eq(mx[2 + i].y, peak_pos[i]);
		ck_assert(mx[2 + i].negative);
	}
}
END_TEST

/* Tied maxima: one of the tied positions is returned, the same one on a repeat call. */
START_TEST(test_get_max_tie) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 4 -maxw 8 -norand");
	p_prob mx[NPLANT], again[NPLANT];
	set_peaks(d);
	d->samples[0]->pY[0][peak_pos[0]] = 0;
	d->samples[0]->pY[0][3] = 7;
	d->samples[0]->pY[0][12] = 7;
	get_max(Oops, d, false, 4, 0, mx, false, false);
	get_max(Oops, d, false, 4, 0, again, false, false);
	ck_assert(mx[0].y == 3 || mx[0].y == 12);
	ck_assert_int_eq(mx[0].y, again[0].y);
	MEME_UT_ASSERT_NEAR(mx[0].prob, 7, 1e-12);
}
END_TEST

/* A sequence shorter than the site width gets no maximum. */
START_TEST(test_get_max_skips_short_sequence) {
	MODEL *m;
	DATASET *d = build(tiny_seqs, 3, &m, NULL, "-dna -mod oops -minw 3 -maxw 4 -norand");
	p_prob mx[3];
	int i, j, n;
	for (i = 0; i < 3; i++) for (j = 0; j < d->samples[i]->length; j++) {
		d->samples[i]->pY[0][j] = 0;
		d->samples[i]->log_not_o[j] = 0;
	}
	n = get_max(Oops, d, false, 4, 0, mx, false, false);
	ck_assert_int_eq(n, 2);
	ck_assert_int_eq(mx[0].x, 0);
	ck_assert_int_eq(mx[1].x, 1);
}
END_TEST

/* Tcm: greedy non-overlapping local maxima, at least w apart. Sequence 0 has length 10, so with
 * w = 3 the last start is 7; pY = 1 5 2 0 0 0 4 9: the maxima are 5 at 1 and 9 at 7
 * (3 and 6 overlap 7, 0 and 2 overlap 1). A flat sequence 1 is tiled at 0, 3 and 6
 * (start 7 would overlap the site at 6). */
START_TEST(test_get_max_local) {
	MODEL *m;
	DATASET *d = build(tiny_seqs, 2, &m, NULL, "-dna -mod anr -minw 3 -maxw 4 -norand");
	p_prob mx[16];
	int j, n;
	int pY0[8] = {1, 5, 2, 0, 0, 0, 4, 9};
	int wx[5] = {0, 0, 1, 1, 1}, wy[5] = {1, 7, 0, 3, 6};
	SAMPLE *s0 = d->samples[0], *s1 = d->samples[1];
	for (j = 0; j < s0->length; j++) { s0->pY[0][j] = 0; s0->log_not_o[j] = 0; s0->pYic[j] = 0; }
	for (j = 0; j < s1->length; j++) { s1->pY[0][j] = 0; s1->log_not_o[j] = 0; s1->pYic[j] = 0; }
	for (j = 0; j < 8; j++) s0->pY[0][j] = pY0[j];
	n = get_max(Tcm, d, false, 3, 0, mx, false, false);
	ck_assert_int_eq(n, 5);
	for (j = 0; j < 5; j++) {
		ck_assert_int_eq(mx[j].x, wx[j]);
		ck_assert_int_eq(mx[j].y, wy[j]);
		ck_assert(!mx[j].ic);
		ck_assert(!mx[j].negative);
	}
	MEME_UT_ASSERT_NEAR(mx[0].prob, 5, 1e-12);
	MEME_UT_ASSERT_NEAR(mx[1].prob, 9, 1e-12);
}
END_TEST

/* Sorting orders local maxima by probability, then larger sequence, then larger position. */
START_TEST(test_get_max_local_sorted) {
	MODEL *m;
	DATASET *d = build(tiny_seqs, 2, &m, NULL, "-dna -mod anr -minw 3 -maxw 4 -norand");
	p_prob mx[16];
	int j, n;
	SAMPLE *s0 = d->samples[0], *s1 = d->samples[1];
	int pY0[8] = {1, 5, 2, 0, 0, 0, 4, 9};
	int wx[5] = {0, 0, 1, 1, 1}, wy[5] = {7, 1, 6, 3, 0};
	for (j = 0; j < s0->length; j++) { s0->pY[0][j] = 0; s0->log_not_o[j] = 0; }
	for (j = 0; j < s1->length; j++) { s1->pY[0][j] = 0; s1->log_not_o[j] = 0; }
	for (j = 0; j < 8; j++) s0->pY[0][j] = pY0[j];
	n = get_max(Tcm, d, false, 3, 0, mx, false, true);
	ck_assert_int_eq(n, 5);
	for (j = 0; j < 5; j++) {
		ck_assert_int_eq(mx[j].x, wx[j]);
		ck_assert_int_eq(mx[j].y, wy[j]);
	}
}
END_TEST

/* The strand flag of a local maximum is read from pYic. */
START_TEST(test_get_max_local_strand) {
	MODEL *m;
	DATASET *d = build(tiny_seqs, 2, &m, NULL, "-dna -revcomp -mod anr -minw 3 -maxw 4 -norand");
	p_prob mx[16];
	int j;
	SAMPLE *s0 = d->samples[0], *s1 = d->samples[1];
	for (j = 0; j < s0->length; j++) { s0->pY[0][j] = 0; s0->log_not_o[j] = 0; s0->pYic[j] = 0; }
	for (j = 0; j < s1->length; j++) { s1->pY[0][j] = 0; s1->log_not_o[j] = 0; s1->pYic[j] = 0; }
	s0->pY[0][7] = 9;
	s0->pYic[7] = 1;
	get_max(Tcm, d, true, 3, 0, mx, true, false);
	/* flat start 0, 3, then the peak at 7 replaces the candidate at 6 */
	ck_assert_int_eq(mx[2].y, 7);
	ck_assert(mx[2].ic);
	ck_assert(mx[2].negative);
	ck_assert(!mx[0].ic);
	ck_assert(!mx[1].ic);
}
END_TEST

/* Sites of the planted motif in input order; log_not_o = 0 so each site weighs 1. */
static void plant_maxima(p_prob *mx, int n) {
	int i;
	memset(mx, 0, n * sizeof(p_prob));
	for (i = 0; i < n; i++) {
		mx[i].x = i;
		mx[i].y = plant_offs[i];
		mx[i].prob = 100 - i;
	}
}

/* Site-to-centre distances (w = 8, length 24, centre 12): site centre y+4 gives
 * 5 2 8 6 1 3. CD scores the (weighted) mean distance of the top n sites, negated. */
START_TEST(test_align_top_cd) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	S_POINT sp[3];
	p_prob mx[NPLANT];
	double col[MAXSITE];
	uint8_t e[8] = {0};
	int i, n;
	get_not_o(d, 8);
	plant_maxima(mx, NPLANT);
	d->objfun = CD;
	for (i = 0; i < 3; i++) {
		memset(&sp[i], 0, sizeof(S_POINT));
		sp[i].score = LITTLE;
		sp[i].evaluate = true;
		sp[i].nsites0 = 2 * (i + 1);
	}
	n = align_top_subsequences(Oops, 8, d, 4, 9, e, "name", 3, NPLANT, 0, mx, col, sp);
	ck_assert_int_eq(n, 3);
	MEME_UT_ASSERT_NEAR(sp[0].score, -3.5, 1e-9);	/* (5+2)/2 */
	MEME_UT_ASSERT_NEAR(sp[1].score, -5.25, 1e-9);	/* (5+2+8+6)/4 */
	MEME_UT_ASSERT_NEAR(sp[2].score, -25.0 / 6.0, 1e-9);	/* 25/6 */
	MEME_UT_ASSERT_NEAR(sp[0].wgt_nsites, 2, 1e-9);
	MEME_UT_ASSERT_NEAR(sp[2].wgt_nsites, 6, 1e-9);
	ck_assert_int_eq(sp[1].iseq, 4);
	ck_assert_int_eq(sp[1].ioff, 9);
	ck_assert_ptr_eq(sp[1].e_cons0, e);
}
END_TEST

/* CE counts the (weighted) sites within ce_max_dist of the sequence centre: with
 * distances 5 2 8 6 1 3 and a limit of 3: 1 of the top 2, 1 of the top 4, 3 of all 6. */
START_TEST(test_align_top_ce) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	S_POINT sp[3];
	p_prob mx[NPLANT];
	double col[MAXSITE];
	uint8_t e[8] = {0};
	int i;
	get_not_o(d, 8);
	plant_maxima(mx, NPLANT);
	d->objfun = CE;
	d->ce_max_dist = 3;
	for (i = 0; i < 3; i++) {
		memset(&sp[i], 0, sizeof(S_POINT));
		sp[i].score = LITTLE;
		sp[i].evaluate = true;
		sp[i].nsites0 = 2 * (i + 1);
	}
	align_top_subsequences(Oops, 8, d, 0, 0, e, "n", 3, NPLANT, 0, mx, col, sp);
	MEME_UT_ASSERT_NEAR(sp[0].score, 1, 1e-9);
	MEME_UT_ASSERT_NEAR(sp[1].score, 1, 1e-9);
	MEME_UT_ASSERT_NEAR(sp[2].score, 3, 1e-9);
}
END_TEST

/* A value of nsites0 larger than the number of maxima is not scored; an s_point that is not
 * to be evaluated keeps its score. */
START_TEST(test_align_top_skips) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	S_POINT sp[3];
	p_prob mx[NPLANT];
	double col[MAXSITE];
	uint8_t e[8] = {0};
	int i, n;
	get_not_o(d, 8);
	plant_maxima(mx, NPLANT);
	d->objfun = CD;
	for (i = 0; i < 3; i++) {
		memset(&sp[i], 0, sizeof(S_POINT));
		sp[i].score = LITTLE;
		sp[i].evaluate = true;
	}
	sp[0].nsites0 = 2; sp[1].nsites0 = 4; sp[2].nsites0 = 6;
	sp[0].evaluate = false;
	n = align_top_subsequences(Oops, 8, d, 0, 0, e, "n", 3, 5, 0, mx, col, sp);	/* 5 maxima */
	ck_assert_int_eq(n, 2);	/* nsites0 = 6 is skipped */
	ck_assert(sp[0].score == LITTLE);
	MEME_UT_ASSERT_NEAR(sp[1].score, -5.25, 1e-9);
	ck_assert(sp[2].score == LITTLE);
}
END_TEST

/* Classic with LLR on six identical sites: every column has one letter, entropy 0, so the
 * score is the log-likelihood of the sites under the background, negated (saved as -score):
 * -sum over sites of (lcb[y+w] - lcb[y]). */
START_TEST(test_align_top_classic_llr_identical_sites) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand -use_llr");
	S_POINT sp[2];
	p_prob mx[NPLANT];
	double col[MAXSITE];
	uint8_t e[8] = {0};
	int i, k;
	get_not_o(d, 8);
	plant_maxima(mx, NPLANT);
	ck_assert(d->use_llr);
	for (i = 0; i < 2; i++) {
		memset(&sp[i], 0, sizeof(S_POINT));
		sp[i].score = LITTLE;
		sp[i].evaluate = true;
		sp[i].nsites0 = 3 * (i + 1);
	}
	align_top_subsequences(Oops, 8, d, 0, 0, e, "n", 2, NPLANT, 0, mx, col, sp);
	for (i = 0; i < 2; i++) {
		double want = 0;
		for (k = 0; k < sp[i].nsites0; k++) {
			SAMPLE *s = d->samples[k];
			want -= s->logcumback[plant_offs[k] + 8] - s->logcumback[plant_offs[k]];
		}
		MEME_UT_ASSERT_NEAR(sp[i].score, want, 1e-3 * fabs(want));
		ck_assert(sp[i].score > 0);
	}
}
END_TEST

/* Classic score (default, p-values) of a single site: get_llr_pv returns p-value 1 when fewer
 * than two sites are aligned, so every column adds log 1 = 0 and the score is exactly 0; the
 * weighted site count is 1. */
START_TEST(test_align_top_classic_single_site) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	S_POINT sp;
	p_prob mx[1];
	double col[MAXSITE];
	uint8_t e[8] = {0};
	int i, n;
	get_not_o(d, 8);
	plant_maxima(mx, 1);
	memset(&sp, 0, sizeof(sp));
	sp.score = LITTLE;
	sp.evaluate = true;
	sp.nsites0 = 1;
	n = align_top_subsequences(Oops, 8, d, 0, 0, e, "n", 1, 1, 0, mx, col, &sp);
	ck_assert_int_eq(n, 1);
	MEME_UT_ASSERT_NEAR(sp.wgt_nsites, 1, 1e-9);
	MEME_UT_ASSERT_NEAR(sp.score, 0, 1e-12);
	for (i = 0; i < 8; i++) MEME_UT_ASSERT_NEAR(col[i], 0, 1e-12);
}
END_TEST

/* A wildcard (N) in a site spreads its count over the letters by the background frequency.
 * Two sites of ACGTACGTAC, the second with N in column 4: column 4 has f_j = ([j = A] + back_j)/2
 * and every other column is a single letter. With -use_llr the saved score is
 * 2 sum_j f_j ln f_j minus the log-likelihood of the two sites under the background. */
START_TEST(test_align_top_wildcard_site) {
	const char *seqs[2] = {"ACGTACGTAC", "ACGTNCGTAC"};
	MODEL *m;
	DATASET *d = build(seqs, 2, &m, NULL, "-dna -mod oops -minw 10 -maxw 10 -norand -use_llr");
	S_POINT sp;
	p_prob mx[2];
	double col[MAXSITE], f[4], ent = 0, ll0 = 0;
	uint8_t e[10] = {0};
	int j, k;
	get_not_o(d, 10);
	memset(mx, 0, sizeof(mx));
	mx[0].x = 0; mx[1].x = 1;
	memset(&sp, 0, sizeof(sp));
	sp.score = LITTLE;
	sp.evaluate = true;
	sp.nsites0 = 2;
	align_top_subsequences(Oops, 10, d, 0, 0, e, "n", 1, 2, 0, mx, col, &sp);
	for (j = 0; j < 4; j++) {
		f[j] = ((j == 0 ? 1.0 : 0.0) + get_array_item(j, d->back)) / 2;
		ent += f[j] * log(f[j]);
	}
	for (k = 0; k < 2; k++) ll0 += d->samples[k]->logcumback[10] - d->samples[k]->logcumback[0];
	MEME_UT_ASSERT_NEAR(sp.score, 2 * ent - ll0, 1e-3 * fabs(ll0));
}
END_TEST

/* ------------------------------------------------------------------ */
/* helpers: from-scratch score of a seed, consistency of heaps          */
/* ------------------------------------------------------------------ */

/* Score of a seed with nsites0 sites computed without any dynamic programming. */
static double scratch_score(DATASET *d, MODEL *m, const char *seed_in, double nsites0) {
	char seed[MAXSITE + 1];
	int *lm[MAXSITE];
	int w;
	int lmap[MAXALPH][MAXALPH];
	bool ic = m->invcomp;
	double col[MAXSITE];
	S_POINT sp;
	strcpy(seed, seed_in);
	convert_to_lmap(d->map, lmap, d->alph);
	create_lmotif(d->alph, seed, lmap, lm, &w);
	get_not_o(d, w);
	if (!ic) {
		get_pY(d, lm, w, 0);
	} else {
		get_pY(d, lm, w, 1);
		get_pY(d, lm, w, 2);
		combine_strands(d, w);
	}
	int nmax = ps(d, w);
	P_PROB mx = malloc(nmax * sizeof(p_prob));
	nmax = get_max(m->mtype, d, false, w, 0, mx, ic, true);
	memset(&sp, 0, sizeof(sp));
	sp.score = LITTLE;
	sp.nsites0 = nsites0;
	sp.evaluate = true;
	align_top_subsequences(m->mtype, w, d, -1, -1, NULL, NULL, 1, nmax, 0, mx, col, &sp);
	free(mx);
	return sp.score;
}

/* Every seed on every evaluated heap of a row has the score a from-scratch evaluation gives. */
static int check_row_scores(DATASET *d, MODEL *m, S_POINT *row, int ncols) {
	int c, k, checked = 0;
	for (c = 0; c < ncols; c++) {
		if (!row[c].evaluate) continue;
		HEAP *h = row[c].seed_heap;
		for (k = 1; k <= get_num_nodes(h); k++) {
			SEED *sd = (SEED *)get_node(h, k);
			double want = scratch_score(d, m, sd->str_seed, sd->nsites0);
			ck_assert_msg(fabs(sd->score - want) <= 1e-9 * (1 + fabs(want)),
				"seed %s: heap score %.12g, from scratch %.12g", sd->str_seed, sd->score, want);
			checked++;
		}
	}
	return checked;
}

/* The e_cons0 of a start from subseq7 points into a sequence; transfer_final_scores replaces it
 * with an owned copy, which free_sp_matrix can free. */
static void release_matrix(DATASET *d, SP_MATRIX *mat) {
	transfer_final_scores(d->alph, mat);
	free_sp_matrix(mat);
}

static char *best_seed(S_POINT *sp) {
	HEAP *h = sp->seed_heap;
	return get_str_seed((SEED *)get_node(h, get_best_node(h)));
}

static int kmer_code(const char *s, int w) {
	static const char letters[] = "ACGT";
	int i, c = 0;
	for (i = 0; i < w; i++) c = c * 4 + (int)(strchr(letters, s[i]) - letters);
	return c;
}

static void code_kmer(int c, int w, char *out) {
	int i;
	for (i = w - 1; i >= 0; i--) { out[i] = "ACGT"[c & 3]; c >>= 2; }
	out[w] = '\0';
}

/* ------------------------------------------------------------------ */
/* subseq7                                                             */
/* ------------------------------------------------------------------ */

static int plant_ws8[1] = {8};
static int plant_ns6[1] = {6};

/* oops, w = 8, six sites: the planted motif is the best start, found at a planted site. */
START_TEST(test_subseq7_finds_planted_motif) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	HASH_TABLE ht = hash_create(1001, NULL);
	subseq7(m, d, NULL, 8, 1, row, ht);
	ck_assert_str_eq(best_seed(&row[0]), MOTIF);
	SEED *sd = (SEED *)get_node(row[0].seed_heap, get_best_node(row[0].seed_heap));
	ck_assert_int_eq(sd->nsites0, 6);
	ck_assert_int_eq(memcmp(d->samples[sd->iseq]->seq + sd->ipos, MOTIF, 8), 0);
	ck_assert(sd->score > 0);
	ck_assert_int_gt(get_num_nodes(row[0].seed_heap), 1);
	ck_assert_int_le(get_num_nodes(row[0].seed_heap), d->main_hs);
	hash_destroy(ht);
	release_matrix(d, mat);
}
END_TEST

/* The hash table of evaluated seeds holds exactly the 8-mers of the sequences. */
START_TEST(test_subseq7_records_every_window) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	HASH_TABLE ht = hash_create(1001, NULL);
	static unsigned char present[65536];
	char kmer[9];
	int i, j, c, distinct = 0;
	memset(present, 0, sizeof(present));
	for (i = 0; i < NPLANT; i++)
		for (j = 0; j + 8 <= 24; j++) {
			c = kmer_code(plant_seqs[i] + j, 8);
			if (!present[c]) { present[c] = 1; distinct++; }
		}
	subseq7(m, d, NULL, 8, 1, row, ht);
	ck_assert_int_eq(get_num_entries(ht), distinct);
	for (c = 0; c < 65536; c++) {
		code_kmer(c, 8, kmer);
		ck_assert_msg((hash_lookup_str(kmer, ht) != NULL) == (present[c] != 0), "k-mer %s", kmer);
	}
	hash_destroy(ht);
	release_matrix(d, mat);
}
END_TEST

/* Incremental pY (next_pY) gives each heap seed the score of a from-scratch evaluation. */
START_TEST(test_subseq7_scores_match_scratch) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	subseq7(m, d, NULL, 8, 1, row, NULL);
	ck_assert_int_gt(check_row_scores(d, m, row, 1), 30);
	release_matrix(d, mat);
}
END_TEST

/* Both strands: some sites are the reverse complement of the motif. */
START_TEST(test_subseq7_both_strands) {
	MODEL *m;
	char rc[] = "CCTACGGT";
	char bufs[NPLANT][64];
	const char *seqs[NPLANT];
	int i;
	for (i = 0; i < NPLANT; i++) {
		make_seq(bufs[i], 24, 200 + i, i % 2 ? rc : MOTIF, plant_offs[i]);
		seqs[i] = bufs[i];
	}
	DATASET *d = build(seqs, NPLANT, &m, NULL, "-dna -revcomp -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	subseq7(m, d, NULL, 8, 1, row, NULL);
	char *b = best_seed(&row[0]);
	ck_assert(strcmp(b, MOTIF) == 0 || strcmp(b, rc) == 0);
	ck_assert_int_gt(check_row_scores(d, m, row, 1), 30);
	release_matrix(d, mat);
}
END_TEST

/* Several nsites values: only the central ones are evaluated (here 3 and 6 of 3..6). */
START_TEST(test_subseq7_zoops_two_depths) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod zoops -minw 8 -maxw 8 -norand");
	int ns[2] = {3, 6};
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, ns, 2, d);
	S_POINT *row = get_sp_arr(mat, 8);
	subseq7(m, d, NULL, 8, 4, row, NULL);
	ck_assert_int_gt(get_num_nodes(row[0].seed_heap), 0);
	ck_assert_int_eq(get_num_nodes(row[1].seed_heap), 0);
	ck_assert_int_eq(get_num_nodes(row[2].seed_heap), 0);
	ck_assert_int_gt(get_num_nodes(row[3].seed_heap), 0);
	ck_assert_str_eq(best_seed(&row[0]), MOTIF);
	ck_assert_str_eq(best_seed(&row[3]), MOTIF);
	ck_assert_int_gt(check_row_scores(d, m, row, 4), 30);
	release_matrix(d, mat);
}
END_TEST

/* anr (Tcm) takes local maxima from every sequence instead of one site per sequence. */
START_TEST(test_subseq7_tcm) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod anr -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	subseq7(m, d, NULL, 8, 1, row, NULL);
	ck_assert_str_eq(best_seed(&row[0]), MOTIF);
	ck_assert_int_gt(check_row_scores(d, m, row, 1), 30);
	release_matrix(d, mat);
}
END_TEST

static DATASET *plant12_dataset(MODEL **m, DATASET **c, const char *opts) {
	int i;
	for (i = 0; i < NPLANT12; i++) {
		make_seq(plant12_buf[i], 24, 300 + i, MOTIF, plant12_offs[i]);
		plant12_seqs[i] = plant12_buf[i];
	}
	return build(plant12_seqs, NPLANT12, m, c, opts);
}

/* A control dataset (DE objective, 12 sequences all carrying the motif): the planted motif
 * is still the best seed. */
START_TEST(test_subseq7_with_control) {
	MODEL *m;
	DATASET *ctl;
	DATASET *d = plant12_dataset(&m, &ctl, "-dna -mod zoops -minw 8 -maxw 8 -norand -objfun de -hsfrac 0.5 -shuf 2");
	int ns[1] = {0};
	SP_MATRIX *mat;
	S_POINT *row;
	ck_assert_ptr_ne(ctl, NULL);
	mat = create_spoint_matrix(plant_ws8, 1, ns, 1, d);
	row = get_sp_arr(mat, 8);
	subseq7(m, d, ctl, 8, 1, row, NULL);
	ck_assert_int_gt(get_num_nodes(row[0].seed_heap), 0);
	ck_assert_str_eq(best_seed(&row[0]), MOTIF);
	release_matrix(d, mat);
}
END_TEST

/* Control dataset with both strands. */
START_TEST(test_subseq7_with_control_both_strands) {
	MODEL *m;
	DATASET *ctl;
	DATASET *d = plant12_dataset(&m, &ctl, "-dna -revcomp -mod zoops -minw 8 -maxw 8 -norand -objfun de -hsfrac 0.5 -shuf 2");
	int ns[1] = {0};
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, ns, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	subseq7(m, d, ctl, 8, 1, row, NULL);
	char *b = best_seed(&row[0]);
	ck_assert(strcmp(b, MOTIF) == 0 || strcmp(b, "CCTACGGT") == 0);
	release_matrix(d, mat);
}
END_TEST

/* Seed words are limited by last_seed_seq / last_seed_pos. */
START_TEST(test_subseq7_limits_seed_words) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	HASH_TABLE ht = hash_create(1001, NULL);
	int j, distinct = 0;
	static unsigned char present[65536];
	memset(present, 0, sizeof(present));
	d->last_seed_seq = 1;
	d->last_seed_pos = 4;
	/* sequences 0 and 1 are used; in sequence 1 only starts 0..4 */
	for (j = 0; j + 8 <= 24; j++) {
		int c = kmer_code(plant_seqs[0] + j, 8);
		if (!present[c]) { present[c] = 1; distinct++; }
	}
	for (j = 0; j <= 4; j++) {
		int c = kmer_code(plant_seqs[1] + j, 8);
		if (!present[c]) { present[c] = 1; distinct++; }
	}
	subseq7(m, d, NULL, 8, 1, row, ht);
	ck_assert_int_eq(get_num_entries(ht), distinct);
	hash_destroy(ht);
	release_matrix(d, mat);
}
END_TEST

/* ------------------------------------------------------------------ */
/* output capture                                                      */
/* ------------------------------------------------------------------ */

static int saved_fd = -1;
static char cap_dir[256], cap_path[300];
static void capture_begin(int fd) {
	fflush(NULL);
	make_tmpdir(cap_dir, sizeof(cap_dir));
	snprintf(cap_path, sizeof(cap_path), "%s/out.txt", cap_dir);
	saved_fd = dup(fd);
	int f = open(cap_path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
	dup2(f, fd);
	close(f);
}

static char *capture_end(int fd) {
	char *buf = calloc(1, 1 << 16);
	FILE *f;
	fflush(NULL);
	dup2(saved_fd, fd);
	close(saved_fd);
	f = fopen(cap_path, "r");
	if (f) {
		size_t got = fread(buf, 1, (1 << 16) - 1, f);
		buf[got] = '\0';
		fclose(f);
	}
	remove(cap_path);
	rmdir(cap_dir);
	return buf;
}

/* trace: one line per start tried and a count of the starts. */
START_TEST(test_subseq7_trace) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	capture_begin(1);
	TRACE = true;
	subseq7(m, d, NULL, 8, 1, row, NULL);
	TRACE = false;
	char *out = capture_end(1);
	ck_assert_ptr_ne(strstr(out, "subseq7: w= 8\n"), NULL);
	/* six sequences of 24 letters: 17 windows each */
	ck_assert_ptr_ne(strstr(out, "subseq7: Tested 102 possible starts...\n"), NULL);
	ck_assert_ptr_ne(strstr(out, " wN 6.0 nsites0      6\n"), NULL);
	free(out);
	release_matrix(d, mat);
}
END_TEST

/* print_pred: after substring search the sites of the best seed are printed. */
START_TEST(test_subseq7_print_pred) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand");
	SP_MATRIX *mat = create_spoint_matrix(plant_ws8, 1, plant_ns6, 1, d);
	S_POINT *row = get_sp_arr(mat, 8);
	d->print_pred = true;
	d->imotif = 1;
	capture_begin(1);
	subseq7(m, d, NULL, 8, 1, row, NULL);
	char *out = capture_end(1);
	ck_assert_ptr_ne(strstr(out, "PREDICTED SITES AFTER SUBSEQUENCE SEARCH WITH W = 8 NSITES = 6 MOTIF = 1"), NULL);
	ck_assert_ptr_ne(strstr(out, MOTIF), NULL);
	free(out);
	release_matrix(d, mat);
}
END_TEST

/* ------------------------------------------------------------------ */
/* evaluate_seed_DP                                                    */
/* ------------------------------------------------------------------ */

static void check_evaluate_dp(const char *opts, const char *old_seed, const char *new_seed,
		int *ws, int nw, int *ns, int nn, int w_new) {
	MODEL *m;
	DATASET *d = plant_dataset(&m, NULL, opts);
	SP_MATRIX *mat = create_spoint_matrix(ws, nw, ns, nn, d);
	char o[MAXSITE + 1], n[MAXSITE + 1];
	int *lm[MAXSITE];
	int w_old, ncols = sp_get_num_cols(mat);
	strcpy(o, old_seed);
	strcpy(n, new_seed);
	convert_to_lmap(d->map, lmap_global, d->alph);
	get_not_o(d, w_new);
	create_lmotif(d->alph, o, lmap_global, lm, &w_old);
	if (!m->invcomp) {
		get_pY(d, lm, w_old, 0);
	} else {
		get_pY(d, lm, w_old, 1);
		get_pY(d, lm, w_old, 2);
	}
	SEED_DIFFS *sd = get_seed_diffs(d->alph, o, n, lmap_global);
	S_POINT *row = get_sp_arr(mat, w_new);
	int c;
	for (c = 0; c < ncols; c++) ck_assert_int_eq(get_num_nodes(row[c].seed_heap), 0);
	evaluate_seed_DP(n, sd, lmap_global, m->mtype, m->invcomp, d, mat);
	free_seed_diffs(sd);
	int found = 0;
	for (c = 0; c < ncols; c++) {
		if (!row[c].evaluate) { ck_assert_int_eq(get_num_nodes(row[c].seed_heap), 0); continue; }
		ck_assert_int_eq(get_num_nodes(row[c].seed_heap), 1);
		SEED *s = (SEED *)get_node(row[c].seed_heap, 1);
		ck_assert_str_eq(s->str_seed, new_seed);
		double want = scratch_score(d, m, new_seed, s->nsites0);
		MEME_UT_ASSERT_NEAR(s->score, want, 1e-9 * (1 + fabs(want)));
		found++;
	}
	ck_assert_int_gt(found, 0);
	release_matrix(d, mat);
}

START_TEST(test_evaluate_seed_DP_point) {
	check_evaluate_dp("-dna -mod oops -minw 8 -maxw 8 -norand", "ACCGTAGG", "ACCGTAGA", plant_ws8, 1, plant_ns6, 1, 8);
}
END_TEST

START_TEST(test_evaluate_seed_DP_two_points) {
	check_evaluate_dp("-dna -mod oops -minw 8 -maxw 8 -norand", "ACCGTAGG", "ACTGTAGC", plant_ws8, 1, plant_ns6, 1, 8);
}
END_TEST

START_TEST(test_evaluate_seed_DP_both_strands) {
	check_evaluate_dp("-dna -revcomp -mod oops -minw 8 -maxw 8 -norand", "ACCGTAGG", "ACCGAAGG", plant_ws8, 1, plant_ns6, 1, 8);
}
END_TEST

START_TEST(test_evaluate_seed_DP_zoops) {
	int ns[2] = {3, 6};
	check_evaluate_dp("-dna -mod zoops -minw 8 -maxw 8 -norand", "ACCGTAGG", "ACCGTNGG", plant_ws8, 1, ns, 2, 8);
}
END_TEST

/* A seed one letter longer than the old one is stored in the row of width 9. */
START_TEST(test_evaluate_seed_DP_wider) {
	int ws[2] = {8, 10};
	check_evaluate_dp("-dna -mod oops -minw 8 -maxw 10 -norand -w_branch", "ACCGTAGG", "ACCGTAGGT", ws, 2, plant_ns6, 1, 9);
}
END_TEST

/* ------------------------------------------------------------------ */
/* branching_search                                                    */
/* ------------------------------------------------------------------ */

typedef struct {
	MODEL *m;
	DATASET *d;
	SP_MATRIX *mat;
	HASH_TABLE ht;
	double best_before;
} BRANCH_FX;

static void run_substring(BRANCH_FX *fx, const char *opts, int *ws, int nw, int *ns, int nn) {
	int w, c;
	fx->d = plant_dataset(&fx->m, NULL, opts);
	fx->mat = create_spoint_matrix(ws, nw, ns, nn, fx->d);
	fx->ht = hash_create(100003, NULL);
	for (c = 0; c < nw; c++) {
		w = ws[c];
		subseq7(fx->m, fx->d, NULL, w, sp_get_num_cols(fx->mat), get_sp_arr(fx->mat, w), fx->ht);
	}
	S_POINT *row = get_sp_arr(fx->mat, ws[0]);
	HEAP *h = row[0].seed_heap;
	fx->best_before = ((SEED *)get_node(h, get_best_node(h)))->score;
}

static void single_mutants_hashed(HASH_TABLE ht, const char *seed, const char *letters) {
	int w = strlen(seed), i, k;
	char mut[MAXSITE + 1];
	for (i = 0; i < w; i++) {
		for (k = 0; letters[k]; k++) {
			strcpy(mut, seed);
			mut[i] = letters[k];
			ck_assert_msg(hash_lookup_str(mut, ht) != NULL, "mutant %s of %s not evaluated", mut, seed);
		}
	}
}

/* One round of ACGT branching: every single-letter mutant of the best seed is evaluated, the
 * score of every seed in the heap equals the from-scratch score and the best score
 * does not go down. */
START_TEST(test_branching_normal) {
	BRANCH_FX fx;
	BRANCH_PARAMS bp = {1, NORMAL, false};
	run_substring(&fx, "-dna -mod oops -minw 8 -maxw 8 -norand", plant_ws8, 1, plant_ns6, 1);
	branching_search(&bp, fx.m, fx.d, fx.mat, fx.ht);
	S_POINT *row = get_sp_arr(fx.mat, 8);
	single_mutants_hashed(fx.ht, MOTIF, "ACGT");
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, row, 1), 30);
	HEAP *h = row[0].seed_heap;
	/* six identical sites are the best alignment any seed can give: the best score is unchanged */
	MEME_UT_ASSERT_NEAR(((SEED *)get_node(h, get_best_node(h)))->score, fx.best_before, 1e-9);
	hash_destroy(fx.ht);
	release_matrix(fx.d, fx.mat);
}
END_TEST

/* X-only branching tries the wildcard (N in the DNA alphabet) in every column and nothing else. */
START_TEST(test_branching_x_only) {
	BRANCH_FX fx;
	BRANCH_PARAMS bp = {1, X_ONLY, false};
	char mut[16];
	int i, k;
	run_substring(&fx, "-dna -mod oops -minw 8 -maxw 8 -norand -x_branch", plant_ws8, 1, plant_ns6, 1);
	ck_assert_int_eq(fx.d->branch_params->point_branch, X_ONLY);
	branching_search(&bp, fx.m, fx.d, fx.mat, fx.ht);
	single_mutants_hashed(fx.ht, MOTIF, "N");
	/* a single-letter mutant of the motif is in the table only if it is a window of the sequences */
	for (i = 0; i < 8; i++) {
		for (k = 0; k < 4; k++) {
			bool is_window = false;
			int s;
			strcpy(mut, MOTIF);
			mut[i] = "ACGT"[k];
			for (s = 0; s < NPLANT; s++) if (strstr(plant_seqs[s], mut)) is_window = true;
			ck_assert_msg((hash_lookup_str(mut, fx.ht) != NULL) == is_window, "mutant %s", mut);
		}
	}
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, get_sp_arr(fx.mat, 8), 1), 30);
	hash_destroy(fx.ht);
	release_matrix(fx.d, fx.mat);
}
END_TEST

/* ALL branching tries the four letters and the wildcard (N). */
START_TEST(test_branching_all) {
	BRANCH_FX fx;
	BRANCH_PARAMS bp = {1, ALL, false};
	run_substring(&fx, "-dna -mod oops -minw 8 -maxw 8 -norand", plant_ws8, 1, plant_ns6, 1);
	fx.d->branch_params->point_branch = ALL;	/* the letters tried are read from the dataset's parameters */
	branching_search(&bp, fx.m, fx.d, fx.mat, fx.ht);
	single_mutants_hashed(fx.ht, MOTIF, "ACGTN");
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, get_sp_arr(fx.mat, 8), 1), 30);
	hash_destroy(fx.ht);
	release_matrix(fx.d, fx.mat);
}
END_TEST

/* Two rounds, both strands. */
START_TEST(test_branching_both_strands_two_rounds) {
	BRANCH_FX fx;
	BRANCH_PARAMS bp = {2, NORMAL, false};
	run_substring(&fx, "-dna -revcomp -mod oops -minw 8 -maxw 8 -norand", plant_ws8, 1, plant_ns6, 1);
	branching_search(&bp, fx.m, fx.d, fx.mat, fx.ht);
	single_mutants_hashed(fx.ht, MOTIF, "ACGT");
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, get_sp_arr(fx.mat, 8), 1), 30);
	hash_destroy(fx.ht);
	release_matrix(fx.d, fx.mat);
}
END_TEST

/* Width branching from width 8 and 10 rows fills the width-9 row (extra letter at either end)
 * and does not evaluate widths outside the matrix. */
START_TEST(test_branching_width) {
	BRANCH_FX fx;
	BRANCH_PARAMS bp = {1, NO_POINT_B, true};
	int ws[2] = {8, 10};
	char seed[16];
	int k;
	run_substring(&fx, "-dna -mod oops -minw 8 -maxw 10 -norand -w_branch", ws, 2, plant_ns6, 1);
	ck_assert_int_eq(get_num_nodes(get_sp_arr(fx.mat, 9)[0].seed_heap), 0);
	branching_search(&bp, fx.m, fx.d, fx.mat, fx.ht);
	ck_assert_int_gt(get_num_nodes(get_sp_arr(fx.mat, 9)[0].seed_heap), 0);
	for (k = 0; k < 4; k++) {
		snprintf(seed, sizeof(seed), "%s%c", MOTIF, "ACGT"[k]);
		ck_assert_ptr_ne(hash_lookup_str(seed, fx.ht), NULL);
		snprintf(seed, sizeof(seed), "%c%s", "ACGT"[k], MOTIF);
		ck_assert_ptr_ne(hash_lookup_str(seed, fx.ht), NULL);
	}
	/* width 7 is below the matrix minimum (8) */
	ck_assert_ptr_eq(hash_lookup_str("ACCGTAG", fx.ht), NULL);
	ck_assert_ptr_eq(hash_lookup_str("CCGTAGG", fx.ht), NULL);
	/* every seed is stored in the row of its own width */
	for (k = 8; k <= 10; k++) {
		HEAP *h = get_sp_arr(fx.mat, k)[0].seed_heap;
		int i;
		for (i = 1; i <= get_num_nodes(h); i++) ck_assert_int_eq((int)strlen(((SEED *)get_node(h, i))->str_seed), k);
	}
	/* Rows 8 and 10 hold seeds from subseq7 and keep their from-scratch scores. Row 9 is not
	 * compared: its left-extended seeds are stale for the bug in bugs-startpoints.md (B1). */
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, get_sp_arr(fx.mat, 8), 1), 0);
	ck_assert_int_gt(check_row_scores(fx.d, fx.m, get_sp_arr(fx.mat, 10), 1), 0);
	hash_destroy(fx.ht);
	release_matrix(fx.d, fx.mat);
}
END_TEST

/* ------------------------------------------------------------------ */
/* starts.c                                                            */
/* ------------------------------------------------------------------ */

/* With a capture path, the status report written to stderr by get_starts is returned in *err. */
static S_POINT *run_get_starts_err(const char *opts, uint8_t *e_cons, int *n, DATASET **dp, MODEL **mp, char **err) {
	MODEL *m;
	DATASET *ctl = NULL;
	DATASET *d = plant_dataset(&m, &ctl, opts);
	if (dp) *dp = d;
	if (mp) *mp = m;
	if (err) {
		capture_begin(2);
		NO_STATUS = false;
	}
	S_POINT *sp = get_starts(d, ctl, m, e_cons, n);
	if (err) {
		NO_STATUS = true;
		*err = capture_end(2);
	}
	return sp;
}

static S_POINT *run_get_starts(const char *opts, uint8_t *e_cons, int *n, DATASET **dp, MODEL **mp, DATASET **cp) {
	(void)cp;
	return run_get_starts_err(opts, e_cons, n, dp, mp, NULL);
}

/* A given consensus is copied into the start for the width: the start has the
 * width, the sequence of the consensus, and the impossible seq/offset -1. */
START_TEST(test_get_starts_given_consensus) {
	uint8_t e[MAXSITE] = {0, 1, 1, 2, 3, 0, 2, 2};	/* ACCGTAGG */
	int n = 0, i;
	DATASET *d;
	S_POINT *sp = run_get_starts("-dna -mod oops -minw 8 -maxw 8 -norand", e, &n, &d, NULL, NULL);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(sp[0].w0, 8);
	ck_assert_str_eq(sp[0].cons0, "ACCGTAGG");
	ck_assert_int_eq(sp[0].iseq, -1);
	ck_assert_int_eq(sp[0].ioff, -1);
	MEME_UT_ASSERT_NEAR(sp[0].nsites0, d->n_group[0], 1e-12);
	for (i = 0; i < 8; i++) ck_assert_int_eq(sp[0].e_cons0[i], e[i]);
}
END_TEST

/* Global search on six planted sites returns the motif, found at a planted position, with a score no
 * lower than a from-scratch evaluation of the motif. */
START_TEST(test_get_starts_global_search) {
	int n = 0;
	DATASET *d;
	MODEL *m;
	S_POINT *sp = run_get_starts("-dna -mod oops -minw 8 -maxw 8 -norand", NULL, &n, &d, &m, NULL);
	ck_assert_int_eq(n, 1);
	ck_assert_int_eq(sp[0].w0, 8);
	ck_assert_str_eq(sp[0].cons0, MOTIF);
	MEME_UT_ASSERT_NEAR(sp[0].nsites0, 6, 1e-12);
	ck_assert_int_ge(sp[0].iseq, 0);
	ck_assert_int_eq(memcmp(d->samples[sp[0].iseq]->seq + sp[0].ioff, MOTIF, 8), 0);
	double want = scratch_score(d, m, MOTIF, 6);
	MEME_UT_ASSERT_NEAR(sp[0].score, want, 1e-9 * (1 + fabs(want)));
}
END_TEST

/* The progression of widths from min to max by x sqrt(2) with steps of at least 2, ending at max,
 * is printed with the status report: 8, max(10, 11) = 11, max(13, 15) = 15, then 20 (21 > 20). */
START_TEST(test_get_starts_width_progression) {
	int n = 0;
	char *err;
	S_POINT *sp = run_get_starts_err("-dna -mod oops -minw 8 -maxw 20 -norand", NULL, &n, NULL, NULL, &err);
	ck_assert_ptr_ne(strstr(err, "SEED WIDTHS: 8 11 15 20\n"), NULL);
	ck_assert_ptr_ne(strstr(err, "SEED DEPTHS: 6\n"), NULL);
	ck_assert_int_gt(n, 0);
	free(err);
	(void)sp;
}
END_TEST

/* -allw tests every width from min to max. */
START_TEST(test_get_starts_all_widths) {
	int n = 0;
	char *err;
	run_get_starts_err("-dna -mod oops -minw 8 -maxw 10 -allw -norand", NULL, &n, NULL, NULL, &err);
	ck_assert_ptr_ne(strstr(err, "SEED WIDTHS: 8 9 10\n"), NULL);
	free(err);
}
END_TEST

/* -pal adds width+1 after each central width and at the end. */
START_TEST(test_get_starts_palindrome_widths) {
	int n = 0;
	char *err;
	run_get_starts_err("-dna -pal -mod oops -minw 8 -maxw 8 -norand", NULL, &n, NULL, NULL, &err);
	ck_assert_ptr_ne(strstr(err, "SEED WIDTHS: 8 9\n"), NULL);
	free(err);
}
END_TEST

/* -pal with a range of widths: each central width w comes with w+1, and max+1 closes the list.
 * From 8 to 12 the distinct widths are 8 9 11 12 13, in non-decreasing order. How many times 12
 * is listed is not asserted (the code lists it twice, see bugs-startpoints.md). */
START_TEST(test_get_starts_palindrome_progression) {
	int n = 0;
	char *err;
	S_POINT *sp = run_get_starts_err("-dna -pal -mod oops -minw 8 -maxw 12 -norand", NULL, &n, NULL, NULL, &err);
	char *line = strstr(err, "SEED WIDTHS:");
	ck_assert_ptr_ne(line, NULL);
	{
		int distinct[16], nd = 0, last = 0, v, used = 0, got;
		const int want[5] = {8, 9, 11, 12, 13};
		line += strlen("SEED WIDTHS:");
		while (sscanf(line, " %d%n", &v, &got) == 1) {
			line += got;
			used = 1;
			ck_assert_int_ge(v, last);
			if (v != last) distinct[nd++] = v;
			last = v;
		}
		ck_assert(used);
		ck_assert_int_eq(nd, 5);
		for (v = 0; v < 5; v++) ck_assert_int_eq(distinct[v], want[v]);
	}
	free(err);
	ck_assert_int_ge(n, 1);
	ck_assert_int_ge(sp[0].w0, 8);
	ck_assert_int_le(sp[0].w0, 13);
}
END_TEST

/* The three point-branching modes inside global search: the returned start's score is the
 * from-scratch score of its seed, and no lower than the planted motif's. */
static void check_get_starts_point_branching(POINT_BRANCHES mode) {
	int n = 0, i;
	DATASET *d;
	MODEL *m;
	MODEL *mm;
	DATASET *dd;
	make_plant();
	dd = build(plant_seqs, NPLANT, &mm, NULL, "-dna -mod oops -minw 8 -maxw 8 -norand -bfactor 2");
	d = dd; m = mm;
	d->branch_params->point_branch = mode;
	S_POINT *sp = get_starts(d, NULL, m, NULL, &n);
	ck_assert_int_ge(n, 1);
	for (i = 0; i < n; i++) {
		double own = scratch_score(d, m, sp[i].cons0, sp[i].nsites0);
		MEME_UT_ASSERT_NEAR(sp[i].score, own, 1e-9 * (1 + fabs(own)));
	}
	double motif = scratch_score(d, m, MOTIF, 6);
	ck_assert(sp[0].score >= motif - 1e-9);
}

START_TEST(test_get_starts_branching_normal) { check_get_starts_point_branching(NORMAL); }
END_TEST
START_TEST(test_get_starts_branching_all) { check_get_starts_point_branching(ALL); }
END_TEST
START_TEST(test_get_starts_branching_x_only) { check_get_starts_point_branching(X_ONLY); }
END_TEST

/* print_starts: the best seed of each s_point after substring search is printed. */
START_TEST(test_get_starts_print_starts) {
	int n = 0;
	capture_begin(1);
	PRINT_STARTS = true;
	run_get_starts("-dna -mod oops -minw 8 -maxw 8 -norand", NULL, &n, NULL, NULL, NULL);
	PRINT_STARTS = false;
	char *out = capture_end(1);
	ck_assert_ptr_ne(strstr(out, "substring_search: w0=  8, nsites0=    6\n"), NULL);
	ck_assert_ptr_ne(strstr(out, "str_seed: " MOTIF "\n"), NULL);
	free(out);
}
END_TEST

/* zoops: depths are a geometric progression of 2 from min to max sites. */
START_TEST(test_get_starts_depths_zoops) {
	int n = 0;
	char *err;
	DATASET *d;
	run_get_starts_err("-dna -mod zoops -minw 8 -maxw 8 -minsites 2 -maxsites 6 -norand", NULL, &n, &d, NULL, &err);
	/* 2, 4 then the terminal 6 */
	ck_assert_ptr_ne(strstr(err, "SEED DEPTHS: 2 4 6\n"), NULL);
	free(err);
}
END_TEST

/* DE: the number of sites is estimated from the data (depth 0), with a shuffled control. */
START_TEST(test_get_starts_de) {
	int n = 0;
	char *err;
	DATASET *d;
	MODEL *m;
	S_POINT *sp;
	{
		DATASET *ctl;
		d = plant12_dataset(&m, &ctl, "-dna -mod zoops -minw 8 -maxw 8 -norand -objfun de -hsfrac 0.5 -shuf 2");
		capture_begin(2);
		NO_STATUS = false;
		sp = get_starts(d, ctl, m, NULL, &n);
		NO_STATUS = true;
		err = capture_end(2);
	}
	ck_assert_ptr_ne(strstr(err, "SEED DEPTHS: estimated from data\n"), NULL);
	free(err);
	ck_assert_int_ge(n, 1);
	ck_assert_str_eq(sp[0].cons0, MOTIF);
}
END_TEST

/* Branching inside global search (ALL points and width branching): the returned seed scores at
 * least as well as the motif evaluated from scratch, and its score is a from-scratch score.
 * The heaps are gone when get_starts returns, so this cannot see B1 (bugs-startpoints.md). */
START_TEST(test_get_starts_with_branching) {
	int n = 0;
	DATASET *d;
	MODEL *m;
	S_POINT *sp = run_get_starts("-dna -mod oops -minw 8 -maxw 10 -norand -w_branch -bfactor 2", NULL, &n, &d, &m, NULL);
	int i;
	ck_assert_int_ge(n, 1);
	for (i = 0; i < n; i++) {
		double own = scratch_score(d, m, sp[i].cons0, sp[i].nsites0);
		MEME_UT_ASSERT_NEAR(sp[i].score, own, 1e-9 * (1 + fabs(own)));
		ck_assert_int_eq((int)strlen(sp[i].cons0), sp[i].w0);
	}
	double motif = scratch_score(d, m, MOTIF, 6);
	double best = LITTLE;
	for (i = 0; i < n; i++) if (sp[i].score > best) best = sp[i].score;
	ck_assert(best >= motif - 1e-9);
}
END_TEST

/* Protein data: the 20-letter alphabet goes through the same search. */
START_TEST(test_get_starts_protein) {
	const char *seqs[5] = {
		"MKLVWAPDQRSTNEGHIYFC", "GGHIYMKLVWAPDQRSTNEE", "QQQQMKLVWAPDQRSTNEFF",
		"CCCCCCCCMKLVWAPDQRST", "AAMKLVWAPDQRSTNEGGGG"};
	MODEL *m;
	DATASET *d = build(seqs, 5, &m, NULL, "-protein -prior dirichlet -mod oops -minw 10 -maxw 10 -norand");
	int n = 0;
	S_POINT *sp = get_starts(d, NULL, m, NULL, &n);
	ck_assert_int_ge(n, 1);
	ck_assert_int_eq(sp[0].w0, 10);
	ck_assert_ptr_ne(strstr("MKLVWAPDQRST", sp[0].cons0), NULL);
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_startpoints_suite(void) {
	Suite *s = suite_create("startpoints");
	TCase *tc = tcase_create("seq2theta");
	tcase_add_test(tc, test_init_map_uni_dna);
	tcase_add_test(tc, test_init_map_uni_protein);
	tcase_add_test(tc, test_init_map_pam1_dna);
	tcase_add_test(tc, test_init_map_pam2_dna);
	tcase_add_test(tc, test_init_map_pam5_dna);
	tcase_add_test(tc, test_init_map_pam_protein_columns);
	tcase_add_test(tc, test_init_map_pam_rna_exits);
	tcase_add_test(tc, test_init_map_pam_logodds_dna);
	tcase_add_test(tc, test_init_map_logodds_protein);
	tcase_add_test(tc, test_init_map_logodds_uniform_alphabet);
	tcase_add_test(tc, test_convert_to_lmap);
	tcase_add_test(tc, test_convert_to_lmap_transposes);
	tcase_add_test(tc, test_init_theta);
	tcase_add_test(tc, test_convert_to_ltheta);
	suite_add_tcase(s, tc);

	tc = tcase_create("calculate_p_y");
	tcase_add_test(tc, test_get_pY);
	tcase_add_test(tc, test_get_pY_strands);
	tcase_add_test(tc, test_get_pY_skips_excluded_group);
	tcase_add_test(tc, test_combine_strands);
	tcase_add_test(tc, test_combine_strands_tie);
	tcase_add_test(tc, test_create_lmotif);
	tcase_add_test(tc, test_init_lmotif);
	tcase_add_test(tc, test_next_pY_one_diff);
	tcase_add_test(tc, test_next_pY_two_diffs);
	tcase_add_test(tc, test_next_pY_shift_right);
	tcase_add_test(tc, test_next_pY_width_changes);
	tcase_add_test(tc, test_next_pY_both_strands);
	suite_add_tcase(s, tc);

	tc = tcase_create("dpalign");
	tcase_add_test(tc, test_dp_align_identical);
	tcase_add_test(tc, test_dp_align_internal_gap);
	tcase_add_test(tc, test_dp_align_gap_in_motif);
	tcase_add_test(tc, test_dp_align_long_gap);
	tcase_add_test(tc, test_dp_align_free_end_gaps);
	tcase_add_test(tc, test_g_align_no_gaps_allowed);
	tcase_add_test(tc, test_g_align_allows_one_gap);
	tcase_add_test(tc, test_g_align_left_bound);
	tcase_add_test(tc, test_g_align_key_gap);
	tcase_add_test(tc, test_g_align_single_sequence);
	suite_add_tcase(s, tc);

	tc = tcase_create("dp_multi_align");
	tcase_add_test(tc, test_dp_multi_align_identical_sites);
	tcase_add_test(tc, test_dp_multi_align_flanks);
	tcase_add_test(tc, test_dp_multi_align_insertion);
	tcase_add_test(tc, test_dp_multi_align_reverse_site);
	suite_add_tcase(s, tc);

	tc = tcase_create("subseq7");
	tcase_add_test(tc, test_pY_compare_order);
	tcase_add_test(tc, test_pY_compare_qsort);
	tcase_add_test(tc, test_get_max_global);
	tcase_add_test(tc, test_get_max_uses_log_not_o);
	tcase_add_test(tc, test_get_max_strand_flag);
	tcase_add_test(tc, test_get_max_appends_negative);
	tcase_add_test(tc, test_get_max_tie);
	tcase_add_test(tc, test_get_max_skips_short_sequence);
	tcase_add_test(tc, test_get_max_local);
	tcase_add_test(tc, test_get_max_local_sorted);
	tcase_add_test(tc, test_get_max_local_strand);
	tcase_add_test(tc, test_align_top_cd);
	tcase_add_test(tc, test_align_top_ce);
	tcase_add_test(tc, test_align_top_skips);
	tcase_add_test(tc, test_align_top_classic_llr_identical_sites);
	tcase_add_test(tc, test_align_top_classic_single_site);
	tcase_add_test(tc, test_align_top_wildcard_site);
	tcase_add_test(tc, test_subseq7_finds_planted_motif);
	tcase_add_test(tc, test_subseq7_records_every_window);
	tcase_add_test(tc, test_subseq7_scores_match_scratch);
	tcase_add_test(tc, test_subseq7_both_strands);
	tcase_add_test(tc, test_subseq7_zoops_two_depths);
	tcase_add_test(tc, test_subseq7_tcm);
	tcase_add_test(tc, test_subseq7_with_control);
	tcase_add_test(tc, test_subseq7_with_control_both_strands);
	tcase_add_test(tc, test_subseq7_trace);
	tcase_add_test(tc, test_subseq7_limits_seed_words);
	tcase_add_test(tc, test_subseq7_print_pred);
	suite_add_tcase(s, tc);

	tc = tcase_create("evaluate_seed_DP");
	tcase_add_test(tc, test_evaluate_seed_DP_point);
	tcase_add_test(tc, test_evaluate_seed_DP_two_points);
	tcase_add_test(tc, test_evaluate_seed_DP_both_strands);
	tcase_add_test(tc, test_evaluate_seed_DP_zoops);
	tcase_add_test(tc, test_evaluate_seed_DP_wider);
	suite_add_tcase(s, tc);

	tc = tcase_create("branching_search");
	tcase_add_test(tc, test_branching_normal);
	tcase_add_test(tc, test_branching_x_only);
	tcase_add_test(tc, test_branching_all);
	tcase_add_test(tc, test_branching_both_strands_two_rounds);
	tcase_add_test(tc, test_branching_width);
	suite_add_tcase(s, tc);

	tc = tcase_create("starts");
	tcase_add_test(tc, test_get_starts_given_consensus);
	tcase_add_test(tc, test_get_starts_global_search);
	tcase_add_test(tc, test_get_starts_width_progression);
	tcase_add_test(tc, test_get_starts_all_widths);
	tcase_add_test(tc, test_get_starts_palindrome_widths);
	tcase_add_test(tc, test_get_starts_palindrome_progression);
	tcase_add_test(tc, test_get_starts_depths_zoops);
	tcase_add_test(tc, test_get_starts_branching_normal);
	tcase_add_test(tc, test_get_starts_branching_all);
	tcase_add_test(tc, test_get_starts_branching_x_only);
	tcase_add_test(tc, test_get_starts_print_starts);
	tcase_add_test(tc, test_get_starts_de);
	tcase_add_test(tc, test_get_starts_with_branching);
	tcase_add_test(tc, test_get_starts_protein);
	suite_add_tcase(s, tc);
	return s;
}

MEME_UT_MAIN(make_startpoints_suite)
