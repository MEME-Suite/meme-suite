/* Part seqio_psp: read_seq_file.c read_sequence.c seq.c psp.c prior.c ushuffle.c string-builder.c */
/* gnu99 would emit external definitions of the mtwist.h inline functions */
#define MT_GENERATE_CODE_IN_HEADER 0
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <dirent.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/types.h>
#include "meme-ut.h"
#include "meme.h"
#include "read_seq_file.h"
#include "read_sequence.h"
#include "seq.h"
#include "psp.h"
#include "ushuffle.h"
#include "string-builder.h"
#include "alphabet.h"
#include "array-list.h"
#include "mtwist.h"
#include "utils.h"

extern int32_t str_code(STR_T *strb, int pos);
extern int str_ncasecmp(const STR_T *strb, const char *s2, size_t n);
extern int compare_samples_by_res(const void *elem1, const void *elem2);
extern void set_database_freq_and_entropy(DATASET *dataset, bool use_comp);

/* ------------------------------------------------------------------ */
/* helpers                                                             */
/* ------------------------------------------------------------------ */

/* Write text to a file in the working directory (the check binary's own). */
static void ut_write(const char *path, const char *text) {
	FILE *f = fopen(path, "w");
	ck_assert_msg(f != NULL, "cannot write %s", path);
	fputs(text, f);
	fclose(f);
}

/* Write text to a temporary FASTA file, read it with read_seq_file, delete it. */
static DATASET *ut_read(const char *tag, const char *text, ALPH_T *alph, bool comp, bool ignore_dup) {
	char path[128];
	snprintf(path, sizeof(path), "ut_seqio_%s.fa", tag);
	ut_write(path, text);
	DATASET *d = read_seq_file(path, alph, comp, ignore_dup);
	remove(path);
	return d;
}

static void ut_free_dataset(DATASET *d) {
	int i;
	for (i = 0; i < d->n_samples; i++) free_sample(d->samples[i]);
	if (d->input_order && d->input_order != d->samples) free(d->input_order);
	free(d->samples);
	free(d->res_freq);
	free(d->seq_weights);
	alph_release(d->alph);
	free(d);
}

/* Give every sample log_psp storage as init.c does when no PSP record is read. */
static void ut_alloc_log_psp(SAMPLE *s, bool revcomp) {
	long n = s->length;
	if (revcomp) {
		s->log_psp_buf = malloc(sizeof(double) * (2 * n + 1));
		s->log_psp = s->log_psp_buf + n;
	} else {
		s->log_psp_buf = malloc(sizeof(double) * (n + 1));
		s->log_psp = s->log_psp_buf;
	}
}

/* Exit tests leave their input file behind; sweep them after each test case. */
static void ut_cleanup_files(void) {
	DIR *dir = opendir(".");
	struct dirent *e;
	if (dir == NULL) return;
	while ((e = readdir(dir)) != NULL) {
		if (strncmp(e->d_name, "ut_seqio_", 9) == 0) remove(e->d_name);
	}
	closedir(dir);
}

#define NEAR(a, b) MEME_UT_ASSERT_NEAR(a, b, 1e-9)

/* Exit tests: ut_expect_msg(text) at the start of the test redirects stderr to a
 * file; when the code under test calls exit(), this handler turns an exit whose
 * message lacks the text into exit status 3, which check reports as a failure. */
static const char *ut_needle;

static void ut_check_msg(void) {
	char buf[4096];
	size_t n = 0;
	FILE *f;
	fflush(stderr);
	f = fopen("ut_seqio_stderr.txt", "r");
	if (f != NULL) {
		n = fread(buf, 1, sizeof(buf) - 1, f);
		fclose(f);
	}
	buf[n] = '\0';
	if (strstr(buf, ut_needle) == NULL) _exit(3);
}

static void ut_expect_msg(const char *needle) {
	ut_needle = needle;
	ck_assert(freopen("ut_seqio_stderr.txt", "w", stderr) != NULL);
	atexit(ut_check_msg);
}

/* ------------------------------------------------------------------ */
/* seq.c                                                               */
/* ------------------------------------------------------------------ */

START_TEST(test_seq_getters) {
	SEQ_T *s = allocate_seq("chr1", "a description", 5, "ACGTN");
	ck_assert_str_eq(get_seq_name(s), "chr1");
	ck_assert_str_eq(get_seq_description(s), "a description");
	ck_assert_str_eq(get_raw_sequence(s), "ACGTN");
	free_seq(s);
}
END_TEST

/* Names are cut at 100 characters, descriptions at 128. */
START_TEST(test_seq_truncation) {
	char name[301], desc[301];
	memset(name, 'n', 300); name[300] = 0;
	memset(desc, 'd', 300); desc[300] = 0;
	SEQ_T *s = allocate_seq(name, desc, 0, "AC");
	ck_assert_int_eq((int)strlen(get_seq_name(s)), 100);
	ck_assert_int_eq((int)strlen(get_seq_description(s)), 128);
	ck_assert(strncmp(get_seq_name(s), name, 100) == 0);
	free_seq(s);
}
END_TEST

START_TEST(test_seq_null_fields) {
	SEQ_T *s = allocate_seq(NULL, NULL, 0, NULL);
	ck_assert_str_eq(get_seq_name(s), "");
	ck_assert_str_eq(get_seq_description(s), "");
	ck_assert(get_raw_sequence(s) == NULL);
	free_seq(s);
}
END_TEST

/* ------------------------------------------------------------------ */
/* read_sequence.c                                                     */
/* ------------------------------------------------------------------ */

/* Returns the text as a rewound anonymous temporary file; *buf stays NULL. */
static FILE *ut_open_text(const char *text, char **buf) {
	*buf = NULL;
	FILE *f = tmpfile();
	ck_assert(f != NULL);
	ck_assert(fwrite(text, 1, strlen(text), f) == strlen(text));
	rewind(f);
	return f;
}

START_TEST(test_read_sequence_fasta) {
	ALPH_T *alph = alph_dna();
	char *buf;
	FILE *f = ut_open_text("junk line\nnothing here\n>s1 desc one\nACGT\nAC GT\n>s2\nTTTT\n", &buf);
	char *name, *de, *seq;
	long len;
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "s1");
	ck_assert_str_eq(de, "desc one");
	ck_assert_str_eq(seq, "ACGTACGT");
	ck_assert_int_eq(len, 8);
	free(name); free(de); free(seq);
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "s2");
	ck_assert_str_eq(de, "");
	ck_assert_str_eq(seq, "TTTT");
	ck_assert_int_eq(len, 4);
	free(name); free(de); free(seq);
	ck_assert(!read_sequence(alph, f, &name, &de, &seq, &len));
	fclose(f); free(buf);
	alph_release(alph);
}
END_TEST

/* The last record has no trailing newline and CRLF line ends are not part of the data. */
START_TEST(test_read_sequence_crlf_and_eof) {
	ALPH_T *alph = alph_dna();
	char *buf;
	FILE *f = ut_open_text(">w1 d\r\nAC\r\nGT\r\n>e\nACG", &buf);
	char *name, *de, *seq;
	long len;
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "w1");
	ck_assert_str_eq(seq, "ACGT");
	ck_assert_int_eq(len, 4);
	free(name); free(de); free(seq);
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "e");
	ck_assert_str_eq(seq, "ACG");
	ck_assert_int_eq(len, 3);
	free(name); free(de); free(seq);
	fclose(f); free(buf);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_sequence_swissprot) {
	ALPH_T *alph = alph_dna();
	char *buf;
	FILE *f = ut_open_text(
		"ID   p1 stuff\nDE   first part\nDE   second part\nSQ   SEQUENCE 8 AA\n     ACGT ACGT\n//\n"
		"ID   p2\nSQ\nGG\n//\n", &buf);
	char *name, *de, *seq;
	long len;
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "p1");
	ck_assert_str_eq(de, "first part second part");
	ck_assert_str_eq(seq, "ACGTACGT");
	ck_assert_int_eq(len, 8);
	free(name); free(de); free(seq);
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_str_eq(name, "p2");
	ck_assert_str_eq(de, "");
	ck_assert_str_eq(seq, "GG");
	ck_assert_int_eq(len, 2);
	free(name); free(de); free(seq);
	ck_assert(!read_sequence(alph, f, &name, &de, &seq, &len));
	fclose(f); free(buf);
	alph_release(alph);
}
END_TEST

/* A character outside the alphabet makes the record fail with length -1. */
START_TEST(test_read_sequence_illegal_char) {
	ALPH_T *alph = alph_dna();
	char *buf;
	FILE *f = ut_open_text(">bad some text\nAC!T\n", &buf);
	char *name, *de, *seq;
	long len = 0;
	ck_assert(!read_sequence(alph, f, &name, &de, &seq, &len));
	ck_assert_int_eq(len, -1);
	fclose(f); free(buf);
	alph_release(alph);
}
END_TEST

/* Descriptions longer than MAXDELEN are cut; the sequence after them is intact. */
START_TEST(test_read_sequence_long_description) {
	ALPH_T *alph = alph_dna();
	size_t n = MAXDELEN + 50;
	char *text = malloc(n + 64);
	strcpy(text, ">big ");
	memset(text + 5, 'x', n);
	strcpy(text + 5 + n, "\nACGT\n");
	char *unused;
	FILE *f = ut_open_text(text, &unused);
	char *name, *de, *seq;
	long len;
	ck_assert(read_sequence(alph, f, &name, &de, &seq, &len));
	/* the exact stored length is not asserted: bug 7 (MAXDELEN + 1 characters are kept) */
	ck_assert_int_ge((int)strlen(de), MAXDELEN);
	ck_assert_int_lt((int)strlen(de), (int)n);
	ck_assert_int_eq((int)strspn(de, "x"), (int)strlen(de));
	ck_assert_str_eq(seq, "ACGT");
	free(name); free(de); free(seq);
	fclose(f); free(text);
	alph_release(alph);
}
END_TEST

/* A single '/' inside a SWISSPROT sequence is a fatal format error. */
START_TEST(test_read_sequence_bad_swissprot_terminator) {
	ut_expect_msg("Error reading SWISSPROT database.");
	ALPH_T *alph = alph_dna();
	char *buf;
	FILE *f = ut_open_text("ID x\nSQ\nA/B\n", &buf);
	char *name, *de, *seq;
	long len;
	read_sequence(alph, f, &name, &de, &seq, &len);
}
END_TEST

/* ------------------------------------------------------------------ */
/* read_seq_file.c                                                     */
/* ------------------------------------------------------------------ */

/* Residue counts by hand: s1 = AACG, s2 = TTTTACGT (A3 C2 G2 T5 over 12);
 * with both strands counted res_freq[j] = res_freq[comp j] = (n_j + n_comp)/2/12. */
START_TEST(test_read_seq_file_basic_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("basic", ">s1 first seq\nAACG\n>s2\nTTTTAC\nGT\n", alph, true, false);
	ck_assert_int_eq(d->n_samples, 2);
	ck_assert_int_eq(d->n_group[0], 2);
	ck_assert_int_eq(d->n_group[1], 0);
	ck_assert_int_eq(d->max_slength, 8);
	ck_assert_int_eq(d->min_slength, 4);
	ck_assert_int_eq(d->total_res, 12);
	ck_assert(d->invcomp);
	ck_assert_int_eq(d->n_region[0], 8);
	ck_assert_int_eq(d->region_last_pos[2], 7);
	ck_assert_int_eq(d->psp_w, 0);
	ck_assert(d->input_order == d->samples);

	SAMPLE *s1 = d->samples[0], *s2 = d->samples[1];
	ck_assert_str_eq(s1->sample_name, "s1");
	ck_assert_str_eq(s1->descript, "first seq");
	ck_assert_str_eq(s1->seq, "AACG");
	ck_assert_int_eq(s1->length, 4);
	ck_assert_int_eq(s1->orig_index, 0);
	ck_assert_int_eq(s2->orig_index, 1);
	ck_assert_int_eq(s1->group, 0);
	uint8_t res1[] = {0, 0, 1, 2};
	uint8_t ic1[] = {1, 2, 3, 3};	/* reverse complement of AACG is CGTT */
	ck_assert(memcmp(s1->res, res1, 4) == 0);
	ck_assert(memcmp(s1->resic, ic1, 4) == 0);
	ck_assert_int_eq((int)s1->counts[0], 2);
	ck_assert_int_eq((int)s1->counts[1], 1);
	ck_assert_int_eq((int)s1->counts[2], 1);
	ck_assert_int_eq((int)s1->counts[3], 0);
	ck_assert_str_eq(s2->seq, "TTTTACGT");
	ck_assert_int_eq((int)s2->counts[3], 5);

	NEAR(d->wgt_total_res, 12.0);
	NEAR(d->res_freq[0], 4.0 / 12);
	NEAR(d->res_freq[1], 2.0 / 12);
	NEAR(d->res_freq[2], 2.0 / 12);
	NEAR(d->res_freq[3], 4.0 / 12);

	ck_assert(get_sample_by_name("s1") == s1);
	ck_assert(get_sample_by_name("s2") == s2);
	ck_assert(get_sample_by_name("no_such_sample") == NULL);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_seq_file_single_strand) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("single", ">s1\nAACG\n>s2\nTTTTACGT\n", alph, false, false);
	ck_assert(!d->invcomp);
	ck_assert(d->samples[0]->resic == NULL);
	NEAR(d->res_freq[0], 3.0 / 12);
	NEAR(d->res_freq[1], 2.0 / 12);
	NEAR(d->res_freq[2], 2.0 / 12);
	NEAR(d->res_freq[3], 5.0 / 12);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Ambiguous letters become the wildcard code and are left out of counts and frequencies. */
START_TEST(test_read_seq_file_ambiguous) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("ambig", ">n1\nACNNGT\n", alph, false, false);
	SAMPLE *s = d->samples[0];
	ck_assert_int_eq(s->length, 6);
	ck_assert_int_eq(s->res[2], alph_wild(alph));
	ck_assert_int_eq(s->res[3], alph_wild(alph));
	ck_assert_int_eq(d->total_res, 6);
	NEAR(d->wgt_total_res, 4.0);
	NEAR(d->res_freq[0], 0.25);
	NEAR(d->res_freq[3], 0.25);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* WEIGHTS a b: first sequences get a and b, the rest weight 1.
 * wgt_total_res = .5*2 + .25*2 + 1*2 = 3.5; A: (.5*1 + 2)/3.5. */
START_TEST(test_read_seq_file_weights) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("wgt", ">w1\nAC\n>WEIGHTS 0.5 0.25\n>w2\nGT\n>w3\nAA\n", alph, false, false);
	ck_assert_int_eq(d->n_samples, 3);
	ck_assert_int_eq(d->n_wgts, 2);
	NEAR(d->seq_weights[0], 0.5);
	NEAR(d->seq_weights[1], 0.25);
	NEAR(d->samples[0]->sw, 0.5);
	NEAR(d->samples[1]->sw, 0.25);
	NEAR(d->samples[2]->sw, 1.0);
	NEAR(d->wgt_total_res, 3.5);
	NEAR(d->res_freq[0], 2.5 / 3.5);
	NEAR(d->res_freq[1], 0.5 / 3.5);
	NEAR(d->res_freq[2], 0.25 / 3.5);
	NEAR(d->res_freq[3], 0.25 / 3.5);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Calling it again on the same dataset (AAAC, counts A=3 C=1) recomputes the
 * frequencies from the current weights with both strands counted. */
START_TEST(test_set_database_freq_and_entropy_recompute) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("sdfe", ">a\nAAAC\n", alph, false, false);
	NEAR(d->res_freq[0], 0.75);
	free(d->res_freq);
	set_database_freq_and_entropy(d, true);
	/* both strands: A and T each get (3/2)/4, C and G each (1/2)/4 */
	NEAR(d->res_freq[0], 0.375);
	NEAR(d->res_freq[3], 0.375);
	NEAR(d->res_freq[1], 0.125);
	NEAR(d->res_freq[2], 0.125);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_seq_file_duplicates_skipped) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("dup", ">d1\nACGT\n>d1\nTTTT\n>d2\nGGGG\n", alph, false, false);
	ck_assert_int_eq(d->n_samples, 2);
	ck_assert_str_eq(d->samples[0]->seq, "ACGT");
	ck_assert_str_eq(d->samples[1]->sample_name, "d2");
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_seq_file_duplicates_kept) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("dupkeep", ">k1\nACGT\n>k1\nTTTT\n", alph, false, true);
	ck_assert_int_eq(d->n_samples, 2);
	ck_assert_str_eq(d->samples[1]->seq, "TTTT");
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_seq_file_missing_file) {
	ut_expect_msg("Cannot open file `ut_seqio_does_not_exist.fa\'");
	ALPH_T *alph = alph_dna();
	read_seq_file("ut_seqio_does_not_exist.fa", alph, false, false);
}
END_TEST

START_TEST(test_read_seq_file_no_sequences) {
	ut_expect_msg("No sequences found in file `ut_seqio_empty.fa\'");
	ALPH_T *alph = alph_dna();
	ut_read("empty", "no sequences here\n", alph, false, false);
}
END_TEST

START_TEST(test_read_seq_file_zero_length) {
	ut_expect_msg("Zero length sequences not allowed. (Sequence `a\')");
	ALPH_T *alph = alph_dna();
	ut_read("zero", ">a\n>b\nAC\n", alph, false, false);
}
END_TEST

START_TEST(test_read_seq_file_bad_weight) {
	ut_expect_msg("Weights must be larger than zero and no greater than 1.");
	ALPH_T *alph = alph_dna();
	ut_read("badw", ">a\nAC\n>WEIGHTS 1.5\n", alph, false, false);
}
END_TEST

/* ------------------------------------------------------------------ */
/* create_meme_dataset_from_momo                                       */
/* ------------------------------------------------------------------ */

START_TEST(test_create_dataset_from_momo) {
	ALPH_T *alph = alph_dna();
	ARRAYLST_T *arr = arraylst_create();
	SEQ_T *a = allocate_seq("m1", "first", 0, "ACGT");
	SEQ_T *b = allocate_seq("m2", "second", 0, "AACC");
	arraylst_add(a, arr);
	arraylst_add(b, arr);
	DATASET *d = create_meme_dataset_from_momo(arr, alph, 4, false);
	ck_assert_int_eq(d->n_samples, 2);
	ck_assert_int_eq(d->n_group[0], 2);
	ck_assert_int_eq(d->max_slength, 4);
	ck_assert_int_eq(d->min_slength, 4);
	ck_assert(d->input_order == d->samples);
	ck_assert_str_eq(d->samples[0]->sample_name, "m1");
	ck_assert_str_eq(d->samples[1]->descript, "second");
	ck_assert_str_eq(d->samples[1]->seq, "AACC");
	ck_assert_int_eq(d->samples[1]->orig_index, 1);
	ck_assert(d->samples[0]->resic == NULL);
	/* A: 1+2, C: 1+2, G: 1, T: 1 of 8 */
	NEAR(d->res_freq[0], 3.0 / 8);
	NEAR(d->res_freq[1], 3.0 / 8);
	NEAR(d->res_freq[2], 1.0 / 8);
	NEAR(d->res_freq[3], 1.0 / 8);
	/* the function frees the raw sequence of each SEQ_T, so only the struct is released */
	free(a); free(b);
	arraylst_destroy(NULL, arr);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* ordering and control samples                                        */
/* ------------------------------------------------------------------ */

/* Replay of the documented algorithm on the expected sort order: sort by the
 * smaller of the sequence and its reverse complement, then Fisher-Yates with
 * the program-wide Mersenne twister from the same seed. */
static void ut_expect_shuffled(const char **sorted, int n, const char **out, uint32_t seed) {
	int i, j;
	for (i = 0; i < n; i++) out[i] = sorted[i];
	mt_seed32(seed);
	for (i = n - 1; i > 0; i--) {
		j = drand_mt() * (i + 1);
		const char *t = out[i]; out[i] = out[j]; out[j] = t;
	}
}

/* Sort keys (both strands): a=TTTT -> AAAA, c=AAAC, b=ACGT (its own reverse
 * complement), d=CCCC (GGGG is larger). Sorted order a, c, b, d. */
START_TEST(test_shuffle_dataset_order_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shufo", ">a\nTTTT\n>b\nACGT\n>c\nAAAC\n>d\nCCCC\n", alph, true, false);
	SAMPLE *orig[4];
	int i;
	for (i = 0; i < 4; i++) orig[i] = d->samples[i];
	const char *sorted[] = {"a", "c", "b", "d"};
	const char *want[4];
	/* pins the current output for seed 7, computed once; the replay is a cross-check */
	const char *pinned[] = {"c", "b", "a", "d"};
	ut_expect_shuffled(sorted, 4, want, 7);
	mt_seed32(7);
	shuffle_dataset_order(d);
	for (i = 0; i < 4; i++) ck_assert_str_eq(d->samples[i]->sample_name, want[i]);
	for (i = 0; i < 4; i++) ck_assert_str_eq(d->samples[i]->sample_name, pinned[i]);
	/* the input order is kept in a separate array */
	ck_assert(d->input_order != d->samples);
	for (i = 0; i < 4; i++) ck_assert(d->input_order[i] == orig[i]);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* One strand only: plain lexicographic order of the integer codes:
 * AAAC < ACGT < CCCC < TTTT. */
START_TEST(test_shuffle_dataset_order_single_strand) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shufo1", ">a\nTTTT\n>b\nACGT\n>c\nAAAC\n>d\nCCCC\n", alph, false, false);
	const char *sorted[] = {"c", "b", "d", "a"};
	const char *want[4];
	int i;
	/* pins the current output for seed 11, computed once; the replay is a cross-check */
	const char *pinned[] = {"d", "b", "a", "c"};
	ut_expect_shuffled(sorted, 4, want, 11);
	mt_seed32(11);
	shuffle_dataset_order(d);
	for (i = 0; i < 4; i++) ck_assert_str_eq(d->samples[i]->sample_name, want[i]);
	for (i = 0; i < 4; i++) ck_assert_str_eq(d->samples[i]->sample_name, pinned[i]);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_shuffle_dataset_order_is_permutation) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shufp", ">a\nAC\n>b\nCA\n>c\nGG\n>d\nTA\n>e\nAAA\n>f\nCCC\n", alph, true, false);
	int i, j, found;
	SAMPLE *orig[6];
	for (i = 0; i < 6; i++) orig[i] = d->samples[i];
	shuffle_dataset_order(d);
	for (i = 0; i < 6; i++) {
		found = 0;
		for (j = 0; j < 6; j++) if (d->samples[j] == orig[i]) found++;
		ck_assert_int_eq(found, 1);
	}
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_compare_samples_by_res) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("cmp", ">a\nAAAA\n>b\nAAAC\n>c\nTTTT\n>e\nAAA\n", alph, true, false);
	SAMPLE *a = d->samples[0], *b = d->samples[1], *c = d->samples[2], *e = d->samples[3];
	ck_assert_int_lt(compare_samples_by_res(&a, &b), 0);
	ck_assert_int_gt(compare_samples_by_res(&b, &a), 0);
	/* TTTT is below AAAC on its other strand (AAAA) */
	ck_assert_int_lt(compare_samples_by_res(&c, &b), 0);
	ck_assert_int_gt(compare_samples_by_res(&b, &c), 0);
	/* a proper prefix sorts first */
	ck_assert_int_lt(compare_samples_by_res(&e, &a), 0);
	ck_assert_int_gt(compare_samples_by_res(&a, &e), 0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Samples without a reverse complement array compare by the forward code only. */
START_TEST(test_compare_samples_by_res_single_strand) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("cmp1", ">a\nTTTT\n>b\nAAAC\n", alph, false, false);
	SAMPLE *a = d->samples[0], *b = d->samples[1];
	ck_assert_int_gt(compare_samples_by_res(&a, &b), 0);
	ck_assert_int_lt(compare_samples_by_res(&b, &a), 0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Two control sequences join groups 1 and 2; the residue frequencies are
 * recomputed over all four sequences: AAAA, CCCC, GGGG, TTTT gives 0.25 each. */
START_TEST(test_add_control_samples) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("ctlp", ">p1\nAAAA\n>p2\nCCCC\n", alph, false, false);
	DATASET *c = ut_read("ctln", ">n1\nGGGG\n>n2\nTTTT\n", alph, false, false);
	NEAR(d->res_freq[0], 0.5);
	add_control_samples(d, c, 1, 1, false);
	ck_assert_int_eq(d->n_samples, 4);
	ck_assert_int_eq(d->n_group[0], 2);
	ck_assert_int_eq(d->n_group[1], 1);
	ck_assert_int_eq(d->n_group[2], 1);
	ck_assert_int_eq(d->group_last_idx[0], 1);
	ck_assert_int_eq(d->group_last_idx[1], 2);
	ck_assert_int_eq(d->group_last_idx[2], 3);
	ck_assert_int_eq(d->samples[0]->group, 0);
	ck_assert_int_eq(d->samples[2]->group, 1);
	ck_assert_int_eq(d->samples[3]->group, 2);
	ck_assert_str_eq(d->samples[2]->sample_name, "n1");
	ck_assert_int_eq(d->total_res, 16);
	NEAR(d->res_freq[0], 0.25);
	NEAR(d->res_freq[1], 0.25);
	NEAR(d->res_freq[2], 0.25);
	NEAR(d->res_freq[3], 0.25);
	/* the control samples now belong to d */
	free(c->samples); free(c->res_freq); alph_release(c->alph); free(c);
	d->input_order = d->samples;
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* shuffle_dataset_letters                                             */
/* ------------------------------------------------------------------ */

static int ut_cmp_str(const void *a, const void *b) { return strcmp(*(char *const *)a, *(char *const *)b); }

/* True if both strings have the same multiset of k-mers. */
static bool ut_same_kmers(const char *a, const char *b, int k) {
	int n = strlen(a), m = strlen(b), i;
	if (n != m) return false;
	int cnt = n - k + 1;
	if (cnt < 1) return strcmp(a, b) == 0;
	char **ka = malloc(sizeof(char *) * cnt), **kb = malloc(sizeof(char *) * cnt);
	for (i = 0; i < cnt; i++) {
		ka[i] = strndup(a + i, k);
		kb[i] = strndup(b + i, k);
	}
	qsort(ka, cnt, sizeof(char *), ut_cmp_str);
	qsort(kb, cnt, sizeof(char *), ut_cmp_str);
	bool same = true;
	for (i = 0; i < cnt; i++) {
		if (strcmp(ka[i], kb[i]) != 0) same = false;
		free(ka[i]); free(kb[i]);
	}
	free(ka); free(kb);
	return same;
}

START_TEST(test_shuffle_dataset_letters_kmer) {
	ALPH_T *alph = alph_dna();
	const char *orig[] = {"ACGTACGTTGCAAGGCTTAC", "AAACCCGGGTTTACGTACGT"};
	DATASET *d = ut_read("shufl", ">x\nACGTACGTTGCAAGGCTTAC\n>y\nAAACCCGGGTTTACGTACGT\n", alph, false, false);
	shuffle_dataset_letters(d, 2, 0);
	ck_assert_int_eq(d->n_samples, 2);
	ck_assert_str_eq(d->samples[0]->sample_name, "x_shuf_1");
	ck_assert_str_eq(d->samples[1]->sample_name, "y_shuf_1");
	int i;
	for (i = 0; i < 2; i++) {
		SAMPLE *s = d->samples[i];
		ck_assert_int_eq(s->length, 20);
		ck_assert_int_eq((int)strlen(s->seq), 20);
		ck_assert(ut_same_kmers(s->seq, orig[i], 2));
		/* an Euler walk keeps the first and last letter */
		ck_assert(s->seq[0] == orig[i][0]);
		ck_assert(s->seq[19] == orig[i][19]);
		/* the integer code matches the new letters */
		ck_assert_int_eq(s->res[5], alph_encodec(alph, s->seq[5]));
	}
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_shuffle_dataset_letters_kmer1) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shufl1", ">x\nACGTACGTTGCAAGGCTTAC\n", alph, false, false);
	shuffle_dataset_letters(d, 1, 0);
	ck_assert(ut_same_kmers(d->samples[0]->seq, "ACGTACGTTGCAAGGCTTAC", 1));
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* A k-mer size of zero leaves the dataset alone. */
START_TEST(test_shuffle_dataset_letters_kmer0) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shufl0", ">x\nACGT\n", alph, false, false);
	SAMPLE *s = d->samples[0];
	shuffle_dataset_letters(d, 0, 0);
	ck_assert(d->samples[0] == s);
	ck_assert_str_eq(s->sample_name, "x");
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* TTTTA has the smaller reverse complement TAAAA (codes 30000 < 33330), so the
 * sample is swapped for it; the only dinucleotide-preserving shuffle of TAAAA
 * that starts with T is TAAAA itself. */
START_TEST(test_shuffle_dataset_letters_revcomp) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shuflrc", ">x\nTTTTA\n", alph, true, false);
	shuffle_dataset_letters(d, 2, 1);
	ck_assert_str_eq(d->samples[0]->seq, "TAAAA");
	ck_assert_str_eq(d->samples[0]->sample_name, "x_shuf_1");
	ck_assert(d->samples[0]->resic != NULL);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* AAAAT is already the smaller strand and is kept (only one valid walk too). */
START_TEST(test_shuffle_dataset_letters_revcomp_keeps_smaller) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("shuflrc2", ">x\nAAAAT\n", alph, true, false);
	shuffle_dataset_letters(d, 2, 1);
	ck_assert_str_eq(d->samples[0]->seq, "AAAAT");
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* ushuffle.c                                                          */
/* ------------------------------------------------------------------ */

static unsigned long ut_lcg_state = 12345;
static long ut_lcg(void) {
	ut_lcg_state = ut_lcg_state * 1103515245UL + 12345UL;
	return (long)((ut_lcg_state >> 8) & 0x7fffff);
}

static long ut_zero_rand(void) { return 0; }

/* With a generator that always returns 0, swapping t[i] with t[0] for
 * i = 3, 2, 1 turns abcd into dbca, cbda, bcda by hand. */
START_TEST(test_permutec_fixed_rand) {
	char t[] = "abcd";
	set_randfunc(ut_zero_rand);
	permutec(t, 4);
	ck_assert_str_eq(t, "bcda");
	char one[] = "z";
	permutec(one, 1);
	ck_assert_str_eq(one, "z");
}
END_TEST

START_TEST(test_ushuffle_preserves_kmers) {
	const char *s = "ACGTACGTTGCAAGGCTTACGGATCCA";
	int l = strlen(s), k, trial;
	set_randfunc(ut_lcg);
	for (k = 2; k <= 4; k++) {
		for (trial = 0; trial < 20; trial++) {
			char *t = calloc(l + 1, 1);
			ushuffle(s, t, l, k);
			ck_assert_int_eq((int)strlen(t), l);
			ck_assert(ut_same_kmers(t, s, k));
			ck_assert(strncmp(t, s, k - 1) == 0);
			ck_assert(t[l - 1] == s[l - 1]);
			free(t);
		}
	}
}
END_TEST

/* ushuffle1 once, ushuffle2 many times: every output is a distinct-capable
 * shuffle with the same dinucleotide counts, and they are not all equal. */
START_TEST(test_ushuffle1_ushuffle2_repeated) {
	const char *s = "ACGTACGTTGCAAGGCTTACGGATCCA";
	int l = strlen(s), trial, distinct = 0;
	char first[64] = "";
	set_randfunc(ut_lcg);
	ushuffle1(s, l, 2);
	for (trial = 0; trial < 30; trial++) {
		char t[64];
		memset(t, 0, sizeof(t));
		ushuffle2(t);
		ck_assert(ut_same_kmers(t, s, 2));
		if (trial == 0) strcpy(first, t);
		else if (strcmp(first, t) != 0) distinct++;
	}
	ck_assert_int_gt(distinct, 0);
}
END_TEST

/* A homopolymer has exactly one k-mer shuffle. */
START_TEST(test_ushuffle_homopolymer) {
	char t[16];
	memset(t, 0, sizeof(t));
	set_randfunc(ut_lcg);
	ushuffle("AAAAAAAAAA", t, 10, 3);
	ck_assert_str_eq(t, "AAAAAAAAAA");
}
END_TEST

/* k >= length: the sequence is copied unchanged. */
START_TEST(test_ushuffle_k_at_least_length) {
	char t[16];
	memset(t, 0, sizeof(t));
	set_randfunc(ut_lcg);
	ushuffle("ACGTA", t, 5, 5);
	ck_assert_str_eq(t, "ACGTA");
	memset(t, 0, sizeof(t));
	ushuffle("ACGTA", t, 5, 9);
	ck_assert_str_eq(t, "ACGTA");
}
END_TEST

/* k = 1 (and 0): any permutation of the letters. */
START_TEST(test_ushuffle_k1_permutation) {
	const char *s = "AACCCGTTTT";
	int trial, k;
	set_randfunc(ut_lcg);
	for (k = 0; k <= 1; k++) {
		for (trial = 0; trial < 10; trial++) {
			char t[16];
			memset(t, 0, sizeof(t));
			ushuffle(s, t, 10, k);
			ck_assert(ut_same_kmers(t, s, 1));
		}
	}
}
END_TEST

/* ------------------------------------------------------------------ */
/* prior.c                                                             */
/* ------------------------------------------------------------------ */

START_TEST(test_alloc_free_priorlib) {
	ALPH_T *alph = alph_dna();
	PriorLib *p = alloc_PriorLib(3, alph);
	int i, j;
	ck_assert_int_eq(p->L, 3);
	ck_assert(p->alph == alph);
	for (i = 0; i < 3; i++) {
		for (j = 0; j < alph_size_wild(alph); j++) p->Distr[i][j] = i + j;
		strcpy(p->StructID[i], "id");
		strcpy(p->Comment[i], "comment");
		p->Mix[i] = 1.0 / 3;
		p->B[i] = 1;
	}
	NEAR(p->Distr[2][4], 6.0);
	free_PriorLib(p);
	free_PriorLib(NULL);
	alph_release(alph);
}
END_TEST

static const char *UT_PLIB =
	"Alphabet= ACGT\n"
	"NumDistr= 2\n"
	"Number= 0\n"
	"Mixture= 0.25\n"
	"B= 2\n"
	"Alpha= 0.1 0.2 0.3 0.4\n"
	"FullUpdate= 1\n"
	"QUpdate= 0\n"
	"StructID=  7\n"
	"Comment=  first component\n"
	"Number= 1\n"
	"Mixture= 0.75\n"
	"B= 4\n"
	"Alpha= 0.25 0 0.5 0.25\n"
	"FullUpdate= 0\n"
	"QUpdate= 1\n"
	"StructID=  9\n"
	"Comment=  second component\n";

START_TEST(test_read_priorlib_unscaled) {
	ut_write("ut_seqio_plib.txt", UT_PLIB);
	PriorLib *p = read_PriorLib("ut_seqio_plib.txt", 0, NULL);
	remove("ut_seqio_plib.txt");
	ck_assert_int_eq(p->L, 2);
	ck_assert_int_eq(alph_size_core(p->alph), 4);
	NEAR(p->Mix[0], 0.25);
	NEAR(p->Mix[1], 0.75);
	NEAR(p->B[0], 2.0);
	NEAR(p->B[1], 4.0);
	/* Distr[i][0] = B, Distr[i][j] = alpha_j * B; a zero alpha becomes 1e-6 first */
	NEAR(p->Distr[0][0], 2.0);
	NEAR(p->Distr[0][1], 0.2);
	NEAR(p->Distr[0][2], 0.4);
	NEAR(p->Distr[0][3], 0.6);
	NEAR(p->Distr[0][4], 0.8);
	NEAR(p->Distr[1][0], 4.0);
	NEAR(p->Distr[1][1], 1.0);
	NEAR(p->Distr[1][2], 4e-6);
	NEAR(p->Distr[1][3], 2.0);
	NEAR(p->Distr[1][4], 1.0);
	ck_assert_int_eq(p->FullUpdate[0], 1);
	ck_assert_int_eq(p->QUpdate[0], 0);
	ck_assert_int_eq(p->FullUpdate[1], 0);
	ck_assert_int_eq(p->QUpdate[1], 1);
	ck_assert_str_eq(p->StructID[0], "  7");
	ck_assert_str_eq(p->StructID[1], "  9");
	ck_assert(strncmp(p->Comment[0], "  first component", 17) == 0);
	free_PriorLib(p);
}
END_TEST

/* desired beta 7 with sum(Mix*B) = .25*2 + .75*4 = 3.5 scales everything by 2. */
START_TEST(test_read_priorlib_scaled) {
	ut_write("ut_seqio_plib2.txt", UT_PLIB);
	PriorLib *p = read_PriorLib("ut_seqio_plib2.txt", 7.0, NULL);
	remove("ut_seqio_plib2.txt");
	NEAR(p->Distr[0][0], 4.0);
	NEAR(p->Distr[0][2], 0.8);
	NEAR(p->Distr[1][0], 8.0);
	NEAR(p->Distr[1][3], 4.0);
	/* the mixture itself is not scaled */
	NEAR(p->Mix[1], 0.75);
	free_PriorLib(p);
}
END_TEST

/* A negative desired beta reads only the header: L and the alphabet. */
START_TEST(test_read_priorlib_header_only) {
	ut_write("ut_seqio_plib3.txt", UT_PLIB);
	PriorLib *p = read_PriorLib("ut_seqio_plib3.txt", -1.0, NULL);
	remove("ut_seqio_plib3.txt");
	ck_assert_int_eq(p->L, 2);
	ck_assert_int_eq(alph_size_core(p->alph), 4);
	free_PriorLib(p);
}
END_TEST

START_TEST(test_read_priorlib_custom_alphabet) {
	ALPH_T *alph = alph_dna();
	ut_write("ut_seqio_plib4.txt", UT_PLIB);
	PriorLib *p = read_PriorLib("ut_seqio_plib4.txt", 0, alph);
	remove("ut_seqio_plib4.txt");
	ck_assert(p->alph == alph);
	NEAR(p->Distr[0][3], 0.6);
	free_PriorLib(p);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_priorlib_missing_file) {
	ut_expect_msg("Can't find prior library ut_seqio_no_such_plib.txt");
	read_PriorLib("ut_seqio_no_such_plib.txt", 0, NULL);
}
END_TEST

START_TEST(test_read_priorlib_wrong_header) {
	ut_expect_msg("should start with \"Alphabet=\" but it starts with \"Letters=\"");
	ut_write("ut_seqio_plib5.txt", "Letters= ACGT\nNumDistr= 1\n");
	read_PriorLib("ut_seqio_plib5.txt", 0, NULL);
}
END_TEST

/* Dirichlet-multinomial with all alpha = 1 is uniform over count vectors:
 * n = 2 draws over 3 categories has C(4,2) = 6 outcomes, 1/6 each.
 * y[0] = n and a[0] = sum of alphas. */
START_TEST(test_logpygaj_uniform_dirichlet) {
	double y1[] = {2, 2, 0, 0}, y2[] = {2, 1, 1, 0}, a[] = {3, 1, 1, 1};
	NEAR(logpygaj(y1, a, 3), log(1.0 / 6));
	NEAR(logpygaj(y2, a, 3), log(1.0 / 6));
	/* two categories, n = 2: three outcomes */
	double z[] = {2, 1, 1}, b[] = {2, 1, 1};
	NEAR(logpygaj(z, b, 2), log(1.0 / 3));
}
END_TEST

/* P(both draws in category i) = a_i (a_i + 1) / (a0 (a0 + 1)):
 * alpha = (2, 3, 5), a0 = 10, category 3: 5*6/(10*11) = 3/11. */
START_TEST(test_logpygaj_dirichlet_closed_form) {
	double y[] = {2, 0, 0, 2}, a[] = {10, 2, 3, 5};
	NEAR(logpygaj(y, a, 3), log(30.0 / 110));
}
END_TEST

START_TEST(test_logpygaj_zero_alpha_dies) {
	ut_expect_msg("Illegal zero probability passed to logpygaj");
	double y[] = {2, 1, 1}, a[] = {2, 1, 0};
	logpygaj(y, a, 2);
}
END_TEST

/* Library with two 4-letter Dirichlets, mixture 1/2 each, observed (n=2; 2,0,0,0):
 * comp 0: alpha (4; 1,1,1,1) gives 1*2/(4*5) = 1/10;
 * comp 1: alpha (8; 1,2,2,3) gives 1*2/(8*9) = 1/36.
 * Posterior of comp 0 = .1/(.1 + 1/36) = 18/23, comp 1 = 5/23. */
static PriorLib *ut_two_component_lib(ALPH_T *alph) {
	PriorLib *p = alloc_PriorLib(2, alph);
	double d0[] = {4, 1, 1, 1, 1}, d1[] = {8, 1, 2, 2, 3};
	int j;
	for (j = 0; j < 5; j++) { p->Distr[0][j] = d0[j]; p->Distr[1][j] = d1[j]; }
	p->Mix[0] = p->Mix[1] = 0.5;
	p->B[0] = 4; p->B[1] = 8;
	return p;
}

START_TEST(test_logpajgy_posterior) {
	ALPH_T *alph = alph_dna();
	PriorLib *p = ut_two_component_lib(alph);
	double y[] = {2, 2, 0, 0, 0};
	NEAR(logpajgy(y, p, 0, 1), log(18.0 / 23));
	/* without recalculation the cached values answer for the same data */
	NEAR(logpajgy(y, p, 1, 0), log(5.0 / 23));
	NEAR(exp(logpajgy(y, p, 0, 0)) + exp(logpajgy(y, p, 1, 0)), 1.0);
	free_PriorLib(p);
	alph_release(alph);
}
END_TEST

/* reg[i] = sum_j posterior_j * alpha_j[i+1] with posteriors 18/23 and 5/23:
 * A: 18/23 + 5/23 = 1; C and G: 18/23 + 10/23 = 28/23; T: 18/23 + 15/23 = 33/23. */
START_TEST(test_mixture_regularizer) {
	ALPH_T *alph = alph_dna();
	PriorLib *p = ut_two_component_lib(alph);
	double freq[] = {2, 0, 0, 0}, reg[4];
	mixture_regularizer(freq, p, reg);
	NEAR(reg[0], 1.0);
	NEAR(reg[1], 28.0 / 23);
	NEAR(reg[2], 28.0 / 23);
	NEAR(reg[3], 33.0 / 23);
	free_PriorLib(p);
	alph_release(alph);
}
END_TEST

/* With one component the posterior is 1 and reg equals that component's alphas. */
START_TEST(test_mixture_regularizer_single_component) {
	ALPH_T *alph = alph_dna();
	PriorLib *p = alloc_PriorLib(1, alph);
	double d[] = {4, 1, 2, 3, 4}, freq[] = {5, 1, 0, 3}, reg[4];
	int j;
	for (j = 0; j < 5; j++) p->Distr[0][j] = d[j];
	p->Mix[0] = 1.0;
	mixture_regularizer(freq, p, reg);
	for (j = 0; j < 4; j++) NEAR(reg[j], d[j + 1]);
	free_PriorLib(p);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* psp.c                                                               */
/* ------------------------------------------------------------------ */

/* One sequence ACGTA (length 5) named p1, PSP file text appended by each test. */
static DATASET *ut_psp_dataset(const char *tag, bool comp, ALPH_T *alph) {
	return ut_read(tag, ">p1\nACGTA\n", alph, comp, false);
}

static void ut_read_psp(const char *tag, const char *text, DATASET *d, bool psp_rc, bool meme_rc, MOTYPE m) {
	char path[128];
	snprintf(path, sizeof(path), "ut_seqio_%s.psp", tag);
	ut_write(path, text);
	read_psp_file(path, d, psp_rc, meme_rc, m);
	remove(path);
}

START_TEST(test_read_psp_oops_single_strand) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp1", false, alph);
	ut_read_psp("psp1", ">p1 3\n0.1 0.2 0.3\n0.2 0.2\n", d, false, false, Oops);
	SAMPLE *s = d->samples[0];
	ck_assert_int_eq(d->psp_w, 3);
	ck_assert(s->psp_original != NULL);
	ck_assert(s->psp_original_buf == s->psp_original);
	ck_assert(s->log_psp == s->log_psp_buf);
	/* index 0 is P(no site): zero under OOPS; the file sums to 1 so nothing is rescaled */
	NEAR(s->psp_original[0], 0.0);
	NEAR(s->psp_original[1], 0.1);
	NEAR(s->psp_original[2], 0.2);
	NEAR(s->psp_original[3], 0.3);
	NEAR(s->psp_original[4], 0.2);
	NEAR(s->psp_original[5], 0.2);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Sum 0.8: ZOOPS keeps the values and sets P(no site) = 0.2. */
START_TEST(test_read_psp_zoops_single_strand) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp2", false, alph);
	ut_read_psp("psp2", ">p1 2\n0.1 0.2 0.2 0.2 0.1\n", d, false, false, Zoops);
	SAMPLE *s = d->samples[0];
	NEAR(s->psp_original[0], 0.2);
	NEAR(s->psp_original[1], 0.1);
	NEAR(s->psp_original[3], 0.2);
	NEAR(s->psp_original[5], 0.1);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Sum 0.8 under OOPS: the values are scaled by 1/(1-0.2) = 1.25 to sum to 1. */
START_TEST(test_read_psp_oops_rescales) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp3", false, alph);
	ut_read_psp("psp3", ">p1 2\n0.1 0.2 0.2 0.2 0.1\n", d, false, false, Oops);
	SAMPLE *s = d->samples[0];
	NEAR(s->psp_original[0], 0.0);
	NEAR(s->psp_original[1], 0.125);
	NEAR(s->psp_original[2], 0.25);
	NEAR(s->psp_original[5], 0.125);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Both strands scanned, single-strand file: each strand gets half of p_j. */
START_TEST(test_read_psp_zoops_meme_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp4", true, alph);
	ut_read_psp("psp4", ">p1 2\n0.1 0.2 0.2 0.2 0.1\n", d, false, true, Zoops);
	SAMPLE *s = d->samples[0];
	int j;
	double p[] = {0, 0.1, 0.2, 0.2, 0.2, 0.1};
	ck_assert(s->log_psp == s->log_psp_buf + 5);
	NEAR(s->psp_original[0], 0.2);
	for (j = 1; j <= 5; j++) {
		NEAR(s->psp_original[j], p[j] / 2);
		NEAR(s->psp_original[-j], p[j] / 2);
	}
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_psp_oops_meme_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp5", true, alph);
	ut_read_psp("psp5", ">p1 2\n0.1 0.2 0.2 0.2 0.1\n", d, false, true, Oops);
	SAMPLE *s = d->samples[0];
	int j;
	double p[] = {0, 0.1, 0.2, 0.2, 0.2, 0.1}, sum = 0;
	NEAR(s->psp_original[0], 0.0);
	for (j = 1; j <= 5; j++) {
		NEAR(s->psp_original[j], p[j] / 2 * 1.25);
		NEAR(s->psp_original[-j], p[j] / 2 * 1.25);
		sum += s->psp_original[j] + s->psp_original[-j];
	}
	NEAR(sum, 1.0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Double-stranded file (2L+1 values, -L..L), both strands scanned. The middle
 * entry becomes ~0 and the pairs (1,5) and (2,4) of the file are averaged
 * where they differ: (.1+.12)/2 and (.2+.15)/2. */
START_TEST(test_read_psp_double_stranded_symmetrized) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("psp6", ">p1\nACG\n", alph, true, false);
	ut_read_psp("psp6", ">p1 2\n0.05 0.1 0.2 0 0.15 0.12 0.05\n", d, true, true, Tcm);
	SAMPLE *s = d->samples[0];
	ck_assert(s->psp_original_buf == NULL);
	NEAR(s->psp_original[1], 0.175);
	NEAR(s->psp_original[-1], 0.175);
	NEAR(s->psp_original[2], 0.11);
	NEAR(s->psp_original[-2], 0.11);
	NEAR(s->psp_original[3], 0.05);
	NEAR(s->psp_original[-3], 0.05);
	ck_assert(s->psp_original[0] < 1e-12);
	free(s->psp_original - 3);
	s->psp_original = NULL;
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Same file shape with unequal values at the two ends (0.05 and 0.07). Only the
 * interior pairs are asserted: the end pair is not averaged and P(no site)
 * is wrong (bug 1 and bug 6 in bugs-seqio_psp.md), so neither is checked. */
START_TEST(test_read_psp_double_stranded_asymmetric_ends) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("psp7", ">p1\nACG\n", alph, true, false);
	ut_read_psp("psp7", ">p1 2\n0.05 0.1 0.2 0 0.15 0.12 0.07\n", d, true, true, Zoops);
	SAMPLE *s = d->samples[0];
	NEAR(s->psp_original[1], 0.175);
	NEAR(s->psp_original[-1], 0.175);
	NEAR(s->psp_original[2], 0.11);
	NEAR(s->psp_original[-2], 0.11);
	free(s->psp_original - 3);
	s->psp_original = NULL;
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* A record whose ID matches no sequence is skipped with a warning. */
START_TEST(test_read_psp_unknown_id) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp8", false, alph);
	ut_read_psp("psp8", ">zzz 2\n0.5 0.5\n", d, false, false, Oops);
	ck_assert(d->samples[0]->psp_original == NULL);
	ck_assert(d->samples[0]->log_psp_buf == NULL);
	ck_assert_int_eq(d->psp_w, 2);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_read_psp_missing_file) {
	ut_expect_msg("Failed to open PSP file: ut_seqio_no_such.psp.");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp9", false, alph);
	read_psp_file("ut_seqio_no_such.psp", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_width_mismatch) {
	ut_expect_msg("doesn't match initial record's W: `2'");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp10", false, alph);
	ut_read_psp("psp10", ">p1 2\n0.2 0.2 0.2 0.2 0.2\n>zz 3\n0.5\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_wrong_count) {
	ut_expect_msg("Is: 2 but should be: 5.");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp11", false, alph);
	ut_read_psp("psp11", ">p1 2\n0.5 0.5\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_negative_value) {
	ut_expect_msg("Illegal value (-0.100000) in PSP record p1 at position 2.");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp12", false, alph);
	ut_read_psp("psp12", ">p1 2\n0.5 -0.1 0.1 0.1 0.1\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_value_above_one) {
	ut_expect_msg("Illegal value (1.500000) in PSP record p1 at position 1.");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp13", false, alph);
	ut_read_psp("psp13", ">p1 2\n1.5 0.1 0.1 0.1 0.1\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_sum_above_one) {
	ut_expect_msg("PSP record p1 does not sum to 0<sum<=1 (2.500000).");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp14", false, alph);
	ut_read_psp("psp14", ">p1 2\n0.5 0.5 0.5 0.5 0.5\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_all_zero) {
	ut_expect_msg("PSP record p1 does not sum to 0<sum<=1 (0.000000).");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp15", false, alph);
	ut_read_psp("psp15", ">p1 2\n0 0 0 0 0\n", d, false, false, Oops);
}
END_TEST

START_TEST(test_read_psp_bad_width) {
	ut_expect_msg("Error occurred in PSP record number 1.");
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("psp16", false, alph);
	ut_read_psp("psp16", ">p1 0\n0.2 0.2 0.2 0.2 0.2\n", d, false, false, Oops);
}
END_TEST

/* ---- psp_renormalize and add_psp_to_log_not_o ---- */

/* OOPS file 0.1 0.2 0.3 0.2 0.2 (W=3) at new width 3 (not larger than W): the
 * first L-w+1 = 3 priors .1 .2 .3 are rescaled to sum 1 (sum .6), and the
 * remaining positions get log(0). */
START_TEST(test_psp_renormalize_same_width) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn1", false, alph);
	ut_read_psp("rn1", ">p1 3\n0.1 0.2 0.3 0.2 0.2\n", d, false, false, Oops);
	psp_renormalize(d, 3, false, Oops);
	SAMPLE *s = d->samples[0];
	ck_assert_int_eq(d->log_psp_w, 3);
	NEAR(s->log_psp[1], log(0.1 / 0.6));
	NEAR(s->log_psp[2], log(0.2 / 0.6));
	NEAR(s->log_psp[3], log(0.3 / 0.6));
	NEAR(s->max_log_psp, log(0.5));
	ck_assert(s->log_psp[4] < -400);
	ck_assert(s->log_psp[5] < -400);
	ck_assert(s->log_psp[0] < -400);	/* OOPS: P(no site) = 0 */
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* ZOOPS: P(no site) .2 is kept as log_psp[0] and the sites sum to 1 - .2.
 * File .1 .2 .2 .2 .1 (W=3), new width 3: sites .1 .2 .2 sum .5, factor .8/.5. */
START_TEST(test_psp_renormalize_zoops_no_site) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn2", false, alph);
	ut_read_psp("rn2", ">p1 3\n0.1 0.2 0.2 0.2 0.1\n", d, false, false, Zoops);
	psp_renormalize(d, 3, false, Zoops);
	SAMPLE *s = d->samples[0];
	NEAR(s->log_psp[0], log(0.2));
	NEAR(s->log_psp[1], log(0.16));
	NEAR(s->log_psp[2], log(0.32));
	NEAR(s->log_psp[3], log(0.32));
	NEAR(exp(s->log_psp[0]) + exp(s->log_psp[1]) + exp(s->log_psp[2]) + exp(s->log_psp[3]), 1.0);
	NEAR(s->max_log_psp, log(0.32));
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* File width 2, new width 3: site j gets the geometric mean of the width-2
 * priors it contains (starts j and j+1): sqrt(p_j p_{j+1}) for j = 1..3, then
 * the three values are rescaled to sum to 1. File .1 .2 .3 .2 .2 (OOPS). */
START_TEST(test_psp_renormalize_wider_geometric_mean) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn3", false, alph);
	ut_read_psp("rn3", ">p1 2\n0.1 0.2 0.3 0.2 0.2\n", d, false, false, Oops);
	psp_renormalize(d, 3, false, Oops);
	SAMPLE *s = d->samples[0];
	double g1 = sqrt(0.1 * 0.2), g2 = sqrt(0.2 * 0.3), g3 = sqrt(0.3 * 0.2);
	double sum = g1 + g2 + g3;
	NEAR(s->log_psp[1], log(g1 / sum));
	NEAR(s->log_psp[2], log(g2 / sum));
	NEAR(s->log_psp[3], log(g3 / sum));
	NEAR(s->max_log_psp, log(g2 / sum));
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Same width as the last call: nothing is recomputed. */
START_TEST(test_psp_renormalize_cached_width) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn4", false, alph);
	ut_read_psp("rn4", ">p1 3\n0.1 0.2 0.3 0.2 0.2\n", d, false, false, Oops);
	psp_renormalize(d, 3, false, Oops);
	d->samples[0]->log_psp[1] = 12345.0;
	psp_renormalize(d, 3, false, Oops);
	NEAR(d->samples[0]->log_psp[1], 12345.0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* A sequence shorter than the motif keeps whatever log_psp it had. */
START_TEST(test_psp_renormalize_sequence_too_short) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn5", false, alph);
	ut_read_psp("rn5", ">p1 3\n0.1 0.2 0.3 0.2 0.2\n", d, false, false, Oops);
	d->samples[0]->log_psp[1] = 777.0;
	psp_renormalize(d, 6, false, Oops);
	NEAR(d->samples[0]->log_psp[1], 777.0);
	ck_assert_int_eq(d->log_psp_w, 6);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* No PSP record: uniform prior over the possible sites. Sequences ACGTA (5) and
 * ACGT (4) at width 2: 4 and 3 sites; both strands double the count. */
START_TEST(test_psp_renormalize_uniform) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("rn6", ">u1\nACGTA\n>u2\nACGT\n", alph, false, false);
	int i;
	for (i = 0; i < 2; i++) ut_alloc_log_psp(d->samples[i], false);
	psp_renormalize(d, 2, false, Zoops);
	SAMPLE *s = d->samples[1];
	NEAR(s->log_psp[1], log(1.0 / 3));
	NEAR(s->log_psp[3], log(1.0 / 3));
	ck_assert(s->log_psp[4] < -400);
	ck_assert(s->log_psp[0] < -400);
	NEAR(s->max_log_psp, log(1.0 / 3));
	NEAR(d->samples[0]->log_psp[4], log(1.0 / 4));
	ck_assert(d->samples[0]->log_psp[5] < -400);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

START_TEST(test_psp_renormalize_uniform_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_read("rn7", ">u2\nACGT\n", alph, true, false);
	ut_alloc_log_psp(d->samples[0], true);
	psp_renormalize(d, 2, true, Oops);
	SAMPLE *s = d->samples[0];
	int j;
	for (j = 1; j <= 3; j++) {
		NEAR(s->log_psp[j], log(1.0 / 6));
		NEAR(s->log_psp[-j], log(1.0 / 6));
	}
	ck_assert(s->log_psp[4] < -400);
	ck_assert(s->log_psp[-4] < -400);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Both strands, ZOOPS, file .1 .2 .2 .2 .1 gives +-j = p_j/2, P0 = .2. At width 3
 * the sites .05 .1 .1 on each strand sum to .5; scale (1-.2)/.5 = 1.6. */
START_TEST(test_psp_renormalize_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("rn8", true, alph);
	ut_read_psp("rn8", ">p1 3\n0.1 0.2 0.2 0.2 0.1\n", d, false, true, Zoops);
	psp_renormalize(d, 3, true, Zoops);
	SAMPLE *s = d->samples[0];
	double want[] = {0, 0.08, 0.16, 0.16};
	int j;
	for (j = 1; j <= 3; j++) {
		NEAR(s->log_psp[j], log(want[j]));
		NEAR(s->log_psp[-j], log(want[j]));
	}
	NEAR(s->log_psp[0], log(0.2));
	NEAR(s->max_log_psp, log(0.16));
	ck_assert(s->log_psp[4] < -400);
	ck_assert(s->log_psp[-5] < -400);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* log_not_o[j] = INT_LOG(not_o[j]) + int(1e6 * (log_psp[j+1] - max_log_psp)).
 * The scaling constant 1e6 is restated from add_psp_to_log_not_o.
 * File .1 .2 .3 .2 .2 (OOPS), width 3: priors .1 .2 .3 over starts 0..2, max .3. */
START_TEST(test_add_psp_to_log_not_o) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("lo1", false, alph);
	ut_read_psp("lo1", ">p1 3\n0.1 0.2 0.3 0.2 0.2\n", d, false, false, Oops);
	SAMPLE *s = d->samples[0];
	int j;
	for (j = 0; j < 5; j++) s->not_o[j] = 1.0;
	s->not_o[1] = 0.5;
	add_psp_to_log_not_o(d, 3, false, Oops);
	ck_assert_int_eq(d->log_psp_w, 3);
	int want0 = (int)(1e6 * log(0.1 / 0.3));
	int want1 = (int)(1e6 * log(0.5)) + (int)(1e6 * log(0.2 / 0.3));
	ck_assert_int_le(abs(s->log_not_o[0] - want0), 1);
	ck_assert_int_le(abs(s->log_not_o[1] - want1), 2);
	ck_assert_int_eq(s->log_not_o[2], 0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* Both strands: the PSP is symmetric, so the same scaled values appear. */
START_TEST(test_add_psp_to_log_not_o_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *d = ut_psp_dataset("lo2", true, alph);
	ut_read_psp("lo2", ">p1 3\n0.1 0.2 0.2 0.2 0.1\n", d, false, true, Zoops);
	SAMPLE *s = d->samples[0];
	int j;
	for (j = 0; j < 5; j++) s->not_o[j] = 1.0;
	add_psp_to_log_not_o(d, 3, true, Zoops);
	ck_assert_int_le(abs(s->log_not_o[0] - (int)(1e6 * log(0.5))), 1);
	ck_assert_int_eq(s->log_not_o[1], 0);
	ck_assert_int_eq(s->log_not_o[2], 0);
	ut_free_dataset(d);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* string-builder.c                                                    */
/* ------------------------------------------------------------------ */

START_TEST(test_str_create_destroy) {
	STR_T *b = str_create(0);
	ck_assert_int_eq((int)str_len(b), 0);
	ck_assert_str_eq(str_internal(b), "");
	ck_assert(str_destroy(b, 0) == NULL);
	b = str_create(16);
	str_append2(b, "kept");
	char *s = str_destroy(b, 1);
	ck_assert_str_eq(s, "kept");
	free(s);
}
END_TEST

START_TEST(test_str_append) {
	STR_T *b = str_create(0);
	str_append(b, "hello", 5);
	str_append2(b, " world");
	ck_assert_str_eq(str_internal(b), "hello world");
	ck_assert_int_eq((int)str_len(b), 11);
	/* only the first len characters are taken, and a shorter string stops early */
	str_append(b, "abcdef", 3);
	ck_assert_str_eq(str_internal(b), "hello worldabc");
	str_append(b, "xy", 10);
	ck_assert_str_eq(str_internal(b), "hello worldabcxy");
	ck_assert_int_eq((int)str_len(b), 16);
	str_destroy(b, 0);
}
END_TEST

/* Growth from a tiny capacity keeps the content. */
START_TEST(test_str_append_grows) {
	STR_T *b = str_create(1);
	int i;
	for (i = 0; i < 500; i++) str_append2(b, "ab");
	ck_assert_int_eq((int)str_len(b), 1000);
	ck_assert_int_eq(str_char(b, 0), 'a');
	ck_assert_int_eq(str_char(b, 999), 'b');
	ck_assert_int_eq(str_char(b, -1), 'b');
	ck_assert_int_eq(str_char(b, -1000), 'a');
	ck_assert_int_eq((int)strlen(str_internal(b)), 1000);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_appendf) {
	STR_T *b = str_create(2);
	str_appendf(b, "%d-%s", 42, "x");
	ck_assert_str_eq(str_internal(b), "42-x");
	str_appendf(b, "[%5.2f]", 3.14159);
	ck_assert_str_eq(str_internal(b), "42-x[ 3.14]");
	/* a result much larger than the capacity */
	str_appendf(b, "%0100d", 7);
	ck_assert_int_eq((int)str_len(b), 11 + 100);
	ck_assert_int_eq(str_char(b, -1), '7');
	str_destroy(b, 0);
}
END_TEST

static void ut_vappend(STR_T *b, const char *fmt, ...) {
	va_list ap;
	va_start(ap, fmt);
	str_vappendf(b, fmt, ap);
	va_end(ap);
}

START_TEST(test_str_vappendf) {
	STR_T *b = str_create(0);
	ut_vappend(b, "%s=%d;", "k", 5);
	ut_vappend(b, "%c", 'z');
	ck_assert_str_eq(str_internal(b), "k=5;z");
	str_destroy(b, 0);
}
END_TEST

/* U+00E9 is C3 A9, U+20AC is E2 82 AC, U+1F600 is F0 9F 98 80 in UTF-8. */
START_TEST(test_str_append_code) {
	STR_T *b = str_create(0);
	str_append_code(b, 0x41);
	str_append_code(b, 0xE9);
	str_append_code(b, 0x20AC);
	str_append_code(b, 0x1F600);
	ck_assert_int_eq((int)str_len(b), 1 + 2 + 3 + 4);
	ck_assert(memcmp(str_internal(b), "A\xC3\xA9\xE2\x82\xAC\xF0\x9F\x98\x80", 10) == 0);
	ck_assert_int_eq(str_code(b, 0), 0x41);
	ck_assert_int_eq(str_code(b, 1), 0xE9);
	ck_assert_int_eq(str_code(b, 3), 0x20AC);
	ck_assert_int_eq(str_code(b, 6), 0x1F600);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_insert_functions) {
	STR_T *b = str_create(0);
	str_append2(b, "abc");
	str_insert2(b, 1, "XX");
	ck_assert_str_eq(str_internal(b), "aXXbc");
	str_insert(b, 0, "12345", 2);
	ck_assert_str_eq(str_internal(b), "12aXXbc");
	str_insertf(b, 2, "%d", 77);
	ck_assert_str_eq(str_internal(b), "1277aXXbc");
	str_insert_code(b, 0, 0xE9);
	ck_assert_int_eq((int)str_len(b), 2 + 9);
	ck_assert_int_eq(str_code(b, 0), 0xE9);
	str_destroy(b, 0);
}
END_TEST

static void ut_vinsert(STR_T *b, int off, const char *fmt, ...) {
	va_list ap;
	va_start(ap, fmt);
	str_vinsertf(b, off, fmt, ap);
	va_end(ap);
}

START_TEST(test_str_vinsertf) {
	STR_T *b = str_create(0);
	str_append2(b, "ad");
	ut_vinsert(b, 1, "%s%s", "b", "c");
	ck_assert_str_eq(str_internal(b), "abcd");
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_replace) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	str_replace(b, 1, 3, "XYZ", 3);		/* grow */
	ck_assert_str_eq(str_internal(b), "aXYZdef");
	str_replace2(b, 1, 5, "-");		/* shrink */
	ck_assert_str_eq(str_internal(b), "a-ef");
	str_replace(b, 0, 1, "QQ", 1);		/* same size */
	ck_assert_str_eq(str_internal(b), "Q-ef");
	str_replace2(b, 4, 4, "!");		/* insert at the end */
	ck_assert_str_eq(str_internal(b), "Q-ef!");
	ck_assert_int_eq((int)str_len(b), 5);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_replacef_setf) {
	STR_T *b = str_create(0);
	str_append2(b, "abc");
	str_replacef(b, 0, 1, "%c%c", 'x', 'y');
	ck_assert_str_eq(str_internal(b), "xybc");
	str_setf(b, "%s=%d", "k", 5);
	ck_assert_str_eq(str_internal(b), "k=5");
	str_replacef(b, 0, 3, "%s", "");
	ck_assert_str_eq(str_internal(b), "");
	str_destroy(b, 0);
}
END_TEST

static void ut_vreplace(STR_T *b, int s, int e, const char *fmt, ...) {
	va_list ap;
	va_start(ap, fmt);
	str_vreplacef(b, s, e, fmt, ap);
	va_end(ap);
}

static void ut_vset(STR_T *b, const char *fmt, ...) {
	va_list ap;
	va_start(ap, fmt);
	str_vsetf(b, fmt, ap);
	va_end(ap);
}

START_TEST(test_str_vreplacef_vsetf) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	ut_vreplace(b, 2, 4, "[%d]", 10);
	ck_assert_str_eq(str_internal(b), "ab[10]ef");
	ut_vset(b, "%s%s", "new", "er");
	ck_assert_str_eq(str_internal(b), "newer");
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_set) {
	STR_T *b = str_create(0);
	str_append2(b, "something long");
	str_set(b, "new", 3);
	ck_assert_str_eq(str_internal(b), "new");
	str_set(b, "ab", 10);	/* stops at the terminator */
	ck_assert_str_eq(str_internal(b), "ab");
	ck_assert_int_eq((int)str_len(b), 2);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_delete) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	str_delete(b, 1, 3);
	ck_assert_str_eq(str_internal(b), "adef");
	str_delete(b, 0, 4);
	ck_assert_str_eq(str_internal(b), "");
	ck_assert_int_eq((int)str_len(b), 0);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_truncate_clear) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	str_truncate(b, 4);
	ck_assert_str_eq(str_internal(b), "abcd");
	str_truncate(b, 10);	/* longer than the string: no change */
	ck_assert_str_eq(str_internal(b), "abcd");
	str_truncate(b, -1);	/* negative: drop that many from the end */
	ck_assert_str_eq(str_internal(b), "abc");
	str_truncate(b, -100);
	ck_assert_str_eq(str_internal(b), "");
	str_append2(b, "xyz");
	str_clear(b);
	ck_assert_int_eq((int)str_len(b), 0);
	ck_assert_str_eq(str_internal(b), "");
	str_destroy(b, 0);
}
END_TEST

/* A large string shrunk to a few characters still reads back correctly and can regrow. */
START_TEST(test_str_shrink_then_grow) {
	STR_T *b = str_create(4);
	int i;
	for (i = 0; i < 1000; i++) str_append2(b, "q");
	str_truncate(b, 3);
	ck_assert_str_eq(str_internal(b), "qqq");
	str_append2(b, "end");
	ck_assert_str_eq(str_internal(b), "qqqend");
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_char) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	ck_assert_int_eq(str_char(b, 0), 'a');
	ck_assert_int_eq(str_char(b, 5), 'f');
	ck_assert_int_eq(str_char(b, -1), 'f');
	ck_assert_int_eq(str_char(b, -6), 'a');
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_copy_subcopy) {
	STR_T *b = str_create(0);
	str_append2(b, "abcdef");
	char *c = str_copy(b);
	char *sub = str_subcopy(b, 1, 4);
	char *none = str_subcopy(b, 3, 3);
	ck_assert_str_eq(c, "abcdef");
	ck_assert_str_eq(sub, "bcd");
	ck_assert_str_eq(none, "");
	free(c); free(sub); free(none);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_compare) {
	STR_T *b = str_create(0);
	str_append2(b, "Hello");
	ck_assert_int_eq(str_cmp(b, "Hello"), 0);
	ck_assert_int_lt(str_cmp(b, "Help"), 0);
	ck_assert_int_gt(str_cmp(b, "Hell"), 0);
	ck_assert_int_ne(str_cmp(b, "hello"), 0);
	ck_assert_int_eq(str_casecmp(b, "hELLO"), 0);
	ck_assert_int_eq(str_ncmp(b, "Help", 3), 0);
	ck_assert_int_ne(str_ncmp(b, "Help", 4), 0);
	ck_assert_int_eq(str_ncasecmp(b, "HELP", 3), 0);
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_fit_ensure) {
	STR_T *b = str_create(64);
	str_append2(b, "abc");
	str_fit(b);
	ck_assert_str_eq(str_internal(b), "abc");
	str_append2(b, "defghijkl");
	ck_assert_str_eq(str_internal(b), "abcdefghijkl");
	str_ensure(b, 200);
	ck_assert_str_eq(str_internal(b), "abcdefghijkl");
	ck_assert_int_eq((int)str_len(b), 12);
	str_truncate(b, 1);
	ck_assert_str_eq(str_internal(b), "a");
	str_destroy(b, 0);
}
END_TEST

START_TEST(test_str_append_path) {
	STR_T *b = str_create(0);
	str_append_path(b, 3, "a", "b/", "c");
	ck_assert_str_eq(str_internal(b), "a/b/c");
	str_clear(b);
	str_append_path(b, 2, "x/", "y/");		/* trailing slash of the last is dropped */
	ck_assert_str_eq(str_internal(b), "x/y");
	str_clear(b);
	str_append_path(b, 1, "/");			/* a lone root stays */
	ck_assert_str_eq(str_internal(b), "/");
	str_clear(b);
	str_append_path(b, 2, "/", "tmp");
	ck_assert_str_eq(str_internal(b), "/tmp");
	str_clear(b);
	str_append_path(b, 3, "a", "", "b");		/* an empty middle segment is skipped */
	ck_assert_str_eq(str_internal(b), "a/b");
	str_destroy(b, 0);
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_seqio_psp_suite(void) {
	Suite *s = suite_create("seqio_psp");
	TCase *tc;

	tc = tcase_create("seq");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_seq_getters);
	tcase_add_test(tc, test_seq_truncation);
	tcase_add_test(tc, test_seq_null_fields);
	suite_add_tcase(s, tc);

	tc = tcase_create("read_sequence");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_read_sequence_fasta);
	tcase_add_test(tc, test_read_sequence_crlf_and_eof);
	tcase_add_test(tc, test_read_sequence_swissprot);
	tcase_add_test(tc, test_read_sequence_illegal_char);
	tcase_add_test(tc, test_read_sequence_long_description);
	tcase_add_exit_test(tc, test_read_sequence_bad_swissprot_terminator, 1);
	suite_add_tcase(s, tc);

	tc = tcase_create("read_seq_file");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_read_seq_file_basic_both_strands);
	tcase_add_test(tc, test_read_seq_file_single_strand);
	tcase_add_test(tc, test_read_seq_file_ambiguous);
	tcase_add_test(tc, test_read_seq_file_weights);
	tcase_add_test(tc, test_set_database_freq_and_entropy_recompute);
	tcase_add_test(tc, test_read_seq_file_duplicates_skipped);
	tcase_add_test(tc, test_read_seq_file_duplicates_kept);
	tcase_add_exit_test(tc, test_read_seq_file_missing_file, 1);
	tcase_add_exit_test(tc, test_read_seq_file_no_sequences, 1);
	tcase_add_exit_test(tc, test_read_seq_file_zero_length, 1);
	tcase_add_exit_test(tc, test_read_seq_file_bad_weight, 1);
	tcase_add_test(tc, test_create_dataset_from_momo);
	tcase_add_test(tc, test_shuffle_dataset_order_both_strands);
	tcase_add_test(tc, test_shuffle_dataset_order_single_strand);
	tcase_add_test(tc, test_shuffle_dataset_order_is_permutation);
	tcase_add_test(tc, test_compare_samples_by_res);
	tcase_add_test(tc, test_compare_samples_by_res_single_strand);
	tcase_add_test(tc, test_add_control_samples);
	tcase_add_test(tc, test_shuffle_dataset_letters_kmer);
	tcase_add_test(tc, test_shuffle_dataset_letters_kmer1);
	tcase_add_test(tc, test_shuffle_dataset_letters_kmer0);
	tcase_add_test(tc, test_shuffle_dataset_letters_revcomp);
	tcase_add_test(tc, test_shuffle_dataset_letters_revcomp_keeps_smaller);
	suite_add_tcase(s, tc);

	tc = tcase_create("ushuffle");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_permutec_fixed_rand);
	tcase_add_test(tc, test_ushuffle_preserves_kmers);
	tcase_add_test(tc, test_ushuffle1_ushuffle2_repeated);
	tcase_add_test(tc, test_ushuffle_homopolymer);
	tcase_add_test(tc, test_ushuffle_k_at_least_length);
	tcase_add_test(tc, test_ushuffle_k1_permutation);
	suite_add_tcase(s, tc);

	tc = tcase_create("prior");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_alloc_free_priorlib);
	tcase_add_test(tc, test_read_priorlib_unscaled);
	tcase_add_test(tc, test_read_priorlib_scaled);
	tcase_add_test(tc, test_read_priorlib_header_only);
	tcase_add_test(tc, test_read_priorlib_custom_alphabet);
	tcase_add_exit_test(tc, test_read_priorlib_missing_file, 1);
	tcase_add_exit_test(tc, test_read_priorlib_wrong_header, 1);
	tcase_add_test(tc, test_logpygaj_uniform_dirichlet);
	tcase_add_test(tc, test_logpygaj_dirichlet_closed_form);
	tcase_add_exit_test(tc, test_logpygaj_zero_alpha_dies, 1);
	tcase_add_test(tc, test_logpajgy_posterior);
	tcase_add_test(tc, test_mixture_regularizer);
	tcase_add_test(tc, test_mixture_regularizer_single_component);
	suite_add_tcase(s, tc);

	tc = tcase_create("psp");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_read_psp_oops_single_strand);
	tcase_add_test(tc, test_read_psp_zoops_single_strand);
	tcase_add_test(tc, test_read_psp_oops_rescales);
	tcase_add_test(tc, test_read_psp_zoops_meme_both_strands);
	tcase_add_test(tc, test_read_psp_oops_meme_both_strands);
	tcase_add_test(tc, test_read_psp_double_stranded_symmetrized);
	tcase_add_test(tc, test_read_psp_double_stranded_asymmetric_ends);
	tcase_add_test(tc, test_read_psp_unknown_id);
	tcase_add_exit_test(tc, test_read_psp_missing_file, 1);
	tcase_add_exit_test(tc, test_read_psp_width_mismatch, 1);
	tcase_add_exit_test(tc, test_read_psp_wrong_count, 1);
	tcase_add_exit_test(tc, test_read_psp_negative_value, 1);
	tcase_add_exit_test(tc, test_read_psp_value_above_one, 1);
	tcase_add_exit_test(tc, test_read_psp_sum_above_one, 1);
	tcase_add_exit_test(tc, test_read_psp_all_zero, 1);
	tcase_add_exit_test(tc, test_read_psp_bad_width, 1);
	tcase_add_test(tc, test_psp_renormalize_same_width);
	tcase_add_test(tc, test_psp_renormalize_zoops_no_site);
	tcase_add_test(tc, test_psp_renormalize_wider_geometric_mean);
	tcase_add_test(tc, test_psp_renormalize_cached_width);
	tcase_add_test(tc, test_psp_renormalize_sequence_too_short);
	tcase_add_test(tc, test_psp_renormalize_uniform);
	tcase_add_test(tc, test_psp_renormalize_uniform_both_strands);
	tcase_add_test(tc, test_psp_renormalize_both_strands);
	tcase_add_test(tc, test_add_psp_to_log_not_o);
	tcase_add_test(tc, test_add_psp_to_log_not_o_both_strands);
	suite_add_tcase(s, tc);

	tc = tcase_create("string_builder");
	tcase_add_unchecked_fixture(tc, NULL, ut_cleanup_files);
	tcase_add_test(tc, test_str_create_destroy);
	tcase_add_test(tc, test_str_append);
	tcase_add_test(tc, test_str_append_grows);
	tcase_add_test(tc, test_str_appendf);
	tcase_add_test(tc, test_str_vappendf);
	tcase_add_test(tc, test_str_append_code);
	tcase_add_test(tc, test_str_insert_functions);
	tcase_add_test(tc, test_str_vinsertf);
	tcase_add_test(tc, test_str_replace);
	tcase_add_test(tc, test_str_replacef_setf);
	tcase_add_test(tc, test_str_vreplacef_vsetf);
	tcase_add_test(tc, test_str_set);
	tcase_add_test(tc, test_str_delete);
	tcase_add_test(tc, test_str_truncate_clear);
	tcase_add_test(tc, test_str_shrink_then_grow);
	tcase_add_test(tc, test_str_char);
	tcase_add_test(tc, test_str_copy_subcopy);
	tcase_add_test(tc, test_str_compare);
	tcase_add_test(tc, test_str_fit_ensure);
	tcase_add_test(tc, test_str_append_path);
	suite_add_tcase(s, tc);

	return s;
}

/* Each test runs in its own process: the sequence-name hash table and the
 * ushuffle state are program-wide. */
static void ut_remove_dir(const char *dir) {
	DIR *d = opendir(dir);
	struct dirent *e;
	char path[2048];
	if (d != NULL) {
		while ((e = readdir(d)) != NULL) {
			if (strcmp(e->d_name, ".") == 0 || strcmp(e->d_name, "..") == 0) continue;
			snprintf(path, sizeof(path), "%s/%s", dir, e->d_name);
			remove(path);
		}
		closedir(d);
	}
	rmdir(dir);
}

/* The tests write and read files by relative name: run them in a private
 * directory under TMPDIR (default /tmp), removed at the end. */
int main(void) {
	char dir[1024];
	const char *tmp = getenv("TMPDIR");
	if (tmp == NULL || *tmp == '\0') tmp = "/tmp";
	snprintf(dir, sizeof(dir), "%s/meme_ut_seqio_psp.XXXXXX", tmp);
	if (mkdtemp(dir) == NULL) { perror("mkdtemp"); return 2; }
	if (chdir(dir) != 0) { perror("chdir"); return 2; }
	SRunner *sr = srunner_create(make_seqio_psp_suite());
	srunner_set_fork_status(sr, CK_FORK);
	srunner_run_all(sr, CK_NORMAL);
	int nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	if (chdir("/") == 0) ut_remove_dir(dir);
	return nfail ? 1 : 0;
}
