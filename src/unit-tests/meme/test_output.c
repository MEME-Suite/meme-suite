/* Part output: display.c ceqlogo.c eps2png.c mast-util.c xml-out.c */
/* gnu99 would emit external definitions of the mtwist.h inline functions */
#define MT_GENERATE_CODE_IN_HEADER 0
#include <dirent.h>
#include <limits.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include "meme-ut.h"
#include "meme.h"
#include "display.h"
#include "em.h"
#include "mast.h"
#include "logodds.h"
#include "ceqlogo.h"
#include "eps2png.h"
#include "xml-out.h"
#include "alphabet.h"
#include "string-builder.h"
#include "motif.h"
#include "matrix.h"
#include "array.h"

/* Not declared in any header. */
extern char* replace_xml_chars(char *input, char *buffer, int buffer_size, int replace_quote, int *extra);
extern char* replace_xml_chars2(char *input, char **expandable_buffer, int *buffer_size, int offset, int replace_quote);
extern void get_aligned_sequence_parts(ALPH_T *alph, int motif_start,
	int motif_width, bool ic, int lseq, char *seq, char *pre, char *site, char *post);

#define NINT_(x) ((int)((x) + 0.5))

/* ------------------------------------------------------------------ */
/* helpers                                                             */
/* ------------------------------------------------------------------ */

/* Repository root, from __FILE__ (<root>/src/unit-tests/meme/test_output.c). */
static const char *ut_root(void) {
	static char root[PATH_MAX];
	int i;
	if (root[0]) return root;
	if (realpath(__FILE__, root) == NULL) {
		strncpy(root, __FILE__, sizeof(root) - 1);
		root[sizeof(root) - 1] = '\0';
	}
	for (i = 0; i < 4; i++) {
		char *slash = strrchr(root, '/');
		if (slash == NULL) { strcpy(root, "."); break; }
		*slash = '\0';
	}
	return root;
}

/* For exit tests: send stderr to a file and, when the child exits, turn the
 * exit status into 97 unless stderr holds the expected message. */
static const char *expect_msg;
static int expect_fd = -1;
static void expect_stderr_check(void) {
	char buf[4096];
	ssize_t n;
	fflush(stderr);
	n = pread(expect_fd, buf, sizeof(buf) - 1, 0);
	if (n < 0) n = 0;
	buf[n] = '\0';
	if (strstr(buf, expect_msg) == NULL) _exit(97);
}
static void expect_stderr(const char *msg) {
	FILE *t = tmpfile();
	expect_msg = msg;
	expect_fd = dup(fileno(t));
	dup2(expect_fd, 2);
	atexit(expect_stderr_check);
}

/* Whole contents of a stream as a malloc'd string. */
static char *slurp(FILE *f) {
	long n;
	char *buf;
	fflush(f);
	fseek(f, 0, SEEK_END);
	n = ftell(f);
	rewind(f);
	buf = malloc(n + 1);
	ck_assert(fread(buf, 1, n, f) == (size_t)n);
	buf[n] = '\0';
	return buf;
}

static char *slurp_path(const char *path) {
	FILE *f = fopen(path, "r");
	char *s;
	ck_assert_msg(f != NULL, "cannot open %s", path);
	s = slurp(f);
	fclose(f);
	return s;
}

static void write_text(const char *path, const char *text) {
	FILE *f = fopen(path, "w");
	ck_assert_msg(f != NULL, "cannot write %s", path);
	fputs(text, f);
	fclose(f);
}

static int exists(const char *path) {
	struct stat st;
	return stat(path, &st) == 0;
}

/* Failure messages stay short: check limits their length. */
#define ASSERT_HAS(hay, needle) \
	ck_assert_msg(strstr((hay), (needle)) != NULL, "missing [%.150s]", (needle))
#define ASSERT_LACKS(hay, needle) \
	ck_assert_msg(strstr((hay), (needle)) == NULL, "unexpected [%.150s]", (needle))

static int count_of(const char *hay, const char *needle) {
	int n = 0;
	size_t len = strlen(needle);
	const char *p = hay;
	while ((p = strstr(p, needle)) != NULL) { n++; p += len; }
	return n;
}

/* Start of the line after the first line that contains needle (NULL if none). */
static const char *after_line(const char *hay, const char *needle) {
	const char *p = strstr(hay, needle);
	if (!p) return NULL;
	p = strchr(p, '\n');
	return p ? p + 1 : NULL;
}

/* Copy of the line that contains needle at its start or inside. */
static void line_of(const char *hay, const char *needle, char *out, size_t n) {
	const char *p = strstr(hay, needle), *s, *e;
	ck_assert_msg(p != NULL, "missing [%.150s]", needle);
	s = p;
	while (s > hay && s[-1] != '\n') s--;
	e = strchr(p, '\n');
	if (!e) e = p + strlen(p);
	snprintf(out, n, "%.*s", (int)(e - s), s);
}

/* Redirect stdout into a temporary file (print_zij and print_wij write to stdout). */
static int saved_fd;
static FILE *cap_f;
static void cap_begin(void) {
	fflush(stdout);
	cap_f = tmpfile();
	ck_assert(cap_f != NULL);
	saved_fd = dup(1);
	dup2(fileno(cap_f), 1);
}
static char *cap_end(void) {
	char *s;
	fflush(stdout);
	dup2(saved_fd, 1);
	close(saved_fd);
	s = slurp(cap_f);
	fclose(cap_f);
	return s;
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

static char tmpdir_path[256];
static void tmpdir_make(void) {
	const char *base = getenv("MEMEUT_ROOT");
	if (!base) base = getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp";
	snprintf(tmpdir_path, sizeof(tmpdir_path), "%s/memeut-out-XXXXXX", base);
	if (!mkdtemp(tmpdir_path)) ck_abort_msg("mkdtemp failed");
}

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

static char comp_(char c) {
	return c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
}

static void revcomp_(const char *in, int n, char *out) {
	int i;
	for (i = 0; i < n; i++) out[i] = comp_(in[n - 1 - i]);
	out[n] = '\0';
}

/* ------------------------------------------------------------------ */
/* xml-out.c: xmlify                                                   */
/* ------------------------------------------------------------------ */

static char *xml_(const char *in, bool quote) {
	STR_T *b = str_create(4);
	char *r = strdup(xmlify(in, b, quote));
	str_destroy(b, false);
	return r;
}

#define ASSERT_XML(in, quote, want) do { \
	char *r_ = xml_((in), (quote)); \
	ck_assert_str_eq(r_, (want)); \
	free(r_); \
} while (0)

START_TEST(test_xmlify_escapes_markup) {
	ASSERT_XML("a&b<c>d", false, "a&amp;b&lt;c&gt;d");
	ASSERT_XML("plain text 123", false, "plain text 123");
	ASSERT_XML("", false, "");
	ASSERT_XML("&&", true, "&amp;&amp;");
}
END_TEST

START_TEST(test_xmlify_quote_and_whitespace_flag) {
	ASSERT_XML("say \"hi\"", false, "say \"hi\"");
	ASSERT_XML("say \"hi\"", true, "say &quot;hi&quot;");
	ASSERT_XML("a\tb\nc\rd", false, "a\tb\nc\rd");
	ASSERT_XML("a\tb\nc\rd", true, "a&#9;b&#10;c&#13;d");
}
END_TEST

/* Valid multibyte letters are copied back out unchanged: U+00E9, U+20AC, U+1F600. */
START_TEST(test_xmlify_utf8_roundtrip) {
	ASSERT_XML("caf\xC3\xA9", false, "caf\xC3\xA9");
	ASSERT_XML("\xE2\x82\xAC 5", true, "\xE2\x82\xAC 5");
	ASSERT_XML("x\xF0\x9F\x98\x80y", false, "x\xF0\x9F\x98\x80y");
	ASSERT_XML("<\xC3\xA9>", false, "&lt;\xC3\xA9&gt;");
}
END_TEST

/* Characters outside the XML 1.0 character set are dropped. */
START_TEST(test_xmlify_drops_invalid_xml_characters) {
	ASSERT_XML("a\x01\x1f\x7f" "b", false, "ab");
	ASSERT_XML("a\xC2\x80" "b", false, "ab");		/* U+0080 */
	ASSERT_XML("a\xC2\x9F" "b", false, "ab");		/* U+009F */
	ASSERT_XML("a\xC2\x85" "b", false, "a\xC2\x85" "b");	/* U+0085 is allowed */
	ASSERT_XML("a\xC2\xA0" "b", false, "a\xC2\xA0" "b");	/* U+00A0 */
	ASSERT_XML("a\xED\x9F\xBF" "b", false, "a\xED\x9F\xBF" "b");	/* U+D7FF */
	ASSERT_XML("a\xED\xA0\x80" "b", false, "ab");		/* U+D800, a surrogate */
	ASSERT_XML("a\xEE\x80\x80" "b", false, "a\xEE\x80\x80" "b");	/* U+E000 */
	ASSERT_XML("a\xEF\xBF\xBD" "b", false, "a\xEF\xBF\xBD" "b");	/* U+FFFD */
	ASSERT_XML("a\xEF\xBF\xBE" "b", false, "ab");		/* U+FFFE */
	ASSERT_XML("a\xF0\x90\x80\x80" "b", false, "a\xF0\x90\x80\x80" "b");	/* U+10000 */
	ASSERT_XML("a\xF4\x90\x80\x80" "b", false, "ab");	/* U+110000 */
}
END_TEST

/* Five and six byte forms are read as one codepoint (beyond U+10FFFF) and dropped. */
START_TEST(test_xmlify_long_forms_are_skipped) {
	ASSERT_XML("x\xF8\x88\x80\x80\x80y", false, "xy");
	ASSERT_XML("x\xFC\x84\x80\x80\x80\x80y", false, "xy");
}
END_TEST

/* A multibyte sequence cut off by the end of the string stops the copy. */
START_TEST(test_xmlify_truncated_multibyte_stops) {
	ASSERT_XML("ab\xC3", false, "ab");
	ASSERT_XML("ab\xE2\x82", false, "ab");
}
END_TEST

/* The buffer is cleared at the start of each call. */
START_TEST(test_xmlify_reuses_buffer) {
	STR_T *b = str_create(4);
	ck_assert_str_eq(xmlify("first&second", b, false), "first&amp;second");
	ck_assert_str_eq(xmlify("x", b, false), "x");
	ck_assert_str_eq(xmlify("", b, false), "");
	str_destroy(b, false);
}
END_TEST

/* The reader exits with status 1 on malformed UTF-8. */
START_TEST(test_xmlify_stray_continuation_byte_exits) {
	expect_stderr("The bit pattern 10xxxxxx is illegal");
	ASSERT_XML("a\x80z", false, "");
}
END_TEST
START_TEST(test_xmlify_ff_byte_exits) {
	expect_stderr("The byte 0xFF is illegal for UTF-8.");
	ASSERT_XML("a\xFFz", false, "");
}
END_TEST
START_TEST(test_xmlify_fe_byte_exits) {
	expect_stderr("The byte 0xFE is illegal for UTF-8.");
	ASSERT_XML("a\xFEz", false, "");
}
END_TEST
START_TEST(test_xmlify_bad_continuation_exits) {
	expect_stderr("Expected the bit pattern 10xxxxxx for a following byte");
	ASSERT_XML("\xC3z", false, "");
}
END_TEST
START_TEST(test_xmlify_overlong_two_byte_exits) {
	expect_stderr("uses too many bytes (2) for the codepoint (0)");
	ASSERT_XML("\xC0\x80", false, "");	/* NUL in two bytes */
}
END_TEST
START_TEST(test_xmlify_overlong_three_byte_exits) {
	expect_stderr("uses too many bytes (3) for the codepoint (47)");
	ASSERT_XML("\xE0\x80\xAF", false, "");	/* '/' in three bytes */
}
END_TEST

/* ------------------------------------------------------------------ */
/* mast-util.c                                                         */
/* ------------------------------------------------------------------ */

/* Single-letter log-odds table of a motif over A C G T N (wildcard column 0). */
static LO *make_lo(ALPH_T *alph, int imotif, int w, const int (*tab)[4]) {
	LO *lo = calloc(1, sizeof(LO));
	int i, j;
	lo->alph = alph_hold(alph);
	lo->alen = alph_size_wild(alph);
	lo->w = lo->ws = w;
	lo->imotif = imotif;
	lo->meme_name = strdup("1");
	lo->meme_id2 = strdup("");
	lo->scale = 1.0;
	lo->offset = 0.0;
	lo->logodds = alloc2(w, lo->alen);
	for (i = 0; i < w; i++) for (j = 0; j < 4; j++) lo->logodds[i][j] = tab[i][j];
	make_double_lo(&lo, 1);
	return lo;
}

static void free_lo(LO *lo) {
	destroy_log_odds(lo);
}

/* Motif ACG scores 3 per matching letter. */
static const int TAB_ACG[3][4] = {{3, 0, 0, 0}, {0, 3, 0, 0}, {0, 0, 3, 0}};
/* Width 2, matches the dinucleotide CT with 5 and 2. */
static const int TAB_CT[2][4] = {{0, 5, 0, 0}, {0, 0, 0, 2}};

static int idx_(char c) {
	return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
}

/* Reference score of a window against a table (wildcard scores 0). */
static int ref_score(const int (*tab)[4], int w, const char *win) {
	int i, s = 0;
	for (i = 0; i < w; i++) if (idx_(win[i]) < 4) s += tab[i][idx_(win[i])];
	return s;
}

START_TEST(test_score_it_forward_matches_window_sums) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	char seq[] = "TACGTACGA";
	int len = 9, j;
	SCORE **sc;
	los[0] = lo;
	sc = score_it(alph, NULL, false, los, 1, seq, len);
	for (j = 0; j <= len - 3; j++) {
		MEME_UT_ASSERT_NEAR(sc[0][j].score, ref_score(TAB_ACG, 3, seq + j), 1e-9);
		ck_assert(!sc[0][j].ic);
	}
	/* by hand: ACG at 1 and 5 score 9; TAC at 0 scores 0 + 0 + 0 */
	MEME_UT_ASSERT_NEAR(sc[0][1].score, 9, 1e-9);
	MEME_UT_ASSERT_NEAR(sc[0][5].score, 9, 1e-9);
	MEME_UT_ASSERT_NEAR(sc[0][0].score, 0, 1e-9);
	MEME_UT_ASSERT_NEAR(sc[0][2].score, 0, 1e-9);
	free_2array(sc, 1);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* Reverse-complement scoring reports, at position p, the motif scored on the
 * reverse complement of the window starting at p. */
START_TEST(test_score_it_reverse_complement) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	char seq[] = "TTCGTAACGTT";	/* CGT (rc of ACG) at 2; ACG at 6 */
	int len = (int)strlen(seq), p;
	SCORE **sc;
	los[0] = lo;
	sc = score_it(alph, NULL, true, los, 1, seq, len);
	for (p = 0; p <= len - 3; p++) {
		char win[4], rc[4];
		memcpy(win, seq + p, 3);
		win[3] = '\0';
		revcomp_(win, 3, rc);
		MEME_UT_ASSERT_NEAR(sc[0][p].score, ref_score(TAB_ACG, 3, rc), 1e-9);
		ck_assert(sc[0][p].ic);
	}
	MEME_UT_ASSERT_NEAR(sc[0][2].score, 9, 1e-9);
	MEME_UT_ASSERT_NEAR(sc[0][6].score, 0, 1e-9);
	free_2array(sc, 1);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* An even-width motif, a second motif in the same call, and a motif longer
 * than the sequence (no score array). */
START_TEST(test_score_it_two_motifs_and_short_sequence) {
	ALPH_T *alph = alph_dna();
	LO *a = make_lo(alph, 1, 3, TAB_ACG), *b = make_lo(alph, 2, 2, TAB_CT);
	LO *los[2];
	char seq[] = "ACTCT";
	SCORE **sc;
	int j;
	los[0] = a;
	los[1] = b;
	sc = score_it(alph, NULL, false, los, 2, seq, 5);
	for (j = 0; j <= 2; j++) MEME_UT_ASSERT_NEAR(sc[0][j].score, ref_score(TAB_ACG, 3, seq + j), 1e-9);
	for (j = 0; j <= 3; j++) MEME_UT_ASSERT_NEAR(sc[1][j].score, ref_score(TAB_CT, 2, seq + j), 1e-9);
	MEME_UT_ASSERT_NEAR(sc[1][1].score, 7, 1e-9);	/* CT at 1 */
	MEME_UT_ASSERT_NEAR(sc[1][3].score, 7, 1e-9);	/* CT at 3 */
	free_2array(sc, 2);
	sc = score_it(alph, NULL, false, los, 2, seq, 2);
	ck_assert(sc[0] == NULL);			/* ACG is longer than the sequence */
	ck_assert(sc[1] != NULL);
	MEME_UT_ASSERT_NEAR(sc[1][0].score, 0, 1e-9);	/* AC against CT */
	free(sc[1]);
	free(sc);
	free_lo(a);
	free_lo(b);
	alph_release(alph);
}
END_TEST

/* Ambiguity codes in the sequence score through the wildcard column (0 here). */
START_TEST(test_score_it_wildcard_letter) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	char seq[] = "ANGACG";
	SCORE **sc;
	los[0] = lo;
	sc = score_it(alph, NULL, false, los, 1, seq, 6);
	MEME_UT_ASSERT_NEAR(sc[0][0].score, 6, 1e-9);	/* A N G: A and G match, N scores 0 */
	MEME_UT_ASSERT_NEAR(sc[0][3].score, 9, 1e-9);
	free_2array(sc, 1);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

START_TEST(test_score_sequence_strand_modes) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	char seq[] = "TTCGTAACGTT";
	int len = (int)strlen(seq), p;
	SCORE **fw, **rc, **both, **un;
	los[0] = lo;
	fw = score_sequence(alph, NULL, Norc, false, seq, len, 1, los);
	rc = score_sequence(alph, NULL, Norc, true, seq, len, 1, los);
	both = score_sequence(alph, NULL, Combine, false, seq, len, 1, los);
	un = score_sequence(alph, NULL, Unstranded, false, seq, len, 1, los);
	for (p = 0; p <= len - 3; p++) {
		char win[4], r[4];
		int f, c;
		memcpy(win, seq + p, 3);
		win[3] = '\0';
		revcomp_(win, 3, r);
		f = ref_score(TAB_ACG, 3, win);
		c = ref_score(TAB_ACG, 3, r);
		MEME_UT_ASSERT_NEAR(fw[0][p].score, f, 1e-9);
		ck_assert(!fw[0][p].ic);
		MEME_UT_ASSERT_NEAR(rc[0][p].score, c, 1e-9);
		ck_assert(rc[0][p].ic);
		MEME_UT_ASSERT_NEAR(un[0][p].score, f, 1e-9);
		MEME_UT_ASSERT_NEAR(both[0][p].score, f >= c ? f : c, 1e-9);
		ck_assert_int_eq(both[0][p].ic, c > f);
	}
	free_2array(fw, 1);
	free_2array(rc, 1);
	free_2array(both, 1);
	free_2array(un, 1);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* P(product of n uniforms <= k) = k * sum_{i<n} (-ln k)^i / i!. */
START_TEST(test_qfast_closed_forms) {
	double k = 0.1, L = -log(0.1);
	MEME_UT_ASSERT_NEAR(qfast(0, 0.3), 1.0, 1e-15);
	MEME_UT_ASSERT_NEAR(qfast(5, 0.0), 0.0, 1e-15);
	MEME_UT_ASSERT_NEAR(qfast(1, 0.3), 0.3, 1e-15);
	MEME_UT_ASSERT_NEAR(qfast(2, k), k * (1 + L), 1e-12);
	MEME_UT_ASSERT_NEAR(qfast(3, k), k * (1 + L + L * L / 2), 1e-12);
	MEME_UT_ASSERT_NEAR(qfast(4, 1.0), 1.0, 1e-15);
	/* by hand: 0.1 * (1 + 2.302585) = 0.3302585 */
	MEME_UT_ASSERT_NEAR(qfast(2, 0.1), 0.3302585093, 1e-9);
	/* monotone in n for fixed k: more variables make a small product likelier */
	ck_assert(qfast(3, 0.01) > qfast(2, 0.01));
	ck_assert(qfast(2, 0.01) > qfast(1, 0.01));
}
END_TEST

static TILING make_tiling(int len, STYPE strand) {
	TILING t;
	t.hits = calloc(len, sizeof(int));
	t.pvalues = calloc(len, sizeof(double));
	t.svalues = calloc(len, sizeof(int));
	(void)strand;
	t.pv = 0;
	t.diagram = NULL;
	return t;
}

static void tiling_hit(TILING *t, int i, int m, double p, int s) {
	t->hits[i] = m;
	t->pvalues[i] = p;
	t->svalues[i] = s;
}

static void free_tiling_parts(TILING *t) {
	free(t->hits);
	free(t->pvalues);
	free(t->svalues);
}

/* Spacer lengths count the positions between motif blocks; '[' marks p < thresh. */
START_TEST(test_create_diagram_blocks_and_spacers) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	TILING t = make_tiling(20, Norc);
	char *d;
	los[0] = lo;
	tiling_hit(&t, 2, 1, 1e-6, 9);
	tiling_hit(&t, 10, -1, 1e-2, 9);
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "2_[+1]_5_<-1>_7");
	free(d);
	d = create_diagram(NULL, Unstranded, false, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "2_[1]_5_<1>_7");
	free(d);
	d = create_diagram(NULL, Norc, false, true, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "2_[+1(1.00e-06)]_5_<-1(1.00e-02)>_7");
	free(d);
	free_tiling_parts(&t);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* With best_motifs only the lowest-p occurrence of a motif is drawn. */
START_TEST(test_create_diagram_best_motifs_only) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	TILING t = make_tiling(20, Norc);
	char *d;
	los[0] = lo;
	tiling_hit(&t, 2, 1, 1e-6, 9);
	tiling_hit(&t, 10, 1, 1e-2, 9);
	d = create_diagram(NULL, Norc, true, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "2_[+1]_15");
	free(d);
	free_tiling_parts(&t);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

START_TEST(test_create_diagram_edges) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	TILING t = make_tiling(20, Norc);
	char *d;
	los[0] = lo;
	/* no hits: one spacer for the whole sequence */
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "20");
	free(d);
	/* empty sequence: empty diagram */
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 0, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "");
	free(d);
	/* a block flush with the end drops the trailing underscore */
	tiling_hit(&t, 17, 1, 1e-6, 9);
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "17_[+1]");
	free(d);
	/* a block flush with the start has no leading spacer */
	free_tiling_parts(&t);
	t = make_tiling(20, Norc);
	tiling_hit(&t, 0, 1, 1e-6, 9);
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, false, NULL, 0, 0, t);
	ck_assert_str_eq(d, "[+1]_17");
	free(d);
	/* skip leaves out the first positions: hit at 2 is skipped over */
	free_tiling_parts(&t);
	t = make_tiling(20, Norc);
	tiling_hit(&t, 2, 1, 1e-6, 9);
	tiling_hit(&t, 10, 1, 1e-6, 9);
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, false, NULL, 5, 0, t);
	ck_assert_str_eq(d, "5_[+1]_7");
	free(d);
	free_tiling_parts(&t);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* hit_list mode: one line per hit, 1-based start and end shifted by offset,
 * score converted back with scaled_to_bit (scale 1, offset 0 here). */
START_TEST(test_create_diagram_hit_list) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	TILING t = make_tiling(20, Norc);
	char *d;
	los[0] = lo;
	tiling_hit(&t, 2, 1, 1e-6, 9);
	tiling_hit(&t, 10, -1, 2.5e-3, 6);
	d = create_diagram(NULL, Norc, false, false, 1e-4, 1, los, 20, true, "seqA", 0, 100, t);
	ck_assert_str_eq(d,
		"seqA +1 1 - 103 105     9.00 1.00e-06\n"
		"seqA -1 1 - 111 113     6.00 2.50e-03\n");
	free(d);
	free(lo->meme_id2);
	lo->meme_id2 = strdup("MX");
	d = create_diagram(NULL, Unstranded, false, false, 1e-4, 1, los, 20, true, "q", 0, 0, t);
	ck_assert_str_eq(d,
		"q 1 1 MX 3 5     9.00 1.00e-06\n"
		"q 1 1 MX 11 13     6.00 2.50e-03\n");
	free(d);
	/* scaled_to_bit(x, w, scale, offset) = x / scale + w * offset: 9 / 2 + 3 * 0.5 = 6, 6 / 2 + 1.5 = 4.5 */
	lo->scale = 2.0;
	lo->offset = 0.5;
	d = create_diagram(NULL, Unstranded, false, false, 1e-4, 1, los, 20, true, "q", 0, 0, t);
	ck_assert_str_eq(d,
		"q 1 1 MX 3 5     6.00 1.00e-06\n"
		"q 1 1 MX 11 13     4.50 2.50e-03\n");
	free(d);
	free_tiling_parts(&t);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

START_TEST(test_print_diagram_wraps_after_underscore) {
	char hdr[41], dia[100], *out, want[400];
	FILE *f = tmpfile();
	int i;
	memset(hdr, 'h', 40);
	hdr[40] = '\0';
	/* a short diagram fits on the first line */
	print_diagram("2_[+1]_5", hdr, f);
	out = slurp(f);
	snprintf(want, sizeof(want), "%s2_[+1]_5\n", hdr);
	ck_assert_str_eq(out, want);
	free(out);
	fclose(f);
	/* 80 digits, an underscore, then "tail": the first line is cut after the
	 * underscore (34 characters fit, the line runs on to the next break) */
	f = tmpfile();
	for (i = 0; i < 80; i++) dia[i] = '0' + (i % 10);
	strcpy(dia + 80, "_tail");
	print_diagram(dia, hdr, f);
	out = slurp(f);
	snprintf(want, sizeof(want), "%s%.81s\n%-40s%s\n", hdr, dia, " ", "tail");
	ck_assert_str_eq(out, want);
	free(out);
	fclose(f);
	/* a comma also ends a line */
	f = tmpfile();
	memset(dia, 'a', 50);
	dia[50] = ',';
	strcpy(dia + 51, "bbbbbbbb");
	print_diagram(dia, hdr, f);
	out = slurp(f);
	snprintf(want, sizeof(want), "%s%.51s\n%-40s%s\n", hdr, dia, " ", "bbbbbbbb");
	ck_assert_str_eq(out, want);
	free(out);
	fclose(f);
}
END_TEST

/* Build the pv table of a motif whose best score (9) has p-value p9 and every
 * lower score p-value 1. */
static double *pv_table(double p9) {
	double *pv = malloc(10 * sizeof(double));
	int i;
	for (i = 0; i < 9; i++) pv[i] = 1.0;
	pv[9] = p9;
	return pv;
}

START_TEST(test_score_tile_diagram_single_motif) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	double *pv[1];
	char seq[] = "TTACGTTTACGTT";
	TILING t;
	los[0] = lo;
	pv[0] = pv_table(1e-5);
	t = score_tile_diagram(NULL, alph, NULL, seq, 13, los, 1, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "2_[+1]_3_[+1]_2");
	ck_assert_int_eq(t.hits[2], 1);
	ck_assert_int_eq(t.hits[8], 1);
	ck_assert_int_eq(t.hits[3], 0);
	MEME_UT_ASSERT_NEAR(t.pvalues[2], 1e-5, 1e-15);
	ck_assert_int_eq(t.svalues[8], 9);
	/* sequence p-value: 11 windows, 1e-5 * 11 = 1.1e-4 is below 0.001; one motif -> qfast(1, k) = k */
	MEME_UT_ASSERT_NEAR(t.pv, 1.1e-4, 1e-12);
	free_tiling(t);
	/* the same call with print_p shows the p-value in each block */
	t = score_tile_diagram(NULL, alph, NULL, seq, 13, los, 1, Norc, false, false, true,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "2_[+1(1.00e-05)]_3_[+1(1.00e-05)]_2");
	free_tiling(t);
	free(pv[0]);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* A hit is only kept if its p-value beats the product of the p-values of the
 * hits it overlaps. */
START_TEST(test_score_tile_diagram_overlap_resolution) {
	ALPH_T *alph = alph_dna();
	static const int TAB_CGT[3][4] = {{0, 3, 0, 0}, {0, 0, 3, 0}, {0, 0, 0, 3}};
	LO *a = make_lo(alph, 1, 3, TAB_ACG), *b = make_lo(alph, 2, 3, TAB_CGT);
	LO *los[2];
	double *pv[2];
	char seq[] = "TTACGTT";	/* ACG at 2, CGT at 3 */
	TILING t;
	los[0] = a;
	los[1] = b;
	pv[0] = pv_table(1e-5);
	/* motif 2 beats motif 1 (1e-6 < 1e-5) and replaces it */
	pv[1] = pv_table(1e-6);
	t = score_tile_diagram(NULL, alph, NULL, seq, 7, los, 2, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "3_[+2]_1");
	ck_assert_int_eq(t.hits[2], 0);
	ck_assert_int_eq(t.hits[3], 2);
	/* product over two motifs: qfast(2, (5e-5)(5e-6)) with the 5 windows of the sequence */
	{
		double k = (1e-5 * 5) * (1e-6 * 5);
		MEME_UT_ASSERT_NEAR(t.pv, k * (1 - log(k)), 1e-20);
	}
	free_tiling(t);
	/* motif 2 is weaker (5e-5 >= 1e-5) and is not placed */
	free(pv[1]);
	pv[1] = pv_table(5e-5);
	t = score_tile_diagram(NULL, alph, NULL, seq, 7, los, 2, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "2_[+1]_2");
	ck_assert_int_eq(t.hits[3], 0);
	free_tiling(t);
	free(pv[0]);
	free(pv[1]);
	free_lo(a);
	free_lo(b);
	alph_release(alph);
}
END_TEST

START_TEST(test_score_tile_diagram_reverse_strand_hit) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	double *pv[1];
	char seq[] = "TTCGTTT";	/* CGT = reverse complement of ACG at 2 */
	TILING t;
	los[0] = lo;
	pv[0] = pv_table(1e-5);
	t = score_tile_diagram(NULL, alph, NULL, seq, 7, los, 1, Combine, false, false, false,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "2_[-1]_2");
	ck_assert_int_eq(t.hits[2], -1);
	/* both strands double the number of tests: 1e-5 * 2 * 5 = 1e-4 */
	MEME_UT_ASSERT_NEAR(t.pv, 1e-4, 1e-12);
	free_tiling(t);
	/* on a forward-only scan the same sequence has no hit */
	t = score_tile_diagram(NULL, alph, NULL, seq, 7, los, 1, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, false, NULL);
	ck_assert_str_eq(t.diagram, "7");
	free_tiling(t);
	free(pv[0]);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* With use_seq_p the threshold applies to the sequence p-value, which is the
 * position p-value times the 11 windows. */
START_TEST(test_score_tile_diagram_sequence_p_values) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	double *pv[1];
	char seq[] = "TTACGTTTACGTT";
	TILING t;
	los[0] = lo;
	pv[0] = pv_table(1e-5);
	t = score_tile_diagram(NULL, alph, NULL, seq, 13, los, 1, Norc, false, false, false,
		pv, 1e-4, 1e-4, true, false, NULL);
	ck_assert_str_eq(t.diagram, "13");	/* 1.1e-4 is not below 1e-4 */
	free_tiling(t);
	t = score_tile_diagram(NULL, alph, NULL, seq, 13, los, 1, Norc, false, false, false,
		pv, 1e-3, 1e-3, true, false, NULL);
	ck_assert_str_eq(t.diagram, "2_[+1]_3_[+1]_2");
	MEME_UT_ASSERT_NEAR(t.pvalues[2], 1.1e-4, 1e-12);
	free_tiling(t);
	free(pv[0]);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* A sequence longer than one swath (100,000) is scanned in overlapping pieces;
 * every planted site must be listed exactly once, in order. */
START_TEST(test_score_tile_diagram_hit_list_across_swaths) {
	ALPH_T *alph = alph_dna();
	LO *lo = make_lo(alph, 1, 3, TAB_ACG);
	LO *los[1];
	double *pv[1];
	long len = 250000, i;
	char *seq = malloc(len + 1), *out, *p;
	long planted[64];
	int np = 0, k;
	FILE *f = tmpfile();
	TILING t;
	memset(seq, 'T', len);
	seq[len] = '\0';
	planted[np++] = 0;
	planted[np++] = 50;
	for (i = 99970; i <= 100030; i += 5) planted[np++] = i;
	for (i = 199960; i <= 200030; i += 5) planted[np++] = i;
	planted[np++] = len - 3;
	for (k = 0; k < np; k++) memcpy(seq + planted[k], "ACG", 3);
	los[0] = lo;
	pv[0] = pv_table(1e-5);
	t = score_tile_diagram(f, alph, NULL, seq, len, los, 1, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, true, "chr");
	out = slurp(f);
	p = out;
	for (k = 0; k < np; k++) {
		char want[80];
		long pos = planted[k];
		/* The hits at 100000 and 199995 are carried across a swath boundary and
		 * reported with a score of 0.00 (see bugs-output.md, B1): their score is not compared. */
		int carried = pos == 100000 || pos == 199995;
		snprintf(want, sizeof(want), "chr +1 1 - %ld %ld ", pos + 1, pos + 3);
		ck_assert_msg(strncmp(p, want, strlen(want)) == 0, "hit %d: expected %s at [%.60s]", k, want, p);
		if (!carried) {
			snprintf(want, sizeof(want), "chr +1 1 - %ld %ld     9.00 1.00e-05\n", pos + 1, pos + 3);
			ck_assert_msg(strncmp(p, want, strlen(want)) == 0, "hit %d: expected %s at [%.60s]", k, want, p);
		} else {
			ck_assert_msg(strstr(strchr(p, '\n') - 8, "1.00e-05\n") != NULL, "p-value of hit %d", k);
		}
		p = strchr(p, '\n') + 1;
	}
	ck_assert_msg(*p == '\0', "extra hits: %s", p);
	/* diagram was freed by the call, the arrays belong to the tiling */
	free(t.hits);
	free(t.pvalues);
	free(t.svalues);
	free(out);
	fclose(f);
	free(pv[0]);
	free(seq);
	free_lo(lo);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* display.c: pure functions                                           */
/* ------------------------------------------------------------------ */

static DATASET *mini_dataset(ALPH_T *alph) {
	DATASET *ds = calloc(1, sizeof(DATASET));
	ds->alph = alph;
	return ds;
}

START_TEST(test_get_aligned_sequence_parts_plus_strand) {
	ALPH_T *alph = alph_dna();
	char seq[] = "AACCGGTTAACCGGTTAACCGGTT";	/* 24 */
	char pre[11], site[301], post[11];
	/* site 12..15: ten letters before, only eight after */
	get_aligned_sequence_parts(alph, 12, 4, false, 24, seq, pre, site, post);
	ck_assert_str_eq(pre, "CCGGTTAACC");
	ck_assert_str_eq(site, "GGTT");
	ck_assert_str_eq(post, "AACCGGTT");
	alph_release(alph);
}
END_TEST

START_TEST(test_get_aligned_sequence_parts_flank_clipping) {
	ALPH_T *alph = alph_dna();
	char seq[] = "ACGTACGTAC";	/* 10 */
	char pre[11], site[301], post[11];
	/* site at 3..5: only 3 letters before, 4 after */
	get_aligned_sequence_parts(alph, 3, 3, false, 10, seq, pre, site, post);
	ck_assert_str_eq(pre, "ACG");
	ck_assert_str_eq(site, "TAC");
	ck_assert_str_eq(post, "GTAC");
	/* site at the very start: empty left flank */
	get_aligned_sequence_parts(alph, 0, 4, false, 10, seq, pre, site, post);
	ck_assert_str_eq(pre, "");
	ck_assert_str_eq(site, "ACGT");
	ck_assert_str_eq(post, "ACGTAC");
	alph_release(alph);
}
END_TEST

START_TEST(test_get_aligned_sequence_parts_minus_strand) {
	ALPH_T *alph = alph_dna();
	char seq[] = "AAAAACCCCCGGGGGTTTTTAC";	/* 22 */
	char pre[11], site[301], post[11], want[40];
	/* forward window 8..11 = "CCGG"; minus strand site is its reverse complement "CCGG" */
	get_aligned_sequence_parts(alph, 8, 4, true, 22, seq, pre, site, post);
	revcomp_(seq + 8, 4, want);
	ck_assert_str_eq(site, want);
	/* the left flank of the minus-strand site is the reverse complement of the
	 * ten letters to the right (12..21), the right flank that of the ten to the left (0..7, 8 letters) */
	revcomp_(seq + 12, 10, want);
	ck_assert_str_eq(pre, want);
	revcomp_(seq, 8, want);
	ck_assert_str_eq(post, want);
	/* near the right end the left flank is clipped to the letters that exist */
	get_aligned_sequence_parts(alph, 14, 4, true, 22, seq, pre, site, post);
	revcomp_(seq + 18, 4, want);
	ck_assert_str_eq(pre, want);
	revcomp_(seq + 4, 10, want);
	ck_assert_str_eq(post, want);
	alph_release(alph);
}
END_TEST

static THETA theta_from(int w, int a, const double *v) {
	THETA t = alloc2(w + 1, a + 1);
	int i, j;
	for (i = 0; i < w; i++) for (j = 0; j < a; j++) t[i][j] = v[i * a + j];
	return t;
}

/* Columns: A.5 C.3 G.1 T.1 | all .25 | all .19 | G1 */
static const double THETA_W4[16] = {
	0.5, 0.3, 0.1, 0.1,
	0.25, 0.25, 0.25, 0.25,
	0.19, 0.19, 0.19, 0.19,
	0.0, 0.0, 1.0, 0.0
};

START_TEST(test_get_consensus_levels) {
	ALPH_T *alph = alph_dna();
	DATASET *ds = mini_dataset(alph);
	THETA t = theta_from(4, 4, THETA_W4);
	char *c;
	/* Five levels (1/MINCONS), each a row of w characters. Letters are sorted
	 * by probability (ties by letter) and blanked when under the cutoff; if
	 * even the best is under it the first level shows the wildcard N. */
	c = get_consensus(t, 4, ds, 5, 0.2);
	ck_assert_str_eq(c, "AANG" "CC  " " G  " " T  " "    ");
	free(c);
	c = get_consensus(t, 4, ds, 2, 0.2);
	ck_assert_str_eq(c, "AANG" "CC  ");
	free(c);
	c = get_consensus(t, 4, ds, 2, 0.5);
	ck_assert_str_eq(c, "ANNG" "    ");
	free(c);
	free2(t, 5);
	free(ds);
	alph_release(alph);
}
END_TEST

START_TEST(test_get_consensus_tie_order_and_protein_wildcard) {
	ALPH_T *alph = alph_protein();
	DATASET *ds = mini_dataset(alph);
	int a = alph_size_core(alph), j;
	double v[20];
	THETA t;
	char *c;
	for (j = 0; j < a; j++) v[j] = 0.05;
	t = theta_from(1, a, v);
	/* all 20 letters at 0.05 are under the 0.2 cutoff: wildcard X, then blanks */
	c = get_consensus(t, 1, ds, 5, 0.2);
	ck_assert_str_eq(c, "X    ");
	free(c);
	/* lower the cutoff: ties are listed in letter order (A C D E F ...) */
	c = get_consensus(t, 1, ds, 5, 0.05);
	ck_assert_str_eq(c, "ACDEF");
	free(c);
	free2(t, 2);
	free(ds);
	alph_release(alph);
}
END_TEST

START_TEST(test_get_single_letter_consensus_ambiguity_codes) {
	ALPH_T *alph = alph_dna();
	MODEL *m = create_model(Oops, false, 5, alph, Classic);
	static const double v[5][4] = {
		{1.0, 0.0, 0.0, 0.0},	/* A */
		{0.5, 0.5, 0.0, 0.0},	/* A or C: M */
		{0.4, 0.3, 0.3, 0.0},	/* A, C or G: V */
		{0.25, 0.25, 0.25, 0.25},	/* anything: N */
		{0.6, 0.1, 0.1, 0.2}	/* A well ahead of the rest */
	};
	char *c;
	int i, j;
	m->w = 5;
	for (i = 0; i < 5; i++) for (j = 0; j < 4; j++) m->theta[i][j] = v[i][j];
	c = get_single_letter_consensus(m, alph);
	ck_assert_str_eq(c, "AMVNA");
	free(c);
	free_model(m);
	alph_release(alph);
}
END_TEST

START_TEST(test_print_theta_probability_format) {
	ALPH_T *alph = alph_dna();
	DATASET *ds = mini_dataset(alph);
	THETA t = theta_from(4, 4, THETA_W4);
	FILE *f = tmpfile();
	char *out, dash[81], want[1200];
	memset(dash, '-', 80);
	dash[80] = '\0';
	print_theta(1, "ACGT", 1, 12, t, 4, log(2.5e-12), "", ds, f);
	out = slurp(f);
	snprintf(want, sizeof(want),
		"%s\n\tMotif ACGT MEME-1 position-specific probability matrix\n%s\n"
		"letter-probability matrix: alength= 4 w= 4 nsites= 12 E= 2.5e-012 \n"
		" 0.500000  0.300000  0.100000  0.100000 \n"
		" 0.250000  0.250000  0.250000  0.250000 \n"
		" 0.190000  0.190000  0.190000  0.190000 \n"
		" 0.000000  0.000000  1.000000  0.000000 \n"
		"%s\n\n", dash, dash, dash);
	ck_assert_str_eq(out, want);
	free(out);
	fclose(f);
	/* without a consensus the motif is identified by its number */
	f = tmpfile();
	print_theta(7, NULL, 1, 12, t, 1, log(2.5e-12), "", ds, f);
	out = slurp(f);
	ASSERT_HAS(out, "\n\tMotif 7 position-specific probability matrix\n");
	ASSERT_HAS(out, "w= 1 nsites= 12");
	free(out);
	fclose(f);
	free2(t, 5);
	free(ds);
	alph_release(alph);
}
END_TEST

/* Format 2: one row per letter, one hex digit per column (round(10 p), 0 as a colon). */
START_TEST(test_print_theta_simplified_format) {
	ALPH_T *alph = alph_dna();
	DATASET *ds = mini_dataset(alph);
	THETA t = theta_from(4, 4, THETA_W4);
	FILE *f = tmpfile();
	char *out;
	print_theta(1, "ACGT", 2, 12, t, 4, 0.0, "", ds, f);
	out = slurp(f);
	ck_assert_str_eq(out,
		"Simplified        A  532:\n"
		"pos.-specific     C  332:\n"
		"probability       G  132a\n"
		"matrix            T  132:\n"
		"\n");
	free(out);
	fclose(f);
	free2(t, 5);
	free(ds);
	alph_release(alph);
}
END_TEST

static DATASET *two_sample_dataset(ALPH_T *alph, int w_len) {
	DATASET *ds = mini_dataset(alph);
	int i;
	ds->n_samples = 2;
	ds->input_order = calloc(2, sizeof(SAMPLE *));
	for (i = 0; i < 2; i++) {
		SAMPLE *s = calloc(1, sizeof(SAMPLE));
		s->sample_name = strdup(i ? "second" : "first");
		s->length = w_len;
		s->weights = calloc(w_len, sizeof(WEIGHTS_T));
		s->z_buf = calloc(2 * w_len + 2, sizeof(Z_T));
		s->z = s->z_buf + w_len;
		ds->input_order[i] = s;
	}
	return ds;
}

static void free_two_sample_dataset(DATASET *ds) {
	int i;
	for (i = 0; i < 2; i++) {
		SAMPLE *s = ds->input_order[i];
		free(s->sample_name);
		free(s->weights);
		free(s->z_buf);
		free(s);
	}
	free(ds->input_order);
	free(ds);
}

START_TEST(test_print_wij_hex_digits) {
	ALPH_T *alph = alph_dna();
	DATASET *ds = two_sample_dataset(alph, 4);
	static const float w0[4] = {0.0f, 0.25f, 0.5f, 1.0f};
	static const float w1[4] = {0.97f, 0.04f, 0.76f, 0.5f};
	char *out;
	memcpy(ds->input_order[0]->weights, w0, sizeof(w0));
	memcpy(ds->input_order[1]->weights, w1, sizeof(w1));
	cap_begin();
	print_wij(ds);
	out = cap_end();
	/* round(10 w) in hex: 0 3 5 a  and  a 0 8 5 */
	ck_assert_str_eq(out, "w_ij:\n>first\n035a\n>second\na085\n\n");
	free(out);
	free_two_sample_dataset(ds);
	alph_release(alph);
}
END_TEST

START_TEST(test_print_zij_single_and_both_strands) {
	ALPH_T *alph = alph_dna();
	DATASET *ds = two_sample_dataset(alph, 6);
	MODEL *m = create_model(Oops, false, 3, alph, Classic);
	static const double zp[4] = {0.5, 0.0, 0.3, 0.25};	/* z at k = 1..4 */
	static const double zm[4] = {0.5, 0.25, 0.9, 0.25};	/* z at k = -1..-4 */
	char *out;
	int i, k;
	m->w = 3;
	m->lambda = 0.5;
	m->ll = -12.5;
	for (i = 0; i < 2; i++) {
		for (k = 1; k <= 4; k++) {
			ds->input_order[i]->z[k] = zp[k - 1];
			ds->input_order[i]->z[-k] = zm[k - 1];
		}
	}
	cap_begin();
	print_zij(ds, m);
	out = cap_end();
	ck_assert_str_eq(out,
		"z_ij: lambda=0.500000 ll=-12.500000\n"
		">first\nz : 5033\n"
		">second\nz : 5033\n\n");
	free(out);
	m->invcomp = true;
	cap_begin();
	print_zij(ds, m);
	out = cap_end();
	/* z = min(1, z(k) + z(-k)) = 1 .25 1.2 .5 -> a 3 a 5; s0 and s1 are the two strands */
	ck_assert_str_eq(out,
		"z_ij: lambda=0.500000 ll=-12.500000\n"
		">first\nz : a3a5\ns0: 5033\ns1: 5393\n"
		">second\nz : a3a5\ns0: 5033\ns1: 5393\n\n");
	free(out);
	free_two_sample_dataset(ds);
	free_model(m);
	alph_release(alph);
}
END_TEST

/* ------------------------------------------------------------------ */
/* display.c: a real model from planted sites                          */
/* ------------------------------------------------------------------ */

#define NSEQ 12
#define SLEN 40
static int g_extra_copies;	/* plant two more copies of the site in sequence 5 */
#define MW 10
static const char BASE_SITE[] = "GATTCCGTAC";
static const int OFFS[NSEQ] = {3, 10, 0, 30, 7, 11, 5, 9, 2, 20, 15, 1};
/* column 0 holds G in 7 sites and A in 5; column 5 C and T in 6 each; column 9 C in 10 and A in 2 */
static const char COL0[] = "GGAGAGGAGGAA";
static const char COL5[] = "CTCTCTCTCTCT";
static const char COL9[] = "CCCCACCCCCAC";

static void site_of(int i, char *site) {
	strcpy(site, BASE_SITE);
	site[0] = COL0[i];
	site[5] = COL5[i];
	site[9] = COL9[i];
}

static void name_of(int i, char *buf) {
	if (i == 0) strcpy(buf, "x&y<z");
	else sprintf(buf, "s%02d", i);
}

/* Random background with the site written at OFFS[i] (reverse complemented in odd sequences if rc). */
static void seq_of(int i, int rc, char *out) {
	unsigned x = (unsigned)(100 + i) * 2654435761u + 12345u;
	char site[MW + 1], rcsite[MW + 1];
	int k;
	for (k = 0; k < SLEN; k++) {
		x = x * 1103515245u + 12345u;
		out[k] = "ACGT"[(x >> 16) & 3];
	}
	out[SLEN] = '\0';
	site_of(i, site);
	revcomp_(site, MW, rcsite);
	memcpy(out + OFFS[i], (rc && (i & 1)) ? rcsite : site, MW);
	if (g_extra_copies && i == 5) {
		memcpy(out, site, MW);
		memcpy(out + 24, site, MW);
	}
}

/* Planted frequency of letter j (A C G T) in column c of the 12 sites. */
static double planted_freq(int c, int j) {
	int i, n = 0;
	for (i = 0; i < NSEQ; i++) {
		char site[MW + 1];
		site_of(i, site);
		if (idx_(site[c]) == j) n++;
	}
	return n / (double)NSEQ;
}

typedef struct {
	MODEL *model, *best, *neg;
	DATASET *ds, *cds;
	char *outdir;
	FILE *text;
	char fa[300];
	char out[300];
} FX;

static void fx_setup(FX *fx, int rc, int oc, const char *alph_opts, const char *extra, int run) {
	char *argv[40], buf[1024];
	int argc = 0, i;
	FILE *f;
	tmpdir_make();
	snprintf(fx->fa, sizeof(fx->fa), "%s/in.fa", tmpdir_path);
	snprintf(fx->out, sizeof(fx->out), "%s/out", tmpdir_path);
	f = fopen(fx->fa, "w");
	ck_assert(f != NULL);
	for (i = 0; i < NSEQ; i++) {
		char name[32], seq[SLEN + 1];
		name_of(i, name);
		if (strstr(alph_opts, "-protein")) {
			unsigned x = (unsigned)(7 + i) * 2654435761u;
			int k;
			for (k = 0; k < SLEN; k++) {
				x = x * 1103515245u + 12345u;
				seq[k] = "ACDEFGHIKLMNPQRSTVWY"[(x >> 16) % 20];
			}
			seq[SLEN] = '\0';
		} else {
			seq_of(i, rc, seq);
			if (strstr(alph_opts, "-rna")) {
				char *t;
				for (t = seq; *t; t++) if (*t == 'T') *t = 'U';
			}
		}
		fprintf(f, ">%s\n%s\n", name, seq);
	}
	fclose(f);
	snprintf(buf, sizeof(buf), "meme %s %s -mod oops -nmotifs 1 -w %d -norand -nostatus -seed 1 %s %s %s",
		fx->fa, alph_opts, MW, rc ? "-revcomp" : "", oc ? "-oc" : "-text", oc ? fx->out : "");
	if (extra) { strcat(buf, " "); strcat(buf, extra); }
	for (char *t = strtok(buf, " "); t; t = strtok(NULL, " ")) argv[argc++] = strdup(t);
	argv[argc] = NULL;
	memset(fx, 0, offsetof(FX, fa));
	cap_begin();	/* init_meme prints a banner */
	init_meme(argc, argv, &fx->model, &fx->best, &fx->neg, &fx->ds, &fx->cds,
		"meme.txt", &fx->outdir, &fx->text, NULL, 0, false);
	free(cap_end());
	if (run) {
		S_POINT *sp;
		int n, b = 0;
		sp = get_starts(fx->ds, fx->cds, fx->model, NULL, &n);
		ck_assert_int_gt(n, 0);
		for (i = 1; i < n; i++) if (sp[i].score > sp[b].score) b = i;
		ck_assert(init_model(sp + b, fx->model, fx->ds, 1));
		em(fx->model, fx->ds, fx->cds, NULL);
		erase(fx->ds, fx->model);
		/* maxima refer to sequences in the original order */
		for (i = 0; i < fx->model->nsites_dis; i++)
			fx->model->maxima[i].x = fx->ds->samples[fx->model->maxima[i].x]->orig_index;
	}
}

static void fx_done(FX *fx) {
	if (fx->text) fclose(fx->text);
	rmrf(tmpdir_path);
}

/* The text report: dataset and command summaries, motif, summary of motifs. */
static char *fx_report(FX *fx) {
	FILE *o = tmpfile();
	CANDIDATE *cand = calloc(fx->model->max_w + 2, sizeof(CANDIDATE));
	char *s;
	int w;
	for (w = 0; w <= fx->model->max_w + 1; w++) cand[w].sig = BIG;
	print_dataset_summary(fx->ds, o);
	print_command_summary(fx->model, fx->ds, o);
	print_results(fx->ds, fx->model, cand, o);
	print_summary(fx->model, fx->ds, 1, o);
	s = slurp(o);
	fclose(o);
	free(cand);
	return s;
}

/* Row of a printed 4-column matrix: reads w rows following the line that contains header. */
static void scan_matrix(const char *out, const char *header, int w, int cols, double *m) {
	const char *p = after_line(out, header);
	int i, j;
	ck_assert_msg(p != NULL, "missing [%s]", header);
	for (i = 0; i < w; i++) {
		char *end;
		for (j = 0; j < cols; j++) {
			m[i * cols + j] = strtod(p, &end);
			p = end;
		}
		p = strchr(p, '\n') + 1;
	}
}

static const char *EXPECT_CONS = "RATTCYGTAC";

START_TEST(test_print_results_motif_header_and_matrices) {
	FX fx;
	char *out, want[200], line[400];
	double m[MW * 4], e, lm;
	int i, j, k, ee;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	ck_assert_int_eq(fx.model->w, MW);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	out = fx_report(&fx);
	snprintf(want, sizeof(want), "MOTIF %s MEME-1\twidth =  10  sites =  12  llr = ", EXPECT_CONS);
	ASSERT_HAS(out, want);
	/* the printed E-value agrees with the model's field (not independently derived) */
	line_of(out, want, line, sizeof(line));
	{
		/* "%3.1fe%+04.0f": a three-character mantissa, 'e', a signed exponent */
		char mant[4], *q = strstr(line, "E-value = ") + 10;
		memcpy(mant, q, 3);
		mant[3] = '\0';
		e = atof(mant);
		ck_assert(q[3] == 'e');
		ee = atoi(q + 4);
	}
	lm = log10(e) + ee;
	ck_assert_msg(fabs(lm - fx.model->logev / log(10.0)) < 0.03, "E-value %g e%d vs logev %g", e, ee, fx.model->logev);
	/* observed frequencies equal the planted letter counts */
	scan_matrix(out, "letter-probability matrix: alength= 4 w= 10 nsites= 12 E=", MW, 4, m);
	for (i = 0; i < MW; i++) for (j = 0; j < 4; j++)
		MEME_UT_ASSERT_NEAR(m[i * 4 + j], planted_freq(i, j), 2e-6);
	/* log-odds are 100 log2(theta / background), rounded; a zero theta gives a very negative score */
	{
		double lo[MW * 4];
		char hdr[100];
		snprintf(hdr, sizeof(hdr), "log-odds matrix: alength= 4 w= 10 n= %d", 480 - NSEQ * (MW - 1));
		scan_matrix(out, hdr, MW, 4, lo);
		for (i = 0; i < MW; i++) for (j = 0; j < 4; j++) {
			double th = fx.model->theta[i][j], bg = get_array_item(j, fx.ds->back);
			if (th > 0) MEME_UT_ASSERT_NEAR(lo[i * 4 + j], NINT_(100 * log(th / bg) / log(2.0) + 1e-9), 1.001);
			else ck_assert(lo[i * 4 + j] < -1000);
		}
	}
	/* bayes threshold printed in the log-odds header: log2((1 - lambda) / lambda) */
	{
		double bayes;
		line_of(out, "log-odds matrix: alength=", line, sizeof(line));
		ck_assert_int_eq(sscanf(strstr(line, "bayes= "), "bayes= %lf", &bayes), 1);
		MEME_UT_ASSERT_NEAR(bayes, log((1 - fx.model->lambda) / fx.model->lambda) / log(2.0), 1e-4);
	}
	/* the regular expression follows from the planted columns */
	ASSERT_HAS(out, "regular expression\n--------------------------------------------------------------------------------\n[GA]ATTC[CT]GTAC\n");
	/* Simplified matrix: a hex digit per column, rows A C G T */
	{
		static const char *labels[4] = {"Simplified", "pos.-specific", "probability", "matrix"};
		static const char *letters = "ACGT";
		for (k = 0; k < 4; k++) {
			char row[MW + 1], pre[64];
			for (i = 0; i < MW; i++) {
				int d = NINT_(10.0 * planted_freq(i, k));
				row[i] = d == 0 ? ':' : "0123456789abcdef"[d];
			}
			row[MW] = '\0';
			snprintf(pre, sizeof(pre), "%-13.13s%6c  %s\n", labels[k], letters[k], row);
			ASSERT_HAS(out, pre);
		}
	}
	free(out);
	fx_done(&fx);
}
END_TEST

/* Bars: a '*' where round(10 RE / maxRE) >= 10 - row; multilevel consensus below them. */
START_TEST(test_print_results_entropy_bars_and_levels) {
	FX fx;
	char *out;
	const char *p;
	double maxre = 1, re_total = 0, re[MW];
	int i, j, k;
	char label[32];
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	out = fx_report(&fx);
	/* relative entropy in bits of each planted column against the background */
	for (j = 0; j < MW; j++) {
		re[j] = 0;
		for (k = 0; k < 4; k++) {
			double pk = planted_freq(j, k);
			if (pk > 0) re[j] += pk * log(pk / get_array_item(k, fx.ds->back)) / log(2.0);
		}
		MEME_UT_ASSERT_NEAR(fx.model->rentropy[j], re[j], 1e-4);
		re_total += re[j];
	}
	for (j = 0; j < 4; j++) if (get_array_item(j, fx.ds->back) < maxre) maxre = get_array_item(j, fx.ds->back);
	maxre = -log(maxre) / log(2.0);
	p = strstr(out, "         bits ");
	ck_assert(p != NULL);
	for (i = 0; i < 10; i++) {
		char want[MW + 1], got[MW + 1], lvl[16];
		const char *eol = strchr(p, '\n');
		for (j = 0; j < MW; j++) want[j] = NINT_(10 * re[j] / maxre) >= 10 - i ? '*' : ' ';
		want[MW] = '\0';
		ck_assert_int_eq((int)(eol - p), 13 + 1 + 6 + 1 + MW);
		memcpy(got, p + 21, MW);
		got[MW] = '\0';
		ck_assert_str_eq(got, want);
		snprintf(lvl, sizeof(lvl), "%6.1f", maxre - i * maxre / 10);
		ck_assert_msg(strncmp(p + 14, lvl, 6) == 0, "level label row %d: [%.6s] want [%s]", i, p + 14, lvl);
		p = eol + 1;
	}
	/* labels in the left margin */
	snprintf(label, sizeof(label), "(%.1f bits)", re_total);
	ASSERT_HAS(out, label);
	ASSERT_HAS(out, "Relative       ");
	ASSERT_HAS(out, "Entropy        ");
	ASSERT_HAS(out, "                 0.0 ----------\n");
	/* multilevel consensus: best letter per column, then the next letter if >= 0.2 */
	ASSERT_HAS(out, "Multilevel           GATTCCGTAC\n");
	ASSERT_HAS(out, "consensus            A    T    \n");
	ASSERT_HAS(out, "sequence                       \n");
	free(out);
	fx_done(&fx);
}
END_TEST

/* Expected flanks of a planted site in the printed alignment. */
static void flanks(const char *seq, int off, int rc, char *pre, char *post) {
	char tmp[16];
	int lo = off - 10 < 0 ? 0 : off - 10;
	int hi = off + MW + 10 > SLEN ? SLEN : off + MW + 10;
	if (!rc) {
		memcpy(pre, seq + lo, off - lo);
		pre[off - lo] = '\0';
		memcpy(post, seq + off + MW, hi - off - MW);
		post[hi - off - MW] = '\0';
	} else {
		/* left flank of the minus-strand site: reverse complement of the right-hand letters */
		revcomp_(seq + off + MW, hi - off - MW, pre);
		revcomp_(seq + lo, off - lo, tmp);
		strcpy(post, tmp);
	}
}

START_TEST(test_print_results_site_alignment_blocks_and_diagrams) {
	FX fx;
	char *out;
	const char *tab, *diag;
	double last = 0;
	int i;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	out = fx_report(&fx);
	tab = strstr(out, "sites sorted by position p-value");
	diag = strstr(out, "block diagrams");
	ck_assert(tab != NULL && diag != NULL);
	ASSERT_HAS(out, "Sequence name             Start   P-value               Site \n");
	for (i = 0; i < NSEQ; i++) {
		char name[32], seq[SLEN + 1], site[MW + 1], pre[16], post[16], row[200], line[400], pfx[64], dg[64];
		char *l;
		name_of(i, name);
		seq_of(i, 0, seq);
		site_of(i, site);
		flanks(seq, OFFS[i], 0, pre, post);
		/* alignment row */
		snprintf(pfx, sizeof(pfx), "%-24.24s %6d ", name, OFFS[i] + 1);
		l = strstr(tab, pfx);
		ck_assert_msg(l != NULL, "no alignment row for %s", name);
		snprintf(line, sizeof(line), "%.*s", (int)(strchr(l, '\n') - l), l);
		snprintf(row, sizeof(row), " %10s %-10s %-10s", pre[0] ? pre : ".", site, post);
		ck_assert_msg(strlen(line) > strlen(row) && strcmp(line + strlen(line) - strlen(row), row) == 0,
			"row [%s] should end with [%s]", line, row);
		/* block diagram: spacer, block, spacer */
		snprintf(pfx, sizeof(pfx), "%-24.24s ", name);
		l = strstr(diag, pfx);
		ck_assert_msg(l != NULL, "no diagram for %s", name);
		snprintf(line, sizeof(line), "%.*s", (int)(strchr(l, '\n') - l), l);
		dg[0] = '\0';
		if (OFFS[i] > 0) sprintf(dg + strlen(dg), "%d_", OFFS[i]);
		strcat(dg, "[+1]");
		if (SLEN - OFFS[i] - MW > 0) sprintf(dg + strlen(dg), "_%d", SLEN - OFFS[i] - MW);
		ck_assert_msg(strlen(line) > strlen(dg) && strcmp(line + strlen(line) - strlen(dg), dg) == 0,
			"diagram [%s] should end with [%s]", line, dg);
	}
	/* sites are sorted by increasing position p-value */
	{
		const char *p = after_line(after_line(tab, "Sequence name"), "");
		for (i = 0; i < NSEQ; i++) {
			double pv;
			int st;
			ck_assert_int_eq(sscanf(p + 25, "%d %lf", &st, &pv), 2);
			ck_assert_msg(pv >= last, "p-values not sorted: %g after %g", pv, last);
			last = pv;
			p = strchr(p, '\n') + 1;
		}
		ck_assert(p[0] == '-');	/* the table ends with the line of dashes */
	}
	/* BLOCKS format, one line per site with the sequence weight */
	ASSERT_HAS(out, "\tMotif RATTCYGTAC MEME-1 in BLOCKS format\n");
	ASSERT_HAS(out, "BL   MOTIF RATTCYGTAC width=10 seqs=12\n");
	for (i = 0; i < NSEQ; i++) {
		char name[32], site[MW + 1], want[120];
		name_of(i, name);
		site_of(i, site);
		snprintf(want, sizeof(want), "%-24.24s ( %4d) %s  1 \n", name, OFFS[i] + 1, site);
		ASSERT_HAS(out, want);
	}
	ASSERT_HAS(out, "//\n\n");
	/* summary of motifs: combined diagrams with p-values in each block */
	ASSERT_HAS(out, "SUMMARY OF MOTIFS");
	ASSERT_HAS(out, "Combined block diagrams: non-overlapping sites with p-value < 0.0001");
	ASSERT_HAS(out, "COMBINED P-VALUE  MOTIF DIAGRAM");
	{
		const char *sum = strstr(out, "SUMMARY OF MOTIFS");
		ck_assert_int_eq(count_of(sum, "_[+1("), 11);	/* 11 sequences have a left spacer */
		ck_assert_int_eq(count_of(sum, "[+1("), 12);
	}
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_print_results_fasta_site_format) {
	FX fx;
	char *out;
	int i;
	extern bool PRINT_FASTA;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	PRINT_FASTA = true;
	out = fx_report(&fx);
	ASSERT_HAS(out, "\tMotif RATTCYGTAC MEME-1 in FASTA format\n");
	ASSERT_LACKS(out, "BL   MOTIF");
	for (i = 0; i < NSEQ; i++) {
		char name[32], site[MW + 1], want[120];
		name_of(i, name);
		site_of(i, site);
		snprintf(want, sizeof(want), ">%-24.24s pos %4d\n%s\n", name, OFFS[i] + 1, site);
		ASSERT_HAS(out, want);
	}
	free(out);
	fx_done(&fx);
}
END_TEST

/* Both strands: odd sequences carry the reverse complement of the site. */
START_TEST(test_print_results_both_strands) {
	FX fx;
	char *out, line[400];
	const char *tab, *diag;
	int i, flip = -1;
	fx_setup(&fx, 1, 0, "-dna", NULL, 1);
	ck_assert_int_eq(fx.model->nsites_dis, NSEQ);
	out = fx_report(&fx);
	ASSERT_HAS(out, "strands: + -\n");
	tab = strstr(out, "sites sorted by position p-value");
	diag = strstr(out, "block diagrams");
	ASSERT_HAS(tab, "Strand  Start   P-value");
	for (i = 0; i < NSEQ; i++) {
		char name[32], seq[SLEN + 1], site[MW + 1], rcsite[MW + 1], pre[16], post[16], pfx[64], row[200], dg[64];
		char *l;
		int minus, f;
		name_of(i, name);
		seq_of(i, 1, seq);
		site_of(i, site);
		revcomp_(site, MW, rcsite);
		snprintf(pfx, sizeof(pfx), "%-24.24s ", name);
		l = strstr(tab, pfx);
		ck_assert_msg(l != NULL, "no alignment row for %s", name);
		snprintf(line, sizeof(line), "%.*s", (int)(strchr(l, '\n') - l), l);
		ck_assert(line[29] == '-' || line[29] == '+');
		minus = line[29] == '-';
		/* odd sequences hold the other strand than even ones; which strand the
		 * motif lies on overall depends on the orientation EM settled on */
		f = minus ^ (i & 1);
		if (flip < 0) flip = f;
		ck_assert_msg(f == flip, "strand of %s does not alternate: %s", name, line);
		/* the start is a forward-strand coordinate on both strands */
		snprintf(row, sizeof(row), " %6d ", OFFS[i] + 1);
		ASSERT_HAS(line, row);
		/* printed site is in motif orientation, flanks follow the strand */
		flanks(seq, OFFS[i], minus, pre, post);
		snprintf(row, sizeof(row), " %10s %-10s %-10s", pre[0] ? pre : ".", flip ? rcsite : site, post);
		ck_assert_msg(strlen(line) > strlen(row) && strcmp(line + strlen(line) - strlen(row), row) == 0,
			"row [%s] should end with [%s]", line, row);
		/* the diagram block carries the strand sign */
		snprintf(pfx, sizeof(pfx), "%-24.24s ", name);
		l = strstr(diag, pfx);
		ck_assert(l != NULL);
		snprintf(line, sizeof(line), "%.*s", (int)(strchr(l, '\n') - l), l);
		snprintf(dg, sizeof(dg), "[%c1]", minus ? '-' : '+');
		ASSERT_HAS(line, dg);
	}
	free(out);
	fx_done(&fx);
}
END_TEST

static void free_summary(MOTIF_SUMMARY *ms, int w) {
	free(ms->sites);
	free_2array(ms->pssm, w + 1);
	free_2array(ms->psfm, w + 1);
	free(ms->regexp);
	free(ms->consensus);
	free(ms);
}

START_TEST(test_record_results_summary) {
	FX fx;
	MOTIF_SUMMARY *ms = calloc(1, sizeof(MOTIF_SUMMARY));
	MODEL *m;
	int i, j, seen[NSEQ];
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	m = fx.model;
	free(fx_report(&fx));	/* meme.c calls print_results first; it fills model->ic, rel and rentropy */
	record_results(fx.ds, m, ms);
	ck_assert_int_eq(ms->width, MW);
	ck_assert_int_eq(ms->num_sites, NSEQ);
	ck_assert_str_eq(ms->consensus, EXPECT_CONS);
	ck_assert_str_eq(ms->regexp, "[GA]ATTC[CT]GTAC");
	/* ic and re summed by hand over the planted columns (ic against the uniform background) */
	{
		double ic = 0, re = 0;
		for (i = 0; i < MW; i++) for (j = 0; j < 4; j++) {
			double pk = planted_freq(i, j);
			if (pk > 0) {
				ic += pk * log(pk / 0.25) / log(2.0);
				re += pk * log(pk / get_array_item(j, fx.ds->back)) / log(2.0);
			}
		}
		MEME_UT_ASSERT_NEAR(ms->ic, ic, 1e-4);
		MEME_UT_ASSERT_NEAR(ms->re, re, 1e-4);
	}
	/* llr and bayes: the summary agrees with the model fields (not independently derived) */
	MEME_UT_ASSERT_NEAR(ms->llr, m->llr, 1e-12);
	MEME_UT_ASSERT_NEAR(ms->bayes, log((1 - m->lambda) / m->lambda) / log(2.0), 1e-9);
	/* mantissa in [1, 10) and mantissa * 10^exponent = exp(log value) */
	ck_assert(ms->p_value_mant >= 1 && ms->p_value_mant < 10);
	ck_assert(ms->e_value_mant >= 1 && ms->e_value_mant < 10);
	MEME_UT_ASSERT_NEAR(log10(ms->p_value_mant) + ms->p_value_exp, m->logpv / log(10.0), 1e-6);
	MEME_UT_ASSERT_NEAR(log10(ms->e_value_mant) + ms->e_value_exp, m->logev / log(10.0), 1e-6);
	ck_assert(ms->elapsed_time >= 0);
	/* matrices: PSFM is the observed (planted) frequency, PSSM is log2(theta / background) */
	for (i = 0; i < MW; i++) for (j = 0; j < 4; j++) {
		double th = m->theta[i][j], bg = get_array_item(j, fx.ds->back);
		MEME_UT_ASSERT_NEAR(ms->psfm[i][j], planted_freq(i, j), 1e-6);
		if (th > 0) MEME_UT_ASSERT_NEAR(ms->pssm[i][j], log(th / bg) / log(2.0), 1e-9);
	}
	/* every sequence appears once, at its planted offset, on the forward strand */
	memset(seen, 0, sizeof(seen));
	for (i = 0; i < ms->num_sites; i++) {
		int x = ms->sites[i].x;
		ck_assert(x >= 0 && x < NSEQ);
		seen[x]++;
		ck_assert_int_eq(ms->sites[i].y, OFFS[x]);
		ck_assert(!ms->sites[i].ic);
	}
	for (i = 0; i < NSEQ; i++) ck_assert_int_eq(seen[i], 1);
	free_summary(ms, MW);
	fx_done(&fx);
}
END_TEST

/* Parses the contents of the XML file written for the fixture. */
static char *fx_xml(FX *fx, const char *reason, int nmotifs) {
	MOTIF_SUMMARY *ms = calloc(1, sizeof(MOTIF_SUMMARY));
	char path[400], *rs = strdup(reason), *x;
	snprintf(path, sizeof(path), "%s/meme.xml", tmpdir_path);
	if (nmotifs > 0) record_results(fx->ds, fx->model, ms);
	print_meme_file_xml(fx->model, fx->ds, fx->cds, nmotifs, ms, rs, path);
	free(rs);
	if (nmotifs > 0) free_summary(ms, fx->model->w);
	else free(ms);
	x = slurp_path(path);
	return x;
}

START_TEST(test_print_meme_file_xml_structure) {
	FX fx;
	char *rep, *x, want[300];
	int i, cnt[4] = {0, 0, 0, 0}, j;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	rep = fx_report(&fx);	/* builds the motif tables the XML scans use */
	free(rep);
	x = fx_xml(&fx, "stopped by\ntest", 1);
	ASSERT_HAS(x, "<!-- Begin document body -->\n<MEME version=\"");
	ASSERT_HAS(x, "primary_count=\"12\" primary_positions=\"480\" control_sequences=\"--none--\" control_count=\"0\" control_positions=\"0\">");
	for (i = 0; i < NSEQ; i++) {
		char name[32];
		name_of(i, name);
		if (i == 0) strcpy(name, "x&amp;y&lt;z");
		snprintf(want, sizeof(want), "<sequence id=\"sequence_%d\" name=\"%s\" length=\"40\" weight=\"1.000000\" />\n", i, name);
		ASSERT_HAS(x, want);
	}
	/* letter frequencies of the training set, 3 significant digits */
	for (i = 0; i < NSEQ; i++) {
		char seq[SLEN + 1];
		seq_of(i, 0, seq);
		for (j = 0; j < SLEN; j++) cnt[idx_(seq[j])]++;
	}
	for (j = 0; j < 4; j++) {
		snprintf(want, sizeof(want), "<value letter_id=\"%c\">%.3g</value>\n", "ACGT"[j], cnt[j] / 480.0);
		ASSERT_HAS(x, want);
	}
	/* model section */
	ASSERT_HAS(x, "<type>oops</type>\n<nmotifs>1</nmotifs>\n<evalue_threshold>inf</evalue_threshold>\n");
	ASSERT_HAS(x, "<min_width>10</min_width>\n<max_width>10</max_width>\n");
	ASSERT_HAS(x, "<num_positions>480</num_positions>\n<seed>1</seed>\n");
	ASSERT_HAS(x, "<strands>forward</strands>\n");
	ASSERT_HAS(x, "<psp_file></psp_file>\n<priors_file></priors_file>\n");
	ASSERT_HAS(x, "<reason_for_stopping>stopped by test</reason_for_stopping>\n");
	ASSERT_HAS(x, "<background_frequencies source=\"--sequences--\" order=\"0\">");
	/* motif */
	snprintf(want, sizeof(want), "<motif id=\"motif_1\" name=\"%s\" alt=\"MEME-1\" width=\"10\" sites=\"12\" ic=\"", EXPECT_CONS);
	ASSERT_HAS(x, want);
	ASSERT_HAS(x, "<regular_expression>\n[GA]ATTC[CT]GTAC\n</regular_expression>\n");
	/* PSFM of the first column: G 7/12, A 5/12 */
	ASSERT_HAS(x, "<probabilities>\n<alphabet_matrix>\n<alphabet_array>\n"
		"<value letter_id=\"A\">0.416667</value>\n<value letter_id=\"C\">0.000000</value>\n"
		"<value letter_id=\"G\">0.583333</value>\n<value letter_id=\"T\">0.000000</value>\n");
	ck_assert_int_eq(count_of(x, "<scores>\n<alphabet_matrix>"), 1);
	ck_assert_int_eq(count_of(x, "<contributing_site "), NSEQ);
	ck_assert_int_eq(count_of(x, "<letter_ref letter_id="), NSEQ * MW);
	for (i = 0; i < NSEQ; i++) {
		char seq[SLEN + 1], pre[16], post[16];
		const char *c;
		seq_of(i, 0, seq);
		flanks(seq, OFFS[i], 0, pre, post);
		snprintf(want, sizeof(want), "<contributing_site sequence_id=\"sequence_%d\" position=\"%d\" strand=\"plus\" pvalue=\"", i, OFFS[i]);
		c = strstr(x, want);
		ck_assert_msg(c != NULL, "no contributing site for sequence %d", i);
		snprintf(want, sizeof(want), "<left_flank>%s</left_flank>\n<site>\n", pre);
		c = strstr(c, "<left_flank>");
		ck_assert_msg(strncmp(c, want, strlen(want)) == 0, "left flank of sequence %d", i);
		snprintf(want, sizeof(want), "</site>\n<right_flank>%s</right_flank>\n</contributing_site>\n", post);
		c = strstr(c, "</site>");
		ck_assert_msg(strncmp(c, want, strlen(want)) == 0, "right flank of sequence %d", i);
	}
	/* scanned sites: one per sequence at the planted offset */
	ASSERT_HAS(x, "<scanned_sites_summary p_thresh=\"0.0001\">\n");
	ck_assert_int_eq(count_of(x, "<scanned_sites sequence_id="), NSEQ);
	for (i = 0; i < NSEQ; i++) {
		snprintf(want, sizeof(want), "<scanned_sites sequence_id=\"sequence_%d\" pvalue=\"", i);
		ASSERT_HAS(x, want);
		snprintf(want, sizeof(want), "<scanned_site motif_id=\"motif_1\" strand=\"plus\" position=\"%d\" pvalue=\"", OFFS[i]);
		ASSERT_HAS(x, want);
	}
	ASSERT_HAS(x, "</scanned_sites_summary>\n</MEME>\n");
	free(x);
	fx_done(&fx);
}
END_TEST

START_TEST(test_print_meme_file_xml_both_strands) {
	FX fx;
	char *rep, *x, want[200];
	int i, flip = -1;
	fx_setup(&fx, 1, 0, "-dna", NULL, 1);
	rep = fx_report(&fx);
	free(rep);
	x = fx_xml(&fx, "done", 1);
	ASSERT_HAS(x, "<strands>both</strands>\n");
	for (i = 0; i < NSEQ; i++) {
		const char *c;
		int minus, f;
		snprintf(want, sizeof(want), "<contributing_site sequence_id=\"sequence_%d\" position=\"%d\" strand=\"", i, OFFS[i]);
		c = strstr(x, want);
		ck_assert_msg(c != NULL, "no contributing site for sequence %d", i);
		c += strlen(want);
		ck_assert(strncmp(c, "plus\"", 5) == 0 || strncmp(c, "minus\"", 6) == 0);
		minus = c[0] == 'm';
		f = minus ^ (i & 1);
		if (flip < 0) flip = f;
		ck_assert_int_eq(f, flip);
		snprintf(want, sizeof(want), "<scanned_site motif_id=\"motif_1\" strand=\"%s\" position=\"%d\" pvalue=\"",
			minus ? "minus" : "plus", OFFS[i]);
		ASSERT_HAS(x, want);
	}
	free(x);
	fx_done(&fx);
}
END_TEST

/* With more sequences than -brief, per-sequence listings are left out. */
START_TEST(test_print_results_and_xml_brief) {
	FX fx;
	char *rep, *x;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	fx.ds->brief = 5;
	rep = fx_report(&fx);
	ASSERT_LACKS(rep, "sites sorted by position p-value");
	ASSERT_LACKS(rep, "block diagrams\n");
	ASSERT_LACKS(rep, "BLOCKS format");
	ASSERT_LACKS(rep, "Sequence name  ");
	ASSERT_HAS(rep, "MOTIF RATTCYGTAC MEME-1");
	ASSERT_HAS(rep, "position-specific scoring matrix");
	free(rep);
	x = fx_xml(&fx, "done", 1);
	ASSERT_LACKS(x, "<sequence id=");
	ASSERT_LACKS(x, "<scanned_sites");
	ASSERT_LACKS(x, "<contributing_site ");
	ASSERT_HAS(x, "<contributing_sites>\n</contributing_sites>\n");
	ASSERT_HAS(x, "<brief>5</brief>\n");
	free(x);
	fx_done(&fx);
}
END_TEST

/* Noise-injected runs describe only the first group of sequences. */
START_TEST(test_noise_group_limits_listing_and_totals) {
	FX fx;
	FILE *o = tmpfile();
	char *out, *x, want[200];
	int i;
	fx_setup(&fx, 0, 0, "-dna", NULL, 0);
	fx.ds->objfun = NZ;
	fx.ds->n_group[0] = 6;
	print_dataset_summary(fx.ds, o);
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	for (i = 0; i < 6; i++) {
		char name[32];
		name_of(i, name);
		snprintf(want, sizeof(want), "%-24.24s 1.0000     40", name);
		ASSERT_HAS(out, want);
	}
	ASSERT_LACKS(out, "s06  ");
	/* total size counts the 6 sequences of 40: 240 */
	ASSERT_HAS(out, "data:   n=             240    N=               6\n");
	ASSERT_HAS(out, "em=       Noise-injected");
	free(out);
	x = fx_xml(&fx, "none", 0);
	ASSERT_HAS(x, "<sequence id=\"sequence_5\" name=\"s05\"");
	ASSERT_LACKS(x, "<sequence id=\"sequence_6\"");
	ASSERT_HAS(x, "<object_function>Noise-injected");
	ASSERT_HAS(x, "<motifs>\n</motifs>\n");
	free(x);
	fx_done(&fx);
}
END_TEST

/* The wording of the objective-function and test labels pins the current output. */
START_TEST(test_command_summary_objective_labels) {
	FX fx;
	static const struct { OBJTYPE o; const char *em, *starts; } objs[] = {
		{Classic, "E-value of product of p-values", "E-value of product of p-values"},
		{NC, "E-value of log likelihood ratio", "log likelihood ratio (LLR)"},
		{DE, "Differential Enrichment", "log likelihood ratio (LLR)"},
		{SE, "Selective", "log likelihood ratio (LLR)"},
		{CE, "Central Enrichment", "Central Enrichment binomial test"},
		{CD, "Central Enrichment: p-value of mean distance", "Mean distance of best site from center"},
		{NZ, "Noise-injected", "log likelihood ratio (LLR)"}
	};
	static const struct { TESTTYPE t; const char *s; } tests[] = {
		{mHG, " mHG"}, {mBN, " mBN"}, {mRS, " mRS"}, {No_testtype, ""}
	};
	unsigned a, b;
	fx_setup(&fx, 0, 0, "-dna", NULL, 0);
	for (a = 0; a < sizeof(objs) / sizeof(objs[0]); a++) {
		for (b = 0; b < sizeof(tests) / sizeof(tests[0]); b++) {
			FILE *o = tmpfile();
			char *out, want[300];
			fx.ds->objfun = objs[a].o;
			fx.ds->test = tests[b].t;
			print_command_summary(fx.model, fx.ds, o);
			out = slurp(o);
			fclose(o);
			snprintf(want, sizeof(want), "em=       %s%s\n                              starts=   %s\n",
				objs[a].em, tests[b].s, objs[a].starts);
			ASSERT_HAS(out, want);
			free(out);
		}
	}
	/* -use_llr switches the classic start criterion */
	{
		FILE *o = tmpfile();
		char *out;
		fx.ds->objfun = Classic;
		fx.ds->use_llr = true;
		print_command_summary(fx.model, fx.ds, o);
		out = slurp(o);
		fclose(o);
		ASSERT_HAS(out, "starts=   log likelihood ratio (LLR)\n");
		free(out);
	}
	fx_done(&fx);
}
END_TEST

START_TEST(test_command_summary_options_and_dataset_fields) {
	FX fx;
	FILE *o = tmpfile();
	char *out, want[300];
	fx_setup(&fx, 0, 0, "-dna", NULL, 0);
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "strands: +\n");
	ASSERT_LACKS(out, "strands: + -");
	ASSERT_HAS(out, "model:  mod=          oops    nmotifs=         1    evt=           inf\n");
	ASSERT_HAS(out, "width:  minw=           10    maxw=           10\n");
	ASSERT_HAS(out, "data:   n=             480    N=              12\n");
	ASSERT_HAS(out, "sample: seed=            1    hsfrac=          0\n");
	ASSERT_HAS(out, "norand=        yes");
	ASSERT_HAS(out, "Background letter frequencies (from file dataset with add-one prior applied):\n");
	ASSERT_HAS(out, "Background model order: 0\n");
	free(out);
	/* changed settings are shown */
	o = tmpfile();
	fx.ds->evt = 0.01;
	fx.ds->plib_name = "mix.plib";
	fx.ds->bfile = "my.bg";
	fx.model->invcomp = true;
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "evt=          0.01\n");
	ASSERT_HAS(out, "Dirichlet mixture priors file: mix.plib\n");
	ASSERT_HAS(out, "Background letter frequencies (from file my.bg):\n");
	ASSERT_HAS(out, "strands: + -\n");
	free(out);
	/* the trim line appears only with multiple-alignment adjustment */
	o = tmpfile();
	fx.ds->ma_adj = false;
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_LACKS(out, "trim:   wg=");
	free(out);
	o = tmpfile();
	fx.ds->ma_adj = true;
	fx.ds->wg = 11;
	fx.ds->ws = 1;
	fx.ds->endgaps = false;
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	snprintf(want, sizeof(want), "trim:   wg=       %8g    ws=       %8g    endgaps=  %8s\n", 11.0, 1.0, "no");
	ASSERT_HAS(out, want);
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_dataset_summary_dna_table) {
	FX fx;
	FILE *o = tmpfile();
	char *out, want[400];
	int i;
	fx_setup(&fx, 0, 0, "-dna", NULL, 0);
	print_dataset_summary(fx.ds, o);
	out = slurp(o);
	fclose(o);
	snprintf(want, sizeof(want), "PRIMARY SEQUENCES= %s\n", fx.fa);
	ASSERT_HAS(out, want);
	ASSERT_HAS(out, "CONTROL SEQUENCES= --none--\n");
	ASSERT_HAS(out, "ALPHABET= ACGT\n");
	ASSERT_LACKS(out, "ALPHABET \"");
	/* the table has three columns of name, weight, length per line (80 columns / 39) */
	ASSERT_HAS(out, "Sequence name            Weight Length  Sequence name            Weight Length  \n");
	for (i = 0; i < NSEQ; i++) {
		char name[32];
		name_of(i, name);
		snprintf(want, sizeof(want), "%-24.24s 1.0000     40", name);
		ASSERT_HAS(out, want);
	}
	free(out);
	/* with more sequences than -brief the table is left out */
	o = tmpfile();
	fx.ds->brief = 3;
	print_dataset_summary(fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_LACKS(out, "Sequence name");
	ASSERT_HAS(out, "ALPHABET= ACGT\n");
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_dataset_summary_and_command_summary_protein) {
	FX fx;
	FILE *o = tmpfile();
	char *out, *p;
	int lines;
	fx_setup(&fx, 0, 0, "-protein", "-prior addone", 0);
	print_dataset_summary(fx.ds, o);
	print_command_summary(fx.model, fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "ALPHABET= ACDEFGHIKLMNPQRSTVWY\n");
	ASSERT_LACKS(out, "strands:");
	/* 20 letter frequencies wrap onto three lines: 9, 9 and 2 entries */
	p = strstr(out, "Letter frequencies in dataset:\n");
	ck_assert(p != NULL);
	p = strchr(p, '\n') + 1;
	for (lines = 0; lines < 3; lines++) {
		char *eol = strchr(p, '\n');
		int sp = 0;
		const char *c;
		for (c = p; c < eol; c++) if (*c == ' ') sp++;
		ck_assert_int_eq(sp, lines < 2 ? 18 : 4);
		ck_assert(strncmp(p, lines == 0 ? "A " : lines == 1 ? "L " : "W ", 2) == 0);
		p = eol + 1;
	}
	ASSERT_HAS(p, "Background letter frequencies");
	free(out);
	fx_done(&fx);
}
END_TEST

/* A user alphabet is listed in full before the training set. */
START_TEST(test_dataset_summary_custom_alphabet) {
	FX fx;
	FILE *o = tmpfile();
	char *out;
	char opts[PATH_MAX + 32];
	snprintf(opts, sizeof(opts), "-alph %s/tests/common/extended_dna.alph", ut_root());
	fx_setup(&fx, 0, 0, opts, NULL, 0);
	print_dataset_summary(fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "ALPHABET \"DNA with covalent modifications\"\n");
	ASSERT_HAS(out, "A \"Adenine\" 8510A8 ~ T \"Thymine\" A89610\n");
	ASSERT_LACKS(out, "ALPHABET= ACGT");
	ASSERT_HAS(out, "TRAINING SET\n");
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_print_results_verbose_candidates_and_details) {
	FX fx;
	FILE *o = tmpfile();
	CANDIDATE *cand;
	char *out, want[700], cons50[51];
	extern bool VERBOSE;
	int w, i;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	fx.model->max_w = 50;
	cand = calloc(52, sizeof(CANDIDATE));
	for (w = 0; w <= 51; w++) cand[w].sig = BIG;
	cand[10].sig = log(1.5e-12);
	cand[10].lambda = 12.0 / 372;
	cand[10].ll = -123.4;
	cand[10].pal = true;
	strcpy(cand[10].cons, EXPECT_CONS);
	cand[8].sig = log(2.0e-3);
	cand[8].lambda = 0.25;
	cand[8].ll = 56.0;
	strcpy(cand[8].cons, "ACGTACGT");
	for (i = 0; i < 50; i++) cons50[i] = "ACGT"[i % 4];
	cons50[50] = '\0';
	cand[50].sig = log(3.0e-5);
	cand[50].lambda = 0.5;
	cand[50].ll = -2.0;
	strcpy(cand[50].cons, cons50);
	VERBOSE = true;
	print_dataset_summary(fx.ds, o);
	print_results(fx.ds, fx.model, cand, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "\nCandidate motifs:\nwidth nsites  ll        signif     consensus\n----- ------  --------- ---------- ---------\n");
	/* nsites = lambda * (total residues - sequences * (w - 1)): 12.0 for w = 10 */
	snprintf(want, sizeof(want), "%5d %6.1f %c%9.0f %5.3fe%+04.0f %-45.45s\n", 10, 12.0, 'P', -123.4, 1.5, -12.0, EXPECT_CONS);
	ASSERT_HAS(out, want);
	snprintf(want, sizeof(want), "%5d %6.1f %c%9.0f %5.3fe%+04.0f %-45.45s\n", 8, 0.25 * (480 - 12 * 7), ' ', 56.0, 2.0, -3.0, "ACGTACGT");
	ASSERT_HAS(out, want);
	/* width 50: the wildcard lowest allowed nsites is 2, and the consensus wraps after 45 columns */
	snprintf(want, sizeof(want), "%5d %6.1f %c%9.0f %5.3fe%+04.0f %-45.45s\n%35s%-45.45s\n", 50, 0.5 * 2, ' ', -2.0, 3.0, -5.0, cons50, "", cons50 + 45);
	ASSERT_HAS(out, want);
	ck_assert_int_eq(count_of(out, "\n    9 "), 0);	/* unused widths are skipped */
	/* verbose adds the p-value line and the best model summary */
	ASSERT_HAS(out, "p-value = ");
	ASSERT_HAS(out, "   E-value = ");
	snprintf(want, sizeof(want), "(best) w %3d nsites %5.1f lambda %8.7f RE/col %6.3f\n", MW,
		fx.model->lambda * (480 - 12 * 9), fx.model->lambda, fx.model->rel);
	ASSERT_HAS(out, want);
	snprintf(want, sizeof(want), "\n(best) RE %6.3f\n\n", MW * fx.model->rel);
	ASSERT_HAS(out, want);
	snprintf(want, sizeof(want), "\n(best) %s --> %s\n", fx.model->cons0, fx.model->cons);
	ASSERT_HAS(out, want);
	free(out);
	free(cand);
	fx_done(&fx);
}
END_TEST

START_TEST(test_print_results_prints_predicted_sites_when_requested) {
	FX fx;
	char *out, *std, want[400];
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	fx.ds->print_pred = true;
	cap_begin();
	out = fx_report(&fx);
	std = cap_end();
	snprintf(want, sizeof(want), "PREDICTED SITES AFTER MEME COMPLETION MOTIF 1-%s\n", EXPECT_CONS);
	ASSERT_HAS(std, want);
	snprintf(want, sizeof(want), "FINAL MODEL SIGNIFICANCE = %f\n", fx.model->logev);
	ASSERT_HAS(std, want);
	ASSERT_LACKS(out, "PREDICTED SITES");
	free(out);
	free(std);
	fx_done(&fx);
}
END_TEST

/* With an output directory print_results writes the logo and its reverse complement. */
START_TEST(test_print_results_writes_logo_files) {
	FX fx;
	char *out, *eps, path[400], want[200];
	double pa = 5 / 12.0, pg = 7 / 12.0, H, R;
	char etc[PATH_MAX + 8];
	snprintf(etc, sizeof(etc), "%s/etc", ut_root());
	setenv("MEME_DATA_DIR", etc, 1);
	fx_setup(&fx, 0, 1, "-dna", NULL, 1);
	out = fx_report(&fx);
	free(out);
	snprintf(path, sizeof(path), "%s/logo1.eps", fx.out);
	ck_assert_msg(exists(path), "no %s", path);
	eps = slurp_path(path);
	ASSERT_HAS(eps, "%!PS-Adobe-3.0 EPSF-3.0\n");
	ASSERT_HAS(eps, "/logoType (NA) def");
	ASSERT_HAS(eps, "/charsPerLine 10 def");
	/* column 1 holds G (7/12) and A (5/12): stack heights are p * (2 - H), smallest first */
	H = -(pa * log(pa) + pg * log(pg)) / log(2.0);
	R = 2 - H;
	snprintf(want, sizeof(want), "(1) startstack\n %f (A) numchar\n %f (G) numchar\nendstack\n", pa * R, pg * R);
	ASSERT_HAS(eps, want);
	/* column 2 is all A: height 2 bits */
	ASSERT_HAS(eps, "(2) startstack\n 2.000000 (A) numchar\nendstack\n");
	/* column 6 is half C, half T: 0.5 each */
	ASSERT_HAS(eps, "(6) startstack\n 0.500000 (C) numchar\n 0.500000 (T) numchar\nendstack\n");
	free(eps);
	snprintf(path, sizeof(path), "%s/logo_rc1.eps", fx.out);
	ck_assert_msg(exists(path), "no %s", path);
	eps = slurp_path(path);
	/* reverse complement: the first column of the original (G/A) is last, as C/T */
	snprintf(want, sizeof(want), "(10) startstack\n %f (T) numchar\n %f (C) numchar\nendstack\n", pa * R, pg * R);
	ASSERT_HAS(eps, want);
	free(eps);
	/* a PNG is made when Ghostscript or ImageMagick is available */
	snprintf(path, sizeof(path), "%s/logo1.png", fx.out);
	ck_assert_int_eq(exists(path), eps_to_png_possible() ? 1 : 0);
	fx_done(&fx);
}
END_TEST

/* ------------------------------------------------------------------ */
/* ceqlogo.c                                                           */
/* ------------------------------------------------------------------ */

/* The shipped EPS template, found relative to the unit-test directory. */
static void use_shipped_template(void) {
	char etc[PATH_MAX + 8];
	snprintf(etc, sizeof(etc), "%s/etc", ut_root());
	setenv("MEME_DATA_DIR", etc, 1);
}

static MOTIF_T *make_motif(ALPH_T *alph, int w, const double *v, int nsites, int ltrim, int rtrim) {
	int a = alph_size_core(alph), i, j;
	double **rows = alloc2(w, a);
	MATRIX_T *freqs;
	MOTIF_T *m;
	for (i = 0; i < w; i++) for (j = 0; j < a; j++) rows[i][j] = v[i * a + j];
	freqs = convert_matrix(rows, w, a);
	m = allocate_motif("m1", "", alph, freqs, NULL);
	set_motif_nsites(m, nsites);
	m->trim_left = ltrim;
	m->trim_right = rtrim;
	free_matrix(freqs);
	free2(rows, w);
	return m;
}

/* A: all A | A or C | all G */
static const double MOT3[12] = {
	1, 0, 0, 0,
	0.5, 0.5, 0, 0,
	0, 0, 1, 0
};

static void logo_path(char *buf, size_t n, const char *name) {
	snprintf(buf, n, "%s/%s", tmpdir_path, name);
}

START_TEST(test_cl_create1_stacks_and_dimensions) {
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char path[400], *eps;
	use_shipped_template();
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 0, 0, 0);
	logo_path(path, sizeof(path), "logo");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "logo.eps");
	eps = slurp_path(path);
	/* width = stacks + 2 = 5 cm, height 7.5 cm; points = cm * 72 / 2.54 truncated */
	ASSERT_HAS(eps, "%%BoundingBox:   0  0  141 212 \n");
	ASSERT_HAS(eps, "/logoType (NA) def");
	ASSERT_HAS(eps, "/logoWidth 5 cm def");
	ASSERT_HAS(eps, "/totalHeight 7.5 cm def");
	ASSERT_HAS(eps, "/logoHeight 7.5 cm def");
	ASSERT_HAS(eps, "/charsPerLine 3 def");
	ASSERT_HAS(eps, "/yaxisBits  2 def % bits");
	ASSERT_HAS(eps, "/yaxisLabel (bits) def");
	ASSERT_HAS(eps, "/logoTitle () def");
	ASSERT_HAS(eps, "/xaxis true def");
	ASSERT_HAS(eps, "/outline false def");
	ASSERT_HAS(eps, "/fineprint (prog ");
	/* stack heights are p * (2 - H); lines with zero height are left out */
	ASSERT_HAS(eps, "StartLine\n(1) startstack\n 2.000000 (A) numchar\nendstack\n\n"
		"(2) startstack\n 0.500000 (A) numchar\n 0.500000 (C) numchar\nendstack\n\n"
		"(3) startstack\n 2.000000 (G) numchar\nendstack\n\nEndLine\n");
	free(eps);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create1_small_sample_correction_and_error_bars) {
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char path[400], *eps, want[300];
	double e = 3.0 / (2 * log(2.0) * 10);
	use_shipped_template();
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 10, 0, 0);
	logo_path(path, sizeof(path), "ssc");
	CL_create1(m, true, true, "prog", path, true, false);
	logo_path(path, sizeof(path), "ssc.eps");
	eps = slurp_path(path);
	/* e(n) = (s - 1) / (2 ln 2 n) is taken off the information of each column and drawn as an I-beam */
	snprintf(want, sizeof(want), "(1) startstack\n %f (A) numchar\n %f Ibeam\nendstack\n", 2 - e, e);
	ASSERT_HAS(eps, want);
	snprintf(want, sizeof(want), "(2) startstack\n %f (A) numchar\n %f (C) numchar\n %f Ibeam\nendstack\n",
		0.5 * (1 - e), 0.5 * (1 - e), e);
	ASSERT_HAS(eps, want);
	free(eps);
	/* without correction the heights are the plain information */
	logo_path(path, sizeof(path), "plain");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "plain.eps");
	eps = slurp_path(path);
	ASSERT_HAS(eps, "(1) startstack\n 2.000000 (A) numchar\nendstack\n");
	ASSERT_LACKS(eps, "Ibeam\nendstack");
	free(eps);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create2_two_logos_labels_and_shift) {
	ALPH_T *alph = alph_dna();
	static const double TWO[8] = {0, 1, 0, 0, 0, 0, 0, 1};
	MOTIF_T *a, *b;
	char path[400], *eps;
	use_shipped_template();
	tmpdir_make();
	a = make_motif(alph, 3, MOT3, 0, 0, 0);
	b = make_motif(alph, 2, TWO, 0, 0, 0);
	logo_path(path, sizeof(path), "two");
	/* a positive shift moves the first logo right: 2 blank stacks at its start */
	CL_create2(a, "First", b, "Second", false, false, 0, 0, 2, "prog", path, true, false);
	logo_path(path, sizeof(path), "two.eps");
	eps = slurp_path(path);
	ASSERT_HAS(eps, "/logoTitle (First) def");
	ASSERT_HAS(eps, "/xaxisLabel (Second) def");
	/* two lines: height 15 cm, 7.5 cm per line; widest line is 2 blanks + 3 stacks */
	ASSERT_HAS(eps, "/totalHeight 15 cm def");
	ASSERT_HAS(eps, "/logoHeight 7.5 cm def");
	ASSERT_HAS(eps, "/charsPerLine 5 def");
	ASSERT_HAS(eps, "/logoWidth 7 cm def");
	ASSERT_HAS(eps, "%%BoundingBox:   0  0  198 425 \n");
	ck_assert_int_eq(count_of(eps, "StartLine\n"), 2);
	ASSERT_HAS(eps, "StartLine\n() startstack\nendstack\n\n() startstack\nendstack\n\n(1) startstack\n");
	ASSERT_HAS(eps, "EndLine\n\nStartLine\n(1) startstack\n 2.000000 (C) numchar\nendstack\n\n(2) startstack\n 2.000000 (T) numchar");
	free(eps);
	/* a negative shift moves the second logo instead */
	logo_path(path, sizeof(path), "neg");
	CL_create2(a, NULL, b, NULL, false, false, 0, 0, -2, "prog", path, true, false);
	logo_path(path, sizeof(path), "neg.eps");
	eps = slurp_path(path);
	ASSERT_HAS(eps, "/charsPerLine 4 def");
	ASSERT_HAS(eps, "StartLine\n(1) startstack\n 2.000000 (A) numchar");
	ASSERT_HAS(eps, "EndLine\n\nStartLine\n() startstack\nendstack\n\n() startstack\nendstack\n\n(1) startstack\n 2.000000 (C) numchar");
	free(eps);
	/* explicit logo size in cm */
	logo_path(path, sizeof(path), "size");
	CL_create2(a, NULL, NULL, NULL, false, false, 5.0, 10.0, 0, "prog", path, true, false);
	logo_path(path, sizeof(path), "size.eps");
	eps = slurp_path(path);
	ASSERT_HAS(eps, "/logoWidth 10 cm def");
	ASSERT_HAS(eps, "/totalHeight 5 cm def");
	ASSERT_HAS(eps, "%%BoundingBox:   0  0  283 141 \n");
	free(eps);
	destroy_motif(a);
	destroy_motif(b);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create_trimmed_columns_are_muted) {
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char path[400], *eps;
	use_shipped_template();
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 0, 1, 1);
	logo_path(path, sizeof(path), "trim");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "trim.eps");
	eps = slurp_path(path);
	/* the trimmed first and last column are drawn in muted colours */
	ASSERT_HAS(eps, "StartLine\nMuteColour\nDrawTrimEdge\n1 DrawTrimBg\n(1) startstack\n");
	ASSERT_HAS(eps, "endstack\n\nDrawTrimEdge\nRestoreColour\n(2) startstack\n");
	ASSERT_HAS(eps, "endstack\n\nMuteColour\n1 DrawTrimBg\n(3) startstack\n");
	ASSERT_HAS(eps, "endstack\n\nRestoreColour\nEndLine\n");
	free(eps);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create_protein_alphabet) {
	ALPH_T *alph = alph_protein();
	double v[40];
	MOTIF_T *m;
	char path[400], *eps, want[200];
	int i;
	use_shipped_template();
	tmpdir_make();
	for (i = 0; i < 40; i++) v[i] = 0;
	v[0] = 1.0;		/* A */
	v[20 + 18] = 1.0;	/* W */
	m = make_motif(alph, 2, v, 0, 0, 0);
	logo_path(path, sizeof(path), "aa");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "aa.eps");
	eps = slurp_path(path);
	ASSERT_HAS(eps, "/logoType (AA) def");
	ASSERT_HAS(eps, "/yaxisBits  4.32193 def % bits");
	snprintf(want, sizeof(want), "(1) startstack\n %f (A) numchar\n", log(20.0) / log(2.0));
	ASSERT_HAS(eps, want);
	snprintf(want, sizeof(want), "(2) startstack\n %f (W) numchar\n", log(20.0) / log(2.0));
	ASSERT_HAS(eps, want);
	free(eps);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

/* The colour dictionary lists each core letter's colour, then a lightened copy
 * (lightness raised by two thirds of the way to white, hue and saturation kept). */
static void ref_lighten(double *r, double *g, double *b) {
	double mx = fmax(*r, fmax(*g, *b)), mn = fmin(*r, fmin(*g, *b)), d = mx - mn;
	double h = 0, s = 0, l = (mx + mn) / 2, c, x, m, hp;
	double rr, gg, bb;
	if (d > 0) {
		s = d / (1 - fabs(2 * l - 1));
		if (mx == *r) h = fmod((*g - *b) / d + 6, 6);
		else if (mx == *g) h = (*b - *r) / d + 2;
		else h = (*r - *g) / d + 4;
	}
	l += (1 - l) * 2.0 / 3.0;
	c = (1 - fabs(2 * l - 1)) * s;
	hp = h;
	x = c * (1 - fabs(fmod(hp, 2) - 1));
	m = l - c / 2;
	if (hp < 1) { rr = c; gg = x; bb = 0; }
	else if (hp < 2) { rr = x; gg = c; bb = 0; }
	else if (hp < 3) { rr = 0; gg = c; bb = x; }
	else if (hp < 4) { rr = 0; gg = x; bb = c; }
	else if (hp < 5) { rr = x; gg = 0; bb = c; }
	else { rr = c; gg = 0; bb = x; }
	*r = rr + m;
	*g = gg + m;
	*b = bb + m;
}

static void check_colour_dicts(ALPH_T *alph, const char *eps) {
	const char *muted = strstr(eps, "/mutedColourDict <<");
	const char *full = strstr(eps, "/fullColourDict <<");
	int i;
	ck_assert(muted != NULL && full != NULL);
	for (i = 0; i < alph_size_core(alph); i++) {
		char want[100], key[16];
		double r = alph_colour_r(alph, i) / 255.0, g = alph_colour_g(alph, i) / 255.0, b = alph_colour_b(alph, i) / 255.0;
		snprintf(key, sizeof(key), " (%c)  [", alph_char(alph, i));
		snprintf(want, sizeof(want), " (%c)  [%.4f %.4f %.4f]\n", alph_char(alph, i), r, g, b);
		ck_assert_msg(strncmp(strstr(full, key), want, strlen(want)) == 0, "full colour of %c", alph_char(alph, i));
		ref_lighten(&r, &g, &b);
		{
			const char *line = strstr(muted, key);
			double pr, pg, pb;
			ck_assert_int_eq(sscanf(line + strlen(key), "%lf %lf %lf", &pr, &pg, &pb), 3);
			MEME_UT_ASSERT_NEAR(pr, r, 1.5e-4);
			MEME_UT_ASSERT_NEAR(pg, g, 1.5e-4);
			MEME_UT_ASSERT_NEAR(pb, b, 1.5e-4);
		}
	}
}

START_TEST(test_cl_create_colour_dictionaries) {
	ALPH_T *dna = alph_dna(), *aa = alph_protein();
	double v[40];
	MOTIF_T *m;
	char path[400], *eps;
	int i;
	use_shipped_template();
	tmpdir_make();
	m = make_motif(dna, 3, MOT3, 0, 0, 0);
	logo_path(path, sizeof(path), "c1");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "c1.eps");
	eps = slurp_path(path);
	check_colour_dicts(dna, eps);
	free(eps);
	destroy_motif(m);
	for (i = 0; i < 40; i++) v[i] = 0.05;
	m = make_motif(aa, 2, v, 0, 0, 0);
	logo_path(path, sizeof(path), "c2");
	CL_create1(m, false, false, "prog", path, true, false);
	logo_path(path, sizeof(path), "c2.eps");
	eps = slurp_path(path);
	check_colour_dicts(aa, eps);
	free(eps);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(dna);
	alph_release(aa);
}
END_TEST

/* A template of our own lists every token, so each substitution can be read directly. */
static const char *TOKEN_TEMPLATE =
	"title={$TITLE}\n"
	"creator={$CREATOR}\n"
	"bw={$BOUNDINGWIDTH} bh={$BOUNDINGHEIGHT}\n"
	"type={$LOGOTYPE}\n"
	"lw={$LOGOWIDTH} lh={$LOGOHEIGHT} line={$LOGOLINEHEIGHT}\n"
	"yaxis={$YAXIS} ylabel={$YAXISLABEL} bits={$BARBITS} tic={$TICBITS}\n"
	"numbering={$NUMBERING} xlabel={$XAXISLABEL} ends={$SHOWENDS}\n"
	"fine={$FINEPRINT}\n"
	"chars={$CHARSPERLINE} box={$SHOWINGBOX} outline={$OUTLINE} ssc={$SSC} errbar={$ERRBAR}\n"
	"ibeam={$ERRORBARFRACTION}\n"
	"fonts={$FONTSIZE},{$TITLEFONTSIZE},{$SMALLFONTSIZE} margins={$TOPMARGIN},{$BOTTOMMARGIN}\n"
	"date={$CREATIONDATE}\n"
	"two={$TITLE}-{$CREATOR}\n"
	"unclosed {$TITLE here\n"
	"plain braces { } and {x}\n"
	"{$COLORDICT}"
	"{$DATA}";

static char *render_with_template(const char *tmpl, MOTIF_T *a, char *la, MOTIF_T *b, char *lb,
		bool errbars, bool ssc, double h, double w, int shift) {
	char dir[400], path[500], *r;
	snprintf(dir, sizeof(dir), "%s/data", tmpdir_path);
	mkdir(dir, 0700);
	snprintf(path, sizeof(path), "%s/template.eps", dir);
	write_text(path, tmpl);
	setenv("MEME_DATA_DIR", dir, 1);
	snprintf(path, sizeof(path), "%s/out", tmpdir_path);
	CL_create2(a, la, b, lb, errbars, ssc, h, w, shift, "prog", path, true, false);
	snprintf(path, sizeof(path), "%s/out.eps", tmpdir_path);
	r = slurp_path(path);
	return r;
}

START_TEST(test_cl_create2_template_tokens) {
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char *r, line[300];
	int d, mo, y, hh, mi, ss;
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 10, 0, 0);
	r = render_with_template(TOKEN_TEMPLATE, m, "Ttl", NULL, NULL, true, true, 0, 0, 0);
	ASSERT_HAS(r, "title=Ttl\ncreator=Ceqlogo\n");
	/* 3 stacks + 2 = 5 cm wide, 7.5 cm high */
	ASSERT_HAS(r, "bw=141 bh=212\n");
	ASSERT_HAS(r, "type=NA\n");
	ASSERT_HAS(r, "lw=5 lh=7.5 line=7.5\n");
	ASSERT_HAS(r, "yaxis=true ylabel=bits bits=2 tic=1\n");
	ASSERT_HAS(r, "numbering=true xlabel= ends=false\n");
	ASSERT_HAS(r, "chars=3 box=false outline=false ssc=true errbar=true\n");
	ASSERT_HAS(r, "ibeam=1.0\n");
	ASSERT_HAS(r, "fonts=12,12,6 margins=0.9,0.9\n");
	ASSERT_HAS(r, "two=Ttl-Ceqlogo\n");
	/* a token with no closing brace is reported and the line copied through */
	ASSERT_HAS(r, "unclosed {$TITLE here\n");
	ASSERT_HAS(r, "plain braces { } and {x}\n");
	/* fine print is "<program> dd.mm.yy HH:MM"; creation date has seconds */
	line_of(r, "fine=", line, sizeof(line));
	ck_assert_int_eq(sscanf(line, "fine=prog %2d.%2d.%2d %2d:%2d", &d, &mo, &y, &hh, &mi), 5);
	ck_assert_int_eq((int)strlen(line), (int)strlen("fine=prog dd.mm.yy HH:MM"));
	ck_assert(d >= 1 && d <= 31 && mo >= 1 && mo <= 12 && hh <= 23 && mi <= 59);
	line_of(r, "date=", line, sizeof(line));
	ck_assert_int_eq(sscanf(line, "date=%2d.%2d.%2d %2d:%2d:%2d", &d, &mo, &y, &hh, &mi, &ss), 6);
	ck_assert(ss <= 61);
	/* dictionaries and data come last */
	ASSERT_HAS(r, "/fullColourDict <<\n (A)  [");
	ASSERT_HAS(r, "StartLine\n(1) startstack\n");
	free(r);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create2_template_token_variants) {
	ALPH_T *alph = alph_protein();
	double v[40];
	MOTIF_T *a, *b;
	char *r;
	int i;
	tmpdir_make();
	for (i = 0; i < 40; i++) v[i] = 0.05;
	a = make_motif(alph, 2, v, 0, 0, 0);
	b = make_motif(alph, 1, v, 0, 0, 0);
	r = render_with_template(TOKEN_TEMPLATE, a, "A", b, "B", false, false, 0, 0, 0);
	/* protein logo, two lines, label of the second motif on the x axis */
	ASSERT_HAS(r, "title=A\n");
	ASSERT_HAS(r, "type=AA\n");
	ASSERT_HAS(r, "bits=4.32193 ");
	ASSERT_HAS(r, "xlabel=B ");
	ASSERT_HAS(r, "ssc=false errbar=false\n");
	/* 2 stacks + 2 = 4 cm wide; two lines of 7.5 cm; 15 * 28.346 = 425 */
	ASSERT_HAS(r, "bw=113 bh=425\n");
	ASSERT_HAS(r, "lw=4 lh=15 line=7.5\n");
	ASSERT_HAS(r, "chars=2 ");
	free(r);
	/* a very long logo is capped at 30 cm */
	destroy_motif(a);
	{
		double *big = calloc(60 * 20, sizeof(double));
		for (i = 0; i < 60; i++) big[i * 20] = 1.0;
		a = make_motif(alph, 60, big, 0, 0, 0);
		free(big);
		r = render_with_template(TOKEN_TEMPLATE, a, NULL, NULL, NULL, false, false, 0, 0, 0);
		ASSERT_HAS(r, "lw=30 ");
		ASSERT_HAS(r, "chars=60 ");
		ASSERT_HAS(r, "bw=850 ");
		free(r);
	}
	destroy_motif(a);
	destroy_motif(b);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

START_TEST(test_cl_create_no_output_when_nothing_requested) {
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char path[400];
	use_shipped_template();
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 0, 0, 0);
	logo_path(path, sizeof(path), "none");
	CL_create1(m, false, false, "prog", path, false, false);
	logo_path(path, sizeof(path), "none.eps");
	ck_assert(!exists(path));
	logo_path(path, sizeof(path), "none.png");
	ck_assert(!exists(path));
	/* PNG only: the intermediate EPS is deleted; the PNG exists if a converter does */
	logo_path(path, sizeof(path), "pngonly");
	CL_create1(m, false, false, "prog", path, false, true);
	logo_path(path, sizeof(path), "pngonly.eps");
	ck_assert(!exists(path));
	logo_path(path, sizeof(path), "pngonly.png");
	ck_assert_int_eq(exists(path), eps_to_png_possible() ? 1 : 0);
	destroy_motif(m);
	rmrf(tmpdir_path);
	alph_release(alph);
}
END_TEST

/* Error exits (status 255) */
START_TEST(test_cl_create_unknown_template_token_exits) {
	expect_stderr("Invalid parameter in template: ");
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 0, 0, 0);
	free(render_with_template("{$NO_SUCH_TOKEN}\n", m, NULL, NULL, NULL, false, false, 0, 0, 0));
}
END_TEST

START_TEST(test_cl_create_missing_template_exits) {
	expect_stderr("Cannot open file");
	ALPH_T *alph = alph_dna();
	MOTIF_T *m;
	char path[400];
	tmpdir_make();
	m = make_motif(alph, 3, MOT3, 0, 0, 0);
	snprintf(path, sizeof(path), "%s/empty", tmpdir_path);
	mkdir(path, 0700);
	setenv("MEME_DATA_DIR", path, 1);
	snprintf(path, sizeof(path), "%s/out", tmpdir_path);
	CL_create1(m, false, false, "prog", path, true, false);
}
END_TEST

START_TEST(test_cl_create2_mismatched_alphabets_exit) {
	expect_stderr("do not match");
	ALPH_T *dna = alph_dna(), *aa = alph_protein();
	double v[20];
	MOTIF_T *a, *b;
	char path[400];
	int i;
	use_shipped_template();
	tmpdir_make();
	for (i = 0; i < 20; i++) v[i] = 0.05;
	a = make_motif(dna, 3, MOT3, 0, 0, 0);
	b = make_motif(aa, 1, v, 0, 0, 0);
	snprintf(path, sizeof(path), "%s/out", tmpdir_path);
	CL_create2(a, NULL, b, NULL, false, false, 0, 0, 0, "prog", path, true, false);
}
END_TEST

START_TEST(test_cl_create_unnormalised_column_exits) {
	expect_stderr("Motif probabilities do not sum to 1.");
	ALPH_T *dna = alph_dna();
	static const double bad[4] = {0.1, 0.1, 0.1, 0.1};
	MOTIF_T *m;
	char path[400];
	use_shipped_template();
	tmpdir_make();
	m = make_motif(dna, 1, bad, 0, 0, 0);
	snprintf(path, sizeof(path), "%s/out", tmpdir_path);
	CL_create1(m, false, false, "prog", path, true, false);
}
END_TEST

/* ------------------------------------------------------------------ */
/* eps2png.c                                                           */
/* ------------------------------------------------------------------ */

static const char *TINY_EPS = "%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 20 20\n"
	"0 0 20 20 rectfill\nshowpage\n";

static int is_png_file(const char *path) {
	FILE *f = fopen(path, "rb");
	unsigned char sig[8];
	size_t n;
	static const unsigned char want[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
	if (!f) return 0;
	n = fread(sig, 1, 8, f);
	fclose(f);
	return n == 8 && memcmp(sig, want, 8) == 0;
}

/* Whether a PNG appears depends on the configured Ghostscript or convert; the
 * answer must agree with eps_to_png_possible(). */
START_TEST(test_eps_to_png2_makes_png_iff_possible) {
	char eps[400], png[400];
	tmpdir_make();
	snprintf(eps, sizeof(eps), "%s/t.eps", tmpdir_path);
	snprintf(png, sizeof(png), "%s/t.png", tmpdir_path);
	write_text(eps, TINY_EPS);
	eps_to_png2(eps, png);
	if (eps_to_png_possible()) ck_assert_msg(is_png_file(png), "no PNG made although conversion is possible");
	else ck_assert(!exists(png));
	ck_assert(exists(eps));
	rmrf(tmpdir_path);
}
END_TEST

START_TEST(test_eps_to_png_uses_path_with_extensions) {
	char base[400], eps[420], png[420];
	tmpdir_make();
	snprintf(base, sizeof(base), "%s/logo", tmpdir_path);
	snprintf(eps, sizeof(eps), "%s.eps", base);
	snprintf(png, sizeof(png), "%s.png", base);
	write_text(eps, TINY_EPS);
	eps_to_png(base);
	if (eps_to_png_possible()) ck_assert(is_png_file(png));
	else ck_assert(!exists(png));
	rmrf(tmpdir_path);
}
END_TEST

/* ------------------------------------------------------------------ */
/* more coverage                                                       */
/* ------------------------------------------------------------------ */

START_TEST(test_replace_xml_chars_fits_and_overflows) {
	char buf[64], small[4];
	int extra = -1;
	char *r;
	r = replace_xml_chars("a&b<c>\"d\"", buf, sizeof(buf), 1, &extra);
	ck_assert_str_eq(r, "a&amp;b&lt;c&gt;&quot;d&quot;");
	ck_assert(r == buf);
	ck_assert_int_eq(extra, 0);
	replace_xml_chars("a&b<c>\"d\"", buf, sizeof(buf), 0, &extra);
	ck_assert_str_eq(buf, "a&amp;b&lt;c&gt;\"d\"");
	replace_xml_chars("t\tn\nr\r", buf, sizeof(buf), 1, &extra);
	ck_assert_str_eq(buf, "t&#9;n&#10;r&#13;");
	replace_xml_chars("t\tn\nr\r", buf, sizeof(buf), 0, &extra);
	ck_assert_str_eq(buf, "t\tn\nr\r");
	replace_xml_chars("caf\xC3\xA9 \x01\xE2\x82\xAC", buf, sizeof(buf), 0, &extra);
	ck_assert_str_eq(buf, "caf\xC3\xA9 \xE2\x82\xAC");
	/* extra may be NULL */
	r = replace_xml_chars("x<y", buf, sizeof(buf), 0, NULL);
	ck_assert_str_eq(r, "x&lt;y");
	/* a buffer of 4 holds 3 characters; the full result "a&amp;b" needs 8 with the terminator */
	r = replace_xml_chars("a&b", small, sizeof(small), 0, &extra);
	ck_assert_str_eq(r, "a&a");
	ck_assert_int_eq(extra, 8 - 4);
}
END_TEST

START_TEST(test_replace_xml_chars2_grows_buffer) {
	char *buf = malloc(4);
	int size = 4;
	char *r;
	strcpy(buf, "xy");
	/* fits: nothing grows */
	r = replace_xml_chars2("a", &buf, &size, 2, 0);
	ck_assert_str_eq(buf, "xya");
	ck_assert(r == buf + 2);
	ck_assert_int_eq(size, 4);
	/* too long: the buffer grows to hold offset + result + terminator (2 + 13 + 1) */
	r = replace_xml_chars2("<&>", &buf, &size, 2, 0);
	ck_assert_str_eq(buf, "xy&lt;&amp;&gt;");
	ck_assert(r == buf + 2);
	ck_assert_int_eq(size, 16);
	free(buf);
}
END_TEST

/* A motif wider than a quarter of the swath cannot be scanned in swaths. */
START_TEST(test_score_tile_diagram_hit_list_rejects_huge_motif) {
	expect_stderr("Maximum motif width 25001 is too large");
	ALPH_T *alph = alph_dna();
	static int tab_dummy[1][4];
	LO *lo = make_lo(alph, 1, 1, (const int (*)[4])tab_dummy);
	LO *los[1];
	double *pv[1];
	char seq[] = "A";
	los[0] = lo;
	pv[0] = pv_table(1e-5);
	lo->w = 25001;	/* only the width is read before the check */
	score_tile_diagram(NULL, alph, NULL, seq, 1, los, 1, Norc, false, false, false,
		pv, 1e-4, 1e-4, false, true, "x");
}
END_TEST

START_TEST(test_print_results_non_classic_objective_adds_p_value) {
	FX fx;
	FILE *o;
	char *out, line[400], mant[4], *q;
	double m;
	int e;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	fx.ds->objfun = DE;
	o = tmpfile();
	print_dataset_summary(fx.ds, o);
	{
		CANDIDATE *cand = calloc(fx.model->max_w + 2, sizeof(CANDIDATE));
		print_results(fx.ds, fx.model, cand, o);
		free(cand);
	}
	out = slurp(o);
	fclose(o);
	line_of(out, "MOTIF RATTCYGTAC MEME-1", line, sizeof(line));
	ASSERT_HAS(out, "  p-value = ");
	ASSERT_HAS(out, "  E-value = ");
	q = strstr(out, "  p-value = ") + 12;
	memcpy(mant, q, 3);
	mant[3] = '\0';
	m = atof(mant);
	e = atoi(q + 4);
	ck_assert_msg(fabs(log10(m) + e - fx.model->logpv / log(10.0)) < 0.03, "p-value %g e%d vs logpv %g", m, e, fx.model->logpv);
	free(out);
	fx_done(&fx);
}
END_TEST

/* Several hits on one sequence make a diagram that has to wrap before the page edge. */
START_TEST(test_print_summary_wraps_long_diagram) {
	FX fx;
	char *out, *p, *eol;
	const char *sum;
	g_extra_copies = 1;
	fx_setup(&fx, 0, 0, "-dna", NULL, 1);
	out = fx_report(&fx);
	sum = strstr(out, "SUMMARY OF MOTIFS");
	p = strstr(sum, "s05                      ");
	ck_assert(p != NULL);
	eol = strchr(p, '\n');
	ck_assert_msg(eol[-1] == '\\', "first line should end in a backslash: [%.*s]", (int)(eol - p), p);
	ck_assert_msg(strncmp(eol + 1, "    ", 4) == 0 && eol[5] != ' ', "continuation indented by 4");
	{
		const char *end = strchr(eol + 1, '\n');
		char *chunk = malloc(end - p + 1);
		memcpy(chunk, p, end - p);
		chunk[end - p] = '\0';
		ck_assert_int_eq(count_of(chunk, "[+1("), 3);
		free(chunk);
	}
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_dataset_summary_rna) {
	FX fx;
	FILE *o = tmpfile();
	char *out;
	fx_setup(&fx, 0, 0, "-rna", NULL, 0);
	print_dataset_summary(fx.ds, o);
	out = slurp(o);
	fclose(o);
	ASSERT_HAS(out, "ALPHABET= ACGU\n");
	ASSERT_LACKS(out, "ALPHABET= ACGT");
	free(out);
	fx_done(&fx);
}
END_TEST

START_TEST(test_xml_model_escapes_file_names_and_shows_evalue) {
	FX fx;
	char *x;
	fx_setup(&fx, 0, 0, "-dna", NULL, 0);
	fx.ds->evt = 0.01;
	fx.ds->pspfile = "a<b.psp";
	fx.ds->plib_name = "mix&match";
	fx.ds->bfile = "my\"bg\".freq";
	x = fx_xml(&fx, "r", 0);
	ASSERT_HAS(x, "<evalue_threshold>0.01</evalue_threshold>\n");
	ASSERT_HAS(x, "<psp_file>a&lt;b.psp</psp_file>\n");
	ASSERT_HAS(x, "<priors_file>mix&amp;match</priors_file>\n");
	ASSERT_HAS(x, "<background_frequencies source=\"my&quot;bg&quot;.freq\" order=\"0\">");
	free(x);
	fx_done(&fx);
}
END_TEST

/* Colours with every ordering of red, green and blue, a grey and a dark one,
 * so that each branch of the lightening code is used. */
START_TEST(test_cl_create_lightens_every_hue_ordering) {
	char apath[400], path[400], *eps;
	ALPH_T *alph;
	double v[9];
	MOTIF_T *m;
	int i;
	use_shipped_template();
	tmpdir_make();
	snprintf(apath, sizeof(apath), "%s/colours.alph", tmpdir_path);
	write_text(apath,
		"ALPHABET \"Colours\"\n"
		"a \"a\" 14C864\n"	/* r < b < g */
		"b \"b\" 1464C8\n"	/* r < g <= b */
		"c \"c\" 64C814\n"	/* b <= r < g */
		"d \"d\" C81464\n"	/* g <= b <= r */
		"e \"e\" 6414C8\n"	/* g <= r <= b */
		"f \"f\" C86414\n"	/* b <= g <= r */
		"g \"g\" 808080\n"	/* grey */
		"h \"h\" 3C0000\n"	/* dark red: lightness under 0.25 */
		"i \"i\" F0E6C8\n");	/* light */
	alph = alph_load(apath, false);
	ck_assert(alph != NULL);
	ck_assert_int_eq(alph_size_core(alph), 9);
	for (i = 0; i < 9; i++) v[i] = 1.0 / 9;
	m = make_motif(alph, 1, v, 0, 0, 0);
	snprintf(path, sizeof(path), "%s/col", tmpdir_path);
	CL_create1(m, false, false, "prog", path, true, false);
	snprintf(path, sizeof(path), "%s/col.eps", tmpdir_path);
	eps = slurp_path(path);
	check_colour_dicts(alph, eps);
	/* a grey keeps its hue-less form: 128/255 lightened by two thirds of the gap to white */
	ASSERT_HAS(eps, " (g)  [0.5020 0.5020 0.5020]\n");
	ASSERT_HAS(eps, " (g)  [0.8340 0.8340 0.8340]\n");
	free(eps);
	destroy_motif(m);
	alph_release(alph);
	rmrf(tmpdir_path);
}
END_TEST


/* Letter frequencies of a sequence. Sequences with an A are left out: see
 * bugs-output.md, B2. */
START_TEST(test_get_seq_comp_frequencies) {
	ALPH_T *alph = alph_dna();
	char s1[] = "CCGT", s2[] = "";
	ARRAY_T *f = get_seq_comp(alph, NULL, s1);
	MEME_UT_ASSERT_NEAR(get_array_item(1, f), 0.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(2, f), 0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 0.25, 1e-12);
	free_array(f);
	/* an empty sequence gives the uniform distribution */
	f = get_seq_comp(alph, NULL, s2);
	MEME_UT_ASSERT_NEAR(get_array_item(0, f), 0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(get_array_item(3, f), 0.25, 1e-12);
	free_array(f);
	alph_release(alph);
}
END_TEST

static Suite *make_output_suite(void) {
	Suite *s = suite_create("output");
	TCase *tc;

	tc = tcase_create("xml-out");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_xmlify_escapes_markup);
	tcase_add_test(tc, test_xmlify_quote_and_whitespace_flag);
	tcase_add_test(tc, test_xmlify_utf8_roundtrip);
	tcase_add_test(tc, test_xmlify_drops_invalid_xml_characters);
	tcase_add_test(tc, test_xmlify_long_forms_are_skipped);
	tcase_add_test(tc, test_xmlify_truncated_multibyte_stops);
	tcase_add_test(tc, test_xmlify_reuses_buffer);
	tcase_add_exit_test(tc, test_xmlify_stray_continuation_byte_exits, 1);
	tcase_add_exit_test(tc, test_xmlify_ff_byte_exits, 1);
	tcase_add_exit_test(tc, test_xmlify_fe_byte_exits, 1);
	tcase_add_exit_test(tc, test_xmlify_bad_continuation_exits, 1);
	tcase_add_exit_test(tc, test_xmlify_overlong_two_byte_exits, 1);
	tcase_add_exit_test(tc, test_xmlify_overlong_three_byte_exits, 1);
	tcase_add_test(tc, test_replace_xml_chars_fits_and_overflows);
	tcase_add_test(tc, test_replace_xml_chars2_grows_buffer);
	suite_add_tcase(s, tc);

	tc = tcase_create("mast-util");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_score_it_forward_matches_window_sums);
	tcase_add_test(tc, test_score_it_reverse_complement);
	tcase_add_test(tc, test_score_it_two_motifs_and_short_sequence);
	tcase_add_test(tc, test_score_it_wildcard_letter);
	tcase_add_test(tc, test_score_sequence_strand_modes);
	tcase_add_test(tc, test_qfast_closed_forms);
	tcase_add_test(tc, test_create_diagram_blocks_and_spacers);
	tcase_add_test(tc, test_create_diagram_best_motifs_only);
	tcase_add_test(tc, test_create_diagram_edges);
	tcase_add_test(tc, test_create_diagram_hit_list);
	tcase_add_test(tc, test_print_diagram_wraps_after_underscore);
	tcase_add_test(tc, test_score_tile_diagram_single_motif);
	tcase_add_test(tc, test_score_tile_diagram_overlap_resolution);
	tcase_add_test(tc, test_score_tile_diagram_reverse_strand_hit);
	tcase_add_test(tc, test_score_tile_diagram_sequence_p_values);
	tcase_add_test(tc, test_score_tile_diagram_hit_list_across_swaths);
	tcase_add_exit_test(tc, test_score_tile_diagram_hit_list_rejects_huge_motif, 1);
	tcase_add_test(tc, test_get_seq_comp_frequencies);
	suite_add_tcase(s, tc);

	tc = tcase_create("display-pure");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_get_aligned_sequence_parts_plus_strand);
	tcase_add_test(tc, test_get_aligned_sequence_parts_flank_clipping);
	tcase_add_test(tc, test_get_aligned_sequence_parts_minus_strand);
	tcase_add_test(tc, test_get_consensus_levels);
	tcase_add_test(tc, test_get_consensus_tie_order_and_protein_wildcard);
	tcase_add_test(tc, test_get_single_letter_consensus_ambiguity_codes);
	tcase_add_test(tc, test_print_theta_probability_format);
	tcase_add_test(tc, test_print_theta_simplified_format);
	tcase_add_test(tc, test_print_wij_hex_digits);
	tcase_add_test(tc, test_print_zij_single_and_both_strands);
	suite_add_tcase(s, tc);

	tc = tcase_create("display-model");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_print_results_motif_header_and_matrices);
	tcase_add_test(tc, test_print_results_entropy_bars_and_levels);
	tcase_add_test(tc, test_print_results_site_alignment_blocks_and_diagrams);
	tcase_add_test(tc, test_print_results_fasta_site_format);
	tcase_add_test(tc, test_print_results_both_strands);
	tcase_add_test(tc, test_record_results_summary);
	tcase_add_test(tc, test_print_meme_file_xml_structure);
	tcase_add_test(tc, test_print_meme_file_xml_both_strands);
	tcase_add_test(tc, test_print_results_and_xml_brief);
	tcase_add_test(tc, test_noise_group_limits_listing_and_totals);
	tcase_add_test(tc, test_command_summary_objective_labels);
	tcase_add_test(tc, test_command_summary_options_and_dataset_fields);
	tcase_add_test(tc, test_dataset_summary_dna_table);
	tcase_add_test(tc, test_dataset_summary_and_command_summary_protein);
	tcase_add_test(tc, test_dataset_summary_custom_alphabet);
	tcase_add_test(tc, test_print_results_verbose_candidates_and_details);
	tcase_add_test(tc, test_print_results_prints_predicted_sites_when_requested);
	tcase_add_test(tc, test_print_results_writes_logo_files);
	tcase_add_test(tc, test_print_results_non_classic_objective_adds_p_value);
	tcase_add_test(tc, test_print_summary_wraps_long_diagram);
	tcase_add_test(tc, test_dataset_summary_rna);
	tcase_add_test(tc, test_xml_model_escapes_file_names_and_shows_evalue);
	suite_add_tcase(s, tc);

	tc = tcase_create("ceqlogo");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_cl_create1_stacks_and_dimensions);
	tcase_add_test(tc, test_cl_create1_small_sample_correction_and_error_bars);
	tcase_add_test(tc, test_cl_create2_two_logos_labels_and_shift);
	tcase_add_test(tc, test_cl_create_trimmed_columns_are_muted);
	tcase_add_test(tc, test_cl_create_protein_alphabet);
	tcase_add_test(tc, test_cl_create_colour_dictionaries);
	tcase_add_test(tc, test_cl_create2_template_tokens);
	tcase_add_test(tc, test_cl_create2_template_token_variants);
	tcase_add_test(tc, test_cl_create_no_output_when_nothing_requested);
	tcase_add_test(tc, test_cl_create_lightens_every_hue_ordering);
	tcase_add_exit_test(tc, test_cl_create_unknown_template_token_exits, 255);
	tcase_add_exit_test(tc, test_cl_create_missing_template_exits, 255);
	tcase_add_exit_test(tc, test_cl_create2_mismatched_alphabets_exit, 255);
	tcase_add_exit_test(tc, test_cl_create_unnormalised_column_exits, 255);
	suite_add_tcase(s, tc);

	tc = tcase_create("eps2png");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_eps_to_png2_makes_png_iff_possible);
	tcase_add_test(tc, test_eps_to_png_uses_path_with_extensions);
	suite_add_tcase(s, tc);

	return s;
}

/* The tests run forked, so a failed test never reaches its own cleanup: all
 * scratch directories live under one root that this parent process removes. */
int main(void) {
	SRunner *sr = srunner_create(make_output_suite());
	char root[256];
	const char *base = getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp";
	int nfail;
	snprintf(root, sizeof(root), "%s/memeut-root-XXXXXX", base);
	if (!mkdtemp(root)) return 1;
	setenv("MEMEUT_ROOT", root, 1);
	srunner_set_fork_status(sr, CK_FORK);
	srunner_run_all(sr, CK_NORMAL);
	nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	rmrf(root);
	return nfail ? 1 : 0;
}
