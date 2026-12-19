/* Part driver: meme.c init.c io.c utils.c logs.c banner.c mtwist.c string-list.c parser-message.c */
/* gnu99 would emit external definitions of the mtwist.h inline functions */
#define MT_GENERATE_CODE_IN_HEADER 0
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 700
#endif
#ifndef _DEFAULT_SOURCE
#define _DEFAULT_SOURCE 1
#endif
#ifndef _DARWIN_C_SOURCE
#define _DARWIN_C_SOURCE 1
#endif
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <errno.h>
#include <fcntl.h>
#include <ftw.h>
#include <time.h>
#include <unistd.h>
#include <dirent.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
/* sys/mman.h defines MAP_TYPE, which meme.h uses as a type name */
#undef MAP_TYPE
#include "meme-ut.h"
#include "meme.h"
#include "dir.h"
#include "projrel.h"
#include "utils.h"
#include "mtwist.h"
#include "string-list.h"
#include "parser-message.h"
#include "banner.h"
#include "logs.h"
#include "io.h"
#include "citation.js.h"

/* Not declared in any header that the tests include. */
extern int meme_cli_main(int argc, char *argv[]);

/* ------------------------------------------------------------------ */
/* Helpers: temporary directory, data files, forked runs               */
/* ------------------------------------------------------------------ */

static char ut_root[1024];	/* repository root, from __FILE__ */
static char ut_tmp[1100];	/* scratch directory shared by the whole suite */

static void ut_find_root(void) {
	char path[PATH_MAX];
	int i;
	if (realpath(__FILE__, path) == NULL) {
		strncpy(path, __FILE__, sizeof(path) - 1);
		path[sizeof(path) - 1] = '\0';
	}
	/* <root>/src/unit-tests/meme/test_driver.c */
	for (i = 0; i < 4; i++) {
		char *slash = strrchr(path, '/');
		if (slash == NULL) { strcpy(path, "."); break; }
		*slash = '\0';
	}
	if (strlen(path) >= sizeof(ut_root)) { fprintf(stderr, "repository path too long\n"); exit(2); }
	strcpy(ut_root, path);
}

static int ut_rm_cb(const char *p, const struct stat *sb, int flag, struct FTW *f) {
	(void)sb; (void)flag; (void)f;
	return remove(p);
}

static void ut_rmtree(const char *dir) {
	nftw(dir, ut_rm_cb, 16, FTW_DEPTH | FTW_PHYS);
}

/* Path of a file in the scratch directory (static ring of buffers). */
static const char *ut_path(const char *name) {
	static char ring[8][1300];
	static int k = 0;
	char *b = ring[k++ % 8];
	snprintf(b, 1300, "%s/%s", ut_tmp, name);
	return b;
}

/* Path of a file in tests/common. */
static const char *ut_common(const char *name) {
	static char ring[8][1300];
	static int k = 0;
	char *b = ring[k++ % 8];
	snprintf(b, 1300, "%s/tests/common/%s", ut_root, name);
	return b;
}

static unsigned ut_lcg(unsigned *s) {
	*s = *s * 1103515245u + 12345u;
	return (*s >> 16) & 0x7fff;
}

/* Writes n random sequences of the given alphabet; lengths len0, len0+dlen,
 * ...  When motif is not NULL it overwrites a random place of each sequence
 * and the 0-based start is stored in pos[i]. */
static void ut_write_fasta(const char *name, int n, int len0, int dlen,
		unsigned seed, const char *alpha, const char *motif, int *pos) {
	FILE *f = fopen(ut_path(name), "w");
	int i, j, na = (int)strlen(alpha);
	char *buf;
	if (f == NULL) { fprintf(stderr, "cannot write %s\n", ut_path(name)); exit(2); }
	for (i = 0; i < n; i++) {
		int len = len0 + i * dlen;
		buf = malloc(len + 1);
		for (j = 0; j < len; j++) buf[j] = alpha[ut_lcg(&seed) % na];
		buf[len] = '\0';
		if (motif != NULL) {
			int ml = (int)strlen(motif);
			int p = ut_lcg(&seed) % (len - ml + 1);
			memcpy(buf + p, motif, ml);
			if (pos) pos[i] = p;
		}
		fprintf(f, ">s%d\n%s\n", i, buf);
		free(buf);
	}
	fclose(f);
}

#define PLANT "GATTACAGCT"
static int ut_plant_pos[10];

static void ut_setup(void) {
	char tmpl[1100];
	const char *base = getenv("TMPDIR") != NULL && getenv("TMPDIR")[0] ? getenv("TMPDIR") : "/tmp";
	ut_find_root();
	snprintf(tmpl, sizeof(tmpl), "%s/driver-ut-XXXXXX", base);
	if (mkdtemp(tmpl) == NULL) { perror("mkdtemp"); exit(2); }
	snprintf(ut_tmp, sizeof(ut_tmp), "%s", tmpl);
	ut_write_fasta("a12.fa", 12, 20, 0, 1, "ACGT", NULL, NULL);
	ut_write_fasta("neg12.fa", 12, 20, 0, 77, "ACGT", NULL, NULL);
	ut_write_fasta("one.fa", 1, 20, 0, 5, "ACGT", NULL, NULL);
	ut_write_fasta("two.fa", 2, 20, 0, 6, "ACGT", NULL, NULL);
	ut_write_fasta("var12.fa", 12, 20, 1, 9, "ACGT", NULL, NULL);
	ut_write_fasta("rna12.fa", 12, 20, 0, 3, "ACGU", NULL, NULL);
	ut_write_fasta("prot6.fa", 6, 30, 0, 4, "ACDEFGHIKLMNPQRSTVWY", NULL, NULL);
	ut_write_fasta("plant10.fa", 10, 50, 0, 11, "ACGT", PLANT, ut_plant_pos);
}

static void ut_teardown(void) {
	ut_rmtree(ut_tmp);
}

/* Reads a whole file into a malloc'd, NUL-terminated string. */
static char *ut_slurp(const char *path) {
	FILE *f = fopen(path, "rb");
	char *buf;
	long n;
	if (f == NULL) return NULL;
	fseek(f, 0, SEEK_END);
	n = ftell(f);
	fseek(f, 0, SEEK_SET);
	buf = malloc(n + 1);
	n = (long)fread(buf, 1, n, f);
	buf[n] = '\0';
	fclose(f);
	return buf;
}

static int ut_exists(const char *path) {
	struct stat sb;
	return stat(path, &sb) == 0;
}

struct ut_run {
	int status;		/* exit code, or -signal */
	char out[65536];
	char err[65536];
};

static void ut_fill(FILE *f, char *buf, size_t cap) {
	size_t n;
	fflush(f);
	rewind(f);
	n = fread(buf, 1, cap - 1, f);
	buf[n] = '\0';
}

/* Runs fn(arg) in a forked child and captures its stdout and stderr. */
static void ut_run(void (*fn)(void *), void *arg, struct ut_run *r) {
	FILE *fo = tmpfile(), *fe = tmpfile();
	int st = 0;
	pid_t pid;
	ck_assert(fo != NULL && fe != NULL);
	fflush(NULL);
	pid = fork();
	ck_assert(pid >= 0);
	if (pid == 0) {
		dup2(fileno(fo), 1);
		dup2(fileno(fe), 2);
		fn(arg);
		fflush(NULL);
		exit(0);
	}
	waitpid(pid, &st, 0);
	r->status = WIFEXITED(st) ? WEXITSTATUS(st) : -WTERMSIG(st);
	ut_fill(fo, r->out, sizeof(r->out));
	ut_fill(fe, r->err, sizeof(r->err));
	fclose(fo);
	fclose(fe);
}

/* Memory shared between parent and forked child. */
static void *ut_shared(size_t n) {
	void *p = mmap(NULL, n, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANON, -1, 0);
	ck_assert(p != MAP_FAILED);
	memset(p, 0, n);
	return p;
}

/* ------------------------------------------------------------------ */
/* utils.c: die, myassert, memory                                      */
/* ------------------------------------------------------------------ */

static void child_die(void *a) { (void)a; die("bad value %d for %s", 7, "x"); puts("after"); }

START_TEST(test_die_message_and_exit) {
	struct ut_run r;
	ut_run(child_die, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: bad value 7 for x\n");
	ck_assert_str_eq(r.out, "");
}
END_TEST

static void child_assert_true(void *a) { (void)a; myassert(true, true, "never %d", 1); myassert(false, true, "never"); puts("done"); }
static void child_assert_warn(void *a) { (void)a; myassert(false, false, "warn %d", 3); puts("after"); }
static void child_assert_fatal(void *a) { (void)a; myassert(true, false, "fatal %s", "msg"); puts("after"); }

START_TEST(test_myassert_true_is_silent) {
	struct ut_run r;
	ut_run(child_assert_true, NULL, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(r.err, "");
	ck_assert_str_eq(r.out, "done\n");
}
END_TEST

START_TEST(test_myassert_false_warns_and_continues) {
	struct ut_run r;
	ut_run(child_assert_warn, NULL, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(r.err, "WARNING: warn 3\n");
	ck_assert_str_eq(r.out, "after\n");
}
END_TEST

START_TEST(test_myassert_false_dies) {
	struct ut_run r;
	ut_run(child_assert_fatal, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: fatal msg\n");
	ck_assert_str_eq(r.out, "");
}
END_TEST

START_TEST(test_mm_malloc_usable) {
	char *p = mm_malloc(100);
	int i;
	ck_assert(p != NULL);
	for (i = 0; i < 100; i++) p[i] = (char)i;
	for (i = 0; i < 100; i++) ck_assert_int_eq(p[i], (char)i);
	free(p);
}
END_TEST

/* A request for 0 bytes still returns a usable 1-byte block. */
START_TEST(test_mm_malloc_zero_size) {
	char *p = mm_malloc(0);
	ck_assert(p != NULL);
	p[0] = 'x';
	ck_assert_int_eq(p[0], 'x');
	free(p);
}
END_TEST

START_TEST(test_mm_calloc_zeroed) {
	int *p = mm_calloc(50, sizeof(int));
	int i;
	ck_assert(p != NULL);
	for (i = 0; i < 50; i++) ck_assert_int_eq(p[i], 0);
	free(p);
}
END_TEST

START_TEST(test_mm_calloc_zero_args) {
	char *p = mm_calloc(0, 0);
	ck_assert(p != NULL);
	ck_assert_int_eq(p[0], 0);
	free(p);
	p = mm_calloc(0, 8);
	ck_assert(p != NULL);
	free(p);
	p = mm_calloc(8, 0);
	ck_assert(p != NULL);
	free(p);
}
END_TEST

START_TEST(test_mm_realloc_null_grow_shrink) {
	char *p = mm_realloc(NULL, 8);
	int i;
	ck_assert(p != NULL);
	for (i = 0; i < 8; i++) p[i] = (char)(i + 1);
	p = mm_realloc(p, 4000);
	for (i = 0; i < 8; i++) ck_assert_int_eq(p[i], i + 1);
	memset(p + 8, 0x55, 3992);
	p = mm_realloc(p, 3);
	for (i = 0; i < 3; i++) ck_assert_int_eq(p[i], i + 1);
	p = mm_realloc(p, 0);	/* becomes a 1-byte block, not NULL */
	ck_assert(p != NULL);
	ck_assert_int_eq(p[0], 1);
	free(p);
}
END_TEST

static void child_malloc_huge(void *a) { (void)a; mm_malloc((size_t)-1); puts("after"); }
static void child_calloc_huge(void *a) { (void)a; mm_calloc((size_t)-1, 8); puts("after"); }
static void child_realloc_huge(void *a) { (void)a; mm_realloc(NULL, (size_t)-1); puts("after"); }

START_TEST(test_mm_alloc_failures_die) {
	struct ut_run r;
#if defined(__SANITIZE_ADDRESS__)
	return;	/* ASan aborts on an impossible allocation size before malloc can fail */
#endif
	ut_run(child_malloc_huge, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "FATAL: Memory exhausted.") != NULL);
	ck_assert_str_eq(r.out, "");
	ut_run(child_calloc_huge, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "FATAL: Memory exhausted.") != NULL);
	ut_run(child_realloc_huge, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "FATAL: Memory exhausted.") != NULL);
}
END_TEST

START_TEST(test_almost_equal) {
	ck_assert(almost_equal(1.0, 1.0005, 0.001));
	ck_assert(almost_equal(1.0005, 1.0, 0.001));
	ck_assert(!almost_equal(1.0, 1.01, 0.001));
	ck_assert(!almost_equal(1.01, 1.0, 0.001));
	ck_assert(almost_equal(1.0, 1.5, 0.5));	/* the bound is inclusive */
	ck_assert(!almost_equal(1.0, 1.5, 0.25));
	ck_assert(almost_equal(-2.0, -2.0, 0.0));
}
END_TEST

/* my_log_helper is a static inline function in utils.h; it is reached
 * through the my_log and my_log2 macros. */
START_TEST(test_my_log) {
	MEME_UT_ASSERT_NEAR(my_log(1.0), 0.0, 1e-15);
	MEME_UT_ASSERT_NEAR(my_log(exp(1.0)), 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(my_log(0.5), -0.69314718055994530942, 1e-12);
	/* the base-2 variant multiplies by the constant 1.44269504 */
	MEME_UT_ASSERT_NEAR(my_log2(8.0), 3.0, 1e-8);
	MEME_UT_ASSERT_NEAR(my_log2(0.25), -2.0, 1e-8);
	ck_assert(my_log(0.0) == SMALL_POS);
	ck_assert(my_log2(0.0) == SMALL_POS);
}
END_TEST

static void child_log_negative(void *a) { (void)a; my_log(-1.0); puts("after"); }

START_TEST(test_my_log_negative_dies) {
	struct ut_run r;
	ut_run(child_log_negative, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: Tried to take the log of a negative value (-1).\n");
}
END_TEST

/* ------------------------------------------------------------------ */
/* utils.c: time, paths                                                */
/* ------------------------------------------------------------------ */

static void sleep_ms(long ms) {
	struct timespec ts;
	ts.tv_sec = ms / 1000;
	ts.tv_nsec = (ms % 1000) * 1000000L;
	nanosleep(&ts, NULL);
}

/* The first call of mytime starts the clock and returns 0. */
START_TEST(test_mytime_first_call_is_zero) {
	ck_assert(mytime(false) == 0.0);
	ck_assert(mytime(true) >= 0.0);
}
END_TEST

START_TEST(test_mytime_elapsed_microseconds) {
	double t1, d, t2;
	mytime(false);
	sleep_ms(40);
	t1 = mytime(false);	/* since the first call */
	ck_assert_msg(t1 >= 35000.0 && t1 < 5e6, "t1 = %g", t1);
	sleep_ms(30);
	d = mytime(true);	/* since the previous call */
	ck_assert_msg(d >= 25000.0 && d < 5e6, "d = %g", d);
	t2 = mytime(false);
	/* total elapsed = elapsed before the previous call + the previous interval */
	ck_assert_msg(t2 >= t1 + d, "t2 = %g, t1 + d = %g", t2, t1 + d);
	ck_assert(t2 < 5e6);
}
END_TEST

START_TEST(test_make_path_to_file) {
	char *p = make_path_to_file("dir", "file.txt");
	ck_assert_str_eq(p, "dir/file.txt");
	free(p);
	p = make_path_to_file("dir/", "file.txt");
	ck_assert_str_eq(p, "dir/file.txt");
	free(p);
	p = make_path_to_file("/", "x");
	ck_assert_str_eq(p, "/x");
	free(p);
	p = make_path_to_file("/a/b", "");
	ck_assert_str_eq(p, "/a/b/");
	free(p);
	p = make_path_to_file("a/b/", "c/d");
	ck_assert_str_eq(p, "a/b/c/d");
	free(p);
}
END_TEST

/* ------------------------------------------------------------------ */
/* utils.c: unicode                                                    */
/* ------------------------------------------------------------------ */

struct ucase { uint32_t cp; int len; unsigned char bytes[6]; };
/* UTF-8 encodings worked out by hand from the bit layout. */
static const struct ucase ucases[] = {
	{0x41, 1, {0x41}},
	{0x7F, 1, {0x7F}},
	{0x80, 2, {0xC2, 0x80}},
	{0xE9, 2, {0xC3, 0xA9}},
	{0x7FF, 2, {0xDF, 0xBF}},
	{0x800, 3, {0xE0, 0xA0, 0x80}},
	{0x20AC, 3, {0xE2, 0x82, 0xAC}},
	{0xFFFF, 3, {0xEF, 0xBF, 0xBF}},
	{0x10000, 4, {0xF0, 0x90, 0x80, 0x80}},
	{0x1F600, 4, {0xF0, 0x9F, 0x98, 0x80}},
	{0x1FFFFF, 4, {0xF7, 0xBF, 0xBF, 0xBF}},
	{0x200000, 5, {0xF8, 0x88, 0x80, 0x80, 0x80}},
	{0x3FFFFFF, 5, {0xFB, 0xBF, 0xBF, 0xBF, 0xBF}},
	{0x4000000, 6, {0xFC, 0x84, 0x80, 0x80, 0x80, 0x80}},
	{0x7FFFFFFF, 6, {0xFD, 0xBF, 0xBF, 0xBF, 0xBF, 0xBF}},
};
#define NUCASES ((int)(sizeof(ucases) / sizeof(ucases[0])))

START_TEST(test_unicode_to_string_known_encodings) {
	int i, k;
	for (i = 0; i < NUCASES; i++) {
		char buf[8];
		int len = -1;
		char *r;
		memset(buf, 0, sizeof(buf));
		r = unicode_to_string(ucases[i].cp, buf, &len);
		ck_assert(r == buf);
		ck_assert_msg(len == ucases[i].len, "cp %x: len %d want %d", ucases[i].cp, len, ucases[i].len);
		for (k = 0; k < len; k++)
			ck_assert_msg((unsigned char)buf[k] == ucases[i].bytes[k], "cp %x byte %d", ucases[i].cp, k);
		ck_assert_int_eq(buf[len], 0);	/* not NUL terminated by the function: untouched */
	}
}
END_TEST

START_TEST(test_unicode_to_string_null_length_pointer) {
	char buf[8];
	unicode_to_string(0x20AC, buf, NULL);
	ck_assert_int_eq((unsigned char)buf[0], 0xE2);
	unicode_to_string(0x41, buf, NULL);
	ck_assert_int_eq(buf[0], 'A');
}
END_TEST

static void child_unicode_too_big(void *a) { char b[8]; (void)a; unicode_to_string(0x80000000u, b, NULL); puts("after"); }

START_TEST(test_unicode_to_string_over_31_bits_dies) {
	struct ut_run r;
	ut_run(child_unicode_too_big, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: a unicode codepoint can be at maximum 31 bits.\n");
}
END_TEST

START_TEST(test_unicode_from_string_known_encodings) {
	int i;
	for (i = 0; i < NUCASES; i++) {
		char buf[8];
		int len = -1;
		int32_t cp;
		memset(buf, 'z', sizeof(buf));	/* trailing bytes must not be read */
		memcpy(buf, ucases[i].bytes, ucases[i].len);
		cp = unicode_from_string(buf, ucases[i].len, &len);
		ck_assert_msg(cp == (int32_t)ucases[i].cp, "cp %x decoded as %d", ucases[i].cp, cp);
		ck_assert_int_eq(len, ucases[i].len);
	}
}
END_TEST

START_TEST(test_unicode_from_string_nul_and_null_length) {
	char z[2] = {0, 'a'};
	int len = -1;
	ck_assert_int_eq(unicode_from_string(z, 2, &len), 0);
	ck_assert_int_eq(len, 1);
	ck_assert_int_eq(unicode_from_string("A", 1, NULL), 'A');
}
END_TEST

START_TEST(test_unicode_from_string_errors) {
	int len;
	/* -1: starts with a continuation byte */
	ck_assert_int_eq(unicode_from_string("\x80\x80", 2, &len), -1);
	ck_assert_int_eq(len, 1);
	/* -2: the code unit runs past the end of the string */
	ck_assert_int_eq(unicode_from_string("\xE2\x82", 2, &len), -2);
	ck_assert_int_eq(len, 3);
	ck_assert_int_eq(unicode_from_string("\xC3", 1, &len), -2);
	/* -3: 0xFE and 0xFF never start a sequence */
	ck_assert_int_eq(unicode_from_string("\xFE\x80\x80\x80\x80\x80\x80", 7, &len), -3);
	ck_assert_int_eq(unicode_from_string("\xFF", 1, &len), -3);
	/* -4: a following byte is not 10xxxxxx */
	ck_assert_int_eq(unicode_from_string("\xE2\x82\x41", 3, &len), -4);
	ck_assert_int_eq(unicode_from_string("\xC3\x41", 2, &len), -4);
	/* -5: overlong encodings of smaller codepoints */
	ck_assert_int_eq(unicode_from_string("\xC0\x80", 2, &len), -5);
	ck_assert_int_eq(unicode_from_string("\xC1\xBF", 2, &len), -5);	/* U+007F in 2 bytes */
	ck_assert_int_eq(unicode_from_string("\xE0\x80\x80", 3, &len), -5);
	ck_assert_int_eq(unicode_from_string("\xE0\x9F\xBF", 3, &len), -5);	/* U+07FF in 3 bytes */
	ck_assert_int_eq(unicode_from_string("\xF0\x80\x80\x80", 4, &len), -5);
	ck_assert_int_eq(unicode_from_string("\xF8\x80\x80\x80\x80", 5, &len), -5);
	ck_assert_int_eq(unicode_from_string("\xFC\x80\x80\x80\x80\x80", 6, &len), -5);
}
END_TEST

START_TEST(test_unicode_round_trip) {
	uint32_t cps[] = {0, 1, 0x7F, 0x80, 0x3FF, 0xD7FF, 0xE000, 0x10FFFF, 0x1234567, 0x7FFFFFFF};
	size_t i;
	for (i = 0; i < sizeof(cps) / sizeof(cps[0]); i++) {
		char buf[8];
		int l1 = 0, l2 = 0;
		memset(buf, 0, sizeof(buf));
		unicode_to_string(cps[i], buf, &l1);
		ck_assert_int_eq(unicode_from_string(buf, 6, &l2), (int32_t)cps[i]);
		ck_assert_int_eq(l1, l2);
	}
}
END_TEST

/* ------------------------------------------------------------------ */
/* utils.c: locating MEME's files                                      */
/* ------------------------------------------------------------------ */

START_TEST(test_get_meme_data_dir_env_and_default) {
	unsetenv("MEME_DATA_DIR");
	ck_assert_str_eq(get_meme_data_dir(), DATA_DIR);
	setenv("MEME_DATA_DIR", "/some/where", 1);
	ck_assert_str_eq(get_meme_data_dir(), "/some/where");
	setenv("MEME_DATA_DIR", "", 1);
	ck_assert_str_eq(get_meme_data_dir(), "");
}
END_TEST

static char *ut_mkfile(const char *dir, const char *name) {
	char *p = make_path_to_file(dir, name);
	FILE *f = fopen(p, "w");
	ck_assert(f != NULL);
	fputs("x\n", f);
	fclose(f);
	return p;
}

START_TEST(test_get_meme_dirs_file_search_order) {
	char d1[1300], d2[1300], list[3000];
	char *p, *want;
	snprintf(d1, sizeof(d1), "%s", ut_path("dirs1"));
	snprintf(d2, sizeof(d2), "%s", ut_path("dirs2"));
	ck_assert_int_eq(mkdir(d1, 0777), 0);
	ck_assert_int_eq(mkdir(d2, 0777), 0);
	free(ut_mkfile(d2, "only2.txt"));
	free(ut_mkfile(d1, "both.txt"));
	free(ut_mkfile(d2, "both.txt"));

	snprintf(list, sizeof(list), "%s:%s", d1, d2);
	/* found in the second directory only */
	p = get_meme_dirs_file(list, "only2.txt");
	want = make_path_to_file(d2, "only2.txt");
	ck_assert(p != NULL);
	ck_assert_str_eq(p, want);
	free(p); free(want);
	/* in both: the first directory wins */
	p = get_meme_dirs_file(list, "both.txt");
	want = make_path_to_file(d1, "both.txt");
	ck_assert_str_eq(p, want);
	free(p); free(want);
	/* a trailing slash on a directory is not doubled */
	snprintf(list, sizeof(list), "%s/:%s/", d1, d2);
	p = get_meme_dirs_file(list, "only2.txt");
	want = make_path_to_file(d2, "only2.txt");
	ck_assert_str_eq(p, want);
	free(p); free(want);
	/* missing everywhere */
	ck_assert(get_meme_dirs_file(list, "nothing-here.txt") == NULL);
	/* NULL arguments */
	ck_assert(get_meme_dirs_file(NULL, "both.txt") == NULL);
	ck_assert(get_meme_dirs_file(list, NULL) == NULL);
	/* empty directory list */
	ck_assert(get_meme_dirs_file("", "both.txt") == NULL);
}
END_TEST

/* utils.h declares get_meme_libexec_file() without a prototype. */
static char *libexec_file(const char *name) {
	return ((char *(*)(const char *))get_meme_libexec_file)(name);
}

START_TEST(test_get_meme_libexec_file_from_environment) {
	char d1[1300], d2[1300];
	char *p, *want;
	snprintf(d1, sizeof(d1), "%s", ut_path("lib1"));
	snprintf(d2, sizeof(d2), "%s", ut_path("lib2"));
	ck_assert_int_eq(mkdir(d1, 0777), 0);
	ck_assert_int_eq(mkdir(d2, 0777), 0);
	free(ut_mkfile(d1, "tool1"));
	free(ut_mkfile(d2, "tool2"));
	free(ut_mkfile(d1, "shared"));
	free(ut_mkfile(d2, "shared"));
	unsetenv("MEME_BIN_DIRS");
	setenv("MEME_LIBEXEC_DIR", d1, 1);
	p = libexec_file("tool1");
	want = make_path_to_file(d1, "tool1");
	ck_assert(p != NULL);
	ck_assert_str_eq(p, want);
	free(p); free(want);
	/* MEME_BIN_DIRS is searched before MEME_LIBEXEC_DIR */
	setenv("MEME_BIN_DIRS", d2, 1);
	p = libexec_file("shared");
	want = make_path_to_file(d2, "shared");
	ck_assert(p != NULL);
	ck_assert_str_eq(p, want);
	free(p); free(want);
}
END_TEST

/* With no environment variables the compiled LIBEXEC_DIR is searched. */
START_TEST(test_get_meme_libexec_file_not_found) {
	unsetenv("MEME_BIN_DIRS");
	unsetenv("MEME_LIBEXEC_DIR");
	ck_assert(libexec_file("no-such-meme-tool-xyz") == NULL);
}
END_TEST

/* ------------------------------------------------------------------ */
/* utils.c, mtwist.c: random numbers                                   */
/* ------------------------------------------------------------------ */

/* Reference MT19937 (Matsumoto and Nishimura), written directly from the
 * published algorithm. */
struct refmt { uint32_t mt[624]; int i; };

static void refmt_init_new(struct refmt *r, uint32_t seed) {
	int k;
	r->mt[0] = seed;
	for (k = 1; k < 624; k++)
		r->mt[k] = 1812433253u * (r->mt[k - 1] ^ (r->mt[k - 1] >> 30)) + (uint32_t)k;
	r->i = 624;
}

/* The 1998 seeding of mtwist (seed 0 means 4357): x[k] = 69069 * x[k-1]. */
static void refmt_init_old(struct refmt *r, uint32_t seed) {
	int k;
	if (seed == 0) seed = 4357;
	r->mt[0] = seed;
	for (k = 1; k < 624; k++) r->mt[k] = 69069u * r->mt[k - 1];
	r->i = 624;
}

static uint32_t refmt_next(struct refmt *r) {
	uint32_t y;
	if (r->i >= 624) {
		int k;
		for (k = 0; k < 624; k++) {
			y = (r->mt[k] & 0x80000000u) | (r->mt[(k + 1) % 624] & 0x7fffffffu);
			r->mt[k] = r->mt[(k + 397) % 624] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
		}
		r->i = 0;
	}
	y = r->mt[r->i++];
	y ^= y >> 11;
	y ^= (y << 7) & 0x9d2c5680u;
	y ^= (y << 15) & 0xefc60000u;
	y ^= y >> 18;
	return y;
}

/* Known values of MT19937 seeded with 5489: the first output and the 10000th
 * output (the C++11 requirement for std::mt19937). Validates the reference. */
START_TEST(test_reference_mt_known_values) {
	struct refmt r;
	uint32_t v = 0;
	int k;
	refmt_init_new(&r, 5489);
	for (k = 1; k <= 10000; k++) {
		v = refmt_next(&r);
		if (k == 1) ck_assert_uint_eq(v, 3499211612u);
	}
	ck_assert_uint_eq(v, 4123659995u);
}
END_TEST

START_TEST(test_mt_seed32new_matches_reference) {
	struct refmt r;
	int k;
	mt_seed32new(5489);
	refmt_init_new(&r, 5489);
	/* 2000 values cross the batch boundary of 624 three times */
	for (k = 0; k < 2000; k++) {
		uint32_t want = refmt_next(&r);
		uint32_t got = mt_lrand();
		ck_assert_msg(got == want, "output %d: %u, expected %u", k, got, want);
	}
}
END_TEST

START_TEST(test_mt_seed32new_first_output_known) {
	mt_seed32new(5489);
	ck_assert_uint_eq(mt_lrand(), 3499211612u);
	ck_assert_uint_eq(mt_lrand(), 581869302u);
	ck_assert_uint_eq(mt_lrand(), 3890346734u);
}
END_TEST

START_TEST(test_mts_seed32new_state_vector) {
	mt_state s;
	struct refmt r;
	int k;
	memset(&s, 0, sizeof(s));
	mts_seed32new(&s, 12345);
	ck_assert_int_ne(s.initialized, 0);
	refmt_init_new(&r, 12345);
	for (k = 0; k < 1500; k++) {
		uint32_t want = refmt_next(&r);
		ck_assert_uint_eq(mts_lrand(&s), want);
	}
}
END_TEST

START_TEST(test_mts_seed32_old_matches_reference) {
	mt_state s;
	struct refmt r;
	int k;
	memset(&s, 0, sizeof(s));
	mts_seed32(&s, 99);
	refmt_init_old(&r, 99);
	for (k = 0; k < 1500; k++) {
		uint32_t want = refmt_next(&r);
		ck_assert_uint_eq(mts_lrand(&s), want);
	}
}
END_TEST

/* A zero seed is replaced by the default seed 4357. */
START_TEST(test_mts_seed32_zero_means_default) {
	mt_state a, b;
	int k;
	memset(&a, 0, sizeof(a));
	memset(&b, 0, sizeof(b));
	mts_seed32(&a, 0);
	mts_seed32(&b, 4357);
	for (k = 0; k < 700; k++) ck_assert_uint_eq(mts_lrand(&a), mts_lrand(&b));
}
END_TEST

START_TEST(test_mts_mark_initialized_sets_flag_and_constants) {
	mt_state s;
	memset(&s, 0, sizeof(s));
	ck_assert_int_eq(s.initialized, 0);
	mts_mark_initialized(&s);
	ck_assert_int_ne(s.initialized, 0);
	ck_assert(mt_32_to_double == 1.0 / 4294967296.0);
	ck_assert(mt_64_to_double == 1.0 / 18446744073709551616.0);
}
END_TEST

/* An uninitialized state is seeded with 4357 on the first refresh. */
START_TEST(test_mts_refresh_seeds_uninitialized_state) {
	mt_state s;
	struct refmt r;
	int k;
	memset(&s, 0, sizeof(s));
	mts_refresh(&s);
	ck_assert_int_ne(s.initialized, 0);
	refmt_init_old(&r, 4357);
	for (k = 0; k < 800; k++) ck_assert_uint_eq(mts_lrand(&s), refmt_next(&r));
}
END_TEST

START_TEST(test_mts_refresh_advances_batch) {
	mt_state s;
	struct refmt r;
	int k;
	memset(&s, 0, sizeof(s));
	mts_seed32new(&s, 2024);
	refmt_init_new(&r, 2024);
	for (k = 0; k < 624; k++) ck_assert_uint_eq(mts_lrand(&s), refmt_next(&r));
	/* state exhausted: the next draw refreshes */
	ck_assert_int_le(s.stateptr, 0);
	ck_assert_uint_eq(mts_lrand(&s), refmt_next(&r));
	ck_assert_int_eq(s.stateptr, 623);
	/* an explicit refresh restarts a batch that follows the reference only if
	 * the old batch is used up; here it generates the next 624 values */
	s.stateptr = 0;
	mts_refresh(&s);
	ck_assert_int_eq(s.stateptr, 624);
}
END_TEST

/* mt_ldrand builds a double from two consecutive 32-bit outputs: the first
 * is the high word, the second the low word, scaled by 2^-64. */
START_TEST(test_mt_ldrand_two_words) {
	struct refmt r;
	int k;
	mt_seed32new(31337);
	refmt_init_new(&r, 31337);
	for (k = 0; k < 400; k++) {
		double hi = refmt_next(&r), lo = refmt_next(&r);
		double want = (hi * 4294967296.0 + lo) / 18446744073709551616.0;
		double got = mt_ldrand();
		ck_assert(got >= 0.0 && got < 1.0);
		MEME_UT_ASSERT_NEAR(got, want, 1e-15);
	}
}
END_TEST

START_TEST(test_srand_mt_is_mt_seed32new) {
	struct refmt r;
	srand_mt(5489);
	refmt_init_new(&r, 5489);
	ck_assert_uint_eq(mt_lrand(), refmt_next(&r));
	srand_mt(5489);
	refmt_init_new(&r, 5489);
	ck_assert_uint_eq(mt_lrand(), refmt_next(&r));
	/* a different seed gives a different stream */
	srand_mt(5490);
	ck_assert_uint_ne(mt_lrand(), 3499211612u);
}
END_TEST

/* 3499211612 is the first output for seed 5489; clearing bit 31 leaves
 * 3499211612 - 2^31 = 1351727964. */
START_TEST(test_random_mt_clears_top_bit) {
	int k;
	srand_mt(5489);
	ck_assert_int_eq(random_mt(), 1351727964L);
	for (k = 0; k < 1000; k++) {
		long v = random_mt();
		ck_assert(v >= 0 && v <= 0x7FFFFFFFL);
	}
}
END_TEST

START_TEST(test_random_mt_sequence) {
	struct refmt r;
	int k;
	srand_mt(777);
	refmt_init_new(&r, 777);
	for (k = 0; k < 1000; k++) {
		long want = (long)(refmt_next(&r) & 0x7FFFFFFFu);
		ck_assert_int_eq(random_mt(), want);
	}
}
END_TEST

START_TEST(test_drand_mt_matches_ldrand) {
	struct refmt r;
	int k;
	srand_mt(4242);
	refmt_init_new(&r, 4242);
	for (k = 0; k < 300; k++) {
		double hi = refmt_next(&r), lo = refmt_next(&r);
		double want = (hi * 4294967296.0 + lo) / 18446744073709551616.0;
		double got = drand_mt();
		ck_assert(got >= 0.0 && got < 1.0);
		MEME_UT_ASSERT_NEAR(got, want, 1e-15);
	}
}
END_TEST

START_TEST(test_rand_int_range_and_value) {
	struct refmt r;
	int k, seen[7] = {0};
	srand_mt(2718);
	refmt_init_new(&r, 2718);
	for (k = 0; k < 2000; k++) {
		double hi = refmt_next(&r), lo = refmt_next(&r);
		double u = (hi * 4294967296.0 + lo) / 18446744073709551616.0;
		int want = (int)(u * 7.0);
		int got = rand_int(7);
		ck_assert_msg(got == want, "draw %d: %d vs %d", k, got, want);
		ck_assert(got >= 0 && got < 7);
		seen[got]++;
	}
	for (k = 0; k < 7; k++) ck_assert_int_gt(seen[k], 200);	/* about 286 each */
}
END_TEST

START_TEST(test_rand_int_one_is_zero) {
	int k;
	srand_mt(1);
	for (k = 0; k < 100; k++) ck_assert_int_eq(rand_int(1), 0);
}
END_TEST

START_TEST(test_rand_int_reproducible_after_reseed) {
	int a[50], b[50], k;
	srand_mt(123);
	for (k = 0; k < 50; k++) a[k] = rand_int(1000);
	srand_mt(123);
	for (k = 0; k < 50; k++) b[k] = rand_int(1000);
	ck_assert_int_eq(memcmp(a, b, sizeof(a)), 0);
}
END_TEST

/* ------------------------------------------------------------------ */
/* string-list.c                                                       */
/* ------------------------------------------------------------------ */

START_TEST(test_new_string_list_is_empty) {
	STRING_LIST_T *l = new_string_list();
	ck_assert(l != NULL);
	ck_assert_int_eq(get_num_strings(l), 0);
	ck_assert_int_eq(max_string_length(l), 1000);
	free_string_list(l);
}
END_TEST

START_TEST(test_add_string_and_get_nth_string) {
	STRING_LIST_T *l = new_string_list();
	add_string("alpha", l);
	add_string("beta", l);
	add_string("", l);
	add_string("gamma", l);
	ck_assert_int_eq(get_num_strings(l), 4);
	ck_assert_str_eq(get_nth_string(0, l), "alpha");
	ck_assert_str_eq(get_nth_string(1, l), "beta");
	ck_assert_str_eq(get_nth_string(2, l), "");
	ck_assert_str_eq(get_nth_string(3, l), "gamma");
	free_string_list(l);
}
END_TEST

/* The list starts with room for 10 strings and grows by 10. */
START_TEST(test_add_string_grows_past_initial_capacity) {
	STRING_LIST_T *l = new_string_list();
	char buf[32];
	int i;
	for (i = 0; i < 45; i++) {
		snprintf(buf, sizeof(buf), "item-%d", i);
		add_string(buf, l);
		ck_assert_int_eq(get_num_strings(l), i + 1);
	}
	for (i = 0; i < 45; i++) {
		snprintf(buf, sizeof(buf), "item-%d", i);
		ck_assert_str_eq(get_nth_string(i, l), buf);
	}
	free_string_list(l);
}
END_TEST

/* A string longer than the default 1000 characters makes every slot longer. */
START_TEST(test_add_string_longer_than_default) {
	STRING_LIST_T *l = new_string_list();
	char *big = malloc(2501);
	int i;
	memset(big, 'q', 2500);
	big[2500] = '\0';
	add_string("short", l);
	add_string(big, l);
	add_string("after", l);
	ck_assert_int_ge(max_string_length(l), 2500);
	ck_assert_str_eq(get_nth_string(0, l), "short");
	ck_assert_int_eq((int)strlen(get_nth_string(1, l)), 2500);
	ck_assert_str_eq(get_nth_string(1, l), big);
	ck_assert_str_eq(get_nth_string(2, l), "after");
	/* growth after the resize allocates slots that hold long strings too */
	for (i = 0; i < 12; i++) add_string(big, l);
	ck_assert_str_eq(get_nth_string(14, l), big);
	free(big);
	free_string_list(l);
}
END_TEST

START_TEST(test_add_string_copies_its_argument) {
	STRING_LIST_T *l = new_string_list();
	char buf[8];
	strcpy(buf, "one");
	add_string(buf, l);
	strcpy(buf, "two");
	ck_assert_str_eq(get_nth_string(0, l), "one");
	free_string_list(l);
}
END_TEST

static void child_add_null_string(void *a) { STRING_LIST_T *l = new_string_list(); (void)a; add_string(NULL, l); puts("after"); }
static void child_num_strings_null(void *a) { (void)a; get_num_strings(NULL); puts("after"); }
static void child_get_nth_far(void *a) { STRING_LIST_T *l = new_string_list(); (void)a; add_string("x", l); get_nth_string(500, l); puts("after"); }
static void child_get_nth_uninit(void *a) { STRING_LIST_T *l = new_string_list(); (void)a; add_string("x", l); get_nth_string(5, l); puts("after"); }

START_TEST(test_string_list_errors_die) {
	struct ut_run r;
	ut_run(child_add_null_string, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: Adding null string to string list.\n");
	ut_run(child_num_strings_null, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: Attempted to access null string list.\n\n");
	ut_run(child_get_nth_far, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: Attempted to access string beyond end of list.\n\n");
	ut_run(child_get_nth_uninit, NULL, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert_str_eq(r.err, "FATAL: Attempted to access uninitialized string.\n\n");
}
END_TEST

/* ------------------------------------------------------------------ */
/* parser-message.c                                                    */
/* ------------------------------------------------------------------ */

START_TEST(test_parmsg_create_fields_and_format) {
	PARMSG_T *m = parmsg_create(SEVERITY_WARNING, 17, 3, 9, "bad %s at %d%%", "token", 42);
	ck_assert(m != NULL);
	ck_assert_int_eq(m->severity, SEVERITY_WARNING);
	ck_assert(m->offset == 17);
	ck_assert(m->line == 3);
	ck_assert(m->column == 9);
	ck_assert_str_eq(m->message, "bad token at 42%");
	parmsg_destroy(m);
}
END_TEST

START_TEST(test_parmsg_create_long_message) {
	char want[2100];
	char fmtarg[2001];
	PARMSG_T *m;
	memset(fmtarg, 'm', 2000);
	fmtarg[2000] = '\0';
	snprintf(want, sizeof(want), "<%s>", fmtarg);
	m = parmsg_create(SEVERITY_ERROR, -1, -1, -1, "<%s>", fmtarg);
	ck_assert_int_eq((int)strlen(m->message), 2002);
	ck_assert_str_eq(m->message, want);
	ck_assert_int_eq(m->severity, SEVERITY_ERROR);
	ck_assert(m->offset == -1 && m->line == -1 && m->column == -1);
	parmsg_destroy(m);
}
END_TEST

START_TEST(test_parmsg_set_and_free) {
	PARMSG_T m;
	memset(&m, 0xAB, sizeof(m));
	parmsg_set(&m, SEVERITY_ERROR, 5, 6, 7, "n=%d", 99);
	ck_assert_int_eq(m.severity, SEVERITY_ERROR);
	ck_assert(m.offset == 5 && m.line == 6 && m.column == 7);
	ck_assert_str_eq(m.message, "n=99");
	parmsg_free(&m);
	/* the structure is cleared but stays usable */
	ck_assert(m.message == NULL);
	ck_assert(m.offset == 0 && m.line == 0 && m.column == 0);
	ck_assert_int_eq(m.severity, SEVERITY_ERROR);	/* SEVERITY_ERROR is 0 */
	parmsg_set(&m, SEVERITY_WARNING, 1, 2, 3, "again");
	ck_assert_str_eq(m.message, "again");
	parmsg_free(&m);
}
END_TEST

START_TEST(test_parmsg_print_prefixes) {
	FILE *f = tmpfile();
	char buf[200];
	PARMSG_T *w = parmsg_create(SEVERITY_WARNING, 0, 1, 1, "careful");
	PARMSG_T *e = parmsg_create(SEVERITY_ERROR, 0, 1, 1, "broken %d", 2);
	ck_assert(f != NULL);
	parmsg_print(w, f);
	parmsg_print(e, f);
	ut_fill(f, buf, sizeof(buf));
	ck_assert_str_eq(buf, "WARNING: careful\nERROR: broken 2\n");
	fclose(f);
	parmsg_destroy(w);
	parmsg_destroy(e);
}
END_TEST

/* ------------------------------------------------------------------ */
/* banner.c, logs.c                                                    */
/* ------------------------------------------------------------------ */

START_TEST(test_banner_exact_text) {
	FILE *f = tmpfile();
	char got[2000], want[2000], stars[PAGEWIDTH + 2];
	ck_assert(f != NULL);
	memset(stars, '*', PAGEWIDTH);
	stars[PAGEWIDTH] = '\n';
	stars[PAGEWIDTH + 1] = '\0';
	banner("PROG", "some info\n", "cite me\n", f);
	ut_fill(f, got, sizeof(got));
	/* the information block is followed by its own line, then the stars */
	snprintf(want, sizeof(want),
		"%s" "PROG\n" "%s"
		"MEME version %s (Release date: %s)\n\nsome info\n\n"
		"%s" "\n\n"
		"%s" "REFERENCE\n" "%s" "cite me\n" "%s" "\n\n",
		stars, stars, VERSION, ARCHIVE_DATE, stars, stars, stars, stars);
	ck_assert_str_eq(got, want);
	fclose(f);
}
END_TEST

START_TEST(test_init_log_table) {
	int i;
	init_log();
	/* log_table[i] = log(i / 1e5) for i = 0 .. 2e5 + 1 */
	MEME_UT_ASSERT_NEAR(log_table[100000], 0.0, 1e-9);
	MEME_UT_ASSERT_NEAR(log_table[200000], 0.69314718055994530942, 1e-9);
	MEME_UT_ASSERT_NEAR(log_table[50000], -0.69314718055994530942, 1e-9);
	MEME_UT_ASSERT_NEAR(log_table[1], log(1e-5), 1e-9);
	MEME_UT_ASSERT_NEAR(log_table[200001], log(2.00001), 1e-9);
	MEME_UT_ASSERT_NEAR(log_table[12345], log(0.12345), 1e-9);
	/* entry 0 is the log of zero, a large negative number */
	ck_assert(log_table[0] < -400.0);
	for (i = 2; i < 200001; i += 997) ck_assert(log_table[i] > log_table[i - 1]);
}
END_TEST

START_TEST(test_init_exp_table) {
	int i;
	init_exp();
	/* exp_table[i] = exp(-i / 1000), i = 0 .. 64 * 1000 + 1 */
	ck_assert(exp_table[0] == 1.0);
	MEME_UT_ASSERT_NEAR(exp_table[1000], exp(-1.0), 1e-15);
	MEME_UT_ASSERT_NEAR(exp_table[500], exp(-0.5), 1e-15);
	MEME_UT_ASSERT_NEAR(exp_table[10000], exp(-10.0), 1e-18);
	MEME_UT_ASSERT_NEAR(exp_table[64000], exp(-64.0), 1e-30);
	MEME_UT_ASSERT_NEAR(exp_table[64001], exp(-64.001), 1e-30);
	for (i = 1; i < 64001; i += 331) ck_assert(exp_table[i] < exp_table[i - 1]);
}
END_TEST

/* ------------------------------------------------------------------ */
/* io.c: create_output_directory                                       */
/* ------------------------------------------------------------------ */

START_TEST(test_create_output_directory_new) {
	char *d = strdup(ut_path("newdir"));
	struct stat sb;
	ck_assert_int_eq(create_output_directory(d, false, false), 0);
	ck_assert_int_eq(stat(d, &sb), 0);
	ck_assert(S_ISDIR(sb.st_mode));
	free(d);
}
END_TEST

START_TEST(test_create_output_directory_new_with_warning) {
	char *d = strdup(ut_path("newdir-warn"));
	struct stat sb;
	int rc;
	/* warn only changes what is printed */
	rc = create_output_directory(d, true, true);
	ck_assert_int_eq(rc, 0);
	ck_assert_int_eq(stat(d, &sb), 0);
	free(d);
}
END_TEST

START_TEST(test_create_output_directory_existing_without_clobber) {
	char *d = strdup(ut_path("existing-noclob"));
	char *marker;
	ck_assert_int_eq(mkdir(d, 0777), 0);
	marker = ut_mkfile(d, "keep.txt");
	ck_assert_int_eq(create_output_directory(d, false, false), -1);
	ck_assert_int_eq(create_output_directory(d, false, true), -1);
	ck_assert(ut_exists(marker));	/* contents are not touched */
	free(marker);
	free(d);
}
END_TEST

START_TEST(test_create_output_directory_existing_with_clobber) {
	char *d = strdup(ut_path("existing-clob"));
	char *marker;
	ck_assert_int_eq(mkdir(d, 0777), 0);
	marker = ut_mkfile(d, "keep.txt");
	ck_assert_int_eq(create_output_directory(d, true, false), 0);
	ck_assert_int_eq(create_output_directory(d, true, true), 0);
	ck_assert(ut_exists(marker));	/* clobber permits writing; it does not delete */
	free(marker);
	free(d);
}
END_TEST

START_TEST(test_create_output_directory_name_is_a_file) {
	char *f = ut_mkfile(ut_tmp, "plainfile");
	ck_assert_int_eq(create_output_directory(f, false, false), -1);
	ck_assert_int_eq(create_output_directory(f, true, true), -1);
	free(f);
}
END_TEST

START_TEST(test_create_output_directory_parent_missing) {
	char *d = strdup(ut_path("no-such-parent/child"));
	ck_assert_int_eq(create_output_directory(d, false, false), -1);
	ck_assert_int_eq(create_output_directory(d, true, true), -1);
	ck_assert(!ut_exists(d));
	free(d);
}
END_TEST

START_TEST(test_create_output_directory_parent_is_a_file) {
	char *f = ut_mkfile(ut_tmp, "plainfile2");
	char *d = make_path_to_file(f, "child");
	ck_assert_int_eq(create_output_directory(d, false, false), -1);
	free(d);
	free(f);
}
END_TEST

/* ------------------------------------------------------------------ */
/* init.c: init_meme through forked children                           */
/* ------------------------------------------------------------------ */

struct snap {
	int reached;		/* init_meme returned */
	int objfun, test, mtype, nmotifs;
	int min_w, max_w, model_pal, model_invcomp, all_widths;
	int n_samples, total_res, n_group[3], group_last_idx[3];
	long min_slength, max_slength;
	double min_nsites, max_nsites, hsfrac, evt, wnsites, beta, map_scale;
	double distance, wg, ws, ce_frac, max_time;
	int search_size, max_words, brief, maxiter, seed, shuffle, pal, ma_adj;
	int endgaps, psp_w, main_hs, bfactor, point_branch, w_branch;
	int print_pred, print_heaps, use_llr, no_rand, classic_max_nsites;
	int ce_max_dist, ncons, cons_w[4], map_pam;
	int neg_present, neg_n_samples, neg_group[3], neg_group_of_first;
	int order[16];
	int alph_core, has_complement;
	int primary_em_g0, control_em_g0, primary_pvalue_g2;
	char priorname[16], mapname[8], negfile[400], datafile[400], plib[64];
	char pspfile[64], command[400], first_name[16], mod[8], outdir[256];
	int outdir_is_null;
	int region_last[3], include_region[3], include_group[3];
};

struct icase {
	const char *cmd;	/* arguments after the program name, space separated */
	struct snap snap;
};

static void snap_str(char *dst, size_t n, const char *s) {
	snprintf(dst, n, "%s", s ? s : "(null)");
}

static void child_init(void *arg) {
	struct icase *c = arg;
	char *copy = strdup(c->cmd);
	char *argv[64];
	int argc = 1, i;
	char *tok;
	char datadir[1300];
	MODEL *model = NULL, *best = NULL, *neg_model = NULL;
	DATASET *ds = NULL, *neg = NULL;
	char *outdir = NULL;
	FILE *text = NULL;
	struct snap *s = &c->snap;

	snprintf(datadir, sizeof(datadir), "%s/etc", ut_root);
	setenv("MEME_DATA_DIR", datadir, 1);
	argv[0] = "meme";
	for (tok = strtok(copy, " "); tok != NULL && argc < 63; tok = strtok(NULL, " "))
		argv[argc++] = tok;
	argv[argc] = NULL;

	init_meme(argc, argv, &model, &best, &neg_model, &ds, &neg, "meme.txt",
		&outdir, &text, NULL, 0, false);
	if (text != NULL && text != stdout) fflush(text);

	s->objfun = ds->objfun; s->test = ds->test; s->mtype = model->mtype;
	s->nmotifs = ds->nmotifs;
	s->min_w = model->min_w; s->max_w = model->max_w; s->model_pal = model->pal;
	s->model_invcomp = model->invcomp; s->all_widths = model->all_widths;
	s->n_samples = ds->n_samples; s->total_res = ds->total_res;
	for (i = 0; i < 3; i++) {
		s->n_group[i] = ds->n_group[i];
		s->group_last_idx[i] = ds->group_last_idx[i];
		s->region_last[i] = ds->region_last_pos[i];
		s->include_region[i] = ds->include_region[i];
		s->include_group[i] = ds->include_group[i];
	}
	s->min_slength = ds->min_slength; s->max_slength = ds->max_slength;
	s->min_nsites = ds->min_nsites; s->max_nsites = ds->max_nsites;
	s->hsfrac = ds->hsfrac; s->evt = ds->evt; s->wnsites = ds->wnsites;
	s->beta = ds->beta; s->map_scale = ds->map_scale; s->distance = ds->distance;
	s->wg = ds->wg; s->ws = ds->ws; s->ce_frac = ds->ce_frac; s->max_time = ds->max_time;
	s->search_size = ds->search_size; s->max_words = ds->max_words;
	s->brief = ds->brief; s->maxiter = ds->maxiter; s->seed = ds->seed;
	s->shuffle = ds->shuffle; s->pal = ds->pal; s->ma_adj = ds->ma_adj;
	s->endgaps = ds->endgaps; s->psp_w = ds->psp_w; s->main_hs = ds->main_hs;
	s->bfactor = ds->branch_params->bfactor;
	s->point_branch = ds->branch_params->point_branch;
	s->w_branch = ds->branch_params->w_branch;
	s->print_pred = ds->print_pred; s->print_heaps = ds->print_heaps;
	s->use_llr = ds->use_llr; s->no_rand = ds->no_rand;
	s->classic_max_nsites = ds->classic_max_nsites; s->ce_max_dist = ds->ce_max_dist;
	s->ncons = ds->p_point->c;
	for (i = 0; i < ds->p_point->c && i < 4; i++) s->cons_w[i] = ds->p_point->w[i];
	s->neg_present = (neg != NULL);
	s->neg_n_samples = ds->neg_n_samples;
	if (neg != NULL) {
		for (i = 0; i < 3; i++) s->neg_group[i] = neg->n_group[i];
		s->neg_group_of_first = neg->samples[0]->group;
	}
	for (i = 0; i < ds->n_samples && i < 16; i++) s->order[i] = ds->samples[i]->orig_index;
	s->alph_core = alph_size_core(ds->alph);
	s->has_complement = alph_has_complement(ds->alph);
	s->primary_em_g0 = ds->primary_groups.em[0];
	s->control_em_g0 = ds->control_groups.em[0];
	s->primary_pvalue_g2 = ds->primary_groups.pvalue[2];
	snap_str(s->priorname, sizeof(s->priorname), ds->priorname);
	snap_str(s->mapname, sizeof(s->mapname), ds->mapname);
	snap_str(s->negfile, sizeof(s->negfile), ds->negfile);
	snap_str(s->datafile, sizeof(s->datafile), ds->datafile);
	snap_str(s->plib, sizeof(s->plib), ds->plib_name);
	snap_str(s->pspfile, sizeof(s->pspfile), ds->pspfile);
	snap_str(s->command, sizeof(s->command), ds->command);
	snap_str(s->first_name, sizeof(s->first_name), ds->samples[0]->sample_name);
	snap_str(s->mod, sizeof(s->mod), ds->mod);
	s->outdir_is_null = (ds->output_directory == NULL);
	snap_str(s->outdir, sizeof(s->outdir), ds->output_directory);
	s->reached = 1;
}

/* Runs init_meme with the given command in a child.  The command may use
 * %A for the scratch dir path prefix; here the paths are filled by callers. */
static int run_init(const char *cmd, struct snap **snap, struct ut_run *r) {
	struct icase *c = ut_shared(sizeof(struct icase));
	c->cmd = cmd;	/* the child shares our address space copy of the literal */
	ut_run(child_init, c, r);
	*snap = &c->snap;
	return r->status;
}

/* Builds "<args> <scratch file>" style commands. */
static char *cmdf(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static char *cmdf(const char *fmt, ...) {
	static char ring[8][2000];
	static int k = 0;
	char *b = ring[k++ % 8];
	va_list ap;
	va_start(ap, fmt);
	vsnprintf(b, 2000, fmt, ap);
	va_end(ap);
	return b;
}

#define A12 ut_path("a12.fa")

START_TEST(test_init_defaults_classic_zoops_dna) {
	struct ut_run r;
	struct snap *s;
	ck_assert_int_eq(run_init(cmdf("%s -dna -text -nostatus", A12), &s, &r), 0);
	ck_assert(s->reached);
	ck_assert_int_eq(s->objfun, Classic);
	ck_assert_int_eq(s->test, No_testtype);
	ck_assert_int_eq(s->mtype, Zoops);
	ck_assert_int_eq(s->nmotifs, 1);
	ck_assert_int_eq(s->n_samples, 12);
	ck_assert_int_eq(s->total_res, 240);
	ck_assert_int_eq(s->min_slength, 20);
	ck_assert_int_eq(s->max_slength, 20);
	/* zoops: 2 .. number of sequences; widths: 8 up to the sequence length */
	MEME_UT_ASSERT_NEAR(s->min_nsites, 2, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 12, 0);
	ck_assert_int_eq(s->min_w, 8);
	ck_assert_int_eq(s->max_w, 20);
	/* option defaults */
	MEME_UT_ASSERT_NEAR(s->wnsites, 0.8, 0);
	MEME_UT_ASSERT_NEAR(s->distance, 1e-5, 0);
	MEME_UT_ASSERT_NEAR(s->wg, 11, 0);
	MEME_UT_ASSERT_NEAR(s->ws, 1, 0);
	ck_assert_int_eq(s->maxiter, 50);
	ck_assert_int_eq(s->brief, 1000);
	ck_assert_int_eq(s->seed, 0);
	ck_assert_int_eq(s->ma_adj, 1);
	ck_assert_int_eq(s->endgaps, 1);
	ck_assert_int_eq(s->pal, 0);
	ck_assert_int_eq(s->model_invcomp, 0);
	ck_assert_int_eq(s->use_llr, 0);
	ck_assert_int_eq(s->no_rand, 0);
	ck_assert(s->evt == HUGE_VAL);
	ck_assert_int_eq(s->classic_max_nsites, 1000);
	ck_assert_int_eq(s->main_hs, 64);
	ck_assert_int_eq(s->bfactor, 3);
	ck_assert_int_eq(s->point_branch, NO_POINT_B);
	ck_assert_int_eq(s->w_branch, 0);
	MEME_UT_ASSERT_NEAR(s->hsfrac, 0, 0);
	MEME_UT_ASSERT_NEAR(s->max_time, 0, 0);
	/* DNA: dirichlet prior with b = 0.01, uniform mapping with 2 / 4 */
	ck_assert_str_eq(s->priorname, "dirichlet");
	MEME_UT_ASSERT_NEAR(s->beta, 0.01, 0);
	ck_assert_str_eq(s->mapname, "uni");
	MEME_UT_ASSERT_NEAR(s->map_scale, 0.5, 1e-15);
	ck_assert_str_eq(s->mod, "zoops");
	ck_assert_int_eq(s->alph_core, 4);
	ck_assert_int_eq(s->has_complement, 1);
	/* sampling: the whole dataset is searched, no control groups */
	ck_assert_int_eq(s->search_size, 240);
	ck_assert_int_eq(s->max_words, 240);
	ck_assert_int_eq(s->n_group[0], 12);
	ck_assert_int_eq(s->n_group[1], 0);
	ck_assert_int_eq(s->n_group[2], 0);
	ck_assert_int_eq(s->neg_present, 0);
	ck_assert_str_eq(s->negfile, "--none--");
	ck_assert_int_eq(s->ncons, 0);
	ck_assert_int_eq(s->psp_w, 8);	/* no PSP file: psp_w is min_w */
	ck_assert_str_eq(s->pspfile, "(null)");
	ck_assert_int_eq(s->outdir_is_null, 1);
	ck_assert_str_eq(s->datafile, A12);
	ck_assert_str_eq(s->command, cmdf("meme %s -dna -text -nostatus ", A12));
	ck_assert(strstr(r.out, "MEME - Motif discovery tool") != NULL);
	/* the default maxw of 50 exceeds the sequence length */
	ck_assert(strstr(r.err, "Setting '-maxw' to 20.") != NULL);
}
END_TEST

START_TEST(test_init_model_types_and_site_counts) {
	struct ut_run r;
	struct snap *s;
	/* oops: exactly one site per sequence */
	run_init(cmdf("%s -dna -text -nostatus -mod oops", A12), &s, &r);
	ck_assert_int_eq(s->mtype, Oops);
	MEME_UT_ASSERT_NEAR(s->min_nsites, 12, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 12, 0);
	/* anr (tcm): 2 up to 5 per sequence, capped by -csites (1000) */
	run_init(cmdf("%s -dna -text -nostatus -mod anr", A12), &s, &r);
	ck_assert_int_eq(s->mtype, Tcm);
	MEME_UT_ASSERT_NEAR(s->min_nsites, 2, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 60, 0);
	run_init(cmdf("%s -dna -text -nostatus -mod tcm -csites 25", A12), &s, &r);
	ck_assert_int_eq(s->mtype, Tcm);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 25, 0);
	ck_assert_int_eq(s->classic_max_nsites, 25);
	/* -nsites fixes both limits */
	run_init(cmdf("%s -dna -text -nostatus -nsites 5", A12), &s, &r);
	MEME_UT_ASSERT_NEAR(s->min_nsites, 5, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 5, 0);
	run_init(cmdf("%s -dna -text -nostatus -minsites 3 -maxsites 7", A12), &s, &r);
	MEME_UT_ASSERT_NEAR(s->min_nsites, 3, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 7, 0);
}
END_TEST

START_TEST(test_init_site_count_limits_are_clipped) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -minsites 30", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	MEME_UT_ASSERT_NEAR(s->min_nsites, 2, 0);
	ck_assert(strstr(r.err, "Minimum number of sites is too large. Setting to 2.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -maxsites 30", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 12, 0);
	ck_assert(strstr(r.err, "Maximum number of sites is exceeded. Setting to 12.") != NULL);
}
END_TEST

START_TEST(test_init_nmotifs_and_evt) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -nmotifs 4", A12), &s, &r);
	ck_assert_int_eq(s->nmotifs, 4);
	/* -evt replaces the number of motifs by the maximum, 1000 */
	run_init(cmdf("%s -dna -text -nostatus -nmotifs 4 -evt 0.05", A12), &s, &r);
	ck_assert_int_eq(s->nmotifs, 1000);
	MEME_UT_ASSERT_NEAR(s->evt, 0.05, 0);
}
END_TEST

START_TEST(test_init_widths) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -w 9", A12), &s, &r);
	ck_assert_int_eq(s->min_w, 9);
	ck_assert_int_eq(s->max_w, 9);
	run_init(cmdf("%s -dna -text -nostatus -minw 10 -maxw 14", A12), &s, &r);
	ck_assert_int_eq(s->min_w, 10);
	ck_assert_int_eq(s->max_w, 14);
	ck_assert_int_eq(s->psp_w, 10);
	run_init(cmdf("%s -dna -text -nostatus -allw", A12), &s, &r);
	ck_assert_int_eq(s->all_widths, 1);
	/* maxw above the sequence length is cut back to it */
	run_init(cmdf("%s -dna -text -nostatus -maxw 30", A12), &s, &r);
	ck_assert_int_eq(s->max_w, 20);
	ck_assert(strstr(r.err, "Setting '-maxw' to 20.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -mod anr -maxw 30", A12), &s, &r);
	ck_assert_int_eq(s->max_w, 20);
	/* minw above maxw is lowered to maxw */
	run_init(cmdf("%s -dna -text -nostatus -minw 15 -maxw 10", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->min_w, 10);
	ck_assert_int_eq(s->max_w, 10);
	ck_assert(strstr(r.err, "minw > maxw.  Setting '-minw' to 10.") != NULL);
}
END_TEST

START_TEST(test_init_width_errors) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -w 25", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "All sequences must be at least 25 characters long.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -minw 1", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Minimum width must be >= 2.") != NULL);
	/* minw is lowered to maxw first, so a small maxw is reported as a small minw */
	run_init(cmdf("%s -dna -text -nostatus -minw 3 -maxw 1", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Minimum width must be >= 2.") != NULL);
}
END_TEST

START_TEST(test_init_alphabets) {
	struct ut_run r;
	struct snap *s;
	/* default alphabet is protein: pam mapping with scale 120 and megap prior */
	run_init(cmdf("%s -text -nostatus -w 8", ut_path("prot6.fa")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->alph_core, 20);
	ck_assert_int_eq(s->has_complement, 0);
	ck_assert_str_eq(s->mapname, "pam");
	MEME_UT_ASSERT_NEAR(s->map_scale, 120, 0);
	ck_assert_str_eq(s->priorname, "megap");
	ck_assert_str_eq(s->plib, "prior30.plib");
	/* mega prior strength is 5 times the weighted size: 6 sequences of 30 */
	MEME_UT_ASSERT_NEAR(s->beta, 5.0 * 180.0, 1e-9);
	run_init(cmdf("%s -text -nostatus -w 8 -mod oops", ut_path("prot6.fa")), &s, &r);
	ck_assert_str_eq(s->priorname, "dmix");
	MEME_UT_ASSERT_NEAR(s->beta, 0, 0);
	/* RNA */
	run_init(cmdf("%s -rna -text -nostatus", ut_path("rna12.fa")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->alph_core, 4);
	ck_assert_int_eq(s->has_complement, 0);	/* the built-in RNA alphabet has no complement */
	ck_assert_str_eq(s->mapname, "uni");
	ck_assert_str_eq(s->priorname, "dirichlet");
	/* custom alphabet file from the repository */
	run_init(cmdf("%s -alph %s -text -nostatus", A12, ut_common("alphabet_dna.txt")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->alph_core, 4);
	ck_assert_str_eq(s->mapname, "uni");
}
END_TEST

START_TEST(test_init_alphabet_errors) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -protein -revcomp -text -nostatus", ut_path("prot6.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must use a complementable alphabet with option '-revcomp'.") != NULL);
	run_init(cmdf("%s -protein -pal -text -nostatus", ut_path("prot6.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must use a complementable alphabet with option '-pal'.") != NULL);
	run_init(cmdf("%s -alph %s -text -nostatus", A12, ut_path("no-such.alph")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	run_init(cmdf("%s -rna -revcomp -text -nostatus", ut_path("rna12.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "complementable alphabet with option '-revcomp'") != NULL);
}
END_TEST

START_TEST(test_init_revcomp_and_pal) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -revcomp -pal -text -nostatus", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->pal, 1);
	ck_assert_int_eq(s->model_pal, 1);
	ck_assert_int_eq(s->model_invcomp, 1);
}
END_TEST

START_TEST(test_init_prior_choices) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -prior addone", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(s->priorname, "addone");
	run_init(cmdf("%s -dna -text -nostatus -prior addone -b 2", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You may not specify '-b' with option '-prior addone'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -prior bogus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Unknown type of prior: bogus!") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -b 0.5", A12), &s, &r);
	MEME_UT_ASSERT_NEAR(s->beta, 0.5, 0);
	/* a mixture prior for DNA needs a library; without one it falls back */
	run_init(cmdf("%s -dna -text -nostatus -prior dmix", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(s->priorname, "dirichlet");
	MEME_UT_ASSERT_NEAR(s->beta, 0.01, 0);
	ck_assert(strstr(r.err, "a prior library must be provided") != NULL);
	/* explicit library, the one shipped in etc/ */
	run_init(cmdf("%s -text -nostatus -w 8 -prior mega -plib %s/etc/prior30.plib", ut_path("prot6.fa"), ut_root), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(s->priorname, "mega");
	ck_assert_str_eq(s->plib, "prior30.plib");
}
END_TEST

START_TEST(test_init_mapping_choices) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -spmap pam", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(s->mapname, "pam");
	MEME_UT_ASSERT_NEAR(s->map_scale, 120, 0);
	run_init(cmdf("%s -dna -text -nostatus -spfuzz 0.3", A12), &s, &r);
	MEME_UT_ASSERT_NEAR(s->map_scale, 0.3, 0);
	run_init(cmdf("%s -dna -text -nostatus -spmap bogus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Unknown mapping type '-spmap bogus'.") != NULL);
	/* pam is only defined for the built-in alphabets */
	run_init(cmdf("%s -alph %s -spmap pam -text -nostatus", A12, ut_common("alphabet_dna.txt")), &s, &r);
	ck_assert_int_eq(r.status, 0);
}
END_TEST

START_TEST(test_init_objective_functions_and_tests) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -objfun de", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->objfun, DE);
	ck_assert_int_eq(s->test, mHG);
	ck_assert_int_eq(s->ma_adj, 0);	/* trimming only in classic mode */
	MEME_UT_ASSERT_NEAR(s->hsfrac, 0.5, 0);
	/* 12 sequences, half searched: 6; control groups 3 and 3 */
	ck_assert_int_eq(s->n_group[0], 6);
	ck_assert_int_eq(s->n_group[1], 3);
	ck_assert_int_eq(s->n_group[2], 3);
	ck_assert_int_eq(s->group_last_idx[0], 5);
	ck_assert_int_eq(s->group_last_idx[1], 8);
	ck_assert_int_eq(s->group_last_idx[2], 11);
	ck_assert_int_eq(s->neg_present, 1);
	ck_assert_int_eq(s->neg_n_samples, 12);
	ck_assert_int_eq(s->shuffle, 2);
	ck_assert_str_eq(s->negfile, "Primary sequences shuffled preserving 2-mers");
	ck_assert_int_eq(s->primary_em_g0, 1);
	ck_assert_int_eq(s->control_em_g0, 1);
	ck_assert_int_eq(s->primary_pvalue_g2, 1);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -test mrs -shuf 3", A12), &s, &r);
	ck_assert_int_eq(s->test, mRS);
	ck_assert_int_eq(s->shuffle, 3);
	ck_assert_str_eq(s->negfile, "Primary sequences shuffled preserving 3-mers");
	run_init(cmdf("%s -dna -text -nostatus -objfun de -test mbn", A12), &s, &r);
	ck_assert_int_eq(s->test, mBN);
	run_init(cmdf("%s -dna -text -nostatus -objfun se", A12), &s, &r);
	ck_assert_int_eq(s->objfun, SE);
	ck_assert_int_eq(s->test, mHG);
	run_init(cmdf("%s -dna -text -nostatus -objfun nc", A12), &s, &r);
	ck_assert_int_eq(s->objfun, NC);
	ck_assert_int_eq(s->test, No_testtype);
	/* synonyms of de */
	run_init(cmdf("%s -dna -text -nostatus -objfun hs", A12), &s, &r);
	ck_assert_int_eq(s->objfun, DE);
	run_init(cmdf("%s -dna -text -nostatus -objfun cv", A12), &s, &r);
	ck_assert_int_eq(s->objfun, DE);
}
END_TEST

START_TEST(test_init_objective_function_errors) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -objfun bogus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Unknown objective function type bogus.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -test bogus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Unknown statistical test type bogus.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -mod bogus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Unknown model type '-mod bogus'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -shuf 7", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-shuf' must be in the range [1,..,6].") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -shuf 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
}
END_TEST

START_TEST(test_init_hsfrac_rules) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -hsfrac 0.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "requires you to specify a non-classic objective function") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -hsfrac 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-hsfrac' must be > 0 with option '-objfun de'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -hsfrac 1.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-hsfrac' must be <= 1 with option '-objfun de'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun se -hsfrac -0.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "must be >= 0 with option '-objfun se'") != NULL);
	/* se alone allows 0: nothing held out */
	run_init(cmdf("%s -dna -text -nostatus -objfun se -hsfrac 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	MEME_UT_ASSERT_NEAR(s->hsfrac, 0, 0);
	ck_assert_int_eq(s->n_group[0], 12);
	/* a larger hold-out: c0 = 12 * (1 - 0.75) = 3, c1 = min(3, 4) = 3, c2 = 6 */
	run_init(cmdf("%s -dna -text -nostatus -objfun de -hsfrac 0.75", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->n_group[0], 3);
	ck_assert_int_eq(s->n_group[1], 3);
	ck_assert_int_eq(s->n_group[2], 6);
	/* the hold-out groups would each have fewer than 2 sequences */
	run_init(cmdf("%s -dna -text -nostatus -objfun de -hsfrac 0.95", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must specify '-hsfrac' at least") != NULL);
}
END_TEST

START_TEST(test_init_nz_adds_control_sequences) {
	struct ut_run r;
	struct snap *s;
	/* hsfrac defaults to 1: (1 / 2) * 12 = 6 control sequences per hold-out group */
	run_init(cmdf("%s -dna -text -nostatus -objfun nz", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->objfun, NZ);
	MEME_UT_ASSERT_NEAR(s->hsfrac, 1.0, 0);
	ck_assert_int_eq(s->n_samples, 24);
	ck_assert_int_eq(s->n_group[0], 12);
	ck_assert_int_eq(s->n_group[1], 6);
	ck_assert_int_eq(s->n_group[2], 6);
	ck_assert_int_eq(s->neg_present, 0);
	/* the number of sites is limited by the primary sequences only */
	MEME_UT_ASSERT_NEAR(s->max_nsites, 12, 0);
	run_init(cmdf("%s -dna -text -nostatus -objfun nz -hsfrac 0.1", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must specify '-hsfrac' at least") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun nz", ut_path("two.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You can only use '-objfun nz' if the dataset has at least 4 sequences.") != NULL);
}
END_TEST

START_TEST(test_init_negative_dataset) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -objfun de -neg %s", A12, ut_path("neg12.fa")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->neg_present, 1);
	ck_assert_int_eq(s->neg_n_samples, 12);
	ck_assert_str_eq(s->negfile, ut_path("neg12.fa"));
	ck_assert_int_eq(s->shuffle, -1);
	/* control groups: c0 = min(12, 6) = 6, c1 = 3, c2 = 3 */
	ck_assert_int_eq(s->neg_group[0], 6);
	ck_assert_int_eq(s->neg_group[1], 3);
	ck_assert_int_eq(s->neg_group[2], 3);
	run_init(cmdf("%s -dna -text -nostatus -neg %s", A12, ut_path("neg12.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You may not use option '-neg' with option '-objfun classic'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun de -neg %s", A12, ut_path("missing.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
}
END_TEST

START_TEST(test_init_central_enrichment) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -objfun ce", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->objfun, CE);
	ck_assert_int_eq(s->test, mBN);
	MEME_UT_ASSERT_NEAR(s->ce_frac, 0.25, 0);
	/* 0.5 * 0.25 * 20 = 2.5 on each side is truncated to 2 by the int member, so the central
	 * region is 4 wide (pins the current truncation) */
	ck_assert_int_eq(s->ce_max_dist, 2);
	ck_assert_int_eq(s->region_last[0], 20 / 2 - 2 - 1);
	ck_assert_int_eq(s->region_last[1], 20 / 2 + 2 - 1);
	ck_assert_int_eq(s->region_last[2], 19);
	ck_assert_int_eq(s->include_region[0], 0);
	ck_assert_int_eq(s->include_region[1], 1);
	ck_assert_int_eq(s->include_region[2], 0);
	run_init(cmdf("%s -dna -text -nostatus -objfun cd -cefrac 0.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->objfun, CD);
	MEME_UT_ASSERT_NEAR(s->ce_frac, 0.5, 0);
	ck_assert_int_eq(s->ce_max_dist, 5);
	/* errors */
	run_init(cmdf("%s -dna -text -nostatus -objfun ce -cefrac 1.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must specify a value between 0 and 1 with option '-cefrac'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -cefrac 0.5", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You may not use option '-cefrac' with option '-objfun classic'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun ce", ut_path("var12.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "All sequences must have the same length with option '-objfun ce'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -objfun ce -mod anr", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-mod anr' not allowed with option '-objfun ce'.") != NULL);
}
END_TEST

START_TEST(test_init_dataset_size_options) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -searchsize 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->search_size, 240);
	ck_assert_int_eq(s->max_words, 240);
	run_init(cmdf("%s -dna -text -nostatus -searchsize 100", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->search_size, 100);
	ck_assert_int_eq(s->max_words, 100);
	/* 100 characters = the first 5 sequences are searched; the rest are hold-out */
	ck_assert_int_eq(s->n_group[0], 5);
	run_init(cmdf("%s -dna -text -nostatus -searchsize 10", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "must not contain sequences longer than set by -searchsize: 10.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -maxsize 239", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "The primary dataset is too large (240 > 239).") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -maxsize 240", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	run_init(cmdf("%s -dna -text -nostatus -brief 5", A12), &s, &r);
	ck_assert_int_eq(s->brief, 5);
}
END_TEST

START_TEST(test_init_sequence_count_rules) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus", ut_path("one.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "must contain at least 2 sequences") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -mod anr", ut_path("one.fa")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->n_samples, 1);
	MEME_UT_ASSERT_NEAR(s->max_nsites, 5, 0);
	run_init(cmdf("%s -dna -text -nostatus -objfun de", ut_path("two.fa")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "if the dataset has at least 6 sequences.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -nsites 3 -mod oops", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You may not specify option '-nsites' with option '-mod oops'.") != NULL);
}
END_TEST

START_TEST(test_init_nsites_consistency_errors) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -minsites 9 -maxsites 4", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "The minimum number of sites is set to 9. It should be less than the max number of sites (4).") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -wnsites 1", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "You must specify option '-wnsites' in the range [0..1).") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -wnsites 0.25", A12), &s, &r);
	MEME_UT_ASSERT_NEAR(s->wnsites, 0.25, 0);
}
END_TEST

START_TEST(test_init_nmotifs_errors) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -nmotifs 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-nmotifs' must be >= 1.") != NULL);
}
END_TEST

START_TEST(test_init_consensus_starts) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -cons ACGTACGT", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->ncons, 1);
	ck_assert_int_eq(s->cons_w[0], 8);
	/* two starts raise -nmotifs to two */
	run_init(cmdf("%s -dna -text -nostatus -cons ACGTACGT -cons TTGACA", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(s->ncons, 2);
	ck_assert_int_eq(s->cons_w[0], 8);
	ck_assert_int_eq(s->cons_w[1], 6);
	ck_assert_int_eq(s->nmotifs, 2);
	ck_assert(strstr(r.err, "Setting '-nmotifs' to 2.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -cons ACGZ", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Illegal letter Z in consensus string '-cons ACGZ'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -maxw 8 -cons ACGTACGTA", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "'-cons ACGTACGTA' requires -w or -maxw to be at least 9.") != NULL);
}
END_TEST

START_TEST(test_init_search_tuning_options) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -nostatus -maxiter 7 -distance 0.5 -wg 3 -ws 2 -noendgaps -nomatrim", A12), &s, &r);
	ck_assert_int_eq(s->maxiter, 7);
	MEME_UT_ASSERT_NEAR(s->distance, 0.5, 0);
	MEME_UT_ASSERT_NEAR(s->wg, 3, 0);
	MEME_UT_ASSERT_NEAR(s->ws, 2, 0);
	ck_assert_int_eq(s->endgaps, 0);
	ck_assert_int_eq(s->ma_adj, 0);
	run_init(cmdf("%s -dna -text -nostatus -heapsize 5 -bfactor 4 -w_branch -x_branch -print_pred -print_heaps -use_llr -time 99.5", A12), &s, &r);
	ck_assert_int_eq(s->main_hs, 5);
	ck_assert_int_eq(s->bfactor, 4);
	ck_assert_int_eq(s->w_branch, 1);
	ck_assert_int_eq(s->point_branch, X_ONLY);
	ck_assert_int_eq(s->print_pred, 1);
	ck_assert_int_eq(s->print_heaps, 1);
	ck_assert_int_eq(s->use_llr, 1);
	MEME_UT_ASSERT_NEAR(s->max_time, 99.5, 0);
	run_init(cmdf("%s -dna -text -nostatus -heapsize 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-heapsize' must be >= 1.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -bfactor 0", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-bfactor' must be >= 1.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -sf shown-name", A12), &s, &r);
	ck_assert_str_eq(s->datafile, "shown-name");
}
END_TEST

START_TEST(test_init_sequence_order_and_seed) {
	struct ut_run r;
	struct snap *s0, *s1, *s2, *s1b, *sn;
	int i, differs = 0;
	run_init(cmdf("%s -dna -text -nostatus -norand", A12), &sn, &r);
	ck_assert_int_eq(r.status, 0);
	for (i = 0; i < 12; i++) ck_assert_int_eq(sn->order[i], i);
	ck_assert_str_eq(sn->first_name, "s0");
	ck_assert_int_eq(sn->no_rand, 1);
	run_init(cmdf("%s -dna -text -nostatus -seed 1", A12), &s1, &r);
	run_init(cmdf("%s -dna -text -nostatus -seed 1", A12), &s1b, &r);
	run_init(cmdf("%s -dna -text -nostatus -seed 2", A12), &s2, &r);
	run_init(cmdf("%s -dna -text -nostatus", A12), &s0, &r);
	ck_assert_int_eq(s1->seed, 1);
	ck_assert_int_eq(s2->seed, 2);
	ck_assert_int_eq(memcmp(s1->order, s1b->order, sizeof(s1->order)), 0);
	/* the order is a permutation of the input order */
	{
		int seen[12] = {0};
		for (i = 0; i < 12; i++) seen[s1->order[i]]++;
		for (i = 0; i < 12; i++) ck_assert_int_eq(seen[i], 1);
	}
	for (i = 0; i < 12; i++) differs += (s1->order[i] != s2->order[i]) + (s1->order[i] != s0->order[i]);
	ck_assert_int_gt(differs, 0);
}
END_TEST

START_TEST(test_init_psp_file) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -revcomp -text -nostatus -minsites 5 -psp %s -searchsize 0",
		ut_common("psp_test.s"), ut_common("psp_test.psp")), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(s->pspfile, "psp_test.psp");
	ck_assert_int_eq(s->psp_w, s->min_w);
	ck_assert(strstr(r.err, "Setting minimum motif width to width of the prior in the PSP file") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -psp %s -mod anr", ut_common("psp_test.s"), ut_common("psp_test.psp")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-mod anr' not yet supported with option '-psp'.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -psp %s -objfun de", ut_common("psp_test.s"), ut_common("psp_test.psp")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Option '-psp' only supported for '-objfun classic'.") != NULL);
}
END_TEST

START_TEST(test_init_command_line_exits) {
	struct ut_run r;
	struct snap *s;
	run_init("", &s, &r);
	ck_assert_int_eq(r.status, 1);	/* no dataset given */
	run_init(cmdf("%s -dna -nosuchoption", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "error at: -nosuchoption") != NULL);
	run_init("-h", &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "Usage:") != NULL);
	run_init(cmdf("%s a-second-dataset", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
	run_init(cmdf("%s -dna -check_syntax", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert(!s->reached);
	run_init("-version", &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(r.out, VERSION "\n");
	ck_assert(!s->reached);
	run_init(cmdf("%s -dna -text -nostatus -p 2", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	run_init(cmdf("%s -dna -text -p 2", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert(strstr(r.err, "Option '-p' given but Parallel MEME not configured. Running Serial MEME.") != NULL);
	run_init(cmdf("%s -dna -text -nostatus -bfile %s", A12, ut_path("no-such.bg")), &s, &r);
	ck_assert_int_eq(r.status, 1);
	run_init(cmdf("%s-missing -dna -text -nostatus", A12), &s, &r);
	ck_assert_int_eq(r.status, 1);
}
END_TEST

START_TEST(test_init_status_messages) {
	struct ut_run r;
	struct snap *s;
	run_init(cmdf("%s -dna -text -objfun de -w 9", A12), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert(strstr(r.err, "Creating shuffled version of primary dataset (preserving 2-mer frequencies) as control...") != NULL);
	ck_assert(strstr(r.err, "PRIMARY (de): n 12 p0 6 p1 3 p2 3") != NULL);
	ck_assert(strstr(r.err, "CONTROL (de): n 12 c0 6 c1 3 c2 3") != NULL);
	ck_assert(strstr(r.err, "w set, setting max and min widths to 9") != NULL);
	ck_assert(strstr(r.err, "SEQUENCE GROUP USAGE-- Starts/EM: p0 vs c0; Trim: p1 vs c1; pvalue: p2 vs c1,c2; nsites: p0,p1,p2 vs c0,c1,c2") != NULL);
}
END_TEST

/* ---- output directory handling in init_meme ---- */

START_TEST(test_init_output_directory_created_with_banner) {
	struct ut_run r;
	struct snap *s;
	const char *d = ut_path("out-new");
	char *txt;
	ck_assert_int_eq(run_init(cmdf("%s -dna -nostatus -o %s", A12, d), &s, &r), 0);
	ck_assert(ut_exists(d));
	ck_assert_str_eq(s->outdir, d);
	ck_assert_int_eq(s->outdir_is_null, 0);
	txt = ut_slurp(ut_path("out-new/meme.txt"));
	ck_assert(txt != NULL);
	ck_assert(strstr(txt, "MEME - Motif discovery tool") != NULL);
	ck_assert(strstr(txt, "MEME version " VERSION " (Release date: " ARCHIVE_DATE ")") != NULL);
	ck_assert(strstr(txt, "REFERENCE") != NULL);
	free(txt);
	ck_assert_str_eq(r.out, "");
}
END_TEST

START_TEST(test_init_output_directory_no_clobber_and_clobber) {
	struct ut_run r;
	struct snap *s;
	const char *d = ut_path("out-exists");
	ck_assert_int_eq(mkdir(d, 0777), 0);
	run_init(cmdf("%s -dna -nostatus -o %s", A12, d), &s, &r);
	ck_assert_int_eq(r.status, 1);
	ck_assert(strstr(r.err, "already exists.\nIts contents will not be overwritten.") != NULL);
	ck_assert(!s->reached);
	run_init(cmdf("%s -dna -nostatus -oc %s", A12, d), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert(ut_exists(ut_path("out-exists/meme.txt")));
	/* without -nostatus the clobber is announced */
	run_init(cmdf("%s -dna -oc %s", A12, d), &s, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert(strstr(r.err, "Its contents will be overwritten.") != NULL);
}
END_TEST

static void child_init_default_dir(void *arg) {
	struct icase *c = arg;
	if (chdir(ut_tmp) != 0) exit(3);
	child_init(c);
}

START_TEST(test_init_default_output_directory_is_clobbered) {
	struct ut_run r;
	struct icase *c = ut_shared(sizeof(struct icase));
	const char *d = ut_path("meme_out");
	/* the default name meme_out may be reused without -oc */
	ck_assert_int_eq(mkdir(d, 0777), 0);
	c->cmd = cmdf("%s -dna -nostatus", A12);
	ut_run(child_init_default_dir, c, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_str_eq(c->snap.outdir, "meme_out");
	ck_assert(ut_exists(ut_path("meme_out/meme.txt")));
}
END_TEST

/* ------------------------------------------------------------------ */
/* meme.c: meme_main, the command-line main and save_candidate         */
/* ------------------------------------------------------------------ */

struct mcase {
	const char *cmd;
	int rc;
	int use_cli_main;
};

static void child_meme_main(void *arg) {
	struct mcase *c = arg;
	char *copy = strdup(c->cmd);
	char *argv[64];
	int argc = 1;
	char *tok;
	char datadir[1300];
	snprintf(datadir, sizeof(datadir), "%s/etc", ut_root);
	setenv("MEME_DATA_DIR", datadir, 1);
	argv[0] = "meme";
	for (tok = strtok(copy, " "); tok != NULL && argc < 63; tok = strtok(NULL, " "))
		argv[argc++] = tok;
	argv[argc] = NULL;
	c->rc = c->use_cli_main ? meme_cli_main(argc, argv) : meme_main(argc, argv, NULL, 0, false);
	fflush(NULL);
}

static void run_meme(const char *cmd, int cli, struct mcase **mc, struct ut_run *r) {
	struct mcase *c = ut_shared(sizeof(struct mcase));
	c->cmd = cmd;
	c->use_cli_main = cli;
	c->rc = -99;
	ut_run(child_meme_main, c, r);
	*mc = c;
}

#define PLANT10 ut_path("plant10.fa")

/* The planted 10-mer is present exactly in each of the 10 sequences, so
 * the oops motif found with width 10 is that 10-mer. */
START_TEST(test_meme_main_text_output_finds_planted_motif) {
	struct ut_run r;
	struct mcase *c;
	char want[200];
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -nmotifs 1", PLANT10), 0, &c, &r);
	ck_assert_int_eq(r.status, 0);
	/* output_error: no HTML converter was found by get_meme_libexec_file only
	 * when writing files; plain text output returns 0 */
	ck_assert_int_eq(c->rc, 0);
	ck_assert(strstr(r.out, "MEME - Motif discovery tool") != NULL);
	snprintf(want, sizeof(want), "MOTIF %s MEME-1", PLANT);
	ck_assert_msg(strstr(r.out, want) != NULL, "no '%s' in output:\n%s", want, r.out);
	ck_assert(strstr(r.out, "width =  10  sites =  10") != NULL);
	/* ten planted copies of a 10-mer: the E-value is far below chance */
	{
		char *ev = strstr(r.out, "E-value = ");
		ck_assert(ev != NULL);
		ck_assert(strtod(ev + 10, NULL) < 1e-20);
	}
	ck_assert(strstr(r.out, "Stopped because requested number of motifs (1) found.") != NULL);
}
END_TEST

START_TEST(test_meme_main_reports_site_positions) {
	struct ut_run r;
	struct mcase *c;
	char *p;
	int i;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	p = strstr(r.out, "Motif GATTACAGCT MEME-1 sites sorted by position p-value");
	ck_assert_msg(p != NULL, "no site table:\n%s", r.out);
	/* every sequence appears with its planted 1-based start */
	for (i = 0; i < 10; i++) {
		char line[64];
		char *q = p;
		int found = 0;
		snprintf(line, sizeof(line), "\ns%d", i);
		while ((q = strstr(q, line)) != NULL) {
			int pos = -1;
			if (q[strlen(line)] == ' ' && sscanf(q + strlen(line), " %d", &pos) == 1 && pos == ut_plant_pos[i] + 1) {
				found = 1;
				break;
			}
			q++;
		}
		ck_assert_msg(found, "s%d site start %d not in table", i, ut_plant_pos[i] + 1);
	}
}
END_TEST

START_TEST(test_meme_main_writes_files_and_html_converter_status) {
	struct ut_run r;
	struct mcase *c;
	const char *d = ut_path("run-files");
	char libdir[1300];
	char *stub, *xml;
	FILE *f;
	/* a stub converter in the first searched directory: the lookup never
	 * reaches the stat(NULL) of a miss (bugs-driver.md, 3) */
	snprintf(libdir, sizeof(libdir), "%s", ut_path("run-lib"));
	ck_assert_int_eq(mkdir(libdir, 0777), 0);
	setenv("MEME_LIBEXEC_DIR", libdir, 1);
	setenv("MEME_BIN_DIRS", libdir, 1);
	/* a converter that succeeds: return code 0 and the converter is run with
	 * the xml and html paths as arguments */
	stub = make_path_to_file(libdir, "meme_xml_to_html");
	f = fopen(stub, "w");
	ck_assert(f != NULL);
	fprintf(f, "#!/bin/sh\necho \"$1 $2\" > \"$2\"\n");
	fclose(f);
	ck_assert_int_eq(chmod(stub, 0755), 0);
	free(stub);
	run_meme(cmdf("%s -dna -nostatus -mod oops -w 10 -oc %s", PLANT10, d), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	ck_assert(ut_exists(ut_path("run-files/meme.txt")));
	xml = ut_slurp(ut_path("run-files/meme.xml"));
	ck_assert(xml != NULL);
	ck_assert(strstr(xml, "<MEME version=\"" VERSION "\" release=\"" ARCHIVE_DATE "\">") != NULL);
	ck_assert(strstr(xml, PLANT) != NULL);
	free(xml);
	{
		char want[3000];
		char *html = ut_slurp(ut_path("run-files/meme.html"));
		ck_assert(html != NULL);
		snprintf(want, sizeof(want), "%s/meme.xml %s/meme.html\n", d, d);
		ck_assert_str_eq(html, want);
		free(html);
	}
	/* a converter that fails: warning and return code 1 */
	stub = make_path_to_file(libdir, "meme_xml_to_html");
	f = fopen(stub, "w");
	fprintf(f, "#!/bin/sh\nexit 3\n");
	fclose(f);
	chmod(stub, 0755);
	free(stub);
	run_meme(cmdf("%s -dna -nostatus -mod oops -w 10 -oc %s", PLANT10, d), 0, &c, &r);
	ck_assert_int_eq(c->rc, 1);
	ck_assert(strstr(r.err, "Warning: meme_xml_to_html exited abnormally and may have failed to create HTML output.") != NULL);
}
END_TEST

/* No converter in the compiled libexec directory (environment variables
 * unset, so the lookup does not go through get_meme_dirs_file): results are
 * written and the return code is 1. Skipped where meme_xml_to_html is installed. */
START_TEST(test_meme_main_no_html_converter) {
	struct ut_run r;
	struct mcase *c;
	const char *d = ut_path("run-nolib");
	char *prog = make_path_to_file(LIBEXEC_DIR, "meme_xml_to_html");
	struct stat sb;
	int present = stat(prog, &sb) == 0;
	free(prog);
	if (present) return;
	unsetenv("MEME_BIN_DIRS");
	unsetenv("MEME_LIBEXEC_DIR");
	run_meme(cmdf("%s -dna -nostatus -mod oops -w 10 -oc %s", PLANT10, d), 0, &c, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(c->rc, 1);
	ck_assert(strstr(r.err, "Warning: could not find meme_xml_to_html. The HTML output could not be created.") != NULL);
	ck_assert(ut_exists(ut_path("run-nolib/meme.txt")));
	ck_assert(ut_exists(ut_path("run-nolib/meme.xml")));
	ck_assert(!ut_exists(ut_path("run-nolib/meme.html")));
}
END_TEST

/* Only the first motif is planted: the second is found in random sequence
 * and has a large E-value. */
START_TEST(test_meme_main_second_motif_is_chance) {
	struct ut_run r;
	struct mcase *c;
	char *p1, *p2, *ev;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -nmotifs 2", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	p1 = strstr(r.out, "MOTIF " PLANT " MEME-1");
	p2 = strstr(r.out, "MEME-2\twidth");
	ck_assert(p1 != NULL);
	ck_assert(p2 != NULL);
	ck_assert(p2 > p1);
	ev = strstr(p2, "E-value = ");
	ck_assert(ev != NULL);
	ck_assert(strtod(ev + 10, NULL) > 1.0);
	ck_assert(strstr(r.out, "Stopped because requested number of motifs (2) found.") != NULL);
}
END_TEST

/* The same two-motif run stops after the first motif once the E-value
 * threshold is 1: the chance motif of the previous test is not reported. */
START_TEST(test_meme_main_evalue_threshold_stops_after_first_motif) {
	struct ut_run r;
	struct mcase *c;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -evt 1", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	ck_assert(strstr(r.out, "MOTIF " PLANT " MEME-1") != NULL);
	ck_assert(strstr(r.out, "MEME-2") == NULL);
	ck_assert(strstr(r.out, "Stopped because the next motif E-value > 1.00e+00.") != NULL);
}
END_TEST

START_TEST(test_meme_main_evalue_threshold_stops) {
	struct ut_run r;
	struct mcase *c;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -evt 1e-10", ut_path("a12.fa")), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	/* random sequences hold no motif with E-value below 1e-10 */
	ck_assert(strstr(r.out, "Stopped because the next motif E-value > 1.00e-10.") != NULL);
	ck_assert(strstr(r.out, "MEME-1") == NULL);
}
END_TEST

/* A time limit far below the time the first motif took stops the search
 * before the second one. */
START_TEST(test_meme_main_time_limit_stops) {
	struct ut_run r;
	struct mcase *c;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -nmotifs 3 -time 0.001", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	ck_assert(strstr(r.out, "MOTIF " PLANT " MEME-1") != NULL);
	ck_assert(strstr(r.out, "MEME-2") == NULL);
	ck_assert(strstr(r.out, "Stopped because MEME would probably exceed the allowed time (0.00 secs) before\nfinding the next motif.") != NULL);
}
END_TEST

/* Pins the current output: with -evt 1e10 the first (chance) motif is reported,
 * then the search stops for lack of starting points. */
START_TEST(test_meme_main_no_starting_points) {
	struct ut_run r;
	struct mcase *c;
	run_meme(cmdf("%s -dna -text -nostatus -mod anr -w 10 -nsites 2 -evt 1e10", ut_path("two.fa")), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	ck_assert(strstr(r.out, "MEME-1") != NULL);
	ck_assert(strstr(r.out, "MEME-2") == NULL);
	ck_assert(strstr(r.out, "Stopped because couldn't find any more starting points for EM.") != NULL);
}
END_TEST

START_TEST(test_meme_cli_main_runs_meme_main) {
	struct ut_run r;
	struct mcase *c;
	char want[200];
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10", PLANT10), 1, &c, &r);
	ck_assert_int_eq(r.status, 0);
	ck_assert_int_eq(c->rc, 0);
	snprintf(want, sizeof(want), "MOTIF %s MEME-1", PLANT);
	ck_assert(strstr(r.out, want) != NULL);
}
END_TEST

START_TEST(test_meme_main_command_line_is_echoed_when_verbose) {
	struct ut_run r;
	struct mcase *c;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -V", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	ck_assert(strstr(r.out, "meme ") != NULL);
	ck_assert(strstr(r.out, "-mod oops -w 10 -V") != NULL);
	ck_assert(strstr(r.out, "CPU: ") != NULL);
}
END_TEST

/* print_starts makes save_candidate print one line per starting point; the
 * best E-value among them is the one reported for the motif. */
START_TEST(test_save_candidate_prints_starts_and_best_is_reported) {
	struct ut_run r;
	struct mcase *c;
	char *p;
	int nstarts = 0;
	double best_v = HUGE_VAL;
	run_meme(cmdf("%s -dna -text -nostatus -mod oops -w 10 -print_starts", PLANT10), 0, &c, &r);
	ck_assert_int_eq(c->rc, 0);
	/* each line reads "(start) w nsites consensus --> final consensus w .. --> E-value" */
	for (p = strstr(r.out, "(start)"); p != NULL; p = strstr(p + 1, "(start)")) {
		char *line_end = strchr(p, '\n');
		char *a1 = strstr(p, "--> "), *a2;
		ck_assert(line_end != NULL && a1 != NULL && a1 < line_end);
		a2 = strstr(a1 + 4, "--> ");
		ck_assert(a2 != NULL && a2 < line_end);
		nstarts++;
		{
			double v = strtod(a2 + 4, NULL);
			if (v < best_v) best_v = v;
		}
	}
	ck_assert_int_gt(nstarts, 0);
	/* the reported E-value of the single motif equals the smallest of the starts */
	{
		char *ev = strstr(r.out, "E-value = ");
		ck_assert(ev != NULL);
		ck_assert_msg(fabs(log10(strtod(ev + 10, NULL)) - log10(best_v)) < 0.05,
			"motif E-value %g, best start %g", strtod(ev + 10, NULL), best_v);
	}
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_driver_suite(void) {
	Suite *s = suite_create("driver");
	TCase *tc;

	tc = tcase_create("utils_basic");
	tcase_add_test(tc, test_die_message_and_exit);
	tcase_add_test(tc, test_myassert_true_is_silent);
	tcase_add_test(tc, test_myassert_false_warns_and_continues);
	tcase_add_test(tc, test_myassert_false_dies);
	tcase_add_test(tc, test_mm_malloc_usable);
	tcase_add_test(tc, test_mm_malloc_zero_size);
	tcase_add_test(tc, test_mm_calloc_zeroed);
	tcase_add_test(tc, test_mm_calloc_zero_args);
	tcase_add_test(tc, test_mm_realloc_null_grow_shrink);
	tcase_add_test(tc, test_mm_alloc_failures_die);
	tcase_add_test(tc, test_almost_equal);
	tcase_add_test(tc, test_my_log);
	tcase_add_test(tc, test_my_log_negative_dies);
	tcase_add_test(tc, test_mytime_first_call_is_zero);
	tcase_add_test(tc, test_mytime_elapsed_microseconds);
	tcase_add_test(tc, test_make_path_to_file);
	suite_add_tcase(s, tc);

	tc = tcase_create("unicode");
	tcase_add_test(tc, test_unicode_to_string_known_encodings);
	tcase_add_test(tc, test_unicode_to_string_null_length_pointer);
	tcase_add_test(tc, test_unicode_to_string_over_31_bits_dies);
	tcase_add_test(tc, test_unicode_from_string_known_encodings);
	tcase_add_test(tc, test_unicode_from_string_nul_and_null_length);
	tcase_add_test(tc, test_unicode_from_string_errors);
	tcase_add_test(tc, test_unicode_round_trip);
	suite_add_tcase(s, tc);

	tc = tcase_create("meme_files");
	tcase_add_test(tc, test_get_meme_data_dir_env_and_default);
	tcase_add_test(tc, test_get_meme_dirs_file_search_order);
	tcase_add_test(tc, test_get_meme_libexec_file_from_environment);
	tcase_add_test(tc, test_get_meme_libexec_file_not_found);
	suite_add_tcase(s, tc);

	tc = tcase_create("random");
	tcase_add_test(tc, test_reference_mt_known_values);
	tcase_add_test(tc, test_mt_seed32new_matches_reference);
	tcase_add_test(tc, test_mt_seed32new_first_output_known);
	tcase_add_test(tc, test_mts_seed32new_state_vector);
	tcase_add_test(tc, test_mts_seed32_old_matches_reference);
	tcase_add_test(tc, test_mts_seed32_zero_means_default);
	tcase_add_test(tc, test_mts_mark_initialized_sets_flag_and_constants);
	tcase_add_test(tc, test_mts_refresh_seeds_uninitialized_state);
	tcase_add_test(tc, test_mts_refresh_advances_batch);
	tcase_add_test(tc, test_mt_ldrand_two_words);
	tcase_add_test(tc, test_srand_mt_is_mt_seed32new);
	tcase_add_test(tc, test_random_mt_clears_top_bit);
	tcase_add_test(tc, test_random_mt_sequence);
	tcase_add_test(tc, test_drand_mt_matches_ldrand);
	tcase_add_test(tc, test_rand_int_range_and_value);
	tcase_add_test(tc, test_rand_int_one_is_zero);
	tcase_add_test(tc, test_rand_int_reproducible_after_reseed);
	suite_add_tcase(s, tc);

	tc = tcase_create("string_list");
	tcase_add_test(tc, test_new_string_list_is_empty);
	tcase_add_test(tc, test_add_string_and_get_nth_string);
	tcase_add_test(tc, test_add_string_grows_past_initial_capacity);
	tcase_add_test(tc, test_add_string_longer_than_default);
	tcase_add_test(tc, test_add_string_copies_its_argument);
	tcase_add_test(tc, test_string_list_errors_die);
	suite_add_tcase(s, tc);

	tc = tcase_create("parser_message");
	tcase_add_test(tc, test_parmsg_create_fields_and_format);
	tcase_add_test(tc, test_parmsg_create_long_message);
	tcase_add_test(tc, test_parmsg_set_and_free);
	tcase_add_test(tc, test_parmsg_print_prefixes);
	suite_add_tcase(s, tc);

	tc = tcase_create("banner_logs");
	tcase_add_test(tc, test_banner_exact_text);
	tcase_add_test(tc, test_init_log_table);
	tcase_add_test(tc, test_init_exp_table);
	suite_add_tcase(s, tc);

	tc = tcase_create("io");
	tcase_add_test(tc, test_create_output_directory_new);
	tcase_add_test(tc, test_create_output_directory_new_with_warning);
	tcase_add_test(tc, test_create_output_directory_existing_without_clobber);
	tcase_add_test(tc, test_create_output_directory_existing_with_clobber);
	tcase_add_test(tc, test_create_output_directory_name_is_a_file);
	tcase_add_test(tc, test_create_output_directory_parent_missing);
	tcase_add_test(tc, test_create_output_directory_parent_is_a_file);
	suite_add_tcase(s, tc);

	tc = tcase_create("init_meme");
	tcase_set_timeout(tc, 120);
	tcase_add_test(tc, test_init_defaults_classic_zoops_dna);
	tcase_add_test(tc, test_init_model_types_and_site_counts);
	tcase_add_test(tc, test_init_site_count_limits_are_clipped);
	tcase_add_test(tc, test_init_nmotifs_and_evt);
	tcase_add_test(tc, test_init_widths);
	tcase_add_test(tc, test_init_width_errors);
	tcase_add_test(tc, test_init_alphabets);
	tcase_add_test(tc, test_init_alphabet_errors);
	tcase_add_test(tc, test_init_revcomp_and_pal);
	tcase_add_test(tc, test_init_prior_choices);
	tcase_add_test(tc, test_init_mapping_choices);
	tcase_add_test(tc, test_init_objective_functions_and_tests);
	tcase_add_test(tc, test_init_objective_function_errors);
	tcase_add_test(tc, test_init_hsfrac_rules);
	tcase_add_test(tc, test_init_nz_adds_control_sequences);
	tcase_add_test(tc, test_init_negative_dataset);
	tcase_add_test(tc, test_init_central_enrichment);
	tcase_add_test(tc, test_init_dataset_size_options);
	tcase_add_test(tc, test_init_sequence_count_rules);
	tcase_add_test(tc, test_init_nsites_consistency_errors);
	tcase_add_test(tc, test_init_nmotifs_errors);
	tcase_add_test(tc, test_init_consensus_starts);
	tcase_add_test(tc, test_init_search_tuning_options);
	tcase_add_test(tc, test_init_sequence_order_and_seed);
	tcase_add_test(tc, test_init_psp_file);
	tcase_add_test(tc, test_init_command_line_exits);
	tcase_add_test(tc, test_init_status_messages);
	tcase_add_test(tc, test_init_output_directory_created_with_banner);
	tcase_add_test(tc, test_init_output_directory_no_clobber_and_clobber);
	tcase_add_test(tc, test_init_default_output_directory_is_clobbered);
	suite_add_tcase(s, tc);

	tc = tcase_create("meme_main");
	tcase_set_timeout(tc, 300);
	tcase_add_test(tc, test_meme_main_text_output_finds_planted_motif);
	tcase_add_test(tc, test_meme_main_reports_site_positions);
	tcase_add_test(tc, test_meme_main_writes_files_and_html_converter_status);
	tcase_add_test(tc, test_meme_main_no_html_converter);
	tcase_add_test(tc, test_meme_main_second_motif_is_chance);
	tcase_add_test(tc, test_meme_main_evalue_threshold_stops_after_first_motif);
	tcase_add_test(tc, test_meme_main_evalue_threshold_stops);
	tcase_add_test(tc, test_meme_main_time_limit_stops);
	tcase_add_test(tc, test_meme_main_no_starting_points);
	tcase_add_test(tc, test_meme_cli_main_runs_meme_main);
	tcase_add_test(tc, test_meme_main_command_line_is_echoed_when_verbose);
	tcase_add_test(tc, test_save_candidate_prints_starts_and_best_is_reported);
	suite_add_tcase(s, tc);
	return s;
}

/* Forks every test: the tests change environment variables and use
 * process-wide state (random generator, timers, init_meme statics). */
int main(void) {
	int nfail;
	SRunner *sr;
	ut_setup();
	sr = srunner_create(make_driver_suite());
	srunner_set_fork_status(sr, CK_FORK);
	srunner_run_all(sr, CK_NORMAL);
	nfail = srunner_ntests_failed(sr);
	srunner_free(sr);
	ut_teardown();
	return nfail ? 1 : 0;
}
