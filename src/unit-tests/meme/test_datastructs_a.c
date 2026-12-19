/* Part datastructs_a: array.c matrix.c array-list.c linked-list.c heap.c red-black-tree.c */
/* gnu99 would emit external definitions of the mtwist.h inline functions */
#define MT_GENERATE_CODE_IN_HEADER 0
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "meme-ut.h"
#include "utils.h"
#include "array.h"
#include "matrix.h"
#include "array-list.h"
#include "linked-list.h"
#include "heap.h"
#include "red-black-tree.h"

/* Not declared in any header. */
extern int array_compare(const void *elem1, const void *elem2);

/* Keeps memory that an exit test abandons reachable (leak checkers). */
static void *kept;

/* Counts destructor calls (free is called as well). */
static int destroyed;
static void count_free(void *p) { destroyed++; free(p); }

/* First statement of an exit test: from then on stderr goes to a temporary
 * file, and an exit handler turns the exit status into 2 unless the file
 * holds `want`. The test then passes only for the specific message. */
static FILE *die_log;
static const char *die_want;
static void check_die_message(void) {
	char buf[1024];
	size_t n;
	fflush(stderr);
	rewind(die_log);
	n = fread(buf, 1, sizeof(buf) - 1, die_log);
	buf[n] = '\0';
	if (strstr(buf, die_want) == NULL) _exit(2);
}
static void expect_die(const char *want) {
	die_log = tmpfile();
	if (die_log == NULL || dup2(fileno(die_log), 2) < 0) _exit(3);
	die_want = want;
	atexit(check_die_message);
}

static ARRAY_T *mk_array(int n, const double *v) {
	ARRAY_T *a = allocate_array(n);
	int i;
	for (i = 0; i < n; i++) a->items[i] = v[i];
	return a;
}

#define ASSERT_ARRAY(a, n, ...) do { \
	const double want_[] = {__VA_ARGS__}; \
	int i_; \
	ck_assert_int_eq(get_array_length(a), (n)); \
	for (i_ = 0; i_ < (n); i_++) \
		MEME_UT_ASSERT_NEAR(get_array_item(i_, (a)), want_[i_], 1e-12); \
} while (0)

/* ------------------------------------------------------------------ */
/* array.c                                                             */
/* ------------------------------------------------------------------ */

/* allocate_array callocs: all items are zero, length is as asked. */
START_TEST(test_allocate_array_zeroed) {
	ARRAY_T *a = allocate_array(5);
	int i;
	ck_assert_int_eq(get_array_length(a), 5);
	for (i = 0; i < 5; i++) MEME_UT_ASSERT_NEAR(a->items[i], 0.0, 0.0);
	free_array(a);
	a = allocate_array(0);
	ck_assert_int_eq(get_array_length(a), 0);
	free_array(a);
}
END_TEST

/* Smoke test: no output to check, only that NULL is accepted. */
START_TEST(test_free_array_null) {
	free_array(NULL);
}
END_TEST

/* resize_array(NULL, n) allocates; growing keeps the old prefix. */
START_TEST(test_resize_array) {
	ARRAY_T *a = resize_array(NULL, 3);
	ck_assert_int_eq(get_array_length(a), 3);
	a->items[0] = 1; a->items[1] = 2; a->items[2] = 3;
	a = resize_array(a, 6);
	ck_assert_int_eq(get_array_length(a), 6);
	MEME_UT_ASSERT_NEAR(a->items[0], 1, 0);
	MEME_UT_ASSERT_NEAR(a->items[2], 3, 0);
	a = resize_array(a, 2);
	ck_assert_int_eq(get_array_length(a), 2);
	MEME_UT_ASSERT_NEAR(a->items[1], 2, 0);
	free_array(a);
}
END_TEST

/* New items take the default; old items are kept; shrinking changes only the length. */
START_TEST(test_resize_init_array) {
	ARRAY_T *a = resize_init_array(NULL, 3, 7.5);
	ASSERT_ARRAY(a, 3, 7.5, 7.5, 7.5);
	a->items[0] = 1.0;
	a = resize_init_array(a, 5, -2.0);
	ASSERT_ARRAY(a, 5, 1.0, 7.5, 7.5, -2.0, -2.0);
	a = resize_init_array(a, 2, 9.0);
	ASSERT_ARRAY(a, 2, 1.0, 7.5);
	free_array(a);
}
END_TEST

START_TEST(test_init_array) {
	ARRAY_T *a = allocate_array(4);
	init_array(3.25, a);
	ASSERT_ARRAY(a, 4, 3.25, 3.25, 3.25, 3.25);
	free_array(a);
}
END_TEST

/* copy_array copies values into an existing array of the same length; the
 * source is untouched and the two do not alias. */
START_TEST(test_copy_array) {
	double v[] = {1, -2, 3.5};
	ARRAY_T *s = mk_array(3, v), *d = allocate_array(3);
	copy_array(s, d);
	ASSERT_ARRAY(d, 3, 1, -2, 3.5);
	d->items[0] = 99;
	MEME_UT_ASSERT_NEAR(s->items[0], 1, 0);
	free_array(s);
	free_array(d);
	/* zero length is a no-op */
	s = allocate_array(0); d = allocate_array(0);
	copy_array(s, d);
	free_array(s);
	free_array(d);
}
END_TEST

START_TEST(test_copy_array_length_mismatch_dies) {
	expect_die("differing lengths (2 != 3)");
	kept = allocate_array(2);
	copy_array(kept, allocate_array(3));
}
END_TEST

START_TEST(test_get_array_length_and_raw) {
	double v[] = {4, 5};
	ARRAY_T *a = mk_array(2, v);
	ck_assert_int_eq(get_array_length(a), 2);
	ck_assert_ptr_eq(raw_array(a), a->items);
	free_array(a);
}
END_TEST

START_TEST(test_extract_subarray) {
	double v[] = {0, 1, 2, 3, 4};
	ARRAY_T *a = mk_array(5, v), *s = extract_subarray(a, 1, 4);
	ASSERT_ARRAY(s, 3, 1, 2, 3);
	free_array(s);
	s = extract_subarray(a, 0, 5);
	ASSERT_ARRAY(s, 5, 0, 1, 2, 3, 4);
	free_array(s);
	free_array(a);
}
END_TEST

START_TEST(test_extract_subarray_bad_range_dies) {
	expect_die("must be greater than the start position");
	double v[] = {0, 1, 2};
	kept = mk_array(3, v);
	extract_subarray(kept, 2, 2);
}
END_TEST

START_TEST(test_extract_subarray_end_past_length_dies) {
	expect_die("less than or equal to the current length of the array (3)");
	double v[] = {0, 1, 2};
	kept = mk_array(3, v);
	extract_subarray(kept, 0, 4);
}
END_TEST

START_TEST(test_remove_array_item) {
	double v[] = {10, 20, 30, 40};
	ARRAY_T *a = mk_array(4, v);
	remove_array_item(1, a);
	ASSERT_ARRAY(a, 3, 10, 30, 40);
	remove_array_item(2, a);
	ASSERT_ARRAY(a, 2, 10, 30);
	remove_array_item(0, a);
	ASSERT_ARRAY(a, 1, 30);
	free_array(a);
}
END_TEST

START_TEST(test_fill_array) {
	double raw[] = {9, 8, 7};
	ARRAY_T *a = allocate_array(3);
	fill_array(raw, a);
	ASSERT_ARRAY(a, 3, 9, 8, 7);
	free_array(a);
}
END_TEST

START_TEST(test_min_max) {
	double v[] = {3, -1.5, 8, 2};
	ARRAY_T *a = mk_array(4, v);
	MEME_UT_ASSERT_NEAR(get_array_minimum(a), -1.5, 0);
	MEME_UT_ASSERT_NEAR(get_array_maximum(a), 8, 0);
	free_array(a);
}
END_TEST

START_TEST(test_min_empty_dies) {
	expect_die("minimum value from an empty array");
	kept = allocate_array(0);
	get_array_minimum(kept);
}
END_TEST

START_TEST(test_max_empty_dies) {
	expect_die("maximum value from an empty array");
	kept = allocate_array(0);
	get_array_maximum(kept);
}
END_TEST

START_TEST(test_equal_arrays) {
	double v[] = {1, 2, 3}, w[] = {1, 2.05, 3}, x[] = {1, 2};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(3, w), *c = mk_array(2, x);
	ck_assert(equal_arrays(0.0, a, a));
	ck_assert(equal_arrays(0.1, a, b));
	ck_assert(!equal_arrays(0.01, a, b));
	ck_assert(!equal_arrays(10.0, a, c));	/* different lengths */
	free_array(a); free_array(b); free_array(c);
}
END_TEST

/* sum_array adds the first into the second; element_product multiplies. */
START_TEST(test_sum_array_and_product) {
	double v[] = {1, 2, 3}, w[] = {10, 20, 30};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(3, w);
	sum_array(a, b);
	ASSERT_ARRAY(b, 3, 11, 22, 33);
	ASSERT_ARRAY(a, 3, 1, 2, 3);
	element_product(a, b);
	ASSERT_ARRAY(b, 3, 11, 44, 99);
	free_array(a); free_array(b);
}
END_TEST

START_TEST(test_dot_product) {
	double v[] = {1, 2, 3}, w[] = {4, -5, 6};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(3, w);
	MEME_UT_ASSERT_NEAR(dot_product(a, b), 4 - 10 + 18, 1e-12);
	free_array(a); free_array(b);
}
END_TEST

START_TEST(test_scalar_ops) {
	double v[] = {1, 2, 3};
	ARRAY_T *a = mk_array(3, v);
	scalar_add(0.5, a);
	ASSERT_ARRAY(a, 3, 1.5, 2.5, 3.5);
	scalar_mult(-2.0, a);
	ASSERT_ARRAY(a, 3, -3, -5, -7);
	free_array(a);
}
END_TEST

START_TEST(test_totals) {
	double v[] = {1, 2, 3, 4, 5};
	ARRAY_T *a = mk_array(5, v);
	MEME_UT_ASSERT_NEAR(array_total(a), 15, 1e-12);
	MEME_UT_ASSERT_NEAR(total_subarray(1, 3, a), 9, 1e-12);
	MEME_UT_ASSERT_NEAR(total_subarray(2, 0, a), 0, 0);
	MEME_UT_ASSERT_NEAR(sum_of_squares(a), 55, 1e-12);
	free_array(a);
}
END_TEST

START_TEST(test_sort_and_is_sorted) {
	double v[] = {3, 1, 4, 1, 5, 9, 2, 6};
	ARRAY_T *a = mk_array(8, v);
	ck_assert(!is_sorted(true, a));
	sort_array(false, a);
	ASSERT_ARRAY(a, 8, 1, 1, 2, 3, 4, 5, 6, 9);
	ck_assert(is_sorted(true, a));
	ck_assert(!is_sorted(false, a));
	sort_array(true, a);
	ASSERT_ARRAY(a, 8, 9, 6, 5, 4, 3, 2, 1, 1);
	ck_assert(is_sorted(false, a));
	free_array(a);
}
END_TEST

START_TEST(test_array_key) {
	ARRAY_T *a = allocate_array(1);
	set_array_key(2.5, a);
	MEME_UT_ASSERT_NEAR(get_array_key(a), 2.5, 0);
	free_array(a);
}
END_TEST

/* median of an odd count is the middle value, of an even count the mean of the two. */
START_TEST(test_compute_median) {
	double v[] = {9, 1, 5}, w[] = {4, 8, 2, 6};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(4, w);
	MEME_UT_ASSERT_NEAR(compute_median(a), 5, 0);
	MEME_UT_ASSERT_NEAR(compute_median(b), 5, 0);
	free_array(a); free_array(b);
}
END_TEST

/* Sample variance (n - 1 denominator) of {2,4,4,4,5,5,7,9}: mean 5, SS 32, 32/7. */
START_TEST(test_mean_variance_distance) {
	double v[] = {2, 4, 4, 4, 5, 5, 7, 9};
	double p[] = {0, 0}, q[] = {3, 4};
	ARRAY_T *a = mk_array(8, v);
	ARRAY_T *pa = mk_array(2, p), *qa = mk_array(2, q);
	MEME_UT_ASSERT_NEAR(ave_array(a), 5.0, 1e-12);
	MEME_UT_ASSERT_NEAR(array_variance(a), 32.0 / 7.0, 1e-12);
	MEME_UT_ASSERT_NEAR(sum_of_square_diffs(pa, qa), 25, 1e-12);
	MEME_UT_ASSERT_NEAR(euclidean_distance(pa, qa), 5, 1e-12);
	free_array(a); free_array(pa); free_array(qa);
}
END_TEST

START_TEST(test_ave_empty_dies) {
	expect_die("average the elements of an empty array");
	kept = allocate_array(0);
	ave_array(kept);
}
END_TEST

START_TEST(test_sum_to_zero_and_variance_one) {
	double v[] = {1, 2, 3, 6};
	ARRAY_T *a = mk_array(4, v);
	sum_to_zero(a);
	ASSERT_ARRAY(a, 4, -2, -1, 0, 3);
	variance_one_array(a);
	MEME_UT_ASSERT_NEAR(array_variance(a), 1.0, 1e-12);
	free_array(a);
}
END_TEST

START_TEST(test_normalize) {
	double v[] = {1, 1, 2}, z[] = {0, 0, 0, 0}, c[] = {0.5, 0.5};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(4, z), *d = mk_array(2, c);
	normalize(0.0, a);
	ASSERT_ARRAY(a, 3, 0.25, 0.25, 0.5);
	normalize(0.0, b);	/* all zero becomes uniform */
	ASSERT_ARRAY(b, 4, 0.25, 0.25, 0.25, 0.25);
	d->items[0] = 0.5001;	/* total within the tolerance of 1: untouched */
	normalize(0.01, d);
	MEME_UT_ASSERT_NEAR(d->items[0], 0.5001, 0);
	free_array(a); free_array(b); free_array(d);
}
END_TEST

/* Only the subarray [start, start + length) is divided by its own total. */
START_TEST(test_normalize_subarray) {
	double v[] = {7, 1, 3, 7};
	ARRAY_T *a = mk_array(4, v);
	normalize_subarray(1, 2, 0.0, a);
	ASSERT_ARRAY(a, 4, 7, 0.25, 0.75, 7);
	free_array(a);
	/* a subarray that already sums to 1 within the tolerance is not rescaled */
	{
		double w[] = {0.3, 0.7001};
		a = mk_array(2, w);
		normalize_subarray(0, 2, 0.01, a);
		MEME_UT_ASSERT_NEAR(a->items[0], 0.3, 0);
		free_array(a);
	}
}
END_TEST

/* Pearson r of y = 2x + 1 against x is exactly 1, against -x is -1. */
START_TEST(test_correlation) {
	double x[] = {1, 2, 3, 4}, y[] = {3, 5, 7, 9}, n[] = {-1, -2, -3, -4};
	ARRAY_T *a = mk_array(4, x), *b = mk_array(4, y), *c = mk_array(4, n);
	MEME_UT_ASSERT_NEAR(correlation(a, b), 1.0, 1e-12);
	MEME_UT_ASSERT_NEAR(correlation(a, c), -1.0, 1e-12);
	free_array(a); free_array(b); free_array(c);
}
END_TEST

START_TEST(test_log_unlog_array) {
	double v[] = {1, 2, 8};
	ARRAY_T *a = mk_array(3, v);
	log_array(a);	/* base 2 */
	MEME_UT_ASSERT_NEAR(a->items[0], 0, 1e-6);
	MEME_UT_ASSERT_NEAR(a->items[1], 1, 1e-6);
	MEME_UT_ASSERT_NEAR(a->items[2], 3, 1e-6);
	unlog_array(a);
	MEME_UT_ASSERT_NEAR(a->items[0], 1, 1e-6);
	MEME_UT_ASSERT_NEAR(a->items[1], 2, 1e-6);
	MEME_UT_ASSERT_NEAR(a->items[2], 8, 1e-6);
	free_array(a);
}
END_TEST

START_TEST(test_all_positive) {
	double v[] = {-3, 0, 2}, w[] = {1, 2};
	ARRAY_T *a = mk_array(3, v), *b = mk_array(2, w);
	all_positive(a);
	ASSERT_ARRAY(a, 3, 0, 3, 5);
	all_positive(b);	/* no negative element: unchanged */
	ASSERT_ARRAY(b, 2, 1, 2);
	free_array(a); free_array(b);
}
END_TEST

/* ------------------------------------------------------------------ */
/* matrix.c                                                            */
/* ------------------------------------------------------------------ */

static MATRIX_T *mk_matrix(int r, int c, const double *v) {
	MATRIX_T *m = allocate_matrix(r, c);
	int i, j;
	for (i = 0; i < r; i++)
		for (j = 0; j < c; j++)
			set_matrix_cell(i, j, v[i * c + j], m);
	return m;
}

START_TEST(test_allocate_matrix) {
	MATRIX_T *m = allocate_matrix(3, 2);
	int i, j;
	ck_assert_int_eq(get_num_rows(m), 3);
	ck_assert_int_eq(get_num_cols(m), 2);
	for (i = 0; i < 3; i++) {
		ck_assert_int_eq(get_array_length(get_matrix_row(i, m)), 2);
		for (j = 0; j < 2; j++) MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m), 0.0, 0.0);
	}
	ck_assert_ptr_ne(get_matrix_row(0, m), get_matrix_row(1, m));
	free_matrix(m);
}
END_TEST

/* Smoke test: no output to check, only that NULL is accepted. */
START_TEST(test_free_matrix_null) {
	free_matrix(NULL);
}
END_TEST

START_TEST(test_duplicate_and_copy_matrix) {
	double v[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(2, 3, v), *d = duplicate_matrix(m), *t = allocate_matrix(2, 3);
	ck_assert_int_eq(get_num_rows(d), 2);
	ck_assert_int_eq(get_num_cols(d), 3);
	ck_assert(equal_matrices(0.0, m, d));
	set_matrix_cell(0, 0, 100, d);	/* deep copy: m unchanged */
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 1, 0);
	copy_matrix(m, t);
	ck_assert(equal_matrices(0.0, m, t));
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 2, t), 6, 0);
	free_matrix(m); free_matrix(d); free_matrix(t);
}
END_TEST

START_TEST(test_copy_matrix_row_mismatch_dies) {
	expect_die("different numbers of rows (2 != 3)");
	kept = allocate_matrix(2, 2);
	copy_matrix(kept, allocate_matrix(3, 2));
}
END_TEST

START_TEST(test_convert_matrix) {
	double r0[] = {0.1, 0.2, 0.7}, r1[] = {0.5, 0.25, 0.25};
	double *theta[2];
	MATRIX_T *m;
	theta[0] = r0; theta[1] = r1;
	m = convert_matrix(theta, 2, 3);
	ck_assert_int_eq(get_num_rows(m), 2);
	ck_assert_int_eq(get_num_cols(m), 3);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 2, m), 0.7, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 0.5, 0);
	free_matrix(m);
}
END_TEST

START_TEST(test_set_matrix_row_and_cells) {
	double rv[] = {7, 8, 9};
	ARRAY_T *row = mk_array(3, rv);
	MATRIX_T *m = allocate_matrix(2, 3);
	set_matrix_row(1, row, m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 8, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 0, 0);
	incr_matrix_cell(1, 1, 0.5, m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 8.5, 0);
	free_array(row);
	free_matrix(m);
}
END_TEST

START_TEST(test_set_matrix_row_wrong_width_dies) {
	expect_die("Adding row of length 2 to matrix of width 3");
	kept = allocate_matrix(2, 3);
	set_matrix_row(0, allocate_array(2), kept);
}
END_TEST

START_TEST(test_grow_matrix) {
	double v[] = {1, 2, 3, 4}, rv[] = {5, 6};
	MATRIX_T *m = mk_matrix(2, 2, v);
	ARRAY_T *row = mk_array(2, rv);
	grow_matrix(row, m);
	ck_assert_int_eq(get_num_rows(m), 3);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 5, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 1, m), 6, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 4, 0);
	row->items[0] = -1;	/* the row is copied, not shared */
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 5, 0);
	free_array(row);
	free_matrix(m);
}
END_TEST

START_TEST(test_grow_matrix_wrong_width_dies) {
	expect_die("Adding row of length 2 to matrix of width 3");
	kept = allocate_matrix(2, 3);
	grow_matrix(allocate_array(2), kept);
}
END_TEST

START_TEST(test_remove_matrix_row) {
	double v[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(3, 2, v);
	remove_matrix_row(1, m);
	ck_assert_int_eq(get_num_rows(m), 2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 5, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 6, 0);
	remove_matrix_row(1, m);
	ck_assert_int_eq(get_num_rows(m), 1);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 2, 0);
	free_matrix(m);
}
END_TEST

START_TEST(test_remove_matrix_col) {
	double v[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(2, 3, v);
	remove_matrix_col(1, m);
	ck_assert_int_eq(get_num_cols(m), 2);
	ck_assert_int_eq(get_array_length(get_matrix_row(0, m)), 2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 3, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 4, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 6, 0);
	free_matrix(m);
}
END_TEST

START_TEST(test_resize_matrix) {
	double v[] = {1, 2, 3, 4};
	MATRIX_T *m = mk_matrix(2, 2, v);
	resize_matrix(3, 3, -1.0, m);
	ck_assert_int_eq(get_num_rows(m), 3);
	ck_assert_int_eq(get_num_cols(m), 3);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 4, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 2, m), -1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), -1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 2, m), -1, 0);
	resize_matrix(1, 2, 0.0, m);
	ck_assert_int_eq(get_num_rows(m), 1);
	ck_assert_int_eq(get_num_cols(m), 2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 2, 0);
	resize_matrix(1, 2, 0.0, m);	/* same size: nothing to do */
	ck_assert_int_eq(get_num_rows(m), 1);
	free_matrix(m);
}
END_TEST

START_TEST(test_matrix_columns) {
	double v[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(3, 2, v);
	ARRAY_T *c = get_matrix_column(1, m), *buf = allocate_array(1);
	ASSERT_ARRAY(c, 3, 2, 4, 6);
	buf = get_matrix_column2(0, buf, m);	/* resized to 3 rows */
	ASSERT_ARRAY(buf, 3, 1, 3, 5);
	c->items[0] = 20; c->items[1] = 40; c->items[2] = 60;
	set_matrix_column(c, 1, m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 20, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 1, m), 60, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 5, 0);
	free_array(c); free_array(buf); free_matrix(m);
}
END_TEST

START_TEST(test_array_to_matrix) {
	double v[] = {1, 2, 3};
	ARRAY_T *a = mk_array(3, v);
	MATRIX_T *r = array_to_matrix(true, a), *c = array_to_matrix(false, a);
	ck_assert_int_eq(get_num_rows(r), 1);
	ck_assert_int_eq(get_num_cols(r), 3);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 2, r), 3, 0);
	ck_assert_int_eq(get_num_rows(c), 3);
	ck_assert_int_eq(get_num_cols(c), 1);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, c), 2, 0);
	free_array(a); free_matrix(r); free_matrix(c);
}
END_TEST

START_TEST(test_init_matrix_and_scalars) {
	MATRIX_T *m = allocate_matrix(2, 2);
	init_matrix(2.0, m);
	MEME_UT_ASSERT_NEAR(sum_of_matrix(m), 8, 0);
	scalar_add_matrix(1.0, m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m), 3, 0);
	scalar_mult_matrix(2.0, m);
	MEME_UT_ASSERT_NEAR(sum_of_matrix(m), 24, 0);
	MEME_UT_ASSERT_NEAR(sum_of_squares_matrix(m), 144, 0);
	free_matrix(m);
}
END_TEST

START_TEST(test_sum_and_mult_matrices) {
	double a[] = {1, 2, 3, 4}, b[] = {10, 20, 30, 40};
	MATRIX_T *m1 = mk_matrix(2, 2, a), *m2 = mk_matrix(2, 2, b);
	sum_matrices(m1, m2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m2), 33, 0);
	mult_matrix(m1, m2);	/* element-wise, stored in the second */
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m2), 2 * 22, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, m2), 4 * 44, 0);
	MEME_UT_ASSERT_NEAR(sum_of_square_diff_matrices(m1, m1), 0, 0);
	free_matrix(m1); free_matrix(m2);
}
END_TEST

START_TEST(test_sum_matrices_mismatch_dies) {
	expect_die("different dimensions (2 != 3)");
	kept = allocate_matrix(2, 2);
	sum_matrices(kept, allocate_matrix(3, 2));
}
END_TEST

/* [[1,2],[3,4]] x [[5,6],[7,8]] = [[19,22],[43,50]]; non-square 1x3 x 3x2. */
START_TEST(test_matrix_multiply) {
	double a[] = {1, 2, 3, 4}, b[] = {5, 6, 7, 8};
	double c[] = {1, 2, 3}, d[] = {1, 0, 0, 1, 1, 1};
	MATRIX_T *m1 = mk_matrix(2, 2, a), *m2 = mk_matrix(2, 2, b), *p;
	MATRIX_T *m3 = mk_matrix(1, 3, c), *m4 = mk_matrix(3, 2, d);
	p = matrix_multiply(m1, m2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, p), 19, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, p), 22, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, p), 43, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, p), 50, 0);
	free_matrix(p);
	p = matrix_multiply(m3, m4);
	ck_assert_int_eq(get_num_rows(p), 1);
	ck_assert_int_eq(get_num_cols(p), 2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, p), 1 + 3, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, p), 2 + 3, 0);
	free_matrix(p);
	free_matrix(m1); free_matrix(m2); free_matrix(m3); free_matrix(m4);
}
END_TEST

START_TEST(test_matrix_multiply_dim_mismatch_dies) {
	expect_die("Tried to multiply 2 x 3 matrix times a 2 x 3 matrix");
	kept = allocate_matrix(2, 3);
	matrix_multiply(kept, allocate_matrix(2, 3));
}
END_TEST

START_TEST(test_diagonal_and_symmetry) {
	double a[] = {1, 2, 3, 4, 5, 6, 7, 8, 9}, s[] = {1, 2, 3, 2, 5, 6, 3, 6, 9};
	MATRIX_T *m = mk_matrix(3, 3, a), *sy = mk_matrix(3, 3, s);
	ARRAY_T *d = extract_diagonal(m);
	ASSERT_ARRAY(d, 3, 1, 5, 9);
	ck_assert(!is_symmetric(false, 0.0, m));
	ck_assert(is_symmetric(false, 0.0, sy));
	ck_assert(is_symmetric(false, 10.0, m));
	add_to_diagonal(0.5, sy);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, sy), 5.5, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, sy), 2, 0);
	free_array(d); free_matrix(m); free_matrix(sy);
}
END_TEST

START_TEST(test_extract_diagonal_non_square_dies) {
	expect_die("not square");
	kept = allocate_matrix(2, 3);
	extract_diagonal(kept);
}
END_TEST

/* Documented: M[x,y] = (M1[x,y] + M2[y,x]) / 2. Only the diagonal and the
 * lower triangle are asserted: the upper triangle is a mirror of the lower
 * one, not the documented formula (bugs-datastructs_a.md). */
START_TEST(test_average_across_diagonal) {
	double a[] = {1, 2, 3, 4}, b[] = {10, 20, 30, 40};
	MATRIX_T *m1 = mk_matrix(2, 2, a), *m2 = mk_matrix(2, 2, b);
	MATRIX_T *r = average_across_diagonal(m1, m2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, r), 5.5, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, r), (3 + 20) / 2.0, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, r), 22, 1e-12);
	free_matrix(m1); free_matrix(m2); free_matrix(r);
}
END_TEST

START_TEST(test_equal_matrices) {
	double a[] = {1, 2, 3, 4}, b[] = {1, 2, 3, 4.5};
	MATRIX_T *m1 = mk_matrix(2, 2, a), *m2 = mk_matrix(2, 2, b);
	ck_assert(equal_matrices(1.0, m1, m2));
	ck_assert(!equal_matrices(0.1, m1, m2));
	free_matrix(m1); free_matrix(m2);
}
END_TEST

START_TEST(test_row_col_sums) {
	double a[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(2, 3, a);
	ARRAY_T *rs = get_matrix_row_sums(m), *cs = get_matrix_col_sums(m);
	ASSERT_ARRAY(rs, 2, 6, 15);
	ASSERT_ARRAY(cs, 3, 5, 7, 9);
	free_array(rs); free_array(cs); free_matrix(m);
}
END_TEST

START_TEST(test_normalize_rows_and_zero_mean) {
	double a[] = {1, 3, 2, 2};
	MATRIX_T *m = mk_matrix(2, 2, a);
	normalize_rows(0.0, m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 0.75, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 0.5, 1e-12);
	zero_mean_matrix_rows(m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), -0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), 0.25, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 0.0, 1e-12);
	free_matrix(m);
}
END_TEST

START_TEST(test_zero_mean_cols_and_variance_one_rows) {
	double a[] = {1, 10, 3, 20, 5, 30};
	MATRIX_T *m = mk_matrix(3, 2, a);
	ARRAY_T *row;
	zero_mean_matrix_cols(m);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), -2, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 2, 1e-12);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 1, m), -10, 1e-12);
	free_matrix(m);
	{
		double b[] = {1, 2, 3, 4, 10, 30, 50, 70};
		m = mk_matrix(2, 4, b);
		variance_one_matrix_rows(m);
		row = get_matrix_row(1, m);
		MEME_UT_ASSERT_NEAR(array_variance(row), 1.0, 1e-12);
		MEME_UT_ASSERT_NEAR(array_variance(get_matrix_row(0, m)), 1.0, 1e-12);
		free_matrix(m);
	}
}
END_TEST

START_TEST(test_sort_matrix_rows) {
	double a[] = {1, 1, 2, 2, 3, 3}, k[] = {30, 10, 20};
	MATRIX_T *m = mk_matrix(3, 2, a);
	ARRAY_T *keys = mk_array(3, k);
	sort_matrix_rows(false, keys, m);
	ASSERT_ARRAY(keys, 3, 10, 20, 30);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 2, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 0, m), 3, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 1, 0);
	sort_matrix_rows(true, keys, m);
	ASSERT_ARRAY(keys, 3, 30, 20, 10);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, m), 1, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(2, 0, m), 2, 0);
	free_array(keys); free_matrix(m);
}
END_TEST

/* Only the identity permutation is exercised: any other one crashes (bugs-datastructs_a.md). */
START_TEST(test_permute_matrix_identity) {
	double a[] = {1, 2, 3, 4, 5, 6};
	MATRIX_T *m = mk_matrix(3, 2, a);
	int perm[3] = {0, 1, 2}, i, j;
	permute_matrix(m, false, perm, 3);
	for (i = 0; i < 3; i++) {
		ck_assert_int_eq(perm[i], i);
		for (j = 0; j < 2; j++) MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m), a[i * 2 + j], 0);
	}
	free_matrix(m);
}
END_TEST

/* get_matrix_rows takes the inclusive row range [start, stop]. */
START_TEST(test_get_matrix_rows) {
	double a[] = {1, 2, 3, 4, 5, 6, 7, 8};
	MATRIX_T *m = mk_matrix(4, 2, a), *sub = NULL;
	get_matrix_rows(1, 2, m, &sub);
	ck_assert_int_eq(get_num_rows(sub), 2);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(0, 0, sub), 3, 0);
	MEME_UT_ASSERT_NEAR(get_matrix_cell(1, 1, sub), 6, 0);
	free_matrix(sub); free_matrix(m);
}
END_TEST

/* shuffle_matrix is a permutation of the 12 entries; over 20 seeds it is not
 * always the identity. */
START_TEST(test_shuffle_matrix_permutes_entries) {
	double a[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
	int seed, moved = 0, i, j;
	for (seed = 1; seed <= 20; seed++) {
		MATRIX_T *m = mk_matrix(3, 4, a);
		int seen[13] = {0};
		srand_mt(seed);
		shuffle_matrix(m);
		ck_assert_int_eq(get_num_rows(m), 3);
		ck_assert_int_eq(get_num_cols(m), 4);
		for (i = 0; i < 3; i++)
			for (j = 0; j < 4; j++) {
				int v = (int)get_matrix_cell(i, j, m);
				ck_assert_int_ge(v, 1);
				ck_assert_int_le(v, 12);
				seen[v]++;
				if (v != a[i * 4 + j]) moved = 1;
			}
		for (i = 1; i <= 12; i++) ck_assert_int_eq(seen[i], 1);
		free_matrix(m);
	}
	ck_assert_int_eq(moved, 1);
}
END_TEST

/* Column (row) shuffling only reorders whole columns (rows). Column j starts
 * as {j+1, j+5, j+9}, row i as {4i+1 .. 4i+4}. The distribution of the
 * result is not tested: it is not uniform (bugs-datastructs_a.md). */
START_TEST(test_shuffle_matrix_cols_keeps_columns_and_rows_intact) {
	double a[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
	int seed, i, j;
	for (seed = 1; seed <= 10; seed++) {
		MATRIX_T *m = mk_matrix(3, 4, a);
		int first_seen[13] = {0};
		srand_mt(seed);
		shuffle_matrix_cols(m, true);
		for (j = 0; j < 4; j++) {
			double c0 = get_matrix_cell(0, j, m);
			MEME_UT_ASSERT_NEAR(get_matrix_cell(1, j, m), c0 + 4, 0);
			MEME_UT_ASSERT_NEAR(get_matrix_cell(2, j, m), c0 + 8, 0);
			first_seen[(int)c0]++;
		}
		for (j = 1; j <= 4; j++) ck_assert_int_eq(first_seen[j], 1);
		free_matrix(m);
		m = mk_matrix(3, 4, a);
		memset(first_seen, 0, sizeof(first_seen));
		shuffle_matrix_cols(m, false);
		for (i = 0; i < 3; i++) {
			double r0 = get_matrix_cell(i, 0, m);
			for (j = 1; j < 4; j++) MEME_UT_ASSERT_NEAR(get_matrix_cell(i, j, m), r0 + j, 0);
			first_seen[(int)r0]++;
		}
		ck_assert_int_eq(first_seen[1], 1);
		ck_assert_int_eq(first_seen[5], 1);
		ck_assert_int_eq(first_seen[9], 1);
		free_matrix(m);
	}
}
END_TEST

/* Pins the current output: one value per line, column by column, each
 * column followed by a blank line. There is no spec for the layout. */
START_TEST(test_print_matrix_text) {
	double a[] = {1, 2.5, 3, 4};
	MATRIX_T *m = mk_matrix(2, 2, a);
	FILE *f = tmpfile();
	char buf[256];
	size_t n;
	ck_assert_ptr_nonnull(f);
	print_matrix(m, 4, 1, false, f);
	rewind(f);
	n = fread(buf, 1, sizeof(buf) - 1, f);
	buf[n] = '\0';
	ck_assert_str_eq(buf, " 1.0 \n 3.0 \n\n 2.5 \n 4.0 \n\n");
	fclose(f);
	free_matrix(m);
}
END_TEST

/* ------------------------------------------------------------------ */
/* array-list.c                                                        */
/* ------------------------------------------------------------------ */

static int vals[64];

static void init_vals(void) {
	int i;
	for (i = 0; i < 64; i++) vals[i] = i;
}

static int *V(int i) { return &vals[i]; }

START_TEST(test_arraylst_create_empty) {
	ARRAYLST_T *l = arraylst_create();
	ck_assert_int_eq(arraylst_size(l), 0);
	ck_assert(arraylst_is_empty(l));
	ck_assert_ptr_null(arraylst_peek(l));
	arraylst_destroy(NULL, l);
	l = arraylst_create_sized(0);
	ck_assert_int_eq(arraylst_size(l), 0);
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_create_negative_dies) {
	expect_die("size must be zero or larger");
	arraylst_create_sized(-1);
}
END_TEST

START_TEST(test_arraylst_destroy_null_dies) {
	expect_die("arraylst_destroy: arraylst is null");
	arraylst_destroy(NULL, NULL);
}
END_TEST

/* Adding more items than the initial allocation (10, and 0) keeps order. */
START_TEST(test_arraylst_add_get_growth) {
	int i, sizes[2] = {10, 0};
	int k;
	init_vals();
	for (k = 0; k < 2; k++) {
		ARRAYLST_T *l = arraylst_create_sized(sizes[k]);
		for (i = 0; i < 50; i++) arraylst_add(V(i), l);
		ck_assert_int_eq(arraylst_size(l), 50);
		ck_assert(!arraylst_is_empty(l));
		for (i = 0; i < 50; i++) ck_assert_ptr_eq(arraylst_get(i, l), V(i));
		ck_assert_ptr_eq(arraylst_peek(l), V(49));
		arraylst_destroy(NULL, l);
	}
}
END_TEST

START_TEST(test_arraylst_get_out_of_range_dies) {
	expect_die("arraylst_get: index must be within bounds");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_add(V(0), l);
	arraylst_get(1, l);
}
END_TEST

/* put_n inserts `times` copies at index, shifting the tail right. */
START_TEST(test_arraylst_put_n) {
	ARRAYLST_T *l = arraylst_create_sized(2);
	init_vals();
	arraylst_add(V(0), l); arraylst_add(V(1), l); arraylst_add(V(2), l);
	arraylst_put_n(2, 1, V(9), l);
	ck_assert_int_eq(arraylst_size(l), 5);
	ck_assert_ptr_eq(arraylst_get(0, l), V(0));
	ck_assert_ptr_eq(arraylst_get(1, l), V(9));
	ck_assert_ptr_eq(arraylst_get(2, l), V(9));
	ck_assert_ptr_eq(arraylst_get(3, l), V(1));
	ck_assert_ptr_eq(arraylst_get(4, l), V(2));
	arraylst_put_n(0, 0, V(7), l);	/* zero copies: no change */
	ck_assert_int_eq(arraylst_size(l), 5);
	arraylst_put_n(1, 5, V(8), l);	/* index == size appends */
	ck_assert_ptr_eq(arraylst_get(5, l), V(8));
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_put_n_bad_index_dies) {
	expect_die("index must be between zero and size inclusive");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_put_n(1, 1, V(0), l);
}
END_TEST

START_TEST(test_arraylst_put_add_n_set_swap) {
	ARRAYLST_T *l = arraylst_create();
	init_vals();
	arraylst_add_n(3, V(5), l);
	ck_assert_int_eq(arraylst_size(l), 3);
	arraylst_put(0, V(1), l);
	ck_assert_ptr_eq(arraylst_get(0, l), V(1));
	ck_assert_ptr_eq(arraylst_get(1, l), V(5));
	ck_assert_int_eq(arraylst_size(l), 4);
	arraylst_set(1, V(2), l);
	ck_assert_ptr_eq(arraylst_get(1, l), V(2));
	ck_assert_int_eq(arraylst_size(l), 4);
	arraylst_swap(0, 1, l);
	ck_assert_ptr_eq(arraylst_get(0, l), V(2));
	ck_assert_ptr_eq(arraylst_get(1, l), V(1));
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_set_out_of_range_dies) {
	expect_die("arraylst_set: index must be within bounds");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_set(0, V(0), l);
}
END_TEST

START_TEST(test_arraylst_remove_take) {
	ARRAYLST_T *l = arraylst_create();
	int i;
	init_vals();
	for (i = 0; i < 6; i++) arraylst_add(V(i), l);
	ck_assert_ptr_eq(arraylst_remove(2, l), V(2));
	ck_assert_int_eq(arraylst_size(l), 5);
	ck_assert_ptr_eq(arraylst_get(2, l), V(3));
	ck_assert_ptr_eq(arraylst_take(l), V(5));
	ck_assert_int_eq(arraylst_size(l), 4);
	ck_assert_ptr_eq(arraylst_remove(0, l), V(0));
	ck_assert_ptr_eq(arraylst_get(0, l), V(1));
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_take_empty_dies) {
	expect_die("No more items to take");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_take(l);
}
END_TEST

/* Removing most of a large list: the survivors stay put and the list stays usable. */
START_TEST(test_arraylst_remove_range_shrinks) {
	ARRAYLST_T *l = arraylst_create_sized(1);
	int i;
	init_vals();
	for (i = 0; i < 40; i++) arraylst_add(V(i), l);
	ck_assert_ptr_eq(arraylst_remove_range(5, 33, NULL, l), V(5));
	ck_assert_int_eq(arraylst_size(l), 7);
	for (i = 0; i < 5; i++) ck_assert_ptr_eq(arraylst_get(i, l), V(i));
	ck_assert_ptr_eq(arraylst_get(5, l), V(38));
	ck_assert_ptr_eq(arraylst_get(6, l), V(39));
	arraylst_remove_range(0, 7, NULL, l);
	ck_assert(arraylst_is_empty(l));
	arraylst_add(V(1), l);	/* still usable after shrinking to zero */
	ck_assert_ptr_eq(arraylst_get(0, l), V(1));
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_remove_range_bad_count_dies) {
	expect_die("index + count is larger than size");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_add(V(0), l);
	arraylst_remove_range(0, 2, NULL, l);
}
END_TEST

/* The destructor runs exactly once on each removed item. */
START_TEST(test_arraylst_clear_with_destructor) {
	ARRAYLST_T *l = arraylst_create();
	int i;
	for (i = 0; i < 12; i++) {
		int *p = mm_malloc(sizeof(int));
		*p = i;
		arraylst_add(p, l);
	}
	destroyed = 0;
	arraylst_clear(count_free, l);
	ck_assert_int_eq(destroyed, 12);
	ck_assert_int_eq(arraylst_size(l), 0);
	arraylst_clear(count_free, l);	/* clearing an empty list is fine */
	ck_assert_int_eq(destroyed, 12);
	arraylst_destroy(NULL, l);
}
END_TEST

/* remove_range from index 0 calls the destructor on the removed items only. */
START_TEST(test_arraylst_remove_range_destructor_from_start) {
	ARRAYLST_T *l = arraylst_create();
	int i;
	for (i = 0; i < 6; i++) {
		int *p = mm_malloc(sizeof(int));
		*p = i;
		arraylst_add(p, l);
	}
	destroyed = 0;
	ck_assert_ptr_null(arraylst_remove_range(0, 3, count_free, l));
	ck_assert_int_eq(destroyed, 3);
	ck_assert_int_eq(arraylst_size(l), 3);
	ck_assert_int_eq(*(int *)arraylst_get(0, l), 3);
	arraylst_destroy(free, l);
}
END_TEST

/* Smoke test: arraylst_free has no destructor hook, so only a leak checker sees it. */
START_TEST(test_arraylst_free_frees_items) {
	ARRAYLST_T *l = arraylst_create();
	int i;
	for (i = 0; i < 5; i++) arraylst_add(mm_malloc(8), l);
	arraylst_free(l);
}
END_TEST

/* The allocation is private; only the contents and size are checked. */
START_TEST(test_arraylst_preallocate_and_fit) {
	ARRAYLST_T *l = arraylst_create_sized(0);
	int i;
	init_vals();
	arraylst_preallocate(100, l);
	ck_assert_int_eq(arraylst_size(l), 0);
	for (i = 0; i < 30; i++) arraylst_add(V(i), l);
	arraylst_preallocate(5, l);	/* below the size: contents untouched */
	arraylst_fit(l);
	for (i = 0; i < 30; i++) ck_assert_ptr_eq(arraylst_get(i, l), V(i));
	arraylst_remove_range(1, 29, NULL, l);
	arraylst_fit(l);
	ck_assert_int_eq(arraylst_size(l), 1);
	ck_assert_ptr_eq(arraylst_get(0, l), V(0));
	arraylst_remove(0, l);
	arraylst_fit(l);	/* empty and fitted */
	arraylst_preallocate(0, l);
	arraylst_destroy(NULL, l);
}
END_TEST

static int apply_sum;
static void add_to_sum(void *p) { apply_sum += *(int *)p; }
static void *dbl_item(void *p) { int *q = mm_malloc(sizeof(int)); *q = 2 * *(int *)p; return q; }
static void *inc_item(void *p) { *(int *)p += 1; return p; }
static void acc_fn(void *item, void *acc) { *(int *)acc += *(int *)item; }

START_TEST(test_arraylst_apply_map_accumulate) {
	ARRAYLST_T *l = arraylst_create();
	int i, acc = 100;
	init_vals();
	for (i = 1; i <= 4; i++) arraylst_add(V(i), l);
	apply_sum = 0;
	arraylst_apply(add_to_sum, l);
	ck_assert_int_eq(apply_sum, 10);
	apply_sum = 0;
	arraylst_apply_range(add_to_sum, 0, 3, l);	/* first three: 1+2+3 */
	ck_assert_int_eq(apply_sum, 6);
	ck_assert_ptr_eq(arraylst_accumulate(acc_fn, &acc, l), &acc);
	ck_assert_int_eq(acc, 110);
	acc = 0;
	arraylst_accumulate_range(acc_fn, &acc, 0, 2, l);	/* 1+2 */
	ck_assert_int_eq(acc, 3);
	arraylst_map(dbl_item, l);
	ck_assert_int_eq(*(int *)arraylst_get(0, l), 2);
	ck_assert_int_eq(*(int *)arraylst_get(3, l), 8);
	arraylst_map_range(inc_item, 0, 1, l);	/* only the first: 2 -> 3 */
	ck_assert_int_eq(*(int *)arraylst_get(0, l), 3);
	ck_assert_int_eq(*(int *)arraylst_get(1, l), 4);
	arraylst_free(l);
}
END_TEST

START_TEST(test_arraylst_apply_null_fun_dies) {
	expect_die("fun is NULL");
	ARRAYLST_T *l = arraylst_create();
	kept = l;
	arraylst_apply(NULL, l);
}
END_TEST

static int cmp_int_ptr(const void *a, const void *b) {
	int x = **(int **)a, y = **(int **)b;
	return (x > y) - (x < y);
}

START_TEST(test_arraylst_qsort_bsearch) {
	ARRAYLST_T *l = arraylst_create();
	int order[] = {5, 3, 9, 1, 7, 2}, i, key;
	int *kp;
	init_vals();
	for (i = 0; i < 6; i++) arraylst_add(V(order[i]), l);
	arraylst_qsort(cmp_int_ptr, l);
	{
		int want[] = {1, 2, 3, 5, 7, 9};
		for (i = 0; i < 6; i++) ck_assert_int_eq(*(int *)arraylst_get(i, l), want[i]);
	}
	key = 7; kp = &key;
	ck_assert_int_eq(arraylst_bsearch(kp, cmp_int_ptr, l), 4);
	key = 1;
	ck_assert_int_eq(arraylst_bsearch(kp, cmp_int_ptr, l), 0);
	key = 4;	/* absent: -(insert position + 1), inserted before 5 at index 3 */
	ck_assert_int_eq(arraylst_bsearch(kp, cmp_int_ptr, l), -4);
	key = 10;
	ck_assert_int_eq(arraylst_bsearch(kp, cmp_int_ptr, l), -7);
	arraylst_destroy(NULL, l);
}
END_TEST

START_TEST(test_arraylst_compar_txt) {
	ARRAYLST_T *l = arraylst_create();
	char *words[] = {"pear", "apple", "fig", "banana"};
	char *want[] = {"apple", "banana", "fig", "pear"};
	char *key = "fig";
	int i;
	for (i = 0; i < 4; i++) arraylst_add(words[i], l);
	arraylst_qsort(arraylst_compar_txt, l);
	for (i = 0; i < 4; i++) ck_assert_str_eq(arraylst_get(i, l), want[i]);
	ck_assert_int_eq(arraylst_bsearch(key, arraylst_compar_txt, l), 2);
	arraylst_destroy(NULL, l);
}
END_TEST

/* ------------------------------------------------------------------ */
/* linked-list.c                                                       */
/* ------------------------------------------------------------------ */

static void collect(LINKLST_T *l, int *out, int *n) {
	LL_LINK_T *k;
	*n = 0;
	for (k = linklst_first(l); k != NULL; k = linklst_next(k))
		out[(*n)++] = *(int *)linklst_get(k);
}

#define ASSERT_LIST(l, ...) do { \
	const int want_[] = {__VA_ARGS__}; \
	int got_[64], n_, i_; \
	collect((l), got_, &n_); \
	ck_assert_int_eq(n_, (int)(sizeof(want_) / sizeof(int))); \
	ck_assert_int_eq(linklst_size(l), n_); \
	for (i_ = 0; i_ < n_; i_++) ck_assert_int_eq(got_[i_], want_[i_]); \
} while (0)

START_TEST(test_linklst_create_empty) {
	LINKLST_T *l = linklst_create();
	ck_assert_int_eq(linklst_size(l), 0);
	ck_assert_ptr_null(linklst_first(l));
	ck_assert_ptr_null(linklst_last(l));
	ck_assert_ptr_null(linklst_peek(l));
	ck_assert_ptr_null(linklst_pop(l));
	ck_assert_ptr_null(linklst_take(l));
	linklst_destroy(l);
}
END_TEST

START_TEST(test_linklst_add_push) {
	LINKLST_T *l = linklst_create();
	init_vals();
	linklst_add(V(2), l);
	linklst_add(V(3), l);
	linklst_push(V(1), l);
	ASSERT_LIST(l, 1, 2, 3);
	ck_assert_ptr_eq(linklst_get(linklst_first(l)), V(1));
	ck_assert_ptr_eq(linklst_get(linklst_last(l)), V(3));
	ck_assert_ptr_eq(linklst_peek(l), V(1));
	linklst_destroy(l);
}
END_TEST

/* Walking forward with next and backward with prev visits the same links. */
START_TEST(test_linklst_next_prev) {
	LINKLST_T *l = linklst_create();
	LL_LINK_T *a, *b, *c;
	init_vals();
	a = linklst_add(V(1), l);
	b = linklst_add(V(2), l);
	c = linklst_add(V(3), l);
	ck_assert_ptr_eq(linklst_next(a), b);
	ck_assert_ptr_eq(linklst_next(b), c);
	ck_assert_ptr_null(linklst_next(c));
	ck_assert_ptr_eq(linklst_prev(c), b);
	ck_assert_ptr_eq(linklst_prev(b), a);
	ck_assert_ptr_null(linklst_prev(a));
	linklst_set(V(9), b);
	ck_assert_ptr_eq(linklst_get(b), V(9));
	linklst_destroy(l);
}
END_TEST

START_TEST(test_linklst_add_after_before) {
	LINKLST_T *l = linklst_create();
	LL_LINK_T *a, *c;
	init_vals();
	a = linklst_add(V(1), l);
	c = linklst_add(V(4), l);
	linklst_add_after(V(2), a, l);
	linklst_add_before(V(3), c, l);
	ASSERT_LIST(l, 1, 2, 3, 4);
	linklst_add_after(V(5), c, l);	/* after the last: becomes last */
	ck_assert_ptr_eq(linklst_get(linklst_last(l)), V(5));
	linklst_add_before(V(0), a, l);	/* before the first: becomes first */
	ck_assert_ptr_eq(linklst_get(linklst_first(l)), V(0));
	ASSERT_LIST(l, 0, 1, 2, 3, 4, 5);
	linklst_destroy(l);
}
END_TEST

START_TEST(test_linklst_pop_take) {
	LINKLST_T *l = linklst_create();
	int i;
	init_vals();
	for (i = 1; i <= 5; i++) linklst_add(V(i), l);
	ck_assert_ptr_eq(linklst_pop(l), V(1));
	ck_assert_ptr_eq(linklst_take(l), V(5));
	ASSERT_LIST(l, 2, 3, 4);
	ck_assert_ptr_eq(linklst_pop(l), V(2));
	ck_assert_ptr_eq(linklst_pop(l), V(3));
	ck_assert_ptr_eq(linklst_pop(l), V(4));	/* last pop empties the list */
	ck_assert_int_eq(linklst_size(l), 0);
	ck_assert_ptr_null(linklst_first(l));
	ck_assert_ptr_null(linklst_last(l));
	linklst_push(V(7), l);	/* usable again */
	ASSERT_LIST(l, 7);
	ck_assert_ptr_eq(linklst_get(linklst_last(l)), V(7));
	linklst_destroy(l);
}
END_TEST

START_TEST(test_linklst_remove) {
	LINKLST_T *l = linklst_create();
	LL_LINK_T *k[5];
	int i;
	init_vals();
	for (i = 0; i < 5; i++) k[i] = linklst_add(V(i), l);
	ck_assert_ptr_eq(linklst_remove(k[2], l), V(2));
	ASSERT_LIST(l, 0, 1, 3, 4);
	ck_assert_ptr_eq(linklst_remove(k[0], l), V(0));
	ck_assert_ptr_eq(linklst_get(linklst_first(l)), V(1));
	ck_assert_ptr_eq(linklst_remove(k[4], l), V(4));
	ck_assert_ptr_eq(linklst_get(linklst_last(l)), V(3));
	ASSERT_LIST(l, 1, 3);
	linklst_remove(k[1], l);
	linklst_remove(k[3], l);
	ck_assert_int_eq(linklst_size(l), 0);
	ck_assert_ptr_null(linklst_first(l));
	ck_assert_ptr_null(linklst_last(l));
	linklst_destroy(l);
}
END_TEST

START_TEST(test_linklst_copy_plus) {
	LINKLST_T *a = linklst_create(), *b = linklst_create(), *c, *p;
	init_vals();
	linklst_add(V(1), a); linklst_add(V(2), a);
	linklst_add(V(3), b); linklst_add(V(4), b);
	c = linklst_copy(a);
	ASSERT_LIST(c, 1, 2);
	linklst_add(V(9), c);	/* the copy is a separate list */
	ASSERT_LIST(a, 1, 2);
	p = linklst_plus(a, b);
	ASSERT_LIST(p, 1, 2, 3, 4);
	ASSERT_LIST(a, 1, 2);
	ASSERT_LIST(b, 3, 4);
	ck_assert_ptr_eq(linklst_plus_equals(a, b), a);
	ASSERT_LIST(a, 1, 2, 3, 4);
	ck_assert_ptr_eq(linklst_get(linklst_last(a)), V(4));
	/* appending onto an empty list sets first and last */
	{
		LINKLST_T *e = linklst_create();
		linklst_plus_equals(e, b);
		ASSERT_LIST(e, 3, 4);
		ck_assert_ptr_eq(linklst_get(linklst_first(e)), V(3));
		linklst_destroy(e);
	}
	linklst_destroy(a); linklst_destroy(b); linklst_destroy(c); linklst_destroy(p);
}
END_TEST

static int cmp_int_items(void *a, void *b) {
	int x = *(int *)a, y = *(int *)b;
	return (x > y) - (x < y);
}

static int cmp_int_qsort(const void *a, const void *b) {
	int x = *(const int *)a, y = *(const int *)b;
	return (x > y) - (x < y);
}

/* Compared against qsort on the same values, for several sizes (with duplicates). */
START_TEST(test_linklst_sort) {
	int sizes[] = {0, 1, 2, 3, 7, 16, 33}, s;
	for (s = 0; s < 7; s++) {
		int n = sizes[s], i, items[40], ref[40], got[64], gn;
		unsigned x = 12345u + (unsigned)n;
		LINKLST_T *l = linklst_create();
		for (i = 0; i < n; i++) {
			x = x * 1103515245u + 12345u;
			items[i] = (int)((x >> 16) % 20);
			ref[i] = items[i];
			linklst_add(&items[i], l);
		}
		linklst_sort(cmp_int_items, l);
		qsort(ref, n, sizeof(int), cmp_int_qsort);
		collect(l, got, &gn);
		ck_assert_int_eq(gn, n);
		ck_assert_int_eq(linklst_size(l), n);
		for (i = 0; i < n; i++) ck_assert_int_eq(got[i], ref[i]);
		if (n > 0) {
			/* first and last pointers and the back links agree with the order */
			LL_LINK_T *k = linklst_last(l);
			ck_assert_int_eq(*(int *)linklst_get(linklst_first(l)), ref[0]);
			for (i = n - 1; i >= 0; i--, k = linklst_prev(k))
				ck_assert_int_eq(*(int *)linklst_get(k), ref[i]);
			ck_assert_ptr_null(k);
		}
		linklst_destroy(l);
	}
}
END_TEST

START_TEST(test_linklst_destroy_all_frees_items) {
	LINKLST_T *l = linklst_create();
	int i;
	destroyed = 0;
	for (i = 0; i < 6; i++) linklst_add(mm_malloc(4), l);
	linklst_destroy_all(l, count_free);
	ck_assert_int_eq(destroyed, 6);
}
END_TEST

/* ------------------------------------------------------------------ */
/* heap.c                                                              */
/* ------------------------------------------------------------------ */

typedef struct { int score; char key[8]; } HITEM;

static HITEM *new_item(int score) {
	HITEM *h = mm_malloc(sizeof(HITEM));
	h->score = score;
	snprintf(h->key, sizeof(h->key), "k%d", score);
	return h;
}
static int hcmp(void *a, void *b) {
	int x = ((HITEM *)a)->score, y = ((HITEM *)b)->score;
	return (x > y) - (x < y);
}
static void *hcopy(void *p) { return new_item(((HITEM *)p)->score); }
static void hdestroy(void *p) { free(p); }
static char *hkey(void *p) { return ((HITEM *)p)->key; }

/* A heap of capacity 3 keeps the 3 largest; the root is the smallest of them. */
START_TEST(test_heap_keeps_largest) {
	HEAP *h = create_heap(3, hcmp, hcopy, hdestroy, NULL, NULL);
	HITEM *b;
	int in[] = {5, 1, 9, 7, 3}, i;
	void *r[5];
	for (i = 0; i < 5; i++) r[i] = add_node_heap(h, new_item(in[i]));
	ck_assert_ptr_null(r[0]);	/* not full yet */
	ck_assert_ptr_null(r[1]);
	ck_assert_ptr_null(r[2]);
	ck_assert_int_eq(((HITEM *)r[3])->score, 1);	/* 7 bumps the root 1 */
	ck_assert_int_eq(((HITEM *)r[4])->score, 3);	/* 3 < root 5: rejected */
	free(r[3]); free(r[4]);
	ck_assert_int_eq(get_num_nodes(h), 3);
	ck_assert_int_eq(get_max_size(h), 3);
	ck_assert_int_eq(((HITEM *)get_node(h, 1))->score, 5);
	ck_assert_int_eq(((HITEM *)get_node(h, get_best_node(h)))->score, 9);
	b = pop_heap_root(h); ck_assert_int_eq(b->score, 5); free(b);
	b = pop_heap_root(h); ck_assert_int_eq(b->score, 7); free(b);
	b = pop_heap_root(h); ck_assert_int_eq(b->score, 9); free(b);
	ck_assert_ptr_null(pop_heap_root(h));
	ck_assert_int_eq(get_num_nodes(h), 0);
	destroy_heap(h);
}
END_TEST

/* Popping returns ascending order for a larger heap built from scrambled input. */
START_TEST(test_heap_pop_order) {
	HEAP *h = create_heap(40, hcmp, hcopy, hdestroy, NULL, NULL);
	int i, last = -1;
	unsigned x = 777;
	for (i = 0; i < 40; i++) {
		void *r;
		x = x * 1103515245u + 12345u;
		r = add_node_heap(h, new_item((int)((x >> 16) % 1000)));
		ck_assert_ptr_null(r);
	}
	ck_assert_int_eq(get_num_nodes(h), 40);
	for (i = 0; i < 40; i++) {
		HITEM *p = pop_heap_root(h);
		ck_assert_int_ge(p->score, last);
		last = p->score;
		free(p);
		ck_assert_int_eq(get_num_nodes(h), 39 - i);
	}
	destroy_heap(h);
}
END_TEST

/* Replacement of the root keeps heap order across a full heap. */
START_TEST(test_heap_full_replacement_order) {
	HEAP *h = create_heap(7, hcmp, hcopy, hdestroy, NULL, NULL);
	int i, vals_in[] = {10, 20, 30, 40, 50, 60, 70, 65, 15, 100, 5, 55}, last = -1;
	for (i = 0; i < 12; i++) {
		void *r = add_node_heap(h, new_item(vals_in[i]));
		if (r) free(r);
	}
	/* the 7 largest of the 12 values, ascending: 40 50 55 60 65 70 100 */
	{
		int expect[] = {40, 50, 55, 60, 65, 70, 100};
		for (i = 0; i < 7; i++) {
			HITEM *p = pop_heap_root(h);
			ck_assert_int_eq(p->score, expect[i]);
			ck_assert_int_ge(p->score, last);
			last = p->score;
			free(p);
		}
	}
	destroy_heap(h);
}
END_TEST

/* With a get_key function a second object with an equal key is refused. */
START_TEST(test_heap_duplicate_keys_rejected) {
	HEAP *h = create_heap(4, hcmp, hcopy, hdestroy, hkey, NULL);
	HITEM *dup, *p;
	ck_assert_ptr_null(add_node_heap(h, new_item(3)));
	ck_assert_ptr_null(add_node_heap(h, new_item(8)));
	dup = new_item(3);
	ck_assert_ptr_eq(add_node_heap(h, dup), dup);	/* returned: not added */
	free(dup);
	ck_assert_int_eq(get_num_nodes(h), 2);
	/* after the key leaves the heap it may be added again */
	p = pop_heap_root(h);
	ck_assert_int_eq(p->score, 3);
	free(p);
	ck_assert_ptr_null(add_node_heap(h, new_item(3)));
	ck_assert_int_eq(get_num_nodes(h), 2);
	destroy_heap(h);
}
END_TEST

/* A full keyed heap: bumping the root releases its key. The key is a name
 * independent of the score; a later item with a better score than the root
 * and the released name is accepted, and one with a held name is refused. */
START_TEST(test_heap_keyed_bump_releases_key) {
	HEAP *h = create_heap(2, hcmp, hcopy, hdestroy, hkey, NULL);
	HITEM *r, *n;
	n = new_item(1); strcpy(n->key, "a"); ck_assert_ptr_null(add_node_heap(h, n));
	n = new_item(2); strcpy(n->key, "b"); ck_assert_ptr_null(add_node_heap(h, n));
	n = new_item(5); strcpy(n->key, "c");
	r = add_node_heap(h, n);
	ck_assert_ptr_nonnull(r);
	ck_assert_int_eq(r->score, 1);	/* "a" leaves the heap */
	free(r);
	n = new_item(6); strcpy(n->key, "c");	/* "c" is held: refused despite 6 > root 2 */
	ck_assert_ptr_eq(add_node_heap(h, n), n);
	free(n);
	ck_assert_int_eq(get_num_nodes(h), 2);
	n = new_item(6); strcpy(n->key, "a");	/* "a" was released: accepted, bumps 2 */
	r = add_node_heap(h, n);
	ck_assert_ptr_ne(r, n);
	ck_assert_int_eq(r->score, 2);
	free(r);
	destroy_heap(h);
}
END_TEST

START_TEST(test_copy_heap_deep) {
	HEAP *h = create_heap(5, hcmp, hcopy, hdestroy, NULL, NULL), *c;
	int i, in[] = {4, 8, 2, 6};
	for (i = 0; i < 4; i++) add_node_heap(h, new_item(in[i]));
	c = copy_heap(h);
	ck_assert_int_eq(get_num_nodes(c), 4);
	ck_assert_int_eq(get_max_size(c), 5);
	for (i = 1; i <= 4; i++) ck_assert_ptr_ne(get_node(c, i), get_node(h, i));
	{
		int expect[] = {2, 4, 6, 8};
		for (i = 0; i < 4; i++) {
			HITEM *p = pop_heap_root(c);
			ck_assert_int_eq(p->score, expect[i]);
			free(p);
		}
	}
	ck_assert_int_eq(get_num_nodes(h), 4);	/* the original is intact */
	destroy_heap(c);
	destroy_heap(h);
}
END_TEST

START_TEST(test_copy_heap_without_copy_function_exits) {
	expect_die("Heap cannot be copied");
	HEAP *h = create_heap(2, hcmp, NULL, hdestroy, NULL, NULL);
	kept = h;
	copy_heap(h);
}
END_TEST

/* ------------------------------------------------------------------ */
/* red-black-tree.c                                                    */
/* ------------------------------------------------------------------ */

static int key_frees, value_frees;
static void count_key_free(void *p) { key_frees++; free(p); }
static void count_value_free(void *p) { value_frees++; free(p); }
static void *int_copy(void *p) { return rbtree_intcpy(p); }

static RBTREE_T *new_int_tree(void) {
	return rbtree_create(rbtree_intcmp, rbtree_intcpy, free, NULL, NULL);
}

START_TEST(test_rbtree_create_empty) {
	RBTREE_T *t = new_int_tree();
	int k = 3;
	ck_assert_int_eq(rbtree_size(t), 0);
	ck_assert_ptr_null(rbtree_first(t));
	ck_assert_ptr_null(rbtree_last(t));
	ck_assert_ptr_null(rbtree_find(t, &k));
	ck_assert_ptr_null(rbtree_get(t, &k));
	ck_assert(!rbtree_remove(t, &k));
	rbtree_check(t);
	rbtree_destroy(t);
}
END_TEST

/* Insert in an order that forces rotations; check order, size and invariants
 * after every insertion, with the expected content tracked by a flag array. */
START_TEST(test_rbtree_insert_order_and_invariants) {
	int n = 200, i, present[200];
	int order[200], keys[200];
	RBTREE_T *t = new_int_tree();
	unsigned x = 4242;
	for (i = 0; i < n; i++) { order[i] = i; keys[i] = i * 3; present[i] = 0; }
	for (i = n - 1; i > 0; i--) {	/* Fisher-Yates with a fixed LCG */
		int j, tmp;
		x = x * 1103515245u + 12345u;
		j = (int)((x >> 16) % (unsigned)(i + 1));
		tmp = order[i]; order[i] = order[j]; order[j] = tmp;
	}
	for (i = 0; i < n; i++) {
		int k = keys[order[i]];
		ck_assert_ptr_nonnull(rbtree_put(t, &k, NULL));
		present[order[i]] = 1;
		ck_assert_int_eq(rbtree_size(t), i + 1);
		rbtree_check(t);
	}
	for (i = 0; i < n; i++) {
		int k = keys[i];
		ck_assert_int_eq(rbtree_find(t, &k) != NULL, present[i]);
	}
	{
		RBNODE_T *nd = rbtree_first(t);
		int expect = 0;
		for (; nd != NULL; nd = rbtree_next(nd), expect++)
			ck_assert_int_eq(*(int *)rbtree_key(nd), expect * 3);
		ck_assert_int_eq(expect, n);
		ck_assert_int_eq(*(int *)rbtree_key(rbtree_last(t)), (n - 1) * 3);
		for (nd = rbtree_last(t), expect = n - 1; nd != NULL; nd = rbtree_prev(nd), expect--)
			ck_assert_int_eq(*(int *)rbtree_key(nd), expect * 3);
		ck_assert_int_eq(expect, -1);
	}
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_sequential_inserts_stay_balanced) {
	int i;
	RBTREE_T *t = new_int_tree();
	for (i = 0; i < 128; i++) {	/* ascending: worst case for an unbalanced tree */
		rbtree_put(t, &i, NULL);
		rbtree_check(t);
	}
	for (i = 127; i >= 0; i--) {	/* delete in descending order */
		ck_assert(rbtree_remove(t, &i));
		rbtree_check(t);
	}
	ck_assert_int_eq(rbtree_size(t), 0);
	rbtree_destroy(t);
}
END_TEST

/* Delete every other key, then the rest in another order; the remaining keys
 * and the invariants are checked after each removal. */
START_TEST(test_rbtree_remove_many) {
	int n = 150, i, alive[150], left;
	RBTREE_T *t = new_int_tree();
	unsigned x = 99;
	for (i = 0; i < n; i++) { rbtree_put(t, &i, NULL); alive[i] = 1; }
	left = n;
	for (i = 0; i < n; i++) {
		int k;
		x = x * 1103515245u + 12345u;
		k = (int)((x >> 16) % (unsigned)n);
		if (alive[k]) {
			ck_assert(rbtree_remove(t, &k));
			alive[k] = 0; left--;
		} else {
			ck_assert(!rbtree_remove(t, &k));
		}
		ck_assert_int_eq(rbtree_size(t), left);
		rbtree_check(t);
	}
	for (i = 0; i < n; i++) {
		RBNODE_T *nd = rbtree_find(t, &i);
		ck_assert_int_eq(nd != NULL, alive[i]);
	}
	{
		RBNODE_T *nd;
		int prev = -1, cnt = 0;
		for (nd = rbtree_first(t); nd; nd = rbtree_next(nd)) {
			int k = *(int *)rbtree_key(nd);
			ck_assert_int_gt(k, prev);
			ck_assert(alive[k]);
			prev = k; cnt++;
		}
		ck_assert_int_eq(cnt, left);
	}
	rbtree_destroy(t);
}
END_TEST

/* Values stored by pointer; get/find/set/make/put semantics on duplicates. */
START_TEST(test_rbtree_put_get_set_make) {
	RBTREE_T *t = new_int_tree();
	int k1 = 1, k2 = 2, v1 = 10, v2 = 20, v3 = 30;
	RBNODE_T *n;
	n = rbtree_put(t, &k1, &v1);
	ck_assert_ptr_eq(rbtree_get(t, &k1), &v1);
	ck_assert_ptr_eq(rbnode_get(n), &v1);
	ck_assert_ptr_eq(rbtree_value(n), &v1);
	ck_assert_ptr_eq(rbtree_find(t, &k1), n);
	ck_assert_ptr_null(rbtree_get(t, &k2));
	ck_assert(rbtree_make(t, &k2, &v2));
	ck_assert(!rbtree_make(t, &k2, &v3));	/* exists: value kept */
	ck_assert_ptr_eq(rbtree_get(t, &k2), &v2);
	ck_assert_int_eq(rbtree_size(t), 2);
	rbtree_put(t, &k1, &v3);	/* overwrite, no new node */
	ck_assert_int_eq(rbtree_size(t), 2);
	ck_assert_ptr_eq(rbtree_get(t, &k1), &v3);
	rbtree_set(t, n, &v2);
	ck_assert_ptr_eq(rbtree_get(t, &k1), &v2);
	ck_assert_ptr_null(rbnode_get(NULL));
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_lookup_create) {
	RBTREE_T *t = new_int_tree();
	int k = 5;
	bool created = true;
	RBNODE_T *n;
	ck_assert_ptr_null(rbtree_lookup(t, &k, false, &created));
	ck_assert(!created);
	ck_assert_int_eq(rbtree_size(t), 0);
	n = rbtree_lookup(t, &k, true, &created);
	ck_assert(created);
	ck_assert_int_eq(*(int *)rbtree_key(n), 5);
	ck_assert_ptr_null(rbtree_value(n));
	ck_assert_ptr_ne(rbtree_key(n), &k);	/* key_copy: the tree owns a copy */
	ck_assert_ptr_eq(rbtree_lookup(t, &k, true, &created), n);
	ck_assert(!created);
	ck_assert_ptr_eq(rbtree_lookup(t, &k, false, NULL), n);
	ck_assert_int_eq(rbtree_size(t), 1);
	rbtree_destroy(t);
}
END_TEST

/* Without key_copy the tree keeps the caller's pointer. */
START_TEST(test_rbtree_no_key_copy_keeps_pointer) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, NULL, NULL, NULL, NULL);
	int k = 4;
	RBNODE_T *n = rbtree_put(t, &k, NULL);
	ck_assert_ptr_eq(rbtree_key(n), &k);
	rbtree_destroy(t);
}
END_TEST

/* value_copy is applied on set, value_free on the old value; destroy frees keys and values. */
START_TEST(test_rbtree_value_copy_and_free) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, rbtree_intcpy, count_key_free,
		rbtree_intcpy, count_value_free);
	int k1 = 1, k2 = 2, v = 10, w = 20;
	RBNODE_T *n;
	key_frees = value_frees = 0;
	n = rbtree_put(t, &k1, &v);
	ck_assert_ptr_ne(rbtree_value(n), &v);	/* a copy */
	ck_assert_int_eq(*(int *)rbtree_value(n), 10);
	rbtree_put(t, &k1, &w);	/* frees the old copy, stores a new one */
	ck_assert_int_eq(value_frees, 1);
	ck_assert_int_eq(*(int *)rbtree_get(t, &k1), 20);
	rbtree_set(t, n, rbtree_value(n));	/* same pointer: nothing happens */
	ck_assert_int_eq(value_frees, 1);
	rbtree_put(t, &k2, &v);
	ck_assert_int_eq(key_frees, 0);
	ck_assert(rbtree_remove(t, &k2));	/* frees one key and one value */
	ck_assert_int_eq(key_frees, 1);
	ck_assert_int_eq(value_frees, 2);
	rbtree_destroy(t);
	ck_assert_int_eq(key_frees, 2);
	ck_assert_int_eq(value_frees, 3);
}
END_TEST

/* With key_free but no key_copy, putting a duplicate frees the caller's duplicate key. */
START_TEST(test_rbtree_put_duplicate_frees_uncopied_key) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, NULL, count_key_free, NULL, NULL);
	int *a = rbtree_intcpy(&(int){7}), *b = rbtree_intcpy(&(int){7});
	key_frees = 0;
	rbtree_put(t, a, NULL);
	rbtree_put(t, b, NULL);
	ck_assert_int_eq(key_frees, 1);
	ck_assert_int_eq(rbtree_size(t), 1);
	rbtree_put(t, a, NULL);	/* the stored pointer itself is not freed */
	ck_assert_int_eq(key_frees, 1);
	rbtree_destroy(t);
	ck_assert_int_eq(key_frees, 2);
}
END_TEST

/* rbtree_delete hands back key and value instead of freeing them when asked. */
START_TEST(test_rbtree_delete_returns_content) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, rbtree_intcpy, count_key_free,
		NULL, count_value_free);
	int k = 3, k2 = 4;
	int *v = rbtree_intcpy(&(int){33}), *v2 = rbtree_intcpy(&(int){44});
	void *rk = NULL, *rv = NULL;
	key_frees = value_frees = 0;
	rbtree_put(t, &k, v);
	rbtree_put(t, &k2, v2);
	rbtree_delete(t, rbtree_find(t, &k), &rk, &rv);
	ck_assert_int_eq(*(int *)rk, 3);
	ck_assert_ptr_eq(rv, v);
	ck_assert_int_eq(key_frees + value_frees, 0);
	free(rk); free(rv);
	rbtree_delete(t, rbtree_find(t, &k2), NULL, NULL);
	ck_assert_int_eq(key_frees, 1);
	ck_assert_int_eq(value_frees, 1);
	ck_assert_int_eq(rbtree_size(t), 0);
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_clear_and_reuse) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, rbtree_intcpy, count_key_free,
		NULL, NULL);
	int i;
	key_frees = 0;
	for (i = 0; i < 30; i++) rbtree_put(t, &i, NULL);
	rbtree_clear(t);
	ck_assert_int_eq(key_frees, 30);
	ck_assert_int_eq(rbtree_size(t), 0);
	ck_assert_ptr_null(rbtree_first(t));
	rbtree_check(t);
	i = 9;
	rbtree_put(t, &i, NULL);
	ck_assert_int_eq(rbtree_size(t), 1);
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_alter_functions) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, NULL, NULL, NULL, NULL);
	int k = 1, v = 5;
	RBNODE_T *n;
	key_frees = value_frees = 0;
	rbtree_alter_key_copy(t, rbtree_intcpy);
	rbtree_alter_key_free(t, count_key_free);
	rbtree_alter_value_copy(t, rbtree_intcpy);
	rbtree_alter_value_free(t, count_value_free);
	n = rbtree_put(t, &k, &v);
	ck_assert_ptr_ne(rbtree_key(n), &k);
	ck_assert_ptr_ne(rbtree_value(n), &v);
	ck_assert_int_eq(*(int *)rbtree_value(n), 5);
	rbtree_destroy(t);
	ck_assert_int_eq(key_frees, 1);
	ck_assert_int_eq(value_frees, 1);
}
END_TEST

START_TEST(test_rbtree_string_keys) {
	RBTREE_T *t = rbtree_create(rbtree_strcmp, rbtree_strcpy, free, NULL, NULL);
	char *words[] = {"pear", "apple", "fig", "banana", "cherry", "date"};
	char *sorted[] = {"apple", "banana", "cherry", "date", "fig", "pear"};
	RBNODE_T *n;
	int i;
	for (i = 0; i < 6; i++) rbtree_put(t, words[i], NULL);
	for (n = rbtree_first(t), i = 0; n; n = rbtree_next(n), i++)
		ck_assert_str_eq(rbtree_key(n), sorted[i]);
	ck_assert_int_eq(i, 6);
	ck_assert_ptr_nonnull(rbtree_find(t, "fig"));
	ck_assert_ptr_null(rbtree_find(t, "Fig"));
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_strcasecmp_tree) {
	RBTREE_T *t = rbtree_create(rbtree_strcasecmp, rbtree_strcpy, free, NULL, NULL);
	rbtree_put(t, "Hello", NULL);
	rbtree_put(t, "HELLO", NULL);
	rbtree_put(t, "world", NULL);
	ck_assert_int_eq(rbtree_size(t), 2);
	ck_assert_ptr_nonnull(rbtree_find(t, "hello"));
	rbtree_destroy(t);
}
END_TEST

START_TEST(test_rbtree_comparators_and_copies) {
	char c1 = 'a', c2 = 'b', *cc;
	int i1 = 1, i2 = 2, i3 = 1, *ic;
	double d = 2.5, *dc;
	long l = 123456789L, *lc;
	char *sc;
	ck_assert_int_lt(rbtree_charcmp(&c1, &c2), 0);
	ck_assert_int_gt(rbtree_charcmp(&c2, &c1), 0);
	ck_assert_int_eq(rbtree_charcmp(&c1, &c1), 0);
	ck_assert_int_eq(rbtree_intcmp(&i1, &i2), -1);
	ck_assert_int_eq(rbtree_intcmp(&i2, &i1), 1);
	ck_assert_int_eq(rbtree_intcmp(&i1, &i3), 0);
	ck_assert_int_lt(rbtree_strcmp("abc", "abd"), 0);
	ck_assert_int_eq(rbtree_strcmp("abc", "abc"), 0);
	ck_assert_int_eq(rbtree_strcasecmp("ABC", "abc"), 0);
	ck_assert_int_lt(rbtree_strcasecmp("ABC", "abd"), 0);
	cc = rbtree_charcpy(&c2); ck_assert(*cc == 'b' && cc != &c2); free(cc);
	ic = rbtree_intcpy(&i2); ck_assert_int_eq(*ic, 2); ck_assert_ptr_ne(ic, &i2); free(ic);
	dc = rbtree_dblcpy(&d); MEME_UT_ASSERT_NEAR(*dc, 2.5, 0); free(dc);
	lc = rbtree_longcpy(&l); ck_assert(*lc == 123456789L); free(lc);
	sc = rbtree_strcpy("copy me"); ck_assert_str_eq(sc, "copy me"); free(sc);
	/* small values compare correctly with the long comparator */
	{
		long a = 3, b = 9;
		ck_assert_int_lt(rbtree_longcmp(&a, &b), 0);
		ck_assert_int_eq(rbtree_longcmp(&a, &a), 0);
	}
}
END_TEST

START_TEST(test_rbtree_value_copy_via_helper) {
	RBTREE_T *t = rbtree_create(rbtree_intcmp, int_copy, free, rbtree_dblcpy, free);
	int k = 1;
	double v = 0.5;
	RBNODE_T *n = rbtree_put(t, &k, &v);
	MEME_UT_ASSERT_NEAR(*(double *)rbtree_value(n), 0.5, 0);
	ck_assert_ptr_ne(rbtree_value(n), &v);
	rbtree_destroy(t);
}
END_TEST

/* ------------------------------------------------------------------ */

static Suite *make_datastructs_a_suite(void) {
	Suite *s = suite_create("datastructs_a");
	TCase *tc;

	tc = tcase_create("array");
	tcase_add_test(tc, test_allocate_array_zeroed);
	tcase_add_test(tc, test_free_array_null);
	tcase_add_test(tc, test_resize_array);
	tcase_add_test(tc, test_resize_init_array);
	tcase_add_test(tc, test_init_array);
	tcase_add_test(tc, test_copy_array);
	tcase_add_exit_test(tc, test_copy_array_length_mismatch_dies, 1);
	tcase_add_test(tc, test_get_array_length_and_raw);
	tcase_add_test(tc, test_extract_subarray);
	tcase_add_exit_test(tc, test_extract_subarray_bad_range_dies, 1);
	tcase_add_exit_test(tc, test_extract_subarray_end_past_length_dies, 1);
	tcase_add_test(tc, test_remove_array_item);
	tcase_add_test(tc, test_fill_array);
	tcase_add_test(tc, test_min_max);
	tcase_add_exit_test(tc, test_min_empty_dies, 1);
	tcase_add_exit_test(tc, test_max_empty_dies, 1);
	tcase_add_test(tc, test_equal_arrays);
	tcase_add_test(tc, test_sum_array_and_product);
	tcase_add_test(tc, test_dot_product);
	tcase_add_test(tc, test_scalar_ops);
	tcase_add_test(tc, test_totals);
	tcase_add_test(tc, test_sort_and_is_sorted);
	tcase_add_test(tc, test_array_key);
	tcase_add_test(tc, test_compute_median);
	tcase_add_test(tc, test_mean_variance_distance);
	tcase_add_exit_test(tc, test_ave_empty_dies, 1);
	tcase_add_test(tc, test_sum_to_zero_and_variance_one);
	tcase_add_test(tc, test_normalize);
	tcase_add_test(tc, test_normalize_subarray);
	tcase_add_test(tc, test_correlation);
	tcase_add_test(tc, test_log_unlog_array);
	tcase_add_test(tc, test_all_positive);
	suite_add_tcase(s, tc);

	tc = tcase_create("matrix");
	tcase_add_test(tc, test_allocate_matrix);
	tcase_add_test(tc, test_free_matrix_null);
	tcase_add_test(tc, test_duplicate_and_copy_matrix);
	tcase_add_exit_test(tc, test_copy_matrix_row_mismatch_dies, 1);
	tcase_add_test(tc, test_convert_matrix);
	tcase_add_test(tc, test_set_matrix_row_and_cells);
	tcase_add_exit_test(tc, test_set_matrix_row_wrong_width_dies, 1);
	tcase_add_test(tc, test_grow_matrix);
	tcase_add_exit_test(tc, test_grow_matrix_wrong_width_dies, 1);
	tcase_add_test(tc, test_remove_matrix_row);
	tcase_add_test(tc, test_remove_matrix_col);
	tcase_add_test(tc, test_resize_matrix);
	tcase_add_test(tc, test_matrix_columns);
	tcase_add_test(tc, test_array_to_matrix);
	tcase_add_test(tc, test_init_matrix_and_scalars);
	tcase_add_test(tc, test_sum_and_mult_matrices);
	tcase_add_exit_test(tc, test_sum_matrices_mismatch_dies, 1);
	tcase_add_test(tc, test_matrix_multiply);
	tcase_add_exit_test(tc, test_matrix_multiply_dim_mismatch_dies, 1);
	tcase_add_test(tc, test_diagonal_and_symmetry);
	tcase_add_exit_test(tc, test_extract_diagonal_non_square_dies, 1);
	tcase_add_test(tc, test_average_across_diagonal);
	tcase_add_test(tc, test_equal_matrices);
	tcase_add_test(tc, test_row_col_sums);
	tcase_add_test(tc, test_normalize_rows_and_zero_mean);
	tcase_add_test(tc, test_zero_mean_cols_and_variance_one_rows);
	tcase_add_test(tc, test_sort_matrix_rows);
	tcase_add_test(tc, test_permute_matrix_identity);
	tcase_add_test(tc, test_get_matrix_rows);
	tcase_add_test(tc, test_shuffle_matrix_permutes_entries);
	tcase_add_test(tc, test_shuffle_matrix_cols_keeps_columns_and_rows_intact);
	tcase_add_test(tc, test_print_matrix_text);
	suite_add_tcase(s, tc);

	tc = tcase_create("array_list");
	tcase_add_test(tc, test_arraylst_create_empty);
	tcase_add_exit_test(tc, test_arraylst_create_negative_dies, 1);
	tcase_add_exit_test(tc, test_arraylst_destroy_null_dies, 1);
	tcase_add_test(tc, test_arraylst_add_get_growth);
	tcase_add_exit_test(tc, test_arraylst_get_out_of_range_dies, 1);
	tcase_add_test(tc, test_arraylst_put_n);
	tcase_add_exit_test(tc, test_arraylst_put_n_bad_index_dies, 1);
	tcase_add_test(tc, test_arraylst_put_add_n_set_swap);
	tcase_add_exit_test(tc, test_arraylst_set_out_of_range_dies, 1);
	tcase_add_test(tc, test_arraylst_remove_take);
	tcase_add_exit_test(tc, test_arraylst_take_empty_dies, 1);
	tcase_add_test(tc, test_arraylst_remove_range_shrinks);
	tcase_add_exit_test(tc, test_arraylst_remove_range_bad_count_dies, 1);
	tcase_add_test(tc, test_arraylst_clear_with_destructor);
	tcase_add_test(tc, test_arraylst_remove_range_destructor_from_start);
	tcase_add_test(tc, test_arraylst_free_frees_items);
	tcase_add_test(tc, test_arraylst_preallocate_and_fit);
	tcase_add_test(tc, test_arraylst_apply_map_accumulate);
	tcase_add_exit_test(tc, test_arraylst_apply_null_fun_dies, 1);
	tcase_add_test(tc, test_arraylst_qsort_bsearch);
	tcase_add_test(tc, test_arraylst_compar_txt);
	suite_add_tcase(s, tc);

	tc = tcase_create("linked_list");
	tcase_add_test(tc, test_linklst_create_empty);
	tcase_add_test(tc, test_linklst_add_push);
	tcase_add_test(tc, test_linklst_next_prev);
	tcase_add_test(tc, test_linklst_add_after_before);
	tcase_add_test(tc, test_linklst_pop_take);
	tcase_add_test(tc, test_linklst_remove);
	tcase_add_test(tc, test_linklst_copy_plus);
	tcase_add_test(tc, test_linklst_sort);
	tcase_add_test(tc, test_linklst_destroy_all_frees_items);
	suite_add_tcase(s, tc);

	tc = tcase_create("heap");
	tcase_add_test(tc, test_heap_keeps_largest);
	tcase_add_test(tc, test_heap_pop_order);
	tcase_add_test(tc, test_heap_full_replacement_order);
	tcase_add_test(tc, test_heap_duplicate_keys_rejected);
	tcase_add_test(tc, test_heap_keyed_bump_releases_key);
	tcase_add_test(tc, test_copy_heap_deep);
	tcase_add_exit_test(tc, test_copy_heap_without_copy_function_exits, 1);
	suite_add_tcase(s, tc);

	tc = tcase_create("rbtree");
	tcase_add_test(tc, test_rbtree_create_empty);
	tcase_add_test(tc, test_rbtree_insert_order_and_invariants);
	tcase_add_test(tc, test_rbtree_sequential_inserts_stay_balanced);
	tcase_add_test(tc, test_rbtree_remove_many);
	tcase_add_test(tc, test_rbtree_put_get_set_make);
	tcase_add_test(tc, test_rbtree_lookup_create);
	tcase_add_test(tc, test_rbtree_no_key_copy_keeps_pointer);
	tcase_add_test(tc, test_rbtree_value_copy_and_free);
	tcase_add_test(tc, test_rbtree_put_duplicate_frees_uncopied_key);
	tcase_add_test(tc, test_rbtree_delete_returns_content);
	tcase_add_test(tc, test_rbtree_clear_and_reuse);
	tcase_add_test(tc, test_rbtree_alter_functions);
	tcase_add_test(tc, test_rbtree_string_keys);
	tcase_add_test(tc, test_rbtree_strcasecmp_tree);
	tcase_add_test(tc, test_rbtree_comparators_and_copies);
	tcase_add_test(tc, test_rbtree_value_copy_via_helper);
	suite_add_tcase(s, tc);

	return s;
}

MEME_UT_MAIN(make_datastructs_a_suite)
