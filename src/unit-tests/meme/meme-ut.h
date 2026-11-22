/* Shared header for the MEME C unit tests (one check binary per part). */
#ifndef MEME_UT_H
#define MEME_UT_H

#include <math.h>
#include <check.h>

/* Absolute-tolerance comparison of two doubles. */
#define MEME_UT_ASSERT_NEAR(got, want, tol) \
	ck_assert_msg(fabs((double)(got) - (double)(want)) <= (tol), \
		"%s = %.15g, expected %.15g +/- %g", #got, (double)(got), (double)(want), (double)(tol))

/* Defines main() for a part: run the suite built by make_suite(). */
#define MEME_UT_MAIN(make_suite) \
	int main(void) { \
		SRunner *sr = srunner_create(make_suite()); \
		srunner_run_all(sr, CK_NORMAL); \
		int nfail = srunner_ntests_failed(sr); \
		srunner_free(sr); \
		return nfail ? 1 : 0; \
	}

#endif
