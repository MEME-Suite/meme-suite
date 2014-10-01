/****************************************************************************
 * FILE: check-ext.h
 * AUTHOR: James Johnson
 * CREATE DATE: 16 July 2014
 * PROJECT: MEME
 * DESCRIPTION: Adds a few macros that check doesn't have.
 * COPYRIGHT: 2014, UQ
 ****************************************************************************/
#ifndef CHECK_EXT_H
#define CHECK_EXT_H

#include <check.h>

/**
 * Check two signed doubles to determine if X==Y with delta D
 *
 * If not X==Y, the test fails.
 *
 * @param X signed double
 * @param Y signed double to compare against X
 * @param D positive double the maximum difference between X and Y
 *
 * @note If the check fails, the remaining of the test is aborted
 */
#define ckext_assert_dbl_eq(X, Y, D) do { \
  long double _ck_x = (X); \
  long double _ck_y = (Y); \
  long double _ck_d = (D); \
  long double _ck_g = (_ck_x > _ck_y ? _ck_x - _ck_y : _ck_y - _ck_x); \
  ck_assert_msg(_ck_g <= _ck_d, "Assertion '%s==%s' failed: %s==%Lg, %s==%Lg", #X, #Y, #X, _ck_x, #Y, _ck_y); \
} while (0)

#endif
