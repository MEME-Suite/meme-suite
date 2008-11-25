/* ----------------------- Implementation -----------------------------

  Module name   : test.c
  Module prefix : T_

  Description: Provides funtions for unit tests.

  ---------------------------------------------------------------------

  Version:

    $Id$

  ---------------------------------------------------------------------

  Author   : S. Maetschke

  Copyright: Institute for Molecular Bioscience (IMB)

------------------------------------------------------------------------ */


/* ---------------------------- Includes ------------------------------- */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "utest.h"


/* -------------------------- Local Variables -------------------------- */
/* Number of failed tests. */
static int T_failed;

/* Number of tests performed */
static int T_counter;

/* Level of verbosity 0..3 */
static int T_verbose = 1;



/* -------------------------- Local Prototypes ------------------------- */

static void T_count(char* expression);
/*
  Description   : Counts the number of performed tests.
    expression  : Test expression.
  Parameter     :
  Example       :
    T_count(expression);
*/

static void T_print_location(int line, char *file);
/*
  Description   : Prints the test location information.
  Parameter     :
    line        : Line number.
    file        : File name.
  Example       :
    T_print_location(__LINE__, __FILE__);
*/

/*.......................................................................*/


/*
  Description   :
  Parameter     :
  Global Var.   :
  Return Values :
    function    :
  Example       :
*/


/* ------------------------- Global Functions -------------------------- */

void T_set_verbose(int verbose_level) {
  T_verbose = verbose_level;
}

/*.......................................................................*/

void _T_start(char *filename) {
  if(T_verbose > 0)
    fprintf(stdout, "test: %s\n", filename);
  T_failed = 0;
  T_counter = 0;
}

/*.......................................................................*/

void T_end() {
  if(!T_failed) {
    if(T_verbose == 1)
      fprintf(stdout, " => OK\n");
    else if(T_verbose > 1)
      fprintf(stdout, " %d tests\n => OK\n", T_counter);
  }
}

/*.......................................................................*/

void _T_is_null(char* expression, void* actual, int line, char *file) {
  T_count(expression);
  if(actual != NULL) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: NULL\n");
    fprintf(stderr, "   actual  : %p\n", actual);
    T_print_location(line, file);
  }
}

/*.......................................................................*/

void _T_string(char* expression, char* expected, char* actual, int line, char *file) {
  T_count(expression);
  if(actual==NULL || strcmp(expected, actual)) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %s\n", expected);
    fprintf(stderr, "   actual  : %s\n", actual);
    T_print_location(line, file);
  }
}

/*.......................................................................*/

void _T_boolean(char* expression, int expected, int actual, int line, char *file) {
  T_count(expression);
  if(!(expected && actual)) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %s\n", expected ? "true" : "false");
    fprintf(stderr, "   actual  : %s\n", actual ? "true" : "false");
    T_print_location(line, file);
  }
}

/*.......................................................................*/

void _T_int(char* expression, int expected, int actual, int line, char *file) {
  T_count(expression);
  if(expected != actual) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %d\n", expected );
    fprintf(stderr, "   actual  : %d\n", actual);
    T_print_location(line, file);
  }
}

/*.......................................................................*/

void _T_char(char* expression, char expected, char actual, int line, char *file) {
  T_count(expression);
  if(expected != actual) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %c\n", expected );
    fprintf(stderr, "   actual  : %c\n", actual);
    T_print_location(line, file);
  }
}

/*.......................................................................*/

void _T_double(char* expression, double expected, double actual, double eps, int line, char *file) {
  T_count(expression);
  if(fabs(expected-actual) > eps) {
    fprintf(stderr, "\n *** failed: %s\n", expression);
    fprintf(stderr, "   expected: %lf\n", expected );
    fprintf(stderr, "   actual  : %lf\n", actual);
    T_print_location(line, file);
  }
}


/*.......................................................................*/





/* -------------------------- Local Functions -------------------------- */

static void T_count(char *expression) {
  T_counter++;
  if(T_verbose == 2)
    fprintf(stdout, ".");
  else if(T_verbose == 3)
    fprintf(stdout, "    %3d: %s\n", T_counter, expression);
}

/*.......................................................................*/

static void T_print_location(int line, char *file) {
  fprintf(stderr, "   file    : %s\n", file);
  fprintf(stderr, "   line    : %d\n", line);
  fprintf(stderr, "   number  : %d\n", T_counter);
  T_failed++;
}

/*.......................................................................*/




/* ------------------------------ Main --------------------------------- */

#ifdef T_MAIN
  int main(int argc, char* argv[])
  {
    T_start();
      T_is_null(NULL);
      T_is_null("Not null");

      T_string("blah", "blah");
      T_string("blah", NULL);
      T_string("blah", "bluh");

      T_boolean(1, 1);
      T_boolean(1, 0);

      T_int(1, 1);
      T_int(1, 2);

      T_char('c', 'c');
      T_char('a', 'c');

      T_double(1.00, 1.00, 0.01);
      T_double(1.00, 1.01, 0.1);
      T_double(1.00, 1.01, 0.01);
    T_end();
    return 0;
  }
#endif
