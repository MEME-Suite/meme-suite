#include <stdarg.h>
#include <stdlib.h>

#include <check.h>
#include <getopt.h>
#include "../utils.h"
#include "check-motif.h"
#include "check-alph-in.h"
#include "check-alphabet.h"
#include "check-array.h"
#include "check-clustalw-io.h"
#include "check-empirical-qvalue.h"
#include "check-evomodels.h"
#include "check-fasta-io.h"
#include "check-motif-in.h"
#include "check-motiph-scoring.h"
#include "check-psp-prior-block-reader.h"
#include "check-fasta-block-reader.h"
#include "check-substmatrix.h"
#include "check-tomtom.h"
#include "check-tree.h"
#include "check-read-mhmm.h"
#include "check-cisml.h"
#include "check-gomo.h"
#include "check-qvalue.h"
#include "check-object-list.h"
#include "check-xlate-in.h"

VERBOSE_T verbosity;

/*****************************************************************************
 * Print a usage message with an optional reason for failure.
 *****************************************************************************/
static void usage(char *format, ...) {
  va_list argp;
  char *usage = 
    "\n"
    "Usage:\n"
    "  unittests [options] [<test suite> [<test case>]]\n"
    "Options:\n"
    "  -no_fork Makes the test case easier to run in a debugger at the\n"
    "            downside of making it vunerable to crashes.\n"
    ;
  if (format) {
    va_start(argp, format);
    vfprintf(stderr, format, argp);
    va_end(argp);
    fprintf(stderr, "\n");
    fputs(usage, stderr);
    fflush(stderr);
  } else {
    fputs(usage, stderr);
  }
  exit(EXIT_FAILURE);
}

int main (int argc, char **argv) {
  bool no_fork;
  SRunner *sr;
  int nf;
  const char *suite;
  const char *tcase;
  struct option args[] = {
    {"no_fork", no_argument, NULL, 'f'},
    {"help", no_argument, NULL, 'h'},
    {NULL, 0, NULL, 0} // boundary indicator
  };
  verbosity = QUIET_VERBOSE;
  sr = srunner_create(NULL);
  srunner_add_suite(sr, make_array_suite());
  srunner_add_suite(sr, make_alph_in_suite());
  srunner_add_suite(sr, make_alphabet_suite());
  srunner_add_suite(sr, make_data_block_reader_from_fasta_suite());
  srunner_add_suite(sr, make_motif_suite());
  srunner_add_suite(sr, make_clustalw_io_suite());
  srunner_add_suite(sr, make_evomodel_suite());
  srunner_add_suite(sr, make_empirical_qvalue_suite());
  srunner_add_suite(sr, make_motiph_scoring_suite());
  srunner_add_suite(sr, make_tomtom_suite());
  srunner_add_suite(sr, make_meme_io_suite());
  srunner_add_suite(sr, make_fasta_io_suite());
  srunner_add_suite(sr, make_read_mhmm_suite());
  srunner_add_suite(sr, make_motiph_scoring_suite());
  srunner_add_suite(sr, make_substmatrix_suite());
  srunner_add_suite(sr, make_tree_suite());
  srunner_add_suite(sr, make_cisml_suite());
  srunner_add_suite(sr, make_gomo_suite());
  srunner_add_suite(sr, make_qvalue_suite());
  srunner_add_suite(sr, make_object_list_suite());
  srunner_add_suite(sr, make_data_block_reader_from_psp_suite());
  srunner_add_suite(sr, make_xlate_in_suite());
  suite = NULL;
  no_fork = false;
  while (1) {
    int opt = getopt_long_only(argc, argv, "", args, NULL);
    if (opt == -1) break;    
    switch (opt) {
      case 'f':
        no_fork = true;
        break;
      case 'h':
      case '?':
        usage(NULL);
    }
  }
  tcase = NULL;
  if (argc > optind) {
    suite = argv[optind];
    if (suite[0] == '-' && suite[1] == '\0') suite = NULL;
  }
  if (argc > (optind + 1)) {
    tcase = argv[optind + 1];
    if (tcase[0] == '-' && tcase[1] == '\0') tcase = NULL;
  }
  srunner_set_fork_status(sr, (no_fork ? CK_NOFORK : CK_FORK));
  srunner_run(sr, suite, tcase, CK_NORMAL);
  nf = srunner_ntests_failed(sr);
  srunner_free(sr);
  return (nf == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
