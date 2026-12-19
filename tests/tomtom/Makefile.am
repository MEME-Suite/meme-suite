#####################################################################
## FILE: Makefile.am
# AUTHOR: Shobhit Gupta
# CREATE DATE: 2006
# PROJECT: Meta-MEME
# COPYRIGHT: 2006, UW
#####################################################################

## Automake uses this file to generate a Makefile

# This Makefile builds the scripts used to test the Meta-MEME components.

# These files should be included with the distribution.
DATAFILES = \
	tomtom.complete.out.allr.html \
	tomtom.complete.out.allr.tsv \
	tomtom.complete.out.blic1.html \
	tomtom.complete.out.blic1.tsv \
	tomtom.complete.out.blic5.html \
	tomtom.complete.out.blic5.tsv \
	tomtom.complete.out.ed.html \
	tomtom.complete.out.ed.tsv \
	tomtom.complete.out.kullback.html \
	tomtom.complete.out.kullback.tsv \
	tomtom.complete.out.pearson.html \
	tomtom.complete.out.pearson.tsv \
	tomtom.complete.out.sandelin.html \
	tomtom.complete.out.sandelin.tsv \
	tomtom.dna_with_covalent.html \
	tomtom.dna_with_covalent.tsv \
	tomtom.out.allr.html \
	tomtom.out.allr.tsv \
	tomtom.out.blic1.html \
	tomtom.out.blic1.tsv \
	tomtom.out.blic5.html \
	tomtom.out.blic5.tsv \
	tomtom.out.ed.html \
	tomtom.out.ed.tsv \
	tomtom.out.kullback.html \
	tomtom.out.kullback.tsv \
	tomtom.out.pearson.html \
	tomtom.out.pearson.tsv \
	tomtom.out.sandelin.html \
	tomtom.out.sandelin.tsv
# The unit tests of tomtom (Python 3 unittest modules that run the built
# program).  "make check" in this directory runs them; the Perl driver in
# ../scripts runs the reference-output tests above.
UNIT_TESTS = \
	test_tomtom_scores.py \
	test_tomtom_search.py \
	test_tomtom_options.py \
	test_tomtom_readers.py \
	test_tomtom_outputs.py

UNIT_TEST_FILES = \
	$(UNIT_TESTS) \
	tomtom_testlib.py \
	data/README.md \
	data/jaspar2026-CTCF-GATA2-SPI1.meme

if HAVE_PYTHON_3
TEST_EXTENSIONS = .py
PY_LOG_COMPILER = $(PYTHON)
AM_PY_LOG_FLAGS =
AM_TESTS_ENVIRONMENT = \
	MEME_BUILD_DIR='$(abs_top_builddir)'; \
	MEME_DIST_DIR='$(abs_top_srcdir)'; \
	PYTHONDONTWRITEBYTECODE=1; \
	export MEME_BUILD_DIR MEME_DIST_DIR PYTHONDONTWRITEBYTECODE;
TESTS = $(UNIT_TESTS)
endif

EXTRA_DIST = $(DATAFILES) $(UNIT_TEST_FILES)

