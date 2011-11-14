#####################################################################
# FILE: Makefile
# AUTHOR: William Stafford Noble, Charles E. Grant
# CREATE DATE: 03/13/2006
# PROJECT: Meta-MEME
# COPYRIGHT: 2006, UW
#
# This file builds units tests for the C source in the parent directory.
#
# Do 'make unittests' and then run ./unittests.  To use a debugger
# such as gdb, first do 'setenv CK_FORK no'; otherwise, the program
# will fork a new process for each test, and the resulting backtrace
# will not be visible.
#
#####################################################################

# These are the source files containing the MEME Suite unit tests.
SRC = \
  meme-unit-tests.c \
  check-array.c \
  check-cisml.c \
  check-gomo.c \
  check-clustalw-io.c \
  check-empirical-qvalue.c \
  check-evomodels.c \
  check-fasta-io.c \
  check-psp-prior-block-reader.c \
  check-fasta-block-reader.c \
  check-motiph-scoring.c \
  check-substmatrix.c \
  check-tomtom.c \
  check-motif-in.c \
  check-motif.c \
  check-object-list.c \
  check-qvalue.c \
  check-read-mhmm.c \
  check-transfac.c \
  check-tree.c \
  ../ranksum_test.c \
  ../read_csv.c \
  ../tomtom.c \
  ../zscore.c

# This is the source for the actual 'check' library.
CHECK_SRC = \
  check/check.c \
  check/check_error.c \
  check/check_list.c \
  check/check_log.c \
  check/check_msg.c \
  check/check_pack.c \
  check/check_print.c \
  check/check_run.c \
  check/check_str.c

MEME_LIBS = \
  ../libcommon.la

LIBXML2 := $(shell xml2-config --libs)
ifeq ( $(LIBXML2), "" )
LIBXML2 = ../libxml2/libxml2.la
endif

all: unittests .svnignore.old

unittests:  $(CHECK_SRC) $(SRC) $(MEME_LIBS)
	../../libtool --mode=link --tag=CC gcc -I/usr/include/libxml2 -Icheck -I..  $(SRC) $(CHECK_SRC) \
		$(MEME_LIBS) $(LIBXML2) $(CFLAGS) -o unittests

#Update SVN svn:ignore property
.svnignore.old:.svnignore
	svn propset svn:ignore -F .svnignore .
	cp .svnignore .svnignore.old

.PHONY : check clean

check: unittests
	./unittests

clean:
	rm -f *.o unittests
