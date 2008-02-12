#####################################################################
# FILE: Makefile
# AUTHOR: William Stafford Noble, Charles E. Grant
# CREATE DATE: 03/13/2006
# PROJECT: Meta-MEME
# COPYRIGHT: 2006, UW
#
# This file builds units tests for the C source in the parent directory.
#
#####################################################################
#

SRC = \
  metameme-unit-tests.c \
  check-cisml.c \
  check-clustalw-io.c \
  check-evomodels.c \
  check-motiph-scoring.c \
  check-substmatrix.c \
  check-tomtom.c \
  check-meme-io.c \
  check-read-mhmm.c \
  check-tree.c \
  check-qvalue.c \
  ../tomtom.c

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
  ../libcommon.la \
  ../liblogo.la \
  ../libmetameme.la

LIBXML2 := $(shell xml2-config --libs)
ifeq ( $(LIBXML2), "" )
LIBXML2 = ../libxml2/libxml2.la
endif

unittests:  $(CHECK_SRC) $(SRC) $(MEME_LIBS)
	../../libtool --mode=link  gcc -Icheck -I..  $(SRC) $(CHECK_SRC) $(MEME_LIBS) $(LIBXML2) \
    -lxslt -o unittests

.PHONY : check clean

check: unittests
	./unittests

clean:
	rm -f *.o unittests
