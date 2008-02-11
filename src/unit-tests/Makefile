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

SRC = metameme-unit-tests.c check-cisml.c check-clustalw-io.c \
      check-evomodels.c check-motiph-scoring.c check-substmatrix.c \
      check-tomtom.c check-meme-io.c check-read-mhmm.c check-tree.c \
      check-qvalue.c ../tomtom.c

CHECK_OBJECTS = check.o \
  check_error.o \
  check_list.o \
  check_log.o \
  check_msg.o \
  check_pack.o \
  check_print.o \
  check_run.o \
  check_str.o

LIBXML2 := $(shell xml2-config --libs)
ifeq ( $(LIBXML2), "" )
LIBXML2 = ../libxml2/.libs/libxml2.al
endif

unittests:  $(CHECK_OBJECTS) $(SRC) ../.libs/liblogo.al \
 ../.libs/libcommon.al ../.libs/libmetameme.al
	$(CC) -I.. -I../.. -Icheck -o unittests $(CFLAGS) $(SRC) $(CHECK_OBJECTS) \
    -lm ../.libs/liblogo.al ../.libs/libcommon.al \
    ../.libs/libmetameme.al $(LIBXML2)

$(CHECK_OBJECTS): %.o: check/%.c
	$(CC) -c $(CFLAGS) -Icheck $< -o $@

.PHONY : check clean

check: unittests
	./unittests

clean:
	rm -f *.o unittests
