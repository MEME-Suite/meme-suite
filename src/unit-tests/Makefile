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
  check-alph-in.c \
  check-alphabet.c \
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
  check-tree.c \
  check-xlate-in.c \
  ../parser-message.c \
  ../ranksum_test.c \
  ../read_csv.c \
  ../tomtom.c \
  ../zscore.c

MEME_LIBS = \
  ../libcommon.la
MEME_CFLAGS := -ggdb -O0

LOCAL_XML2 := $(wildcard ../libxml2/libxml2.la)
ifeq ($(strip $(LOCAL_XML2)), )
XML2_LIB := $(shell xml2-config --libs)
XML2_CFLAGS := $(shell xml2-config --cflags)
else
XML2_LIB := $(LOCAL_XML2)
XML2_CFLAGS := -I../libxml2/include
endif

# we might need a better way of doing this
CHECK_LIB := -lcheck -lpthread -lrt
CHECK_CFLAGS :=

all: unittests

unittests:  $(SRC) $(MEME_LIBS)
	../../libtool --mode=link --tag=CC gcc -I.. -I../.. $(SRC) \
		 $(MEME_CFLAGS) $(MEME_LIBS) $(XML2_CFLAGS) $(XML2_LIB) \
		 $(CHECK_CFLAGS) $(CHECK_LIB) -o unittests

.PHONY : check clean

check: unittests
	./unittests

clean:
	rm -f *.o unittests
