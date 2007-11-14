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

SRC = metameme-unit-tests.c check-clustalw-io.c check-evomodels.c \
      check-motiph-scoring.c check-substmatrix.c check-tomtom.c \
      check-meme-io.c check-read-mhmm.c check-tree.c

unittests:  $(SRC)
	$(CC) -I.. -o unittests $(CFLAGS) $(SRC) -lxml2 \
  ../.libs/liblogo.al ../.libs/libcommon.al ../.libs/libmetameme.al \
  -lcheck -lm  

.PHONY : check clean

check: unittests
	./unittests

clean:
	rm -f *.o unittests
