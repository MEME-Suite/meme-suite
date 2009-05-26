## $Id$
##
## Process this file with automake to produce Makefile.in
##

#
# To MAKE in DEBUG mode (it will write out lots of status info):
#	make CFLAGS=" -DDEBUG_PARALLEL"

# redefine make macros 
#CC = $(MPICC)
# TLB: FIXME This command makes things at least compile with the -DPARALLEL switch,
# but there are two -O switches
#CFLAGS=
#INCLUDES = -I.. $(MPIINC)
#COMPILE = $(CC) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES)
#LINK = $(CCLD) $(AM_CFLAGS) $(AM_LDFLAGS) $(LDFLAGS) -o $@
#LINK = $(LIBTOOL) --mode=link --tag=CC $(CCLD) $(AM_CFLAGS) $(CFLAGS) \
#	$(AM_LDFLAGS) $(LDFLAGS) -o $@ 

CC = $(MPICC)

bin_PROGRAMS = meme_p
meme_p_LDADD = ../liblogo.la ../libcommon.la $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
meme_p_CFLAGS = -I.. $(MPIFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)

meme_p_SOURCES = \
  ../alphabet.c \
  ../alphabet.h \
  ../array.c \
  ../array.h \
  ../banner.c \
  ../banner.h \
  ../branching_search.c \
  ../calculate_p_y.c \
  ../calculate_p_y.h \
  ../dir.h \
  ../discretize.c \
  ../display.c \
  ../display.h \
  ../display_globals.h \
  ../dpalign.c \
  ../dpalign.h \
  ../em.c  \
  ../em.h \
  ../heap.c \
  ../heap.h \
  ../histogram.h \
  ../init.c  \
  ../io.c \
  ../io.h \
  ../justlike.c \
  ../likelihood.c \
  ../llr.c \
  ../llr.h \
  ../logodds.c \
  ../logodds.h \
  ../logs.c \
  ../logs.h \
  ../mast.h \
  ../mast-util.c \
	../matrix.c \
	../matrix.h \
  ../meme.c \
  ../meme.h \
  ../meme-dtd.h \
  ../meme-print-html.c \
  ../meme-print-html.h \
  ../meme_util.c \
  ../message.c \
  ../message.h \
  ../motif.c \
  ../motif.h \
  ../motifs.c \
  ../motifs.h \
  ../mp.c \
  ../mp.h \
  ../mtype.h \
  ../oops.c \
	../partition.c \
	../partition.h \
  ../prior.c  \
  ../prior.h  \
  ../pssm-distr.c  \
  ../pssm-distr.h  \
  ../read_seq_file.c \
  ../read_seq_file.h \
  ../regress.c \
  ../regress.h \
  ../seed.c \
  ../seed.h \
  ../seed_diffs.c \
  ../seed_diffs.h \
  ../seq2theta.c \
  ../sp_matrix.c \
  ../sp_matrix.h \
  ../star.h \
  ../starts.c \
  ../string-list.h \
  ../string-list.c \
  ../subseq7.c \
  ../tcm.c \
  ../utils.h \
  ../utils.c \
  ../verbosity.c

