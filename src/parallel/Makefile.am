## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.5  2005/10/25 21:22:09  nadya
## # add pssm-distr.c to list of sources
## #
## # Revision 1.4  2005/10/07 02:48:45  nadya
## # create a rule for making an *.o file with mpicc
## # use $< in place of $? to compile on SUN
## #
## # Revision 1.3  2005/10/07 02:43:14  nadya
## # *** empty log message ***
## #
## # Revision 1.2  2005/10/01 23:55:05  nadya
## # redefine make's macros COMPILE and LINK in order to compile with
## # correct MPI flags when using mpicc
## #
## # Revision 1.1.1.1  2005/07/31 19:23:53  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

#
# To MAKE in DEBUG mode (it will write out lots of status info):
#	make CFLAGS=" -DDEBUG_PARALLEL"

# redefine make macros 
#CC = $(MPICC)
# TLB: FIXME This command makes things at least compile with the -DPARALLEL switch,
# but there are two -O switches
CFLAGS=
CC = $(MPICC) $(MPIFLAGS)
INCLUDES = -I .. $(MPIINC)
COMPILE = $(CC) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES)
#LINK = $(CCLD) $(AM_CFLAGS) $(AM_LDFLAGS) $(LDFLAGS) -o $@
#LINK = $(LIBTOOL) --mode=link --tag=CC $(CCLD) $(AM_CFLAGS) $(CFLAGS) \
#	$(AM_LDFLAGS) $(LDFLAGS) -o $@ 
LINK = $(LIBTOOL) --mode=link $(CCLD)  \
	$(AM_LDFLAGS) $(LDFLAGS) -o $@ 

COMMON_LIBS = liblogo.la libcommon.la

# Build the source common to all the binaries into a library
libcommon_la_SOURCES = \
  ../background.c \
  ../background.h \
  ../general.h \
  ../hash.c \
  ../hash.h \
  ../hash_alph.c \
  ../hash_alph.h \
  ../macros.h \
  ../mp.c \
  ../mp.h \
  ../read_sequence.c \
  ../read_sequence.h \
  ../user.h \
  ../xml-util.c \
  ../xml-util.h

libcommon_la_CFLAGS = $(LIBXML2_CFLAGS)

# Build the source for the logo into a library
liblogo_la_SOURCES = \
  ../ceqlogo.c \
  ../ceqlogo.h

meme_p_LDADD = liblogo.la libcommon.la $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
meme_p_CFLAGS = $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)

if MEME
meme_p_SOURCES = \
        ../background.c \
        ../background.h \
        ../banner.c \
        ../banner.h \
        ../discretize.c \
        ../discretize.h \
        ../display.c \
        ../display.h \
        ../dpalign.c \
        ../dpalign.h \
        ../em.c  \
        ../em.h  \
        ../hash.c \
        ../hash.h \
        ../hash_alph.c \
        ../hash_alph.h \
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
        ../macros.h \
        ../mast.h \
        ../mast-util.c \
        ../meme.c \
        ../meme.h \
        ../meme-print-html.c \
        ../meme-print-html.h \
        ../meme_util.c \
        ../message.c \
        ../message.h \
        ../motifs.c \
        ../motifs.h \
        ../mtype.h \
        ../mp.h \
        ../mtype.h \
        ../oops.c \
        ../prior.c  \
        ../prior.h  \
        ../pssm-distr.c  \
        ../pssm-distr.h  \
	      ../rdb-matrix.c \
	      ../rdb-matrix.h \
        ../read_seq_file.c \
        ../read_seq_file.h \
        ../read_sequence.c \
        ../read_sequence.h \
        ../regress.c \
        ../seq2theta.c \
        ../star.h \
        ../starts.c \
        ../subseq7.c \
        ../tcm.c \
        ../user.h \
	      ../array.h \
	      ../array.c \
	      ../matrix.h \
	      ../matrix.c \
	      ../alphabet.h \
	      ../alphabet.c \
	      ../motif.h \
	      ../motif.c \
	      ../string-list.h \
	      ../string-list.c \
	      ../meme-io.h \
	      ../meme-io.c \
	      ../utils.h \
	      ../utils.c \
	      ../verbosity.c


# need this rule for making object files with mpicc
COMPILE_RULE = $(COMPILE) -c `test -f $? || echo '$(srcdir)/'`$?

%.o: ../%.c
	$(COMPILE_RULE)

endif

bin_PROGRAMS = meme_p
noinst_LTLIBRARIES = $(COMMON_LIBS)
