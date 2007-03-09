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

# redefine make macros 
CC = $(MPICC)
AM_CFLAGS = $(MPIFLAGS)
INCLUDES = -I .. $(MPIINC)
COMPILE = $(CC) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(AM_CFLAGS)
LINK = $(CCLD) $(AM_CFLAGS) $(AM_LDFLAGS) $(LDFLAGS) -o $@

bin_PROGRAMS = meme_p

if MEME
meme_p_SOURCES = \
        ../background.c \
        ../background.h \
        ../banner.c \
        ../banner.h \
        ../chi.h \
        ../clock.c \
        ../clock.h \
        ../discretize.c \
        ../display.c \
        ../display.h \
        ../dpalign.c \
        ../dpalign.h \
        ../em.c  \
        ../em.h  \
        ../gamma.c \
        ../gamma.h \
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
        ../meme_util.c \
        ../message.c \
        ../message.h \
        ../motifs.c \
        ../motifs.h \
        ../mp.c \
        ../mp.h \
        ../mtype.h \
        ../oops.c \
        ../prior.c  \
        ../prior.h  \
        ../pssm-distr.c  \
        ../pssm-distr.h  \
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
        ../user.h

# need this rule for making object files with mpicc
COMPILE_RULE = $(COMPILE) -c `test -f $? || echo '$(srcdir)/'`$?

%.o: ../%.c
	$(COMPILE_RULE)
endif
