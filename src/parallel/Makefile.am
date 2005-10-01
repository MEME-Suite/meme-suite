## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.2  2005/10/01 23:55:05  nadya
## # redefine make's macros COMPILE and LINK in order to compile with
## # correct MPI flags when using mpicc
## #
## # Revision 1.1.1.1  2005/07/31 19:23:53  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

# redefine make macros 
CC = $(MPICC)
AM_CFLAGS = $(MPIFLAGS)
INCLUDES = -I../include $(MPIINC)
COMPILE = $(CC) $(DEFS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(AM_CFLAGS)
LINK = $(CCLD) $(AM_CFLAGS) $(AM_LDFLAGS) $(LDFLAGS) -o $@

bin_PROGRAMS = meme_p
meme_p_SOURCES = \
        ../background.c \
        ../banner.c \
        ../clock.c \
        ../display.c \
        ../discretize.c \
        ../dpalign.c \
        ../em.c  \
        ../gamma.c \
        ../hash.c \
        ../hash_alph.c \
        ../init.c  \
        ../io.c \
        ../justlike.c \
        ../likelihood.c \
        ../llr.c \
        ../logs.c \
        ../logodds.c \
        ../mast-util.c \
        ../meme.c \
        ../meme_util.c \
        ../message.c \
        ../motifs.c \
        ../mp.c \
        ../oops.c \
        ../prior.c  \
        ../read_seq_file.c \
        ../regress.c \
        ../seq2theta.c \
        ../starts.c \
        ../subseq7.c \
        ../tcm.c 

background.o: ../background.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
banner.o: ../banner.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
clock.o: ../clock.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
display.o: ../display.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
discretize.o: ../discretize.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
dpalign.o: ../dpalign.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
em.o: ../em.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
gamma.o: ../gamma.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
hash.o: ../hash.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
hash_alph.o: ../hash_alph.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
init.o: ../init.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
io.o: ../io.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
justlike.o: ../justlike.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
likelihood.o: ../likelihood.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
llr.o: ../llr.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
logs.o: ../logs.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
logodds.o: ../logodds.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
mast-util.o: ../mast-util.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
meme.o: ../meme.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
meme_util.o: ../meme_util.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
message.o: ../message.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
motifs.o: ../motifs.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
mp.o: ../mp.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
oops.o: ../oops.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
prior.o: ../prior.c  
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
read_seq_file.o: ../read_seq_file.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
regress.o: ../regress.c
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
seq2theta.o: ../seq2theta.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
starts.o: ../starts.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
subseq7.o: ../subseq7.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<
tcm.o: ../tcm.c 
	$(COMPILE) -c `test -f $< || echo '$(srcdir)/'`$<


