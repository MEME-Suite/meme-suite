## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/31 19:23:53  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

CC = $(MPICC)
AM_CFLAGS = $(MPIFLAGS)

bin_PROGRAMS = meme_p

meme_p_SOURCES = \
        ../clock.c ../display.c ../dpalign.c ../em.c  ../init.c  ../mast-util.c \
        ../meme.c ../meme_util.c ../seq2theta.c ../starts.c ../prior.c  ../justlike.c \
        ../oops.c ../tcm.c ../banner.c ../gamma.c ../likelihood.c ../subseq7.c \
        ../discretize.c ../mp.c ../message.c ../llr.c ../io.c ../logs.c \
        ../hash.c ../hash_alph.c ../read_seq_file.c ../background.c \
        ../logodds.c ../motifs.c ../regress.c

INCLUDES = -I../include 
LDADD = -lm 
