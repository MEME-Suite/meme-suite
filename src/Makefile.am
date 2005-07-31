## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/31 18:59:08  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies


if WANT_STRLCPY
ADDDIR = libadd
READSEQ_ADDSRC = $(ADDDIR)/strlcpy.c
endif

if SERVER 
SERVER_PROGS = mast meme meme-server mast-server 
if PARALLEL
SUBDIRS = . parallel
endif
endif

bin_PROGRAMS = alphtype getsize readseq meme-client $(SERVER_PROGS) 

SEQ= hash.c hash_alph.c read_seq_file.c background.c
MOTIF = logodds.c motifs.c regress.c

alphtype_SOURCES = alphtype.c hash_alph.c
getsize_SOURCES = getsize.c $(SEQ)
getsize_LDADD = -lm
mast_SOURCES = mast.c clock.c diagram.c mast-util.c $(MOTIF) $(SEQ) 
mast_LDADD = -lm
meme_SOURCES = clock.c display.c dpalign.c em.c init.c mast-util.c \
               meme.c meme_util.c seq2theta.c starts.c prior.c justlike.c \
               oops.c tcm.c banner.c gamma.c likelihood.c subseq7.c \
               discretize.c mp.c message.c $(MOTIF) $(SEQ) llr.c io.c logs.c
meme_LDADD = -lm
meme_client_SOURCES = meme-client.c readwrite.c
meme_server_SOURCES = meme-server.c readwrite.c
mast_server_SOURCES = mast-server.c readwrite.c
readseq_SOURCES = readseq.c ureadseq.c $(READSEQ_ADDSRC)

INCLUDES = -I./include -I./libadd

EXTRA_DIST = include libadd parallel diagram.y 
