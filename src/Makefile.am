## Process this file with automake to produce Makefile.in

#####################################################################
# Note:
#
# To change compiler options at build time set the CFLAGS parameter
# on the make command line. For example, to turn on debugging symbols,
# turn off optimization and turn on the DEBUG preprocessor definition
# the command line would be:
#
#   make CFLAGS=" -ggdb -O0 -DDEBUG"
#
#####################################################################

COMMON_PROGS = alphtype getsize readseq
COMMON_LIB = libcommon.a

if MEME
MEME_PROGS = meme.bin mast.bin meme-client.bin
if SERVER 
SERVER_PROGS = meme-server mast-server 
if PARALLEL
SUBDIRS = parallel
endif
endif
endif

if METAMEME
METAMEME_LIB = libmetameme.a
METAMEME_PROGS = clustalw-io clustalw2fasta draw-mhmm fasta-io fitevd log-hmm \
                 meme-io mhmm mhmm-io mhmme mhmms mhmmscan \
                 motiph shadow motif-scan tomtom tree
endif

# Describe the dependencies and build options for each executable
alphtype_SOURCES = alphtype.c
alphtype_LDADD = libcommon.a
clustalw2fasta_SOURCES = clustalw2fasta.c
clustalw2fasta_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw2fasta_LDADD = libmetameme.a -lm
clustalw_io_SOURCES = clustalw-io.c
clustalw_io_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw_io_LDADD = libmetameme.a -lm
draw_mhmm_SOURCES = draw-mhmm.c
draw_mhmm_CFLAGS = -DMAIN $(AM_CFLAGS)
draw_mhmm_LDADD = libmetameme.a -lm
fasta_io_SOURCES = fasta-io.c
fasta_io_CFLAGS = -DMAIN $(AM_CFLAGS)
fasta_io_LDADD = libmetameme.a -lm
fitevd_SOURCES = fitevd.c
fitevd_CFLAGS = -DMAIN $(AM_CFLAGS)
fitevd_LDADD = libmetameme.a -lm
getsize_SOURCES = getsize.c
getsize_LDADD = libcommon.a -lm
log_hmm_SOURCES = log-hmm.c
log_hmm_CFLAGS = -DMAIN $(AM_CFLAGS)
log_hmm_LDADD = libmetameme.a -lm
mast_bin_SOURCES = mast.c clock.c diagram.c mast-util.c pssm-distr.c \
                   logodds.c motifs.c regress.c
mast_bin_LDADD = libcommon.a -lm
mast_server_SOURCES = mast-server.c readwrite.c
meme_bin_SOURCES = clock.c display.c dpalign.c em.c init.c mast-util.c \
               pssm-distr.c meme.c meme_util.c seq2theta.c starts.c prior.c \
               justlike.c oops.c tcm.c banner.c gamma.c likelihood.c subseq7.c \
               discretize.c mp.c message.c llr.c io.c logs.c logodds.c \
               motifs.c regress.c
meme_bin_LDADD = libcommon.a -lm
meme_client_bin_SOURCES = meme-client.c readwrite.c
meme_io_SOURCES = meme-io.c
meme_io_CFLAGS = -DMAIN $(AM_CFLAGS)
meme_io_LDADD = libmetameme.a -lm
meme_server_SOURCES = meme-server.c readwrite.c
mhmm_SOURCES = mhmm.c
mhmm_LDADD = libmetameme.a -lm
mhmm_io_SOURCES = mhmm-io.c
mhmm_io_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmm_io_LDADD = libmetameme.a -lm
mhmme_SOURCES = mhmme.c
mhmme_LDADD = libmetameme.a -lm
mhmms_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmms_SOURCES = mhmms.c
mhmms_LDADD = libmetameme.a -lm
mhmmscan_SOURCES = mhmmscan.c
mhmmscan_LDADD = libmetameme.a libcommon.a -lm
motiph_CFLAGS = -DMOTIPH $(AM_CFLAGS)
motiph_SOURCES = motiph.c
motiph_LDADD = libmetameme.a -lm
readseq_SOURCES = readseq.c ureadseq.c $(READSEQ_ADDSRC)
shadow_CFLAGS = -DSHADOW $(AM_CFLAGS)
shadow_SOURCES = shadow.c
shadow_LDADD = libmetameme.a -lm
motif_scan_CFLAGS = -DMOTIF_SCAN $(AM_CFLAGS)
motif_scan_SOURCES = motif-scan.c 
motif_scan_LDADD = libmetameme.a -lm
tomtom_SOURCES = tomtom.c
tomtom_CFLAGS =  -DMAIN $(AM_CFLAGS)
tomtom_LDADD = libmetameme.a -lm
tree_SOURCES = tree.c
tree_CFLAGS = -DMAIN $(AM_CFLAGS)
tree_LDADD = libmetameme.a -lm

# Build the source common to all the metameme binaries into a library
libmetameme_a_SOURCES = alignment.c \
  alphabet.c \
  tomtom.c \
  array.c \
  build-hmm.c \
  clustalw-io.c \
  dp.c \
  evomodel.c \
  fasta-io.c \
  fisher2.c \
  fitevd.c \
  gendb.c \
  karlin.c \
  log-hmm.c \
  match.c \
  matrix.c \
  meme-io.c \
  metameme.c \
  mhmms.c \
  mhmm-state.c \
  motif.c \
  motiph-scoring.c \
  object-list.c \
  order.c \
  params.c \
  pssm.c \
  qsort.c \
  rdb-matrix.c \
  read-mhmm.c \
  seq.c \
  simple-getopt.c \
  string-list.c \
  subst-matrix.c \
  substmatrix-table.c \
  tree.c \
  utils.c \
  write-mhmm.c

# Build the source common to all the meme binaries into a library
libcommon_a_SOURCES = hash.c hash_alph.c background.c read_seq_file.c

bin_PROGRAMS = $(COMMON_PROGS) $(MEME_PROGS) $(SERVER_PROGS) $(METAMEME_PROGS)
noinst_LIBRARIES = $(COMMON_LIB) $(METAMEME_LIB)

EXTRA_DIST = diagram.y \
        aa.h \
        align.h \
        alignment.h \
        alphabet.h \
        array.h \
        background.h \
        banner.h \
        Boolean.h \
        build-hmm.h \
        chi.h \
        clock.h \
        clustalw-io.h \
        Constants.h \
        curves.h \
        diagram.h \
        display.h \
        dpalign.h \
        dp.h \
        em.h \
        evomodel.h \
        fasta-io.h \
        fcodon.h \
        fisher2.h \
        fitevd.h \
        gamma.h \
        gendb.h \
        general.h \
        hash_alph.h \
        hash-alph.h \
        hash.h \
        hashu.h \
        histogram.h \
        ic.h \
        io.h \
        karlin.h \
        llr.h \
        log-hmm.h \
        logodds.h \
        logs.h \
        macros.h \
        mast.h \
        match.h \
        matrix.h \
        meme-cs.h \
        meme.h \
        meme-io.h \
        Memory.h \
        message.h \
        metameme.h \
        metameme-macros.h \
        meta-pssm-distr.h \
        mhmms.h \
        mhmm-state.h \
        motif.h \
        motifnormal.h \
        motifs.h \
        motiph-scoring.h \
        mp.h \
        mtype.h \
        nrutil.h \
        object-list.h \
        order.h \
        params.h \
        prior.h \
        ProfileNormal.h \
        projrel.h \
        pssm-distr.h \
        pssm.h \
        rdb-matrix.h \
        read-mhmm.h \
        read_seq_file.h \
        readwrite.h \
        regress.h \
        rtarray.h \
        seq.h \
        shuffle_int.h \
        simple-getopt.h \
        split.h \
        star.h \
        string-list.h \
        strlcpy.h \
        subst-matrix.h \
        substmatrix-table.h \
        tomtom.h \
        tree.h \
        ureadseq.h \
        user.h \
        utils.h \
        write-mhmm.h
