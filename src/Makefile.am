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

# Build the source common to all the binaries into a library
libcommon_a_SOURCES = \
  background.c \
  background.h \
  general.h \
  hash.c \
  hash.h \
  hash_alph.c \
  hash_alph.h \
  macros.h \
  read_sequence.c \
  read_sequence.h \
  user.h

alphtype_SOURCES = alphtype.c
alphtype_LDADD = libcommon.a
getsize_SOURCES = getsize.c meme-cs.h
getsize_LDADD = libcommon.a -lm
readseq_SOURCES = readseq.c ureadseq.c ureadseq.h

if MEME

MEME_PROGS = meme.bin mast.bin meme-client.bin
if SERVER 
SERVER_PROGS = meme-server mast-server 
if PARALLEL
SUBDIRS = parallel
endif
endif

meme_client_bin_SOURCES = meme-client.c meme-cs.h readwrite.c readwrite.h
mast_server_SOURCES = mast-server.c meme-cs.h readwrite.c readwrite.h
meme_server_SOURCES = meme-server.c meme-cs.h readwrite.c readwrite.h

mast_bin_LDADD = libcommon.a -lm
mast_bin_SOURCES = \
  clock.c \
  clock.h \
  diagram.c \
  diagram.h \
  logodds.c \
  logodds.h \
  macros.h \
  mast.c \
  mast.h \
  motifs.c \
  motifs.h \
  mast-util.c \
  projrel.h \
  pssm-distr.c \
  pssm-distr.h \
  regress.c \
  regress.h

meme_bin_LDADD = libcommon.a -lm
meme_bin_SOURCES = \
  banner.c \
  banner.h \
  clock.c  \
  clock.h \
  discretize.c \
  display.c  \
  display.h \
  dpalign.c  \
  dpalign.h \
  em.c  \
  em.h \
  histogram.h \
  init.c  \
  io.c \
  io.h \
  justlike.c \
  likelihood.c \
  llr.c \
  llr.h \
  logodds.c \
  logodds.h \
  logs.c \
  logs.h \
  macros.h \
  mast.h \
  mast-util.c \
  meme.c \
  meme.h \
  meme_util.c \
  message.c \
  message.h \
  motifs.c \
  motifs.h \
  mp.c \
  mp.h \
  mtype.h \
  oops.c \
  prior.c \
  prior.h \
  pssm-distr.c \
  pssm-distr.h \
  read_seq_file.c \
  read_seq_file.h \
  regress.c \
  seq2theta.c \
  star.h \
  starts.c \
  subseq7.c \
  tcm.c

MEME_DATAFILES = diagram.y

endif               

if METAMEME

METAMEME_LIB = libmetameme.a
METAMEME_PROGS = clustalw-io clustalw2fasta draw-mhmm fasta-io fitevd log-hmm \
                 meme-io mhmm mhmm-io mhmme mhmms mhmmscan \
                 motiph shadow fimo select-star-species tomtom tree

# Describe the dependencies and build options for each executable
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
log_hmm_SOURCES = log-hmm.c
log_hmm_CFLAGS = -DMAIN $(AM_CFLAGS)
log_hmm_LDADD = libmetameme.a -lm
meme_io_SOURCES = meme-io.c
meme_io_CFLAGS = -DMAIN $(AM_CFLAGS)
meme_io_LDADD = libmetameme.a -lm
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
shadow_CFLAGS = -DSHADOW $(AM_CFLAGS)
shadow_SOURCES = shadow.c
shadow_LDADD = libmetameme.a -lm
fimo_CFLAGS = -DMOTIF_SCAN $(AM_CFLAGS)
fimo_SOURCES = fimo.c 
fimo_LDADD = libmetameme.a -lm
select_star_species_CFLAGS = $(AM_CFLAGS)
select_star_species_SOURCES = select-star-species.c 
select_star_species_LDADD = libmetameme.a -lm
tomtom_SOURCES = tomtom.c
tomtom_CFLAGS =  -DMAIN $(AM_CFLAGS)
tomtom_LDADD = libmetameme.a -lm
tree_SOURCES = tree.c
tree_CFLAGS = -DMAIN $(AM_CFLAGS)
tree_LDADD = libmetameme.a -lm

# Build the source common to all the metameme binaries into a library
libmetameme_a_SOURCES = \
  alignment.c \
  alignment.h \
  alphabet.c \
  alphabet.h \
  array.c \
  array.h \
  Boolean.h \
  build-hmm.c \
  build-hmm.h \
  clustalw-io.c \
  clustalw-io.h \
  Constants.h \
  dp.c \
  dp.h \
  evomodel.c \
  evomodel.h \
  fasta-io.c \
  fasta-io.h \
  fcodon.h \
  fitevd.c \
  fitevd.h \
  gendb.c \
  gendb.h \
  karlin.c \
  karlin.h \
  log-hmm.c \
  log-hmm.h \
  match.c \
  match.h \
  matrix.c \
  matrix.h \
  meme-io.c \
  meme-io.h \
  Memory.h \
  metameme.c \
  metameme.h \
  mhmms.c \
  mhmms.h \
  mhmm-state.c \
  mhmm-state.h \
  motif.c \
  motif.h \
  motiph-scoring.c \
  motiph-scoring.h \
  object-list.c \
  object-list.h \
  order.c \
  order.h \
  params.c \
  params.h \
  pssm.c \
  pssm.h \
  qsort.c \
  rdb-matrix.c \
  rdb-matrix.h \
  read-mhmm.c \
  read-mhmm.h \
  seq.c \
  seq.h \
  simple-getopt.c \
  simple-getopt.h \
  star.h \
  string-list.c \
  string-list.h \
  subst-matrix.c \
  subst-matrix.h \
  substmatrix-table.c \
  substmatrix-table.h \
  tomtom.c \
  tomtom.h \
  tree.c \
  tree.h \
  utils.c \
  utils.h \
  write-mhmm.c \
  write-mhmm.h

METAMEME_DATAFILES =
endif


bin_PROGRAMS = $(COMMON_PROGS) $(MEME_PROGS) $(SERVER_PROGS) $(METAMEME_PROGS)
noinst_LIBRARIES = $(COMMON_LIB) $(METAMEME_LIB)

EXTRA_DIST = $(MEME_DATAFILES) $(METAMEME_DATAFILES)
