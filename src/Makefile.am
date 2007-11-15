## Process this file with automake to produce Makefile.in

#####################################################################
#
#  $Id$
#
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

BUILT_SOURCES = dir.h

dir.h: Makefile
	echo '#define MEME_DIR "$(prefix)"' >$@; \
  echo '#define ETC_DIR "$(sysconfdir)" ' >> $@  

COMMON_PROGS = alphtype getsize readseq 
COMMON_LIBS = liblogo.la libcommon.la

# Build the source common to all the binaries into a library
libcommon_la_SOURCES = \
  background.c \
  background.h \
  general.h \
  hash.c \
  hash.h \
  hash_alph.c \
  hash_alph.h \
  macros.h \
  meme-io.c \
  meme-io.h \
  rdb-matrix.c \
  rdb-matrix.h \
  read_sequence.c \
  read_sequence.h \
  user.h \
  xml-util.c \
  xml-util.h

libcommon_la_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS)
  
# Build the source for the logo into a library
liblogo_la_SOURCES = \
  ceqlogo.c \
  ceqlogo.h

liblogo_la_CFLAGS = $(AM_CFLAGS)

alphtype_SOURCES = alphtype.c
alphtype_LDADD = libcommon.la
getsize_SOURCES = getsize.c meme-cs.h
getsize_LDADD = libcommon.la 
readseq_SOURCES = readseq.c ureadseq.c ureadseq.h


if MEME

MEME_PROGS = meme.bin mast.bin meme-client.bin meme-xml-html
if SERVER 
SERVER_PROGS = meme-server mast-server 
if PARALLEL
PARALLEL_DIR = parallel
endif
endif

SUBDIRS = libxml2 libxslt $(PARALLEL_DIR) .

meme_client_bin_SOURCES = meme-client.c meme-cs.h readwrite.c readwrite.h
mast_server_SOURCES = mast-server.c meme-cs.h readwrite.c readwrite.h
meme_server_SOURCES = meme-server.c meme-cs.h readwrite.c readwrite.h

mast_bin_LDADD = libcommon.la 
mast_bin_SOURCES = \
  array.c \
  array.h \
  diagram.c \
  diagram.h \
  logodds.c \
  logodds.h \
  mast.c \
  mast.h \
  mast-util.c \
  motifs.c \
  motifs.h \
  projrel.h \
  pssm-distr.c \
  pssm-distr.h \
  regress.c \
  regress.h \
  utils.h \
  utils.c 

meme_bin_LDADD = liblogo.la libcommon.la $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
meme_bin_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
meme_bin_SOURCES = \
  alphabet.h \
  alphabet.c \
  motif.h \
  array.h \
  array.c \
  banner.c \
  banner.h \
  discretize.c \
  display.c  \
  display.h \
  display_globals.h \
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
  mast.h \
  mast-util.c \
  meme.c \
  meme.h \
  meme-dtd.h \
  meme-print-html.c \
  meme-print-html.h \
  meme_util.c \
  message.c \
  message.h \
  matrix.h \
  matrix.c \
  motif.c \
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
  string-list.h \
  string-list.c \
  subseq7.c \
  tcm.c \
  utils.h \
  utils.c \
  verbosity.c

MEME_DATAFILES = diagram.y

meme_xml_html_LDADD = $(LIBXSLT_LIBS)
meme_xml_html_CFLAGS = ${meme_bin_CFLAGS}
meme_xml_html_SOURCES = \
  meme-xml-html.c \
  meme-print-html.c \
  meme-print-html.h

endif               

if METAMEME

METAMEME_LIBS = libmetameme.la

METAMEME_PROGS = beadstring ceqlogo clustalw-io clustalw2fasta draw-mhmm \
                 fasta-io fimo fitevd gendb log-hmm meme-io mhmm mhmm-io mhmme \
                 mhmms mhmmscan motiph shadow tomtom tree qvalue

# Describe the dependencies and build options for each executable
beadstring_SOURCES = beadstring.c
beadstring_CFLAGS = $(AM_CFLAGS)
beadstring_LDADD = $(METAMEME_LIBS)
ceqlogo_SOURCES = ceqlogo.c
ceqlogo_CFLAGS = -DCL_MAIN $(AM_CFLAGS)
ceqlogo_LDADD = $(METAMEME_LIBS) liblogo.la
clustalw2fasta_SOURCES = clustalw2fasta.c
clustalw2fasta_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw2fasta_LDADD = $(METAMEME_LIBS)
clustalw_io_SOURCES = clustalw-io.c
clustalw_io_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw_io_LDADD = $(METAMEME_LIBS) 
draw_mhmm_SOURCES = draw-mhmm.c
draw_mhmm_CFLAGS = -DMAIN $(AM_CFLAGS)
draw_mhmm_LDADD = $(METAMEME_LIBS) 
fasta_io_SOURCES = fasta-io.c
fasta_io_CFLAGS = -DMAIN $(AM_CFLAGS)
fasta_io_LDADD = $(METAMEME_LIBS) 
fimo_SOURCES = fimo.c 
fimo_CFLAGS = $(AM_CFLAGS)
fimo_LDADD = $(METAMEME_LIBS) 
fitevd_SOURCES = fitevd.c
fitevd_CFLAGS = -DMAIN $(AM_CFLAGS)
fitevd_LDADD = $(METAMEME_LIBS) 
gendb_SOURCES = gendb.c
gendb_CFLAGS = -DMAIN $(AM_CFLAGS)
gendb_LDADD = $(METAMEME_LIBS) 
log_hmm_SOURCES = log-hmm.c
log_hmm_CFLAGS = -DMAIN $(AM_CFLAGS)
log_hmm_LDADD = $(METAMEME_LIBS) 
meme_io_SOURCES = meme-io.c
meme_io_CFLAGS = -DMAIN $(AM_CFLAGS) $(LIBXML2_CFLAGS)
meme_io_LDADD = $(METAMEME_LIBS) $(LIBXML2_LIBS)
mhmm_SOURCES = mhmm.c
mhmm_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmm_LDADD = $(METAMEME_LIBS) 
mhmm_io_SOURCES = mhmm-io.c
mhmm_io_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmm_io_LDADD = $(METAMEME_LIBS) 
mhmme_SOURCES = mhmme.c
mhmme_LDADD = $(METAMEME_LIBS) 
mhmms_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmms_SOURCES = mhmms.c
mhmms_LDADD = $(METAMEME_LIBS) 
mhmmscan_SOURCES = mhmmscan.c
mhmmscan_LDADD = $(METAMEME_LIBS) libcommon.la 
motiph_CFLAGS = -DMOTIPH $(AM_CFLAGS)
motiph_SOURCES = motiph.c
motiph_LDADD = $(METAMEME_LIBS) 
shadow_CFLAGS = -DSHADOW $(AM_CFLAGS)
shadow_SOURCES = shadow.c
shadow_LDADD = $(METAMEME_LIBS) 
qvalue_CFLAGS = -DMAIN $(AM_CFLAGS)
qvalue_SOURCES = qvalue.c 
qvalue_LDADD = libmetameme.a -lm
tomtom_SOURCES = tomtom.c
tomtom_CFLAGS =  -DMAIN $(AM_CFLAGS)
tomtom_LDADD = $(METAMEME_LIBS) liblogo.la
tree_SOURCES = tree.c
tree_CFLAGS = -DMAIN $(AM_CFLAGS)
tree_LDADD = $(METAMEME_LIBS) 


# Build the source common to all the metameme binaries into a library
libmetameme_la_SOURCES = \
  alignment.c \
  alignment.h \
  alphabet.c \
  alphabet.h \
  array.c \
  array.h \
  Boolean.h \
  build-hmm.c \
  build-hmm.h \
  cisml.h \
  cisml.c \
  cisml-dtd.h \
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
  io.c \
  io.h \
  karlin.c \
  karlin.h \
  log-hmm.c \
  log-hmm.h \
  match.c \
  match.h \
  matrix.c \
  matrix.h \
  Memory.h \
  meme-io.h \
  Memory.h \
  metameme.c \
  metameme.h \
  mhmm.c \
  mhmm.h \
  mhmms.c \
  mhmms.h \
  mhmm-dtd.h \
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
  qvalue.c \
  qvalue.h \
  rdb-matrix.c \
  rdb-matrix.h \
  read-mhmm.c \
  read-mhmm.h \
  scored-sites.c \
  scored-sites.h \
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
  
libmetameme_la_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS)
libmetameme_la_LIBADD = libcommon.la liblogo.la $(LIBXML2_LIBS)


METAMEME_DATAFILES =
endif

bin_PROGRAMS = $(COMMON_PROGS) $(MEME_PROGS) $(SERVER_PROGS) $(METAMEME_PROGS)
noinst_LTLIBRARIES = $(COMMON_LIBS) $(METAMEME_LIBS)

CLEANFILES = dir.h
DISTCLEANFILES = dir.h

EXTRA_DIST = $(MEME_DATAFILES) $(METAMEME_DATAFILES)
