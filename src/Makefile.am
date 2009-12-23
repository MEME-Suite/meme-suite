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
if PARALLEL
PARALLEL_DIR = parallel
else
PARALLEL_DIR =
endif

SUBDIRS = filters libxml2 libxslt . $(PARALLEL_DIR)

BUILT_SOURCES = dir.h

dir.h: Makefile
	echo '#define MEME_DIR "$(prefix)"' >$@; \
  echo '#define ETC_DIR "$(sysconfdir)" ' >> $@  
	echo '#define BIN_DIR "$(bindir)" ' >> $@

COMMON_LIBS = liblogo.la libcommon.la

# Build the source common to all the binaries into a library
libcommon_la_SOURCES = \
  array.h \
  array.c \
  background.c \
  background.h \
	buffer.c \
	buffer.h \
  general.h \
  hash_table.c \
  hash_table.h \
  hash_alph.c \
  hash_alph.h \
  heap.c \
  heap.h \
  io.c \
  io.h \
  macros.h \
  meme-io.c \
  meme-io.h \
  matrix.c \
  matrix.h \
  motif.c \
  motif.h \
  psp.c \
  psp.h \
  rdb-matrix.c \
  rdb-matrix.h \
  read_sequence.c \
  read_sequence.h \
  read_csv.c \
  read_csv.h \
  read_tamo.c \
  read_tamo.h \
	string-list.c \
	string-list.h \
	string-match.c \
	string-match.h \
  user.h \
  utils.c \
  utils.h \
  xml-util.c \
  xml-util.h \
  zscore.c \
  zscore.h

libcommon_la_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
libcommon_la_LIBADD = $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
  
# Build the source for the logo into a library
liblogo_la_SOURCES = \
	alphabet.c \
	alphabet.h \
  ceqlogo.c \
  ceqlogo.h \
	motif.c \
	motif.h

liblogo_la_CFLAGS = $(AM_CFLAGS)

alphtype_SOURCES = alphtype.c
alphtype_LDADD = libcommon.la
getsize_SOURCES = getsize.c
getsize_LDADD = libcommon.la 
readseq_SOURCES = readseq.c ureadseq.c ureadseq.h
xsltproc_lite_SOURCES = xsltproc_lite.c
xsltproc_lite_LDADD = $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
xsltproc_lite_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)

mast_LDADD = libcommon.la 
mast_SOURCES = \
	alphabet.c \
	alphabet.h \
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
  regress.h 

meme_bin_LDADD = liblogo.la libcommon.la $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
meme_bin_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
meme_bin_SOURCES = \
  alphabet.h \
  alphabet.c \
  array-list.c \
  array-list.h \
  banner.c \
  banner.h \
  binary-search.c \
  binary-search.h \
  branching_search.c \
	buffer.c \
	buffer.h \
  calculate_p_y.c \
  calculate_p_y.h \
  discretize.c \
  display.c  \
  display.h \
  display_globals.h \
  dpalign.c  \
  dpalign.h \
  em.c  \
  em.h \
  hash_table.c \
  hash_table.h \
  histogram.h \
  init.c  \
  justlike.c \
  likelihood.c \
  linked-list.c \
  linked-list.h \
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
  merger.c \
  merger.h \
  message.c \
  message.h \
  motifs.c \
  motifs.h \
  mp.c \
  mp.h \
  mtype.h \
  oops.c \
  partition.c \
  partition.h \
  prior.c \
  prior.h \
  pssm-distr.c \
  pssm-distr.h \
  read_seq_file.c \
  read_seq_file.h \
	red-black-tree.c \
	red-black-tree.h \
  regress.c \
  regress.h \
  seed.c \
  seed.h \
  seed_diffs.c \
  seed_diffs.h \
  seq2theta.c \
  sp_matrix.c \
  sp_matrix.h \
  star.h \
  starts.c \
  string-list.h \
  string-list.c \
	string-match.c \
	string-match.h \
  subseq7.c \
  tcm.c \
  verbosity.c

meme_xml_html_LDADD = $(LIBXML2_LIBS) $(LIBXSLT_LIBS)
meme_xml_html_CFLAGS = ${meme_bin_CFLAGS}
meme_xml_html_SOURCES = \
  meme-xml-html.c \
  meme-print-html.c \
  meme-print-html.h

# Describe glam2 depencies and build options for each executable
glam2_LDADD = libcommon.la liblogo.la
#glam2_LDADD = liblogo.la
glam2_CFLAGS = $(AM_CFLAGS)
glam2_SOURCES = glam2_alphabet.c \
                glam2_alphabet.h \
                glam2_args.c \
                glam2_args.h \
                glam2_column_sample.c \
                glam2_column_sample.h \
                glam2_dirichlet.c \
                glam2_dirichlet.h \
                glam2_dna_prior.c \
                glam2_dna_prior.h \
                glam2_fasta.c \
                glam2_fasta.h \
                glam2_glam2.c \
                glam2_glam2.h \
                glam2_glam2_aln.c \
                glam2_glam2_aln.h \
                glam2_init.c \
                glam2_init.h \
                glam2_output.c \
                glam2_output.h \
                glam2_recode3_20comp.c \
                glam2_recode3_20comp.h \
                glam2_site_sample.c \
                glam2_site_sample.h \
                glam2_util.c \
                glam2_util.h \
                glam2_version.h \
		utils.c matrix.c array.c io.c ceqlogo.c


#glam2scan_LDADD = libcommon.la
glam2scan_CFLAGS = $(AM_CFLAGS)
glam2scan_SOURCES = glam2_alignment.c \
                    glam2_alignment.h \
                    glam2_alphabet.c \
                    glam2_alphabet.h \
                    glam2_dna_prior.c \
                    glam2_dna_prior.h \
                    glam2_fasta.c \
                    glam2_fasta.h \
		    glam2_dirichlet.c \
		    glam2_dirichlet.h \
                    glam2_heap.c \
                    glam2_heap.h \
                    glam2_motif.c \
                    glam2_motif.h \
                    glam2_scan.c \
                    glam2_scan.h \
                    glam2_scan_args.c \
                    glam2_scan_args.h \
                    glam2_scan_init.c \
                    glam2_scan_init.h \
                    glam2_scan_output.c \
                    glam2_scan_output.h \
                    glam2_recode3_20comp.c \
                    glam2_recode3_20comp.h \
                    glam2_util.c \
                    glam2_util.h \
		    utils.c array.c 

glam2format_LDADD = libcommon.la
glam2format_CFLAGS = $(AM_CFLAGS)
glam2format_SOURCES = glam2_glam2format.c \
                      glam2_alignment.c \
                      glam2_alignment.h \
                      glam2_fasta.c \
                      glam2_fasta.h \
                      glam2_util.c \
                      glam2_util.h

glam2mask_LDADD = libcommon.la
glam2mask_CLFAGS= $(AM_CFLAGS)
glam2mask_SOURCES= glam2_glam2mask.c \
                   glam2_alignment.c \
                   glam2_alignment.h \
                   glam2_fasta.c \
                   glam2_fasta.h \
                   glam2_util.c \
                   glam2_util.h


METAMEME_LIBS = libmetameme.la

PROGS = \
	alphtype \
	ama \
	beadstring \
	ceqlogo \
	clustalw-io \
	clustalw2fasta \
	clustalw2phylip \
	draw-mhmm \
	fasta-io \
	fimo \
	fitevd \
	gendb \
	getsize \
	glam2 \
	glam2format \
	glam2mask \
	glam2scan \
	gomo \
	gomo_highlight \
	log-hmm \
	mast \
	meme.bin \
	meme-io \
	meme-xml-html \
	meme2images \
	mhmm \
	mhmm-io \
	mhmme \
	mhmms \
	mhmmscan \
	motiph \
	pmp_bf \
  readseq \
	shadow \
	tomtom \
	tree \
	qvalue \
	ranksum_test \
	reconcile-tree-alignment \
	reduce-alignment \
	remove-alignment-gaps \
  xsltproc_lite

# Describe the dependencies and build options for each executable
ama_SOURCES = ama.c
ama_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS) $(OPENMP_CFLAGS)
ama_LDADD = $(METAMEME_LIBS)
beadstring_SOURCES = beadstring.c beadstring.h
beadstring_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
beadstring_LDADD = $(METAMEME_LIBS)
ceqlogo_SOURCES = ceqlogo.c
ceqlogo_CFLAGS = -DCL_MAIN $(AM_CFLAGS)
ceqlogo_LDADD = $(METAMEME_LIBS) liblogo.la
clustalw_io_SOURCES = clustalw-io.c
clustalw_io_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw_io_LDADD = $(METAMEME_LIBS) 
clustalw2fasta_SOURCES = clustalw2fasta.c
clustalw2fasta_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw2fasta_LDADD = $(METAMEME_LIBS)
clustalw2phylip_SOURCES = clustalw2phylip.c
clustalw2phylip_CFLAGS = -DMAIN $(AM_CFLAGS)
clustalw2phylip_LDADD = $(METAMEME_LIBS)
draw_mhmm_SOURCES = draw-mhmm.c
draw_mhmm_CFLAGS = -DMAIN $(AM_CFLAGS)
draw_mhmm_LDADD = $(METAMEME_LIBS) 
fasta_io_SOURCES = fasta-io.c
fasta_io_CFLAGS = -DMAIN $(AM_CFLAGS)
fasta_io_LDADD = $(METAMEME_LIBS) 
fimo_SOURCES = fimo.c 
fimo_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
fimo_LDADD = $(METAMEME_LIBS) 
gomo_SOURCES = gomo.c
gomo_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS) $(OPENMP_CFLAGS)
gomo_LDADD = $(METAMEME_LIBS)
gomo_highlight_SOURCES = gomo_highlight.c gomo_highlight.h 
gomo_highlight_CFLAGS = -DMAIN $(AM_CFLAGS)
gomo_highlight_LDADD = $(METAMEME_LIBS)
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
meme2images_SOURCES = meme2images.c
meme2images_CFLAGS = $(AM_CFLAGS)
meme2images_LDADD = $(METAMEME_LIBS)
mhmm_SOURCES = mhmm.c
mhmm_CFLAGS = -DMAIN $(AM_CFLAGS)
mhmm_LDADD = $(METAMEME_LIBS) 
mhmm_io_SOURCES = mhmm-io.c
mhmm_io_CFLAGS = -DMAIN $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
mhmm_io_LDADD = $(METAMEME_LIBS) 
mhmme_SOURCES = mhmme.c
mhmme_LDADD = $(METAMEME_LIBS) 
mhmms_CFLAGS = -DMAIN $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
mhmms_SOURCES = mhmms.c
mhmms_LDADD = $(METAMEME_LIBS) 
mhmmscan_SOURCES = mhmmscan.c
mhmmscan_CFLAGS = -DMAIN $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
mhmmscan_LDADD = $(METAMEME_LIBS) libcommon.la 
motiph_CFLAGS = -DMOTIPH $(AM_CFLAGS) $(LIBXML2_CFLAGS)
motiph_SOURCES = motiph.c
motiph_LDADD = $(METAMEME_LIBS) 
pmp_bf_CFLAGS = -DMOTIPH $(AM_CFLAGS) $(LIBXML2_CFLAGS)
pmp_bf_LDADD = $(METAMEME_LIBS) 
shadow_CFLAGS = -DSHADOW $(AM_CFLAGS) $(LIBXML2_CFLAGS)
shadow_SOURCES = shadow.c
shadow_LDADD = $(METAMEME_LIBS) 
tomtom_SOURCES = tomtom.c tomtom.h
tomtom_CFLAGS =  -DMAIN $(AM_CFLAGS)
tomtom_LDADD = $(METAMEME_LIBS) liblogo.la
tree_SOURCES = tree.c
tree_CFLAGS = -DMAIN $(AM_CFLAGS)
tree_LDADD = $(METAMEME_LIBS) 
qvalue_CFLAGS = -DMAIN $(AM_CFLAGS)
qvalue_SOURCES = qvalue.c 
qvalue_LDADD = $(METAMEME_LIBS) -lm
ranksum_test_CFLAGS = -DMAIN $(AM_CFLAGS)
ranksum_test_SOURCES = ranksum_test.c 
ranksum_test_LDADD = $(METAMEME_LIBS) -lm
reconcile_tree_alignment_CFLAGS = -DMAIN $(AM_CFLAGS)
reconcile_tree_alignment_SOURCES = reconcile-tree-alignment.c 
reconcile_tree_alignment_LDADD = $(METAMEME_LIBS) -lm
reduce_alignment_CFLAGS = -DMAIN $(AM_CFLAGS)
reduce_alignment_SOURCES = reduce-alignment.c 
reduce_alignment_LDADD = $(METAMEME_LIBS) -lm
remove_alignment_gaps_CFLAGS = -DMAIN $(AM_CFLAGS)
remove_alignment_gaps_SOURCES = remove-alignment-gaps.c
remove_alignment_gaps_LDADD = $(METAMEME_LIBS) -lm

# Build the source common to all the metameme binaries into a library
libmetameme_la_SOURCES = \
  ama_scan.c \
  ama_scan.h \
  alignment.c \
  alignment.h \
  alphabet.c \
  alphabet.h \
  array-list.c \
  array-list.h \
  beadstring-xml.c \
  beadstring-xml.h \
  binary-search.c \
  binary-search.h \
	buffer.c \
	buffer.h \
  build-hmm.c \
  build-hmm.h \
  cisml.c \
  cisml.h \
  cisml-dtd.h \
  clustalw-io.c \
  clustalw-io.h \
  dp.c \
  dp.h \
  evomodel.c \
  evomodel.h \
  evomodel_with_loss.c \
  evomodel_with_loss.h \
  fasta-io.c \
  fasta-io.h \
  fcodon.h \
  fitevd.c \
  fitevd.h \
  gendb.c \
  gendb.h \
	gomo_highlight.c \
	gomo_highlight.h \
  karlin.c \
  karlin.h \
  linked-list.c \
  linked-list.h \
  log-hmm.c \
  log-hmm.h \
  match.c \
  match.h \
  merger.c \
  merger.h \
  metameme.c \
  metameme.h \
  mhmm.c \
  mhmm.h \
  mhmms.c \
  mhmms.h \
  mhmm-dtd.h \
  mhmm-state.c \
  mhmm-state.h \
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
  ranksum_test.c \
  ranksum_test.h \
  read-mhmm.c \
  read-mhmm.h \
	red-black-tree.c \
	red-black-tree.h \
  scored-sites.c \
  scored-sites.h \
  seq.c \
  seq.h \
  simple-getopt.c \
  simple-getopt.h \
  string-list.c \
  string-list.h \
	string-match.c \
	string-match.h \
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
 
libmetameme_la_CFLAGS = $(AM_CFLAGS) $(LIBXML2_CFLAGS) $(LIBXSLT_CFLAGS)
libmetameme_la_LIBADD = libcommon.la liblogo.la $(LIBXML2_LIBS) $(LIBXSLT_LIBS)

bin_PROGRAMS = $(PROGS)
noinst_LTLIBRARIES = $(COMMON_LIBS) $(METAMEME_LIBS)

# If .svnignore file doesn't exist
# create an empty one
.svnignore:
	if [ -e .svn ] ; then touch .svnignore ; fi

# Update SVN svn:ignore property
# If .svnignore exists and longer then 0 bytes.
.svnignore.old:.svnignore
	if [ -e .svn ] ; \
  then \
    if [ -s .svnignore ] ; \
    then \
      svn propset svn:ignore -F .svnignore .  ; \
      cp .svnignore .svnignore.old; \
    fi \
  fi

CLEANFILES = dir.h
DISTCLEANFILES = dir.h

EXTRA_DIST = 

dist-hook:
	echo "#define REVISION \"`svnversion`\"" > projrel.h
	echo "#define ARCHIVE_DATE \"`date`\"" >> projrel.h
