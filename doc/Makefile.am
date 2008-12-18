#####################################################################
## FILE: Makefile.am
# AUTHOR: William Stafford Noble, Charles E. Grant
# CREATE DATE: 2003
# PROJECT: Meta-MEME
# COPYRIGHT: 2003, UW
#####################################################################

## Automake uses this file to generate a Makefile

#####################################################################
#  This is the Makefile for the documentation directory.
#####################################################################

SUBDIRS = examples images .

SEDSPEC = -e 's%\@VERSION\@%$(VERSION)%g' \
          -e 's%\@CONTACT\@%$(CONTACT)%g' \
          -e 's%\@METAMEME_CONTACT\@%$(METAMEME_CONTACT)%g' \
          -e 's%\@URL\@%$(URL)%g'

# Rule for creating HTML output from XML input.
# Uses XSLT to expand common option descriptions.
# Can also be used to add other common elements.
%.html: %.xml options.xsl
	../src/xsltproc_lite options.xsl $< $@

modified-template-footer.js: modified-template-footer.in Makefile
	$(SED) $(SEDSPEC) modified-template-footer.in > $@

# XML source files needed by both MEME and Meta-MEME.
# Included in distribution, but not installed.
COMMON_XML = \
  ceqlogo.xml \
  gendb.xml \
  readseq.xml

# Included in distribution, but not installed.
COMMON_IN_FILES = \
  modified-template-footer.in

# Files generated from XML source, needed by both MEME and Meta-MEME.
# Not included in distribution, but installed.
COMMON_BUILT_DOC = \
  ceqlogo.html \
  gendb.html \
  readseq.html \
  modified-template-footer.js

# Files needed by both MEME and Meta-MEME.
# Included in distribution.
COMMON_DOC = \
  authors.html \
  cite.html \
  meme.dtd \
  meme-format.html \
  meme-install.html \
  meme-suite-logo.js \
  meme-suite.css \
  overview.html \
  release-notes.html

if MEME

# XML source files needed by MEME.
# Included in distribution, but not installed.
MEME_XML = \
  fasta-get-markov.xml \
  fitevd.xml \
  getsize.xml

# Files generated from XML source, needed by MEME.
# Not included in distribution, but installed.
MEME_BUILT_DOC = \
  fasta-get-markov.html \
  fitevd.html \
  getsize.html

# Files needed by MEME.
# Included in distribution and installed.
MEME_DOC =  \
  mast.html \
  meme.html \
  purge.html \
  glam2.css \
  glam2format_man.html \
  glam2mask_man.html \
  glam2scan_man.html \
  glam2_alphabet.html \
  glam2_dirichlet.html \
  glam2_install.html \
  glam2_intro.html \
  glam2-template-header.js \
  GLAM2_method.pdf \
  glam2_ref.html \
  glam2_tut.html \
  transfac2meme.html 

# Set installation location for MEME doc files.
if WEBSITE
MEME_DOC_DIR = $(WEBDIR)/doc
else
MEME_DOC_DIR = $(prefix)/doc
endif
endif

if METAMEME

# XML source files needed by Meta-MEME.
# Included in distribution, but not installed.
METAMEME_XML = \
  options.xsl \
  alphtype.xml \
  ama.xml \
  beadstring.xml \
  clustalw2phylip.xml \
  draw-mhmm.xml \
  fasta-io.xml \
  fimo.xml \
  gomo.xml \
  log-hmm.xml \
  meme-io.xml \
  mhmm.xml \
  mhmme.xml \
  mhmms.xml \
  miao.xml \
  motiph.xml \
  pmp_bf.xml \
  qvalue.xml \
  reconcile-tree-alignment.xml \
  reduce-alignment.xml \
  remove-alignment-gaps.xml \
  shadow.xml

# Files generated from XML source, needed by Meta-MEME.
# Not included in distribution, but installed.
METAMEME_BUILT_DOC = \
  alphtype.html \
  ama.html \
  beadstring.html \
  clustalw2phylip.html \
  draw-mhmm.html \
  fasta-io.html \
  fimo.html \
  log-hmm.html \
  meme-io.html \
  mhmm.html \
  mhmme.html \
  mhmms.html \
  miao.html \
  gomo.html \
  motiph.html \
  pmp_bf.html \
  qvalue.html \
  reconcile-tree-alignment.html \
  reduce-alignment.html \
  remove-alignment-gaps.html \
  shadow.html

# Files needed by MEME.
# Included in distribution and installed.
METAMEME_DOC = alphabets.html \
  bfile-format.html \
  clustalw2fasta.html \
  clustalw-format.html \
  copyright.html \
  fasta-format.html \
  install.html \
  lipo.fasta \
  lipo.linear.all.mhmms \
  lipo.linear.mhmm \
  lipo.meme.html \
  lipo.meme.stripped.txt \
  mcast.html \
  meme-install.html \
  metameme.css \
  meta-meme.gif \
  mhmm-output.html \
  mhmmscan.html \
  sdsc.gif \
  select-star-species.html \
  standards.html \
  tomtom.html \
  transfac-format.html 

# Set installation location for Meta-MEME doc files.
if WEBSITE
METAMEME_DOC_DIR = $(METAMEME_WEBDIR)/doc
else
METAMEME_DOC_DIR = $(prefix)/doc
endif
endif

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


memedocdir = $(MEME_DOC_DIR)
metamemedocdir = $(METAMEME_DOC_DIR)
memedoc_DATA =  $(COMMON_DOC) $(COMMON_BUILT_DOC) $(MEME_DOC) $(MEME_BUILT_DOC)
metamemedoc_DATA =  $(COMMON_DOC) $(COMMON_BUILT_DOC) $(METAMEME_DOC) $(METAMEME_BUILT_DOC)

CLEANFILES = $(COMMON_BUILT_DOC) $(MEME_BUILT_DOC) $(METAMEME_BUILT_DOC)
EXTRA_DIST = $(COMMON_XML) $(COMMON_IN_FILES) $(COMMON_DOC) $(MEME_XML) $(MEME_DOC) \
             $(METAMEME_XML) $(METAMEME_DOC) 
