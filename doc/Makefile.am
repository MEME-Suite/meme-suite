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

# Rule for creating HTML from XML
%.html: %.xml options.xsl
	../src/xsltproc_lite options.xsl $< $@

# Files needed by both MEME and Meta-MEME
COMMON_XML = \
  ceqlogo.xml \
  gendb.xml

COMMON_BUILT_DOC = \
  ceqlogo.html \
  gendb.html

COMMON_DOC = \
  meme.dtd \
  meme-format.html \
  meme-suite-logo.js \
  meme-suite.css \
  overview.html

if MEME
# Files needed by MEME
MEME_XML = \
  fitevd.xml \
  getsize.xml

MEME_BUILT_DOC = \
  fitevd.html \
  getsize.html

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

if WEBSITE
MEME_DOC_DIR = $(WEBDIR)/doc
else
MEME_DOC_DIR = $(prefix)/doc
endif
endif

if METAMEME

METAMEME_XML = \
  options.xsl \
  alphtype.xml \
  beadstring.xml \
  clustalw2phylip.xml \
  draw-mhmm.xml \
  fasta-io.xml \
  fimo.xml \
  log-hmm.xml \
  meme-io.xml \
  motiph.xml \
  pmp_bf.xml \
  shadow.xml

# Files that should be built by the Make process for Meta-MEME
METAMEME_BUILT_DOC = \
  alphtype.html \
  beadstring.html \
  clustalw2phylip.html \
  draw-mhmm.html \
  fasta-io.html \
  fimo.html \
  log-hmm.html \
  meme-io.html \
  miao.html \
  motiph.html \
  pmp_bf.html \
  shadow.html

# Files needed by Meta-MEME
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
  metameme.css \
  meta-meme.gif \
  mhmme.html \
  mhmm.html \
  mhmm-output.html \
  mhmmscan.html \
  mhmms.html \
  release-notes.html \
  sdsc.gif \
  standards.html \
  tomtom.html \
  transfac-format.html 

if WEBSITE
METAMEME_DOC_DIR = $(METAMEME_WEBDIR)/doc
else
METAMEME_DOC_DIR = $(prefix)/doc
endif
endif

memedocdir = $(MEME_DOC_DIR)
metamemedocdir = $(METAMEME_DOC_DIR)
memedoc_DATA =  $(COMMON_DOC) $(COMMON_BUILT_DOC) $(MEME_DOC) $(MEME_BUILT_DOC)
metamemedoc_DATA =  $(COMMON_DOC) $(COMMON_BUILT_DOC) $(METAMEME_DOC) $(METAMEME_BUILT_DOC)

CLEANFILES = $(COMMON_BUILT_DOC) $(MEME_BUILT_DOC) $(METAMEME_BUILT_DOC)
EXTRA_DIST = $(COMMON_XML) $(COMMON_DOC) $(MEME_XML) $(MEME_DOC) $(METAMEME_XML) $(METAMEME_DOC) 
