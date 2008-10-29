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

# Files needed by both MEME and Meta-MEME
COMMON_DOC = \
  meme.dtd \
  meme-format.html \
  meme-suite-logo.js \
  meme-suite.css \
  overview.html


if MEME
# Files needed by MEME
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
fimo.html: options.xsl fimo.xml
	../src/xsltproc_lite options.xsl fimo.xml fimo.html 

beadstring.html: options.xsl beadstring.xml
	../src/xsltproc_lite options.xsl beadstring.xml beadstring.html 

log-hmm.html: options.xsl log-hmm.xml
	../src/xsltproc_lite options.xsl log-hmm.xml log-hmm.html 

meme-io.html: options.xsl meme-io.xml
	../src/xsltproc_lite options.xsl meme-io.xml meme-io.html 

miao.html: options.xsl miao.xml
	../src/xsltproc_lite options.xsl miao.xml miao.html 

motiph.html: options.xsl motiph.xml
	../src/xsltproc_lite options.xsl motiph.xml motiph.html 

pmp_bf.html: options.xsl pmp_bf.xml
	../src/xsltproc_lite options.xsl pmp_bf.xml pmp_bf.html 

shadow.html: options.xsl shadow.xml
	../src/xsltproc_lite options.xsl shadow.xml shadow.html 

clustalw2phylip.html: options.xsl clustalw2phylip.xml
	../src/xsltproc_lite options.xsl clustalw2phylip.xml clustalw2phylip.html 

METAMEME_XML = \
  options.xsl \
  beadstring.xml \
  clustalw2phylip.xml \
  fimo.xml \
  log-hmm.xml \
  meme-io.xml \
  motiph.xml \
  pmp_bf.xml \
  shadow.xml

# Files that should be built by the Make process for Meta-MEME
METAMEME_BUILT_DOC = \
  beadstring.html \
  clustalw2phylip.html \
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
  ceqlogo.html \
  clustalw2fasta.html \
  clustalw-format.html \
  copyright.html \
  draw-mhmm.html \
  fasta-format.html \
  install.html \
  lipo.fasta \
  lipo.linear.all.mhmms \
  lipo.linear.mhmm \
  lipo.meme.html \
  lipo.meme.stripped.txt \
  mcast.html \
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
memedoc_DATA = $(MEME_DOC) $(COMMON_DOC)
metamemedoc_DATA = $(METAMEME_DOC) $(METAMEME_BUILT_DOC) $(COMMON_DOC)

CLEANFILES = $(METAMEME_BUILT_DOC)
EXTRA_DIST = $(COMMON_DOC) $(MEME_DOC) $(METAMEME_DOC) $(METAMEME_XML)

