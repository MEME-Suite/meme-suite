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
MEME_HTML =  \
  purge.html \
  glam2.css \
  glam2format_man.html \
  glam2mask_man.html \
  glam2scan_man.html \
  glam2_alphabet.html \
  glam2_dirichlet.html \
  glam2_install.html \
  glam2_intro.html \
  GLAM2_method.pdf \
  glam2_ref.html \
  glam2_tut.html

METAMEME_XML = \
  options.xsl \
  beadstring.xml \
  fimo.xml

METAMEME_GENERATED_HTML = \
 beadstring.html \
 fimo.html \
 miao.html

METAMEME_HTML = alphabets.html \
  bfile-format.html \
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
  meme-format.html \
  metameme.css \
  metameme.html \
  meta-meme.gif \
  mhmme.html \
  mhmm.html \
  mhmm-output.html \
  mhmmscan.html \
  mhmms.html \
  motif-order.html \
  release-notes.html \
  sdsc.gif \
  standards.html \
  tomtom.html \
  ceqlogo.html \
  transfac-format.html 

fimo.html: options.xsl fimo.xml
	../src/xsltproc_lite options.xsl fimo.xml fimo.html 

beadstring.html: options.xsl beadstring.xml
	../src/xsltproc_lite options.xsl beadstring.xml beadstring.html 

mcast.html: options.xsl mcast.xml
	../src/xsltproc_lite options.xsl mcast.xml mcast.html 

miao.html: options.xsl miao.xml
	../src/xsltproc_lite options.xsl miao.xml miao.html 

#if METAMEME
if WEBSITE
# Define the installation directory for the documentation
htmldir = $(METAMEME_WEBDIR)/doc
else
htmldir = $(prefix)/doc
endif
# The following files should be included in the distribution
dist_html_DATA = $(MEME_HTML) $(METAMEME_HTML) $(METAMEME_GENERATED_HTML)
#endif

EXTRA_DIST = $(MEME_HTML) $(METAMEME_HTML) $(METAMEME_XML)
