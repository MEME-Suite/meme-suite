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

METAMEME_HTML = alphabets.html \
  beadstring.xml \
  bfile-format.html \
  clustalw2fasta.html \
  clustalw-format.html \
  copyright.html \
  draw-mhmm.html \
  fasta-format.html \
  fimo.xml \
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
  miao.xml \
  motif-order.html \
  options.xsl \
  release-notes.html \
  sdsc.gif \
  standards.html \
  tomtom.html \
  ceqlogo.html \
  transfac-format.html 

#if METAMEME
if WEBSITE
# Define the installation directory for the documentation
htmldir = $(METAMEME_WEBDIR)/doc
else
htmldir = $(prefix)/doc
endif
# The following files should be included in the distribution
dist_html_DATA = $(MEME_HTML) $(METAMEME_HTML)
#endif

EXTRA_DIST = $(MEME_HTML) $(METAMEME_HTML)
