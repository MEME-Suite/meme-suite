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
          -e 's%\@DEV_CONTACT\@%$(DEV_CONTACT)%g' \
          -e 's%\@URL\@%$(URL)%g' \
          -e 's%\@PREV_URL\@%$(PREV_URL)%g' \
          -e 's%\@PREV_VER\@%$(PREV_VER)%g' \
          -e 's%\@NOTICES_URL\@%$(NOTICES_URL)%g'

menu-configure.js: menu-configure.js.in Makefile
	$(SED) $(SEDSPEC) $< > $@

copyright.html: copyright.html.in ../COPYING Makefile
	$(SED) -e "/INSERT_COPYING_FILE/r ../COPYING" -e "/INSERT_COPYING_FILE/d" copyright.html.in > copyright.html

# files linked from the etc directory
SYMLINK_FILES = \
 centrimo_graph.js \
 delay_draw.js \
 eps_context.js \
 motif_logo.js \
 spamo_graph.js \
 utilities.js

# Included in distribution, but not installed.
COMMON_IN_FILES = \
  menu-configure.js.in

# Not included in distribution, but installed.
COMMON_BUILT_DOC = \
  menu-configure.js

# Files Included in distribution and installed.
COMMON_DOC = \
  alphabets.html \
  alphtype.html \
  ama.html \
  ama-qvalues.html \
  ame.html \
  authors.html \
  beadstring.html \
  beeml2meme.html \
  bfile-format.html \
  centrimo.html \
  ceqlogo.html \
  chen2meme.html \
  cite.html \
  clustalw2fasta.html \
  clustalw2phylip.html \
  clustalw-format.html \
  compute-prior-dist.html \
  copyright.html \
  create-priors.html \
  dmix-format.html \
  download.html \
  draw-mhmm.html \
  dreme.html \
  dreme-tutorial.html \
  fasta-format.html \
  fasta-get-markov.html \
  fasta-io.html \
  fasta-subsample.html \
  fimo.html \
  fitevd.html \
  gendb.html \
  general-faq.html \
  getsize.html \
  glam2.html \
  glam2format.html \
  glam2mask.html \
  glam2scan.html \
  glam2_alphabet.html \
  glam2_tut.html \
  GLAM2_method.pdf \
  godag-format.html \
  gomo.html \
  gomo-format.html \
  gomo_highlight.html \
  install.html \
  iupac.html \
  iupac2meme.html \
  jaspar2meme.html \
  log-hmm.html \
  mast.html \
  mast2txt.html \
  mcast.html \
  meme.html \
  meme-chip.html \
  meme-format.html \
  meme-rename.html \
  meme-suite.css \
  meme2meme.html \
  menu.css \
  menu.js \
  menu-data.js \
  mhmme.html \
  mhmm.html \
  mhmm2html.html \
  mhmm-format.html \
  mhmmscan.html \
  mhmmscan-format.html \
  mhmms.html \
  motiph.html \
  nmica2meme.html \
  overview.html \
  pmp_bf.html \
  priority2meme.html \
  psp-format.html \
  psp-gen.html \
  purge.html \
  qvalue.html \
  readseq.html \
  reconcile-tree-alignment.html \
  reduce-alignment.html \
  release-notes.html \
  remove-alignment-gaps.html \
  rna2meme.html \
  scpd2meme.html \
  scripting.html \
  shadow.html \
  shared-doc.js \
  spamo.html \
  style.css \
  taipale2meme.html \
  tamo2meme.html \
  tomtom.html \
  transfac2meme.html \
  transfac-format.html \
  uniprobe2meme.html

# Set installation location for doc files.
MENU_PATH_ALL = menu-path.js menu-path-web.js
if WEBSITE
MEME_DOC_DIR = $(WEBDIR)/doc
MENU_PATH = menu-path-web.js
install-data-hook:
	mv $(WEBDIR)/doc/menu-path-web.js $(WEBDIR)/doc/menu-path.js

else
MEME_DOC_DIR = $(prefix)/doc
MENU_PATH = menu-path.js
endif

memedocdir = $(MEME_DOC_DIR)
memedoc_DATA =  $(COMMON_DOC) $(MENU_PATH) $(COMMON_BUILT_DOC) $(SYMLINK_FILES)

CLEANFILES = $(COMMON_BUILT_DOC) 
EXTRA_DIST = $(COMMON_IN_FILES) $(COMMON_DOC) $(MENU_PATH_ALL) $(SYMLINK_FILES)
