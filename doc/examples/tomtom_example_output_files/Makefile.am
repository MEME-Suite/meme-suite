## $Id: Makefile.am 2599 2008-04-30 08:59:29Z tbailey $
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.3  2005/09/15 21:35:28  nadya
## # remove extra trailing slash
## #
## # Revision 1.2  2005/09/14 00:39:52  nadya
## # add mast sample sequences
## #
## # Revision 1.1.1.1  2005/07/25 23:21:55  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

EXAMPLES = \
  align_STRGGTCAN_1_+MA0016.1.eps \
  align_STRGGTCAN_1_+MA0016.1.png \
  align_STRGGTCAN_1_+MA0065.2.eps \
  align_STRGGTCAN_1_+MA0065.2.png \
  align_STRGGTCAN_1_+MA0066.1.eps \
  align_STRGGTCAN_1_+MA0066.1.png \
  align_STRGGTCAN_1_+MA0071.1.eps \
  align_STRGGTCAN_1_+MA0071.1.png \
  align_STRGGTCAN_1_+MA0072.1.eps \
  align_STRGGTCAN_1_+MA0072.1.png \
  align_STRGGTCAN_1_+MA0074.1.eps \
  align_STRGGTCAN_1_+MA0074.1.png \
  align_STRGGTCAN_1_+MA0112.1.eps \
  align_STRGGTCAN_1_+MA0112.1.png \
  align_STRGGTCAN_1_+MA0112.2.eps \
  align_STRGGTCAN_1_+MA0112.2.png \
  align_STRGGTCAN_1_+MA0129.1.eps \
  align_STRGGTCAN_1_+MA0129.1.png \
  align_STRGGTCAN_1_+MA0141.1.eps \
  align_STRGGTCAN_1_+MA0141.1.png \
  align_STRGGTCAN_1_+MA0159.1.eps \
  align_STRGGTCAN_1_+MA0159.1.png \
  align_STRGGTCAN_1_+MA0160.1.eps \
  align_STRGGTCAN_1_+MA0160.1.png \
  align_STRGGTCAN_1_+MA0258.1.eps \
  align_STRGGTCAN_1_+MA0258.1.png \
  align_STRGGTCAN_1_+MA0451.1.eps \
  align_STRGGTCAN_1_+MA0451.1.png \
  align_STRGGTCAN_1_-MA0018.1.eps \
  align_STRGGTCAN_1_-MA0018.1.png \
  align_STRGGTCAN_1_-MA0150.1.eps \
  align_STRGGTCAN_1_-MA0150.1.png \
  align_STRGGTCAN_1_-MA0286.1.eps \
  align_STRGGTCAN_1_-MA0286.1.png \
  align_STRGGTCAN_2_+UP00009_1.eps \
  align_STRGGTCAN_2_+UP00009_1.png \
  align_STRGGTCAN_2_+UP00009_2.eps \
  align_STRGGTCAN_2_+UP00009_2.png \
  align_STRGGTCAN_2_+UP00048_1.eps \
  align_STRGGTCAN_2_+UP00048_1.png \
  align_STRGGTCAN_2_+UP00053_2.eps \
  align_STRGGTCAN_2_+UP00053_2.png \
  align_STRGGTCAN_2_+UP00079_1.eps \
  align_STRGGTCAN_2_+UP00079_1.png \
  align_STRGGTCAN_2_+UP00197_1.eps \
  align_STRGGTCAN_2_+UP00197_1.png \
  align_STRGGTCAN_2_-UP00050_1.eps \
  align_STRGGTCAN_2_-UP00050_1.png \
  tomtom.xml \
  tomtom.html \
  tomtom.txt \
  STRGGTCAN.meme

if WEBSITE
exdir = $(WEBDIR)/doc/examples/tomtom_example_output_files
else
exdir = $(prefix)/doc/examples/tomtom_example_output_files
endif

ex_DATA = $(EXAMPLES)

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

EXTRA_DIST = $(EXAMPLES)
