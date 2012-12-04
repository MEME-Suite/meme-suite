##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

MEME_IMAGES = \
  bkg.jpg \
  consensus-eq-1.png \
  consensus-eq-2.png \
  euclidean-eq.png \
  help.png \
  logo_alignment.png \
  minus.png \
  pearson-eq.png \
  plus.png \
  sandelin-eq.png

if WEBSITE
memeimgdir = $(WEBDIR)/images
memeimg_DATA = $(MEME_IMAGES)
endif

EXTRA_DIST = $(MEME_IMAGES)
