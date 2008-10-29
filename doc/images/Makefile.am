AUTOMAKE_OPTIONS = no-dependencies

%.png: %.fig
	fig2dev -L png -S 4 $< > $@

COMMON_DOC = \
  schematic.fig \
  schematic.png

if MEME
MEME_IMAGES = \
  glam2_logo.png \
  glam2scan_logo.png

if WEBSITE
memeimgdir = $(WEBDIR)/doc/images
else
memeimgdir = $(prefix)/doc/images
endif
memeimg_DATA = $(MEME_IMAGES) $(COMMON_DOC)
endif

if METAMEME
METAMEME_IMAGES = \
  fimo_logo.png \
	tomtom_logo.png 

if WEBSITE
metamemeimgdir = $(METAMEME_WEBDIR)/doc/images
else
metamemeimgdir = $(prefix)/doc/images
endif
metamemeimg_DATA = $(METAMEME_IMAGES) $(COMMON_DOC)
endif

EXTRA_DIST = $(MEME_IMAGES) $(METAMEME_IMAGES) $(COMMON_DOC)
