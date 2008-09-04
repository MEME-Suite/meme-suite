AUTOMAKE_OPTIONS = no-dependencies

%.png: %.fig
	fig2dev -L png $< > $@

COMMON_DOC = \
  schematic.fig

COMMON_BUILT_DOC = schematic.png

if MEME
MEME_IMAGES = \
  glam2_logo.png \
  glam2scan_logo.png

if WEBSITE
memeimgdir = $(WEBDIR)/doc/images
else
memeimgdir = $(prefix)/doc/images
endif
memeimg_DATA = $(MEME_IMAGES) $(COMMON_BUILT_DOC)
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
metamemeimg_DATA = $(METAMEME_IMAGES) $(COMMON_BUILT_DOC)
endif


CLEAN_FILES = $(COMMON_BUILT_DOC)
EXTRA_DIST = $(MEME_IMAGES) $(METAMEME_IMAGES)
