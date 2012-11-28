##
## Automake uses this file to generate a Makefile
##

AUTOMAKE_OPTIONS = no-dependencies

%.png: %.fig
	fig2dev -L png -S 4 $< > $@

PROGRAM_ICONS = \
  centrimo_icon.png \
  dreme_icon.png \
  fimo_icon.png \
  glam2_icon.png \
  glam2scan_icon.png \
  gomo_icon.png \
  mast_icon.png \
  mcast_icon.png \
  meme_icon.png \
  memechip_icon.png \
  spamo_icon.png \
  tomtom_icon.png

PROGRAM_LOGOS = \
  centrimo_logo.png \
  dreme_logo.png \
  fimo_logo.png \
  glam2_logo.png \
  glam2scan_logo.png \
  gomo_logo.png \
  mast_logo.png \
  mcast_logo.png \
  meme_logo.png \
  memechip_logo.png \
  spamo_logo.png \
  tomtom_logo.png

OTHER_IMAGES = \
  cbrc_logo.png \
  memesuite_icon.ico \
  memesuite_icon.png \
  nbcr_logo_trans.gif \
  ncrr_logo.gif \
  sdsc_logo.png \
  uq_logo.png \
  ucsd_logo.png \
  UWlogo150p.gif \
  webserver_schema.png

MEME_IMAGES = $(PROGRAM_ICONS) $(PROGRAM_LOGOS) $(OTHER_IMAGES)

if WEBSITE
memeimgdir = $(WEBDIR)/doc/images
else
memeimgdir = $(prefix)/doc/images
endif

memeimg_DATA = $(MEME_IMAGES)

EXTRA_DIST = $(MEME_IMAGES)
