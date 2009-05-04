AUTOMAKE_OPTIONS = no-dependencies

%.png: %.fig
	fig2dev -L png -S 4 $< > $@

COMMON_DOC = \
  cbrc_logo.png \
  nbcr_logo_trans.gif \
  ncrr_logo.gif \
  schematic.fig \
  schematic.png \
  sdsc_logo.png \
  uq_logo.png \
  ucsd_logo.png \
  UWlogo150p.gif \
  webserver_schema.png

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

# If .svnignore file doesn't exist
# create an empty one
.svnignore:
	touch .svnignore

# Update SVN svn:ignore property
# If .svnignore exists and longer then 0 bytes.
.svnignore.old:.svnignore
	if [ -s .svnignore ] ; \
  then \
    svn propset svn:ignore -F .svnignore .  ; \
    cp .svnignore .svnignore.old; \
  fi

EXTRA_DIST = $(MEME_IMAGES) $(METAMEME_IMAGES) $(COMMON_DOC)
