## $Id$
##
## Process this file with automake to produce Makefile.in
##
#

AUTOMAKE_OPTIONS = no-dependencies

memehtmldir = $(WEBDIR)

if WEBSITE
SUBDIRS = cgi-bin images
else
if WEBSERVICE
# needed for the templates
SUBDIRS = cgi-bin
else
SUBDIRS = 
endif
endif


HTML_FILES = \
  canvas-test.html \
  intro.html

JS_FILES = \
  centrimo.js \
  check-submission-form.js \
  dreme.js \
  fasta-debug.js \
  meme-chip.js \
  menu-path.js \
  selectdb.js \
  seqs.js \
  site.js \
  spamo.js \
  tomtom.js \
  validate.js

CSS_FILES = \
  fasta-debug.css \
  tomtom.css \
  site.css



if WEBSITE

MEME_FILES = $(HTML_FILES) $(JS_FILES) $(CSS_FILES)

install-data-hook:
	cd $(WEBDIR); \
	if [ ! -e index.html ]; then \
		ln -s intro.html index.html; \
	fi

else

MEME_FILES =

endif

memehtml_DATA = $(MEME_FILES)

CLEANFILES =

EXTRA_DIST = $(MEME_FILES)
