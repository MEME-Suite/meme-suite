##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

memehtmldir = $(WEBDIR)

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

MEME_FILES = $(HTML_FILES) $(JS_FILES) $(CSS_FILES)


if WEBSITE

install-data-hook:
	cd $(WEBDIR); \
	if [ ! -e index.html ]; then \
		ln -s intro.html index.html; \
	fi

endif

memehtml_DATA = $(MEME_FILES)

CLEANFILES =

EXTRA_DIST = $(MEME_FILES)
