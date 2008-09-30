## $Id$
##
## Process this file with automake to produce Makefile.in
##
##

AUTOMAKE_OPTIONS = no-dependencies

SEDSPEC = -e 's%\@VERSION\@%$(VERSION)%g' \
          -e 's%\@CONTACT\@%$(CONTACT)%g' \
          -e 's%\@URL\@%$(URL)%g'


SUFFIXES = html


COPYRIGHT.html: $(HEAD) $(top_srcdir)/COPYING
	/bin/cat $(HEAD) $(top_srcdir)/COPYING $(TAIL) > COPYRIGHT.html

memehtmldir = $(WEBDIR)

if MEME

IN_FILES = \
  meme-suite-menu.in \
	template-footer.in \
	update-supported-db.in

meme-suite-menu.js: meme-suite-menu.in Makefile
	$(SED)  $(SEDSPEC) meme-suite-menu.in > meme-suite-menu.js

template-footer.js: template-footer.in Makefile
	$(SED)  $(SEDSPEC) template-footer.in > template-footer.js

update-supported-db.js: update-supported-db.in Makefile
	$(SED)  $(SEDSPEC) update-supported-db.in > update-supported-db.js

HEAD = head-copyright
TAIL = tail-copyright

MEME_JSFILES = \
  check-submission-form.js \
  search.js \
  template-css.js \
  template-header.js

# These files must be built from the corresponding .in files
# and should not be included in the distribution.
MEME_BUILT_JSFILES = \
  meme-suite-menu.js \
  update-supported-db.js \
  template-footer.js

MEME_FILES = \
  $(MEME_JSFILES) \
  alternates.html \
  authors.html \
  cite.html \
  documentation.html \
  downloads.html \
  general-faq.html \
  help_alphabet.html \
  help_distribution.html \
  help_format.html \
  intro.html \
  mast-faq.html \
  mast-input.html \
  mast-intro.html \
  mast-output.html \
  meme-download.html \
  meme-faq.html \
  meme-input.html \
  meme-intro.html \
  meme-install.html \
  motif_discovery.html \
  motif-format.html \
  motif_search.html \
  papers.html \
  release_notes.html \
  resources.html \
  search.html \
  submit.html

MEME_INSTALL = $(MEME_FILES) COPYRIGHT.html

endif

metamemehtmldir = $(METAMEME_WEBDIR)
if METAMEME
METAMEME_FILES = \
  cisml.css \
  cisml.pattern.html.xsl \
  fimo-intro.html \
  metameme-help-format.html \
  mcast-intro.html \
  mcast-server.html \
  metameme.css \
  mhmm-download.html \
  mhmm-faq.html \
  mhmm-links.html \
  mhmm-options.html \
  mhmm-overview.html \
  mhmm-papers.html \
  sample.database \
  sample.query \
  submit-verify.html \
  validate.js

cisml.pattern.html.xsl: cisml.pattern.html.xsl.txt Makefile
	$(SED) $(SEDSPEC) $< > $@
search.html: search.txt
	$(SED) $(SEDSPEC) $< > $@
mast-input.html: mast-input.txt
	$(SED) $(SEDSPEC) $< > $@

METAMEME_INSTALL = $(METAMEME_FILES)

endif

if WEBSITE

if MEME
install-data-hook:
	cd $(WEBDIR); \
	if [ ! -e index.html ]; then \
		ln -s intro.html index.html; \
	fi
else

if METAMEME
install-data-hook:
	cd $(METAMEME_WEBDIR); \
	if [ ! -e index.html ]; then \
		ln -s metameme-intro.html index.html; \
	fi
endif

endif

endif

memehtml_DATA = $(MEME_INSTALL) $(MEME_BUILT_JSFILES)
metamemehtml_DATA = $(METAMEME_INSTALL)

CLEANFILES = \
  cisml.pattern.html.xsl \
  COPYRIGHT.html \
  index.html \
  mast-input.html \
  meme-suite-menu.js \
  search.html \
  update-supported-db.js \
  template-footer.js

EXTRA_DIST = $(MEME_FILES) $(METAMEME_FILES) $(IN_FILES) \
             $(HEAD) $(TAIL) $(MEME_JSFILES) cisml.pattern.html.xsl.txt \
	     mast-input.txt search.txt
