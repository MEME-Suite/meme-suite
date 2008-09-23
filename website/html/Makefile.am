## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.8  2006/03/07 23:30:20  nadya
## # merge branches v3_5_1 and v3_5_2 back to the trunk
## #
## # Revision 1.7.4.1.2.2  2006/02/23 19:03:57  nadya
## # add installation of js and css templates
## #
## # Revision 1.7.4.1.2.1  2006/02/22 20:49:02  nadya
## # enabling styling with js and css
## #
## # Revision 1.7.4.1  2006/01/24 21:14:57  nadya
## # create COPYRIGHT.htmlk from new header file and copyright notice
## #
## # Revision 1.7  2005/12/21 20:20:07  nadya
## # add meme-install.html
## #
## # Revision 1.6  2005/10/13 21:15:52  nadya
## # move meme-explanation.html to etc/ to allow html conversion without installing web site
## #
## # Revision 1.5  2005/09/01 22:14:34  nadya
## # create template files to use version automatically
## #
## # Revision 1.4  2005/08/25 00:48:28  nadya
## # check for existing file before installing
## #
## # Revision 1.3  2005/08/24 19:22:17  nadya
## # add hook to make a symbolic link for index.html
## #
## # Revision 1.2  2005/08/24 05:29:06  nadya
## # add job-status and general-faq files
## #
## # Revision 1.1.1.1  2005/07/31 20:22:38  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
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
  meme-suite.css \
  meme-suite-logo.js \
  template-css.js \
  template-header.js \
  style-default.css

# These files must be built from the corresponding .in files
# and should no be included in the distribution.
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
  metameme-intro.html \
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
