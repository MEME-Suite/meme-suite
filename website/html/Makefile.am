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
          -e 's%\@METAMEME_CONTACT\@%$(METAMEME_CONTACT)%g' \
          -e 's%\@URL\@%$(URL)%g'


SUFFIXES = html
HEAD = head-copyright
TAIL = tail-copyright

COMMON_IN_FILES = \
  $(HEAD) \
  $(TAIL)

COMMON_BUILT_FILES = \
  COPYRIGHT.html

COPYRIGHT.html: $(HEAD) $(top_srcdir)/COPYING
	/bin/cat $(HEAD) $(top_srcdir)/COPYING $(TAIL) > COPYRIGHT.html

COMMON_INSTALL = $(COMMON_BUILT_FILES)

memehtmldir = $(WEBDIR)

if MEME

MEME_IN_FILES = \
  mast-input.in \
  meme-suite-menu.in \
  resources.in \
  search.in \
	template-footer.in \
	update-supported-db.in

MEME_JSFILES = \
  check-submission-form.js \
  search.js \
  meme-suite.css \
  meme-suite-logo.js \
  template-css.js \
  template-header.js \
  style-default.css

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
  submit.html

# These files must be built from the corresponding .in files
# and should not be included in the distribution.
MEME_BUILT_FILES = \
  mast-input.html \
  resources.html \
  search.html \
  $(MEME_BUILT_JSFILES)

mast-input.html: mast-input.in Makefile
	$(SED) $(SEDSPEC) mast-input.in > $@

meme-suite-menu.js: meme-suite-menu.in Makefile
	$(SED)  $(SEDSPEC) meme-suite-menu.in > $@

resources.html: resources.in Makefile
	$(SED) $(SEDSPEC) resources.in > $@

search.html: search.in Makefile
	$(SED) $(SEDSPEC) search.in > $@

template-footer.js: template-footer.in Makefile
	$(SED)  $(SEDSPEC) template-footer.in > $@

update-supported-db.js: update-supported-db.in Makefile
	$(SED)  $(SEDSPEC) update-supported-db.in > $@

MEME_INSTALL = $(MEME_FILES) $(MEME_BUILT_FILES) COPYRIGHT.html

endif

metamemehtmldir = $(METAMEME_WEBDIR)
if METAMEME

METAMEME_IN_FILES = \
  cisml.pattern.html.xsl.in \
  metameme-help-format.in \
  metameme-intro.in \
  mhmm-download.in \
  mhmm-faq.in \
  mhmm-links.in \
  mhmm-options.in \
  mhmm-overview.in \
  mhmm-papers.in \
  submit-verify.in

METAMEME_FILES = \
  cisml.css \
  fimo-intro.html \
  mcast-intro.html \
  mcast-server.html \
  metameme.css \
  sample.database \
  sample.query \
  validate.js

METAMEME_BUILT_FILES = \
  cisml.pattern.html.xsl \
  metameme-help-format.html \
  metameme-intro.html \
  mhmm-download.html \
  mhmm-faq.html \
  mhmm-links.html \
  mhmm-options.html \
  mhmm-overview.html \
  mhmm-papers.html \
  submit-verify.html

cisml.pattern.html.xsl: cisml.pattern.html.xsl.in Makefile
	$(SED) $(SEDSPEC) cisml.pattern.html.xsl.in > $@

metameme-help-format.html: metameme-help-format.in Makefile
	$(SED) $(SEDSPEC) metameme-help-format.in > $@

metameme-intro.html: metameme-intro.in Makefile
	$(SED) $(SEDSPEC) metameme-intro.in > $@

mhmm-download.html: mhmm-download.in Makefile
	$(SED) $(SEDSPEC) mhmm-download.in > $@

mhmm-faq.html: mhmm-faq.in Makefile
	$(SED) $(SEDSPEC) mhmm-faq.in > $@

mhmm-links.html: mhmm-links.in Makefile
	$(SED) $(SEDSPEC) mhmm-links.in > $@

mhmm-options.html: mhmm-options.in Makefile
	$(SED) $(SEDSPEC) mhmm-options.in > $@

mhmm-overview.html: mhmm-overview.in Makefile
	$(SED) $(SEDSPEC) mhmm-overview.in > $@

mhmm-papers.html: mhmm-papers.in Makefile
	$(SED) $(SEDSPEC) mhmm-papers.in > $@

submit-verify.html: submit-verify.in Makefile
	$(SED) $(SEDSPEC) submit-verify.in > $@


METAMEME_INSTALL = $(METAMEME_FILES) $(METAMEME_BUILT_FILES)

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

memehtml_DATA = $(COMMON_INSTALL) $(MEME_INSTALL)
metamemehtml_DATA = $(COMMON_INSTALL) $(METAMEME_INSTALL)

CLEANFILES = \
  $(COMMON_BUILT_FILES) \
  $(MEME_BUILT_FILES) \
  $(METAMEME_BUILT_FILES) \
  index.html

EXTRA_DIST = $(COMMON_IN_FILES) \
             $(MEME_FILES) $(MEME_IN_FILES) \
             $(METAMEME_FILES) $(METAMEME_IN_FILES) \
             $(HEAD) $(TAIL)
