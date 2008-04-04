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
          -e 's%\@URL\@%$(MEME_URL)%g'


SUFFIXES = .in .html
if WANT_DARWIN
.in.html:
	xsltproc web-template.xsl $< | $(SED) $(SEDSPEC) > $@
else
.in.html:
	xsltproc web-template.xsl $< | $(SED) $(SEDSPEC) - > $@
endif

COPYRIGHT.in: $(HEAD) $(top_srcdir)/COPYING
	/bin/cat $(HEAD) $(top_srcdir)/COPYING $(TAIL) > COPYRIGHT.in

memehtmldir = $(WEBDIR)
if MEME
INFILES = \
  alternates.in \
  authors.in \
  cite.in \
  documentation.in \
  downloads.in \
  intro.in \
  meme-download.in \
  meme-install.in \
	release_notes.in \
  resources.in \
  search.in \
  submit.in

IN_FORMATTED = ${INFILES:.in=.html}

HEAD = head-copyright
TAIL = tail-copyright
JSFILES = \
	check-submission-form.js \
	search.js \
  meme-suite.css \
  meme-suite.js \
	template-css.js \
	template-footer.js \
	template-header.js \
	style-default.css

MEME_FILES = $(JSFILES) \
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
	mast-databases.html \
	mast-faq.html \
	mast-input.html \
	mast-intro.html \
	mast-output-example.html \
	mast-output.html \
	meme-download.html \
	meme-faq.html \
	meme-input.html \
	meme-intro.html \
	meme-install.html \
	meme-output-example.html \
	motif-format.html \
  new_meme_intro.html \
	papers.html \
	release_notes.html \
  resources.html \
  search.html \
  submit.html

MEME_INSTALL = $(MEME_FILES) $(IN_FORMATTED) COPYRIGHT.html

endif

metamemehtmldir = $(METAMEME_WEBDIR)
if METAMEME
METAMEME_FILES = \
  cisml.css \
  cisml.pattern.html.xsl \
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

cisml.pattern.html.xsl: cisml.pattern.html.xsl.txt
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

memehtml_DATA = $(MEME_INSTALL)
metamemehtml_DATA = $(METAMEME_INSTALL) web-template.xsl

CLEANFILES = \
  $(IN_FORMATTED) \
  cisml.pattern.html.xsl \
  COPYRIGHT.html \
  index.html 

EXTRA_DIST = $(MEME_FILES) $(METAMEME_FILES) $(INFILES) \
             $(HEAD) $(TAIL) $(JSFILES) cisml.pattern.html.xsl.txt web-template.xsl
