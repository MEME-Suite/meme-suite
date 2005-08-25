## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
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

if WEBSITE
htmldir = $(WEBDIR)
html_DATA = $(FILES)
install-data-hook:
	cd $(WEBDIR); \
	if [ ! -e index.html ]; then \
	    ln -s intro.html index.html; \
	fi
endif

FILES = \
	COPYRIGHT.html \
	general-faq.html \
	help_alphabet.html \
	help_distribution.html \
	help_format.html \
	intro.html \
	job-status.html \
	mast-databases.html \
	mast-faq.html \
	mast-input.html \
	mast-intro.html \
	mast-output-example.html \
	mast-output.html \
	mast.html \
	meme-download.html \
	meme-explanation.html \
	meme-faq.html \
	meme-input.html \
	meme-intro.html \
	meme-output-example.html \
	meme.html \
	motif-format.html \
	papers.html \
	release_notes.html 

EXTRA_DIST = $(FILES)

