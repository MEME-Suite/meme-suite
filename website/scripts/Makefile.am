## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/31 20:40:05  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if WEBSITE
moduledir = $(libdir)/perl
module_SCRIPTS = Globals.pm

SUFFIXES= .txt .pm
.txt.pm:
	sed -e 's%@SITE_CONTACT@%$(CONTACT)%'  \
	    -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@SITE_URL@%$(URL)%' $< > $@

CLEANFILES = $(module_SCRIPTS)

endif

EXTRA_DIST = Globals.txt
