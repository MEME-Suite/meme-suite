## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/31 20:30:51  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if WEBSITE
SUBDIRS = html cgi-bin images scripts examples
install-data-hook:
	mkdir -p $(MEME_DIRECTORY)/LOGS
endif
