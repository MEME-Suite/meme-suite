## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/29 23:37:56  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

FILES = mast_db.list prior1.plib prior30.plib meme.doc

if WEBSITE
etcdir = $(prefix)/etc
etc_DATA = $(FILES)
endif

EXTRA_DIST = $(FILES)
