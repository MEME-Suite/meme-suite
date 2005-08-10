## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.2  2005/08/10 20:12:00  nadya
## # add environment setting scripts
## #
## # Revision 1.1.1.1  2005/07/29 23:37:56  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

SEDSPEC = \
	-e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' 


SHELLFILES_IN = meme.sh.in meme.csh.in
WEBFILES = mast_db.list prior1.plib prior30.plib meme.doc

if WEBSITE
etc_DATA = $(WEBFILES)
endif

etcdir = $(prefix)/etc
etc_SCRIPTS = $(SHELLFILES)


SHELLFILES = ${SHELLFILES_IN:.in=}

$(SHELLFILES): $$@.in
	$(SED) $(SEDSPEC) $< > $@

CLEANFILES = $(SHELLFILES)

EXTRA_DIST = $(SHELLFILES_IN) $(WEBFILES)
