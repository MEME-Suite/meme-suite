## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/25 23:17:00  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if WEBSITE
cgidir = $(WEBDIR)/cgi-bin
cgi_SCRIPTS = check_address.cgi mast.cgi meme.cgi process_request.cgi

SUFFIXES= .pl .cgi
.pl.cgi:
	sed -e 's%@WHICHPERL@%$(PERL)%'  \
	    -e 's%@PERLLIBDIR@%$(libdir)/perl%' $< > $@

CLEANFILES = $(cgi_SCRIPTS)

endif

EXTRA_DIST = check_address.pl mast.pl meme.pl process_request.pl
