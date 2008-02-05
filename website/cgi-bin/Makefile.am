## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.7  2005/09/13 19:32:50  nadya
## # don't use reserved names
## #
## # Revision 1.6  2005/09/13 18:40:43  nadya
## # make clean target independent of conditional variable
## #
## # Revision 1.5  2005/08/19 22:59:20  nadya
## # move email validation to Validation module from check_address.cgi
## #
## # Revision 1.4  2005/08/19 01:25:44  nadya
## # use "mail" variable in meme.cgi and mast.cgi
## #
## # Revision 1.3  2005/08/10 21:02:39  nadya
## # mv MAXTIME to Globals module
## #
## # Revision 1.2  2005/08/10 20:33:24  nadya
## # use variable for MAXTIME, set by configure
## #
## # Revision 1.1.1.1  2005/07/25 23:17:00  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

memecgidir = $(WEBDIR)/cgi-bin
metamemecgidir = $(METAMEME_WEBDIR)/cgi-bin

SEDSPEC = -e 's%@sendmail@%$(SENDMAIL)%' \
          -e 's%@mail@%$(MAIL)%' \
	  -e 's%@WHICHPERL@%$(PERL)%' \
	  -e 's%@PERLLIBDIR@%$(libdir)/perl%' \
	  -e 's%@MEME_DIR@%$(MEME_DIRECTORY)%' \
	  -e 's%@S_VERSION@%$(VERSION)%' \
	  -e 's%@SITE_URL@%$(URL)%' \
	  -e 's%@OPAL@%$(OPAL_URL)%'


SUFFIXES= .pl .cgi
.pl.cgi:
	$(SED) $(SEDSPEC) $< > $@
%.pm: %.pm.in
	$(SED) $(SEDSPEC) $< > $@

if MEME

MEME_FILES = job-status.pl \
             mast.pl \
             meme.pl \
             meme-opal.pl \
             mast-opal.pl \
             glam2.pl \
             glam2scan.pl \
             process_request.pl \
             querystatus.pl \
             OpalServices.pm.in \
             OpalTypes.pm.in \
             ParseParam.pm.in \
	     Utils.pm.in

MEME_CGI = job-status.cgi mast.cgi meme.cgi meme-opal.cgi mast-opal.cgi glam2.cgi glam2scan.cgi process_request.cgi querystatus.cgi OpalServices.pm OpalTypes.pm ParseParam.pm Utils.pm

endif

if METAMEME

METAMEME_FILES = metameme.pl \
                 nph-endpointtest.pl \
                 nph-mcast-submit.pl \
                 nph-placeholder.pl \
                 mhmm_process_request.pl \
                 submit-verify.pl \
	         tomtom.pl

METAMEME_CGI = metameme.cgi \
  nph-endpointtest.cgi \
  nph-mcast-submit.cgi \
  nph-placeholder.cgi  \
  mhmm_process_request.cgi  \
  submit-verify.cgi \
  tomtom.cgi

endif

if WEBSITE
memecgi_SCRIPTS = $(MEME_CGI)
metamemecgi_SCRIPTS = $(METAMEME_CGI)
endif

CLEANFILES = $(MEME_CGI) $(METAMEME_CGI)

# These files should be included in the distribution.
EXTRA_DIST = $(MEME_FILES) $(METAMEME_FILES)
