## $Id$
##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

memecgidir = $(WEBDIR)/cgi-bin
metamemecgidir = $(METAMEME_WEBDIR)/cgi-bin

SEDSPEC = -e 's%\@sendmail\@%$(SENDMAIL)%' \
          -e 's%\@mail\@%$(MAIL)%' \
	  -e 's%\@WHICHPERL\@%$(PERL)%' \
	  -e 's%\@PERLLIBDIR\@%$(libdir)/perl%' \
	  -e 's%\@contact\@%$(CONTACT)%g' \
	  -e 's%\@MEME_DIR\@%$(MEME_DIRECTORY)%' \
	  -e 's%\@MEMEDB\@%$(MEME_DB)%' \
	  -e 's%\@S_VERSION\@%$(VERSION)%' \
	  -e 's%\@SITE_URL\@%$(URL)%' \
	  -e 's%\@OPAL\@%$(OPAL_URL)%' \
	  -e 's%\@BLOCKS_URL\@%$(BLOCKS_URL)%'
	  -e 's%\@AMIGO_URL\@%$(GOSERVER_URL)%'

SUFFIXES= .pl .cgi
%.cgi: %.pl Makefile
	$(SED) $(SEDSPEC) $< > $@
%.pm: %.pm.in Makefile
	$(SED) $(SEDSPEC) $< > $@

if MEME

MEME_FILES = \
  db_doc.pl \
  mast.pl \
  meme.pl \
  get_db_doc.pl \
  get_db_doc_gomo.pl \
  get_db_list.pl \
  get_db_list_gomo.pl \
  glam2.pl \
  glam2scan.pl \
  process_request.pl \
  querystatus.pl \
  OpalServices.pm.in \
  OpalTypes.pm.in \
  ParseParam.pm.in \
  Utils.pm.in

MEME_CGI = \
  db_doc.cgi \
  get_db_doc.cgi \
  mast.cgi \
  meme.cgi \
  get_db_doc.cgi \
  get_db_doc_gomo.cgi \
  get_db_list.cgi \
  get_db_list_gomo.cgi \
  glam2.cgi\
  glam2scan.cgi \
  process_request.cgi \
  querystatus.cgi \
  OpalServices.pm \
  OpalTypes.pm \
  ParseParam.pm \
  Utils.pm

endif

if METAMEME

METAMEME_FILES = \
  fimo.pl \
  gomo.pl \
  metameme.pl \
  nph-endpointtest.pl \
  nph-mcast-submit.pl \
  nph-placeholder.pl \
  mhmm_process_request.pl \
  submit-verify.pl \
	tomtom.pl

METAMEME_CGI = \
  fimo.cgi \
  gomo.cgi \
  metameme.cgi \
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

# If .svnignore file doesn't exist
# create an empty one
.svnignore:
	if [ -e .svn ] ; then touch .svnignore ; fi

# Update SVN svn:ignore property
# If .svnignore exists and longer then 0 bytes.
.svnignore.old:.svnignore
	if [ -e .svn ] ; \
  then \
    if [ -s .svnignore ] ; \
    then \
      svn propset svn:ignore -F .svnignore .  ; \
      cp .svnignore .svnignore.old; \
    fi \
  fi

CLEANFILES = $(MEME_CGI) $(METAMEME_CGI)

# These files should be included in the distribution.
EXTRA_DIST = $(MEME_FILES) $(METAMEME_FILES)
