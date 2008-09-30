## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.9  2005/10/25 21:25:20  nadya
## # make LOGS/ location configurable during "configure" step
## #
## # Revision 1.8  2005/10/13 20:11:42  nadya
## # install Globals.pm with or without website. Need for perl scripts
## #
## # Revision 1.7  2005/09/13 19:32:50  nadya
## # don't use reserved names
## #
## # Revision 1.6  2005/09/13 18:48:45  nadya
## # make clean target independent of conditional variable
## #
## # Revision 1.5  2005/08/20 02:21:49  nadya
## # add Validation module
## #
## # Revision 1.4  2005/08/11 17:41:29  nadya
## # rm trailing space
## #
## # Revision 1.3  2005/08/10 21:02:40  nadya
## # mv MAXTIME to Globals module
## #
## # Revision 1.2  2005/08/07 06:20:31  nadya
## # clean typos, rm debug
## #
## # Revision 1.1.1.1  2005/07/31 20:40:05  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

moduledir=$(libdir)/perl

SEDSPEC = \
	-e 's%@SITE_CONTACT@%$(CONTACT)%'  \
	-e 's%@METAMEME_SITE_CONTACT@%$(METAMEME_CONTACT)%'  \
	-e 's%@BIN_DIR@%$(bindir)%'  \
	-e 's%@MODULE_DIR@%$(moduledir)%'  \
	-e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	-e 's%@METAMEMEDIR@%$(MEME_DIRECTORY)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@WEB_DIR@%$(WEBDIR)%' \
	-e 's%@METAMEME_WEB_DIR@%$(METAMEME_WEBDIR)%' \
	-e 's%@MAX_TIME@%$(MAXTIME)%' \
	-e 's%@SITE_URL@%$(URL)%' \
	-e 's%@METAMEME_SITE_URL@%$(METAMEME_URL)%'

SUFFIXES= .txt .pm
%.pm: %.txt Makefile
	$(SED) $(SEDSPEC) $< > $@

if MEME
MEME_FILES = Globals.txt Validation.txt
MEME_CLEANFILES = Globals.pm Validation.pm
if WEBSITE
MODULES_MEME = Globals.pm Validation.pm
else 
MODULES_MEME = Globals.pm
endif
endif

if METAMEME
if WEBSITE
## If we are building the web application then generate the
## supporting perl scripts with the local Perl path and module path.
if METAMEME_EXTERNAL
SCRIPTS_METAMEME = changetoweb metameme oldmeme2meme

changetoweb: changetoweb.txt Makefile
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@
metameme: metameme.txt Makefile
	sed -e 's%use lib qw(.)%use lib qw($(moduledir))%' \
      -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@
oldmeme2meme: oldmeme2meme.txt Makefile
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@

# Build the supporting Perl modules with local configuration information.
MODULES_METAMEME = \
                   CGIutil.pm \
                   Log.pm \
                   MetaGlobals.pm \
                   mhmm_globals.pm \
                   Process.pm \
                   Queue.pm \
                   Submit.pm  \
                   UID.pm

METAMEME_FILES = \
             changetoweb.txt \
             Log.txt \
             CGIutil.pm \
             metameme.txt \
             mhmm_globals.txt \
             MetaGlobals.txt \
             oldmeme2meme.txt \
             Process.pm \
             Queue.pm \
             Submit.txt \
             UID.txt

METAMEME_CLEANFILES = \
             changetoweb \
             Log.pm \
             MetaGlobals.pm \
             metameme \
             mhmm_globals.pm \
             oldmeme2meme \
             Submit.pm \
             UID.pm
else
$(error Meta-MEME web application cannot find external programs convert and dot)
endif
endif
endif

module_SCRIPTS = $(MODULES_MEME) $(MODULES_METAMEME)
bin_SCRIPTS = $(SCRIPTS_METAMEME)

# The Meta-MEME web application requires the dot and convert utilities
# to be in $(bindir) due to restrictions on the PATH set by perl
# taint mode.
install-exec-hook:
if METAMEME
if WEBSITE
	if test ! -e $(bindir)/convert; then ln -sf $(CONVERT) $(bindir)/convert; fi
	if test ! -e $(bindir)/dot; then ln -sf $(DOT) $(bindir)/dot; fi
endif
endif

# These files should be deleted if the target is 'make clean'
CLEANFILES = $(MEME_CLEANFILES) $(METAMEME_CLEANFILES)

# These files should included with the distribution
EXTRA_DIST = $(MEME_FILES) $(METAMEME_FILES)
