## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.16  2006/03/08 20:50:11  nadya
## # merge chamges from v3_5_2 branch
## #
## # Revision 1.15.4.2  2006/01/24 02:24:29  nadya
## # EXT is obsoleted by using printf()
## #
## # Revision 1.15.4.1  2006/01/24 02:13:32  nadya
## # add handling of EXT variable
## #
## # Revision 1.15  2005/12/16 23:34:33  nadya
## # reorganize scripts separation for serer and client.
## #
## # Revision 1.14  2005/10/28 23:48:51  nadya
## # set MEME_LOGS and MEME_DB to user provided
## # need both environment settings when starting servers.
## #
## # Revision 1.13  2005/10/05 06:17:56  nadya
## # rm .txt.csh: rule and anything related.
## # It breaks making meme_config.csh on solaris if non-gnu make is used
## #
## # Revision 1.12  2005/10/02 05:56:49  nadya
## # rm ".csh" extension from scripts. Add ".bin" to the executables names.
## # add creation of meme_config.csh to source the environment in csh scripts
## #
## # Revision 1.11  2005/09/28 22:11:03  nadya
## # revert roc.csh to roc
## #
## # Revision 1.10  2005/09/23 20:07:06  nadya
## # change $< to $? in target rules. Some make variants on solaris
## # don't understand former.
## #
## # Revision 1.9  2005/09/21 20:37:42  nadya
## # add variable to specify user to run servers
## #
## # Revision 1.8  2005/08/31 04:51:55  nadya
## # create script and target for "make check"
## #
## # Revision 1.7  2005/08/25 20:18:02  nadya
## # use vavriable for setting mpi-lam direcotry
## #
## # Revision 1.6  2005/08/24 04:17:20  nadya
## # change convert2html from .pm to .pl
## # add machid handling
## #
## # Revision 1.5  2005/08/18 01:40:18  nadya
## # new runtests, initial revision
## #
## # Revision 1.4  2005/08/14 19:55:28  nadya
## # change $$@ target. Does not work with some versions of make.
## #
## # Revision 1.3  2005/08/11 18:53:09  nadya
## # rename from 2html. Perl does not understand modules if their name start as numeric.
## #
## # Revision 1.2  2005/08/09 23:08:30  nadya
## # simplify rules.
## #
## # Revision 1.1.1.1  2005/07/31 19:42:29  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

SCRIPTS_COMMON = fasta-get-markov jaspar2meme

SEDSPEC = \
	-e 's%@WHICHPERL@%$(PERL)%' \
	-e 's%@PERLMODDIR@%$(perlmoddir)%' \
	-e 's%@PERLLIBDIR@%$(libdir)/perl%' \
	-e 's%@WHICHPYTHON@%$(PYTHON)%' \
	-e 's%@MACH_ID@%$(MACHID)%' \
	-e 's%@sendmail@%$(SENDMAIL)%' \
	-e 's%@mail@%$(MAIL)%'\
	-e 's%@CONTACT@%$(CONTACT)%'\
	-e 's%@LAM_BIN@%$(LAMBIN)%'\
	-e 's%@MPICMD@%$(MPI_CMD)%' \
	-e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@HOST_NAME@%$(HOSTNAME)%' \
	-e 's%@MEMEUSER@%$(MEME_USER)%' \
	-e 's%@MPI_TYPE@%$(MPITYPE)%' \
	-e 's%@SITE_URL@%$(URL)%' \
	-e 's%@DOCDIR@%$(DOCDIR)%'

# Needed by both MEME and Meta-MEME
fasta-get-markov: fasta-get-markov.txt Makefile
	$(SED) $(SEDSPEC) fasta-get-markov.txt > $@

jaspar2meme: jaspar2meme.pl Makefile
	$(SED) $(SEDSPEC) jaspar2meme.pl > $@

perlmoddir=$(libdir)/perl
perlmod_SCRIPTS = convert2html.pl

convert2html.pl: convert2html.txt Makefile
	$(SED) $(SEDSPEC) convert2html.txt > $@

TXTFILES = \
	cat_max.txt \
	compare_dates.txt \
	fasta-fetch.txt \
	fasta-get-markov.txt \
	fasta-make-index.txt \
	fasta-shuffle-letters.txt \
	fasta-unique-names.txt \
  	get_db_csv.txt \
	make_logodds.txt \
	lrun.txt \
	mailer.txt \
	meme.txt \
	mast.txt \
	transfac2meme.txt \
	update-plot-usage.txt \
	roc.txt \
  	update_db.txt

REST = \
    download \
    plot-usage \
    plotgen \
    rocket \
    runtests \
    sd \
    texit \
    usage-reports \
    update_meme_tests  


if MEME

if PARALLEL
MEME_TESTS = runcheck runcheck_p
if PARALLEL_IS_LAM
runcheck_p: runcheck_p.in Makefile
	sed -e "s%@mpirun@%$(top_srcdir)/scripts/lrun -n %" runcheck_p.in > runcheck_p; \
  chmod +x runcheck_p;
else
runcheck_p: runcheck_p.in Makefile
	sed -e "s%@mpirun@%$(MPI_CMD) %" runcheck_p.in > runcheck_p; \
  chmod +x runcheck_p
endif
else
MEME_TESTS = runcheck
endif

if WEBSITE
SCRIPTS_SERVER = \
    lrun \
    mailer \
    plot-usage \
    texit \
    update-plot-usage \
    usage-reports 
endif

SCRIPTS_CLIENT = \
    download \
    cat_max \
    compare_dates \
    fasta-fetch \
    fasta-get-markov \
    fasta-make-index \
    fasta-shuffle-letters \
    fasta-unique-names \
    glam2html \
    glam2psfm \
    glam2scan2html \
    get_db_csv \
    make_logodds \
    mast \
    mast2html \
    meme \
    plotgen \
    roc \
    rocket \
    sd \
    transfac2meme \
    update_db \
    update_meme_tests

mast2html: mast2html.pl Makefile
	$(SED) $(SEDSPEC) mast2html.pl > $@

glam2html: glam2html.py Makefile
	$(SED) $(SEDSPEC) glam2html.py > $@
glam2scan2html: glam2scan2html.py Makefile
	$(SED) $(SEDSPEC) glam2scan2html.py > $@
glam2psfm: glam2psfm.py Makefile
	$(SED) $(SEDSPEC) glam2psfm.py > $@

TXT_FORMATTED = ${TXTFILES:.txt=}

cat_max: cat_max.txt  Makefile
	$(SED) $(SEDSPEC) cat_max.txt > $@
compare_dates: compare_dates.txt Makefile
	$(SED) $(SEDSPEC) compare_dates.txt > $@
fasta-fetch: fasta-fetch.txt Makefile
	$(SED) $(SEDSPEC) fasta-fetch.txt > $@
fasta-make-index: fasta-make-index.txt Makefile
	$(SED) $(SEDSPEC) fasta-make-index.txt > $@
fasta-shuffle-letters: fasta-shuffle-letters.txt Makefile
	$(SED) $(SEDSPEC) fasta-shuffle-letters.txt > $@
fasta-unique-names: fasta-unique-names.txt Makefile
	$(SED) $(SEDSPEC) fasta-unique-names.txt > $@
get_db_csv: get_db_csv.txt Makefile
	$(SED) $(SEDSPEC) get_db_csv.txt > $@
lrun: lrun.txt Makefile
	$(SED) $(SEDSPEC) lrun.txt > $@; \
  chmod +x $@
make_logodds: make_logodds.txt Makefile
	$(SED) $(SEDSPEC) make_logodds.txt > $@
mailer: mailer.txt Makefile
	$(SED) $(SEDSPEC) mailer.txt  > $@
mast: mast.txt Makefile
	$(SED) $(SEDSPEC) mast.txt > $@
meme: meme.txt Makefile
	$(SED) $(SEDSPEC) meme.txt > $@
transfac2meme: transfac2meme.txt Makefile
	$(SED) $(SEDSPEC) transfac2meme.txt > $@
update_db: update_db.txt  Makefile
	$(SED) $(SEDSPEC) update_db.txt > $@
update-plot-usage: update-plot-usage.txt Makefile
	$(SED) $(SEDSPEC) update-plot-usage.txt > $@
roc: roc.txt Makefile
	$(SED) $(SEDSPEC) roc.txt > $@

MEME_CLEANFILES = \
	$(TXT_FORMATTED) \
	glam2html \
	glam2psfm \
        glam2scan2html \
	mast2html \
	runcheck_p

# These files should be included in the distribution
MEME_EXTRA_DIST = \
	$(TXTFILES) \
	$(REST) \
	$(TESTS) \
        runcheck \
        runcheck_p.in \
        glam2html.py \
        glam2psfm.py \
        glam2scan2html.py \
	mast2html.pl 

endif

if METAMEME
METAMEME_TESTS = metatest
TESTS_ENVIRONMENT = testdir=$(top_srcdir)/tests
# Update the testing script with the local path to Perl.
metatest: metatest.pl Makefile
	sed -e 's#!/usr/bin/perl#!$(PERL)#'  \
      -e 's#@MEME_ETC_DIR@#$(top_srcdir)/etc#' \
      $(srcdir)/metatest.pl > metatest
	chmod ugo+x metatest
if WEBSITE
DOCDIR = $(METAMEME_WEBDIR)/doc
else
DOCDIR = $(prefix)/doc
endif


# This Makefile builds supporting Perl scripts
SCRIPTS_METAMEME = mcast mhmm2html memehtml2text

# Descibe dependencies and build instructions for scripts.
# (substitute in local path to Perl).
mcast: mcast.pl Makefile
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' mcast.pl > $@
mhmm2html: mhmm2html.pl Makefile
	$(SED) $(SEDSPEC) mhmm2html.pl > $@
#jaspar2meme: jaspar2meme.pl Makefile
#	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' jaspar2meme.pl > $@
memehtml2text: memehtml2text.pl Makefile
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' memehtml2text.pl > $@

# Define which files to delete if target is 'make clean'.
METAMEME_CLEANFILES = $(SCRIPTS_METAMEME) $(METAMEME_TESTS)

METAMEME_EXTRA_DIST = mcast.pl \
	mhmm2html.pl \
	memehtml2text.pl \
  metatest.pl


endif

COMMON_EXTRA_DIST = convert2html.txt fasta-get-markov.txt jaspar2meme.pl
COMMON_CLEANFILES = fasta-get-markov jaspar2meme convert2html.pl

TESTS = $(MEME_TESTS) $(METAMEME_TESTS)
bin_SCRIPTS = $(SCRIPTS_COMMON) $(SCRIPTS_SERVER) $(SCRIPTS_CLIENT) \
              $(SCRIPTS_METAMEME)

CLEANFILES = $(COMMON_CLEANFILES) $(MEME_CLEANFILES) $(METAMEME_CLEANFILES)

EXTRA_DIST =  $(COMMON_EXTRA_DIST) $(MEME_EXTRA_DIST) $(METAMEME_EXTRA_DIST)

dist-hook:
	rm -f $(distdir)/metatest
	rm -f $(distdir)/runcheck_p
