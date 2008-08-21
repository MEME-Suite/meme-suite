## $Id$
##
## Process this file with automake to produce Makefile.in
##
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
	-e 's%@BINDIR@%$(bindir)%' \
	-e 's%@MEMELOGS@%$(MEME_LOGS)%' \
	-e 's%@MEMEDB@%$(MEME_DB)%' \
	-e 's%@HOST_NAME@%$(HOSTNAME)%' \
	-e 's%@MEMEUSER@%$(MEME_USER)%' \
	-e 's%@MPI_TYPE@%$(MPITYPE)%' \
	-e 's%@SITE_URL@%$(URL)%' \
	-e 's%@DOCDIR@%$(DOCDIR)%'

# Needed by both MEME and Meta-MEME
fasta-get-markov: fasta-get-markov.txt 
	$(SED) $(SEDSPEC) $? > $@

jaspar2meme: jaspar2meme.pl
	$(SED) $(SEDSPEC) $? > $@

perlmoddir=$(libdir)/perl
perlmod_SCRIPTS = convert2html.pl

convert2html.pl: convert2html.txt
	$(SED) $(SEDSPEC) $? > $@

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
runcheck_p: runcheck_p.in
	sed -e "s%@mpirun@%$(top_srcdir)/scripts/lrun -n %" runcheck_p.in > runcheck_p; \
  chmod +x runcheck_p;
else
runcheck_p: runcheck_p.in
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

mast2html: mast2html.pl
	$(SED) $(SEDSPEC) $? > $@

glam2html: glam2html.py
	$(SED) $(SEDSPEC) $? > $@
glam2scan2html: glam2scan2html.py
	$(SED) $(SEDSPEC) $? > $@
glam2psfm: glam2psfm.py
	$(SED) $(SEDSPEC) $? > $@

TXT_FORMATTED = ${TXTFILES:.txt=}

cat_max: cat_max.txt 
	$(SED) $(SEDSPEC) $? > $@
compare_dates: compare_dates.txt 
	$(SED) $(SEDSPEC) $? > $@
fasta-fetch: fasta-fetch.txt 
	$(SED) $(SEDSPEC) $? > $@
fasta-make-index: fasta-make-index.txt 
	$(SED) $(SEDSPEC) $? > $@
fasta-shuffle-letters: fasta-shuffle-letters.txt 
	$(SED) $(SEDSPEC) $? > $@
fasta-unique-names: fasta-unique-names.txt 
	$(SED) $(SEDSPEC) $? > $@
get_db_csv: get_db_csv.txt 
	$(SED) $(SEDSPEC) $? > $@
lrun: lrun.txt 
	$(SED) $(SEDSPEC) $? > $@; \
  chmod +x $@
make_logodds: make_logodds.txt 
	$(SED) $(SEDSPEC) $? > $@
mailer: mailer.txt 
	$(SED) $(SEDSPEC) $? > $@
mast: mast.txt 
	$(SED) $(SEDSPEC) $? > $@
meme: meme.txt 
	$(SED) $(SEDSPEC) $? > $@
transfac2meme: transfac2meme.txt
	$(SED) $(SEDSPEC) $? > $@
update_db: update_db.txt 
	$(SED) $(SEDSPEC) $? > $@
update-plot-usage: update-plot-usage.txt 
	$(SED) $(SEDSPEC) $? > $@
roc: roc.txt
	$(SED) $(SEDSPEC) $? > $@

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
METAMEME_TESTS = metatest-wrapper.sh

# Create wrapper script to call metatest with argument 'normal'
metatest-wrapper.sh: metatest
	echo "#!/bin/sh" > metatest-wrapper.sh	
	echo "$(top_srcdir)/scripts/metatest normal" >> metatest-wrapper.sh	
	chmod a+x metatest-wrapper.sh

TESTS_ENVIRONMENT = testdir=$(top_srcdir)/tests
# Update the testing script with the local path to Perl.
metatest: metatest.pl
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
mcast: mcast.pl
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@
mhmm2html: mhmm2html.pl
	$(SED) $(SEDSPEC) $? > $@
#jaspar2meme: jaspar2meme.pl
#	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@
memehtml2text: memehtml2text.pl
	sed -e 's%#!/usr/bin/perl%#!$(PERL)%' $< > $@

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
