## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.1  2005/07/31 19:42:29  nadya
## # Initial revision
## #
##

AUTOMAKE_OPTIONS = no-dependencies

SCRIPTS_CLIENT = \
        meme-client.csh \
        mast-client.csh 

if SERVER
perlmoddir=$(libdir)/perl
perlmod_SCRIPTS = 2html.pm
SCRIPTS_SERVER = \
	fasta-get-markov \
	fasta-make-index \
	fasta-shuffle-letters \
	fasta-unique-names \
	transfac2meme \
	rocket \
	sd \
	cat_max \
	start-server \
        meme-server.csh \
        mast-server.csh \
	meme.csh \
	mast.csh \
	update_mast_databases \
	download \
	compare_dates \
	update_meme_tests \
	make_logodds \
	roc.csh \
	lrun \
	runtests \
	meme2html \
	mast2html \
	mailer \
	usage-reports \
	plotgen \
	texit \
	update-plot-usage \
	plot-usage 
endif

bin_SCRIPTS = $(SCRIPTS_SERVER) $(SCRIPTS_CLIENT)

2html.pm: 2html.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

cat_max: cat_max.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

compare_dates: compare_dates.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

fasta-get-markov: fasta-get-markov.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

fasta-make-index: fasta-make-index.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

fasta-shuffle-letters: fasta-shuffle-letters.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

fasta-unique-names: fasta-unique-names.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

meme2html: meme2html.pl
	sed -e 's%@WHICHPERL@%$(PERL)%' \
	    -e 's%@PERLMODDIR@%$(perlmoddir)%' $< > $@

mast2html: mast2html.pl
	sed -e 's%@WHICHPERL@%$(PERL)%' \
	    -e 's%@PERLMODDIR@%$(perlmoddir)%' $< > $@ 

make_logodds: make_logodds.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

mailer: mailer.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' \
	    -e 's%@sendmail@%$(SENDMAIL)%' $< > $@ 

transfac2meme: transfac2meme.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

update-plot-usage: update-plot-usage.txt
	sed -e 's%@WHICHPERL@%$(PERL)%' $< > $@

update_mast_databases: update_mast_databases.txt
	sed -e 's%@mail@%$(MAIL)%' $< > $@

mast-server.csh: mast-server.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@MASTPORT@%$(MAST_PORT)%' $< > $@ 

meme-server.csh: meme-server.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@MEMEPORT@%$(MEME_PORT)%' $< > $@ 

mast-client.csh: mast-client.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@HOST_NAME@%$(HOSTNAME)%' \
	    -e 's%@MASTPORT@%$(MAST_PORT)%' $< > $@ 

meme-client.csh: meme-client.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@HOST_NAME@%$(HOSTNAME)%' \
	    -e 's%@MEMEPORT@%$(MEME_PORT)%' $< > $@ 

meme.csh: meme.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' \
	    -e 's%@MPICMD@%$(MPI_CMD)%' $< > $@ 

mast.csh: mast.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' $< > $@ 

roc.csh: roc.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' $< > $@ 

start-server: start-server.txt
	sed -e 's%@MEMEDIR@%$(MEME_DIRECTORY)%' $< > $@ 

CLEANFILES = \
	start-server \
	2html.pm \
	cat_max \
	compare_dates \
	fasta-get-markov \
	fasta-make-index \
	fasta-shuffle-letters \
	fasta-unique-names \
	meme2html \
	mast2html \
	make_logodds \
	mailer \
	transfac2meme \
	update-plot-usage \
	update_mast_databases \
	meme-client.csh \
	mast-client.csh \
	meme-server.csh \
	mast-server.csh \
	meme.csh \
	mast.csh \
	roc.csh

EXTRA_DIST = \
	start-server.txt \
	2html.txt \
	cat_max.txt \
	compare_dates.txt \
	download \
	fasta-get-markov.txt \
	fasta-make-index.txt \
	fasta-shuffle-letters.txt \
	fasta-unique-names.txt \
	lrun \
	meme2html.pl \
	mast2html.pl \
	make_logodds.txt \
	mailer.txt \
	plot-usage \
	roc.txt \
	rocket \
	runtests \
	sd \
	usage-reports \
	plotgen \
	texit \
	transfac2meme.txt \
	update-plot-usage.txt \
	update_mast_databases.txt \
	update_meme_tests  \
        meme-server.txt \
        mast-server.txt \
        meme-client.txt \
        mast-client.txt \
	meme.txt \
	mast.txt
