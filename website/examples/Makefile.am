## $Id$
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
## # Revision 1.3  2005/09/15 21:35:28  nadya
## # remove extra trailing slash
## #
## # Revision 1.2  2005/09/14 00:39:52  nadya
## # add mast sample sequences
## #
## # Revision 1.1.1.1  2005/07/25 23:21:55  nadya
## # Importing from meme-3.0.14, and adding configure/make
## #
##

AUTOMAKE_OPTIONS = no-dependencies

if MEME
if WEBSITE
exdir = $(WEBDIR)/examples
ex_DATA = $(EXAMPLES)
install-data-hook: ex_file_dirs
else
install-data-hook:
endif

endif

ex_file_dirs:
	cp -rf glam2_example_output_files $(WEBDIR)/examples
	cp -rf meme_example_output_files $(WEBDIR)/examples

EXAMPLES = \
	At.fa \
	glam2_example_output.html \
	meme_example_output.html \
        sample-kabat.seq \
        sample-glam2-aln.dna \
        sample-glam2-aln.protein \
        sample-motif.dna 

EXTRA_DIST = $(EXAMPLES)
