## $Id: Makefile.am 2599 2008-04-30 08:59:29Z tbailey $
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
##

AUTOMAKE_OPTIONS = no-dependencies

if MEME
EXAMPLES = \
  mast.html 

if WEBSITE
exdir = $(WEBDIR)/examples/mast_example_output_files
else
exdir = $(prefix)/doc/examples/mast_example_output_files
ex_DATA = $(EXAMPLES)
endif

endif

EXTRA_DIST = $(EXAMPLES)
