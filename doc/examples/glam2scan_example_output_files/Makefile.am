## $Id: Makefile.am 2599 2008-04-30 08:59:29Z tbailey $
##
## Process this file with automake to produce Makefile.in
##
## # $Log$
##

AUTOMAKE_OPTIONS = no-dependencies

if MEME
EXAMPLES = \
  glam2scan.html 

if WEBSITE
exdir = $(WEBDIR)/doc/examples/glam2scan_example_output_files
else
exdir = $(prefix)/doc/examples/glam2scan_example_output_files
endif

ex_DATA = $(EXAMPLES)
endif

EXTRA_DIST = $(EXAMPLES)
