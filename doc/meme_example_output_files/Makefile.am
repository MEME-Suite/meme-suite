## $Id$
##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

# We just want to copy files from the website MEME examples directory
MEME_EXAMPLES = \
  ../../website/examples/meme_example_output_files/meme.xml \
  ../../website/examples/meme_example_output_files/meme.xsl \
  ../../website/examples/meme_example_output_files/meme.html \
  ../../website/examples/meme_example_output_files/meme.txt \
  ../../website/examples/meme_example_output_files/logo1.png \
  ../../website/examples/meme_example_output_files/logo2.png \
  ../../website/examples/meme_example_output_files/logo3.png \
  ../../website/examples/meme_example_output_files/logo1.eps \
  ../../website/examples/meme_example_output_files/logo2.eps \
  ../../website/examples/meme_example_output_files/logo3.eps \
  ../../website/examples/meme_example_output_files/logo_ssc1.png \
  ../../website/examples/meme_example_output_files/logo_ssc2.png \
  ../../website/examples/meme_example_output_files/logo_ssc3.png \
  ../../website/examples/meme_example_output_files/logo_ssc1.eps \
  ../../website/examples/meme_example_output_files/logo_ssc2.eps \
  ../../website/examples/meme_example_output_files/logo_ssc3.eps 

if WEBSITE
MEME_EXAMPLE_DIR = $(WEBDIR)/doc/meme_example_output_files
else
MEME_EXAMPLE_DIR = $(prefix)/doc/meme_example_output_files
endif

memeexampledir = $(MEME_EXAMPLE_DIR)
memeexample_DATA = $(MEME_EXAMPLES)

EXTRA_DIST = $(MEME_EXAMPLES)
