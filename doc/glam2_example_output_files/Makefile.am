## $Id$
##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

# We just want to copy files from the website MEME examples directory
GLAM2_EXAMPLES = \
  ../../website/examples/glam2_example_output_files/glam2.html \
  ../../website/examples/glam2_example_output_files/glam2.txt \
  ../../website/examples/glam2_example_output_files/logo10.eps \
  ../../website/examples/glam2_example_output_files/logo10.png \
  ../../website/examples/glam2_example_output_files/logo1.eps \
  ../../website/examples/glam2_example_output_files/logo1.png \
  ../../website/examples/glam2_example_output_files/logo2.eps \
  ../../website/examples/glam2_example_output_files/logo2.png \
  ../../website/examples/glam2_example_output_files/logo3.eps \
  ../../website/examples/glam2_example_output_files/logo3.png \
  ../../website/examples/glam2_example_output_files/logo4.eps \
  ../../website/examples/glam2_example_output_files/logo4.png \
  ../../website/examples/glam2_example_output_files/logo5.eps \
  ../../website/examples/glam2_example_output_files/logo5.png \
  ../../website/examples/glam2_example_output_files/logo6.eps \
  ../../website/examples/glam2_example_output_files/logo6.png \
  ../../website/examples/glam2_example_output_files/logo7.eps \
  ../../website/examples/glam2_example_output_files/logo7.png \
  ../../website/examples/glam2_example_output_files/logo8.eps \
  ../../website/examples/glam2_example_output_files/logo8.png \
  ../../website/examples/glam2_example_output_files/logo9.eps \
  ../../website/examples/glam2_example_output_files/logo9.png \
  ../../website/examples/glam2_example_output_files/logo_ssc10.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc10.png \
  ../../website/examples/glam2_example_output_files/logo_ssc1.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc1.png \
  ../../website/examples/glam2_example_output_files/logo_ssc2.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc2.png \
  ../../website/examples/glam2_example_output_files/logo_ssc3.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc3.png \
  ../../website/examples/glam2_example_output_files/logo_ssc4.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc4.png \
  ../../website/examples/glam2_example_output_files/logo_ssc5.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc5.png \
  ../../website/examples/glam2_example_output_files/logo_ssc6.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc6.png \
  ../../website/examples/glam2_example_output_files/logo_ssc7.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc7.png \
  ../../website/examples/glam2_example_output_files/logo_ssc8.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc8.png \
  ../../website/examples/glam2_example_output_files/logo_ssc9.eps \
  ../../website/examples/glam2_example_output_files/logo_ssc9.png 

if WEBSITE
GLAM2_EXAMPLE_DIR = $(WEBDIR)/doc/glam2_example_output_files
else
GLAM2_EXAMPLE_DIR = $(prefix)/doc/glam2_example_output_files
endif

glam2exampledir = $(GLAM2_EXAMPLE_DIR)
glam2example_DATA = $(GLAM2_EXAMPLES)

EXTRA_DIST = $(GLAM2_EXAMPLES)
