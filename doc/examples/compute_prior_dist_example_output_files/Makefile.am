##
## Process this file with automake to produce Makefile.in
##

AUTOMAKE_OPTIONS = no-dependencies

EXAMPLES = \
  prior.dist.txt

if WEBSITE
exdir = $(WEBDIR)/doc/examples/compute_prior_dist_example_output_files
else
exdir = $(prefix)/doc/examples/compute_prior_dist_example_output_files
endif

ex_DATA = $(EXAMPLES)

EXTRA_DIST = $(EXAMPLES)
