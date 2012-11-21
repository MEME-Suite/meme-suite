##
## Process this file with automake to produce Makefile.in
##

##############################################
# some examples are also used in tests: check
# scripts/metatest.pl.in before changing

AUTOMAKE_OPTIONS = no-dependencies


SUBDIRS = \
  compute_prior_dist_example_output_files \
  sample_opal_scripts

EXAMPLES = \
  At.fa \
  sample-kabat.seq \
  sample-glam2-aln.dna \
  sample-glam2-aln.protein \
  sample-dna-Klf1.fa \
  sample-dna-motif.meme-io \
  sample-protein-motif.meme-io

EXAMPLES_TAR = \
  centrimo_example_output_files.tgz \
  dreme_example_output_files.tgz \
  fimo_example_output_files.tgz \
  glam2_example_output_files.tgz \
  glam2scan_example_output_files.tgz \
  mast_example_output_files.tgz \
  mcast_example_output_files.tgz \
  meme_example_output_files.tgz \
  memechip_example_output_files.tgz \
  spamo_example_output_files.tgz \
  tomtom_example_output_files.tgz 

if WEBSITE
exdir = $(WEBDIR)/examples
other_exdir = $(WEBDIR)/doc/examples
else
exdir = $(prefix)/doc/examples
other_exdir = $(exdir)
endif

ex_DATA = $(EXAMPLES)

install-data-hook:
	tar xzvf centrimo_example_output_files.tgz -C $(other_exdir)
	tar xzvf dreme_example_output_files.tgz -C $(other_exdir)
	tar xzvf fimo_example_output_files.tgz -C $(other_exdir)
	tar xzvf glam2_example_output_files.tgz -C $(other_exdir)
	tar xzvf glam2scan_example_output_files.tgz -C $(other_exdir)
	tar xzvf mast_example_output_files.tgz -C $(other_exdir)
	tar xzvf mcast_example_output_files.tgz -C $(other_exdir)
	tar xzvf meme_example_output_files.tgz -C $(other_exdir)
	tar xzvf memechip_example_output_files.tgz -C $(other_exdir)
	tar xzvf spamo_example_output_files.tgz -C $(other_exdir)
	tar xzvf tomtom_example_output_files.tgz -C $(other_exdir)

EXTRA_DIST = $(EXAMPLES) $(EXAMPLES_TAR)
