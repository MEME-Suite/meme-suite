#!/usr/bin/perl

use strict;
use warnings;

use Getopt::Long;
use Pod::Usage;


=head1 SYNOPSIS

create_examples [options]

  Options:
    -tar              generates examples.tgz for uploading
    -help             displays this help message.
=cut

my $tar = 0; #FALSE
my $help = 0; #FALSE

GetOptions("tar" => \$tar, "help|?" => \$help) or pod2usage(2);



sub create_examples {
  #
  # centrimo -local -ethresh 1 mm9_tss_500bp_sampled.fa some_vertebrates.meme
  # dreme -png -p sample-dna-Klf1.fa
  # fimo --oc fimo_example_output_files ../../../tests/common/crp0.meme.html ../../../tests/common/crp0.fasta
  # glam2 -Q -O . -M -A 'meme@nbcr.net' -X '' -z 2 -a 2 -b 50 -w 20 -r 10 -n 2000 -D 0.1 -E 2 -I 0.02 -J 1 p sequences
  # glam2scan -n 25 p aln /home/tbailey/trunk/INSTALLED/db/fasta_databases/c_elegans.aa
  # mast meme.adh.zoops adh.s
  # mcast crp0.meme.html crp0.s
  # meme-chip -db JASPAR_CORE_2009.meme sample-dna-Klf1.fa
  # meme crp0.s -dna -mod zoops -nmotifs 3 -revcomp
  # spamo  -png sample-dna-Klf1.fa dreme-Klf1.meme JASPAR_CORE_2009.meme
  # tomtom -min-overlap 5 -mi 1 -dist pearson -evalue -thresh 10 -no-ssc STRGGTCAN.meme JASPAR_CORE_2009.meme
  #
}

sub tar_upload_examples {

}
