#!/usr/bin/env python
# AUTHOR: Tom Whitington
# CREATE DATE: 10 AUGUST 2006

from utility import FormatError
import fileinput, optparse, sys
import bfile_parser, markov_model, seq_utility, sequence

def main():
    align_file = None

    alph = sequence.dnachar

    usage = """%prog [options]

    Convert a specified sequence alignment (from stdin) into a count matrix."""

    # Parse the command line arguments:
    parser = optparse.OptionParser(usage=usage)
    parser.add_option("-p", "--protein", action="store_false", dest='use_dna',
                      default=True,
                      help="Protein sequences. DNA is the default.")
    (options, args) = parser.parse_args()

    # Parse the specified alignment from stdin:
    alignment = None
    try:
        alignment = seq_utility.parse_alignment(sys.stdin, alph)
    except FormatError, e:
        print "PROBLEM WITH INPUT:", e
        sys.exit(1)

    for seq in alignment:
        print seq

main()



