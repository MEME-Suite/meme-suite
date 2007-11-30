#!/usr/bin/env python
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 2 JUNE 2006

import fileinput, sys
import bfile_parser, markov_model, seq_utility, sequence

def main():
    sites_file = None
    bfile_name = None
    alph = sequence.dnachar
    
    usage = """
USAGE: %s <sites_filename> [<nuc_freqs_filename>]

    Calculate the IC of the fasta-formatted alignment specified in the first
    file (<sites_filename>). Use uniform background frequencies in the
    calculation by default. If two files are specified, then parse the
    second file using the bfile format. The bfile must be order zero, as
    only the zero-order model is required when calculating IC.
""" % (sys.argv[0])

    if (len(sys.argv) == 3):
        sites_file = fileinput.input(sys.argv[1])
        bfile_name = sys.argv[2]
    else:
        try:
            sites_file = fileinput.input(sys.argv[1])
        except IndexError, e:
            print >> sys.stderr, usage
            sys.exit(1)

    aligned_sites = []
    for line in sites_file:
        if (line[0] != ">"):
            aligned_sites.append(line[:(len(line) - 1)])

    total_seqs = []

    # If a bfile was specified, then parse it. Otherwise, construct
    # a markov model corresponding to uniform letter probabilities...
    m_model = None
    if (bfile_name != None):
        parser = bfile_parser.Bfile_parser(0, alph)
        try:
            bfile_handle = fileinput.input(bfile_name)
            m_model = parser.parse_bfile(bfile_handle)
            bfile_handle.close()
        except IOError, e:
            print >> sys.stderr, "IOError when reading bfile: ", e
            sys.exit(1)
        except SyntaxWarning, e:
            print >> sys.stderr, "Error in bfile: ", e
            sys.exit(1)
    else:
        m_model = markov_model.make_uniform_model(alph)
    zero_order = m_model.get_markov_model(0)
    back_freqs = []
    for lett in alph:
        back_freqs.append(zero_order.get_seq_prob(lett))

    # FIXME TMP:
    #print "BACKGROUND FREQUENCIES USED: ", back_freqs

    count_matrix = seq_utility.get_alignment_counts(aligned_sites, alph)
    freq_matrix = seq_utility.convert_to_freq(count_matrix)

    #print "COUNT MATRIX:"
    #for line in count_matrix:
    #    print line
    #print "FREQUENCY MATRIX:"
    #for line in freq_matrix:
    #    print line
    

    # Calculate IC of the sequence alignment:
    total_IC = 0
    for col in freq_matrix:
        col_ic = seq_utility.calc_IC(col, back_freqs=back_freqs) #[0.25]*4)
        total_IC += col_ic

    print total_IC
    
main()


