#!/usr/bin/env python2
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 18 APR 2006

import sys
import string
import sequence
import make_signals
import random

dna_char = "ACGT"
def makeSeq2(seq1):
  # inputs:
  # seq1    The (string) sequence to consider when randomly generating this
  #         second sequence.
  #
  # Generates a second sequence, given the first sequence.
  # This second sequence will be the same length as the specified first
  # sequence, and will exhibit a different letter at every position, compared
  # with the first sequence.
  # ASSUMES that the random number has already been initialised.
  seq = ""
  for lett in list(seq1):
    # Choose letter for current column:
    cand_letters = list(dna_char)
    cand_letters.remove(lett)
    curr_lett = random.choice(cand_letters)
    seq += curr_lett
  return seq


def main():
    # set defaults
    seed = 1
    n = 1
    seq_len = 15

    # get command line arguments
    usage = """
USAGE: %s [options]

\t[-s <s>]      seed for python random number generator (default %d)
\t[-n <n>]      number of random sequences to generate (default: %d)
\t[-seq_len <seq_len>] length of each of the sequences to be generated
\t              (default: %d)
\t[-h]          print usage message

\tCreates either a single sequence, or two sequences, of identical length.
\tThese sequence(s) can then be used as a "consensus" representation of a
\tmotif. If two sequences are requested, then the script ensures that at
\tevery position in the "motif", the two sequences differ in their residues.
""" % (sys.argv[0], seed, n, seq_len)

    # parse command line
    i=1
    while i < len(sys.argv):
	arg = sys.argv[i]
        if (arg == "-s"):
	    i += 1
	    try: seed = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-n"):
	    i += 1
	    try: n = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
            if ((n < 1) or (n > 2)):
                print >> sys.stderr, "n must be 1 or 2. It was " + str(n)
                sys.exit(1)
	elif (arg == "-seq_len"):
            i += 1
            try: seq_len = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-h"):
            print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	i += 1
    
    # initialize the random number generator
    random.seed(seed)

    # create an array for synthetic sequences
    seq_list = []

    # Generate the first sequence:
    seq1 = make_signals.makeSeq(seq_len)
    name1 = 'seq_1'
    seq_list.append(sequence.Seq(name1, seq1))

    # Generate the second sequence:
    seq2 = makeSeq2(seq1)
    name2 = 'seq_2'
    seq_list.append(sequence.Seq(name2, seq2))

    # print sequences to std out
    print (">" + seq_list[0].getName())
    print (seq_list[0].getSeq())
    print (">" + seq_list[1].getName())
    print (seq_list[1].getSeq())


main()
