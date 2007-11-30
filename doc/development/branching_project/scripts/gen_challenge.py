#!/usr/bin/env python2
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 18 APR 2006

import sys
import string
import sequence
import make_signals
import random

def main():
    # set defaults
    chall_prob = "FM"
    seed = 1
    n = 20

    l = 600
    offset = None
    c1 = None
    c2 = None
    w1 = 15
    # Default is for 4 positions out of every 15 to be chosen from the
    # nucleotides complementing those defining the motif at the given position:
    p = 1 - (4.0/15)
    revcomp = 0
    direction = None

    # get command line arguments
    usage = """
USAGE: %s [options]

\t[-chall_prob FM|VM|VM2] the type of challenge problem (default %s)
\t[-s <s>]      random seed (default %d)
\t[-n <n>]      number of sequences (default: %d)
\t[-l <seqlen>] total length of sequence including motif (default: %d)
\t[-o <offset>] position of motif in sequence, counting from 0
\t              (default: random offsets)
\t[-c1 <c1>]    sequence describing the motif. Consensus if chall_prob
\t              = FM|VM
\t[-c1b <c1b>]  second sequence describing the motif. Only used if
\t              chall_prob = VM2.
\t[-p <p>]      proportion of nucleotides (in each planted site) that are
\t              chosen from the sequence(s) describing the motif.
\t              (default: %f)
\t[-w1 <w1>]    width of "random motif 1" if -c1 not given (default: %d)
\t[-revcomp]    add motifs to both positive and negative 
\t              strands (default positive strand only)
\t[-h]          print usage message

\tCreates a set of random DNA strings with the format:
\t      <sp> [<motif 1>] <sp>
\twhere
\t      <sp>
\tis a 'spacer' sequence of length sp generated according to the
\tbackground model, and (optional) '<motif 1>' is an instance of a motif
\tdescribed by the sequences c1 and c1b. The set of strings are produced
\taccording to a "challenge problem", FM, VM, or VM2.

\tIf -c1 is not specified, -w1 will cause random DNA with length '<w1>'
\tto be inserted where the motif instance would go.

\tIf -revcomp is specified, motif instances are either
\ton the positive or negative DNA strand with
\tequal probability.

""" % (sys.argv[0], chall_prob, seed, n, l, p, w1)

    # no arguments: print usage
    if len(sys.argv) == 1:
        print >> sys.stderr, usage; sys.exit(1)

    # parse command line
    i=1
    while i < len(sys.argv):
	arg = sys.argv[i]
        if (arg == "-chall_prob"):
            i += 1
            try: chall_prob = sys.argv[i]
            except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-s"):
	    i += 1
	    try: seed = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-revcomp"):
	    revcomp = 1
        elif (arg == "-n"):
	    i += 1
	    try: n = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-l"):
            i += 1
            try: l = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-o"):
            i += 1
            try: offset = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-c1"):
            i += 1
            try: c1 = sys.argv[i]
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-c1b"):
            i += 1
            try: c1b = sys.argv[i]
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-p"):
            i += 1
            try: p = float(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-w1"):
            i += 1
            try: w1 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-h"):
            print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-d"):
            try: debug = 1
	    except: print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	i += 1

    mot_width = w1
    if (c1 != None):
        mot_width = len(c1)

    # check that required arguments are given
    if (n == None):
    	print >> sys.stderr, usage; sys.exit(1)

    # check that input is valid...
    if (not((chall_prob == "FM") or (chall_prob == "VM") or \
            (chall_prob == "VM2"))):
        print >> sys.stderr, "Invalid chall_prob: " + chall_prob; sys.exit(1)

    if ((offset != None) and ((offset < 0) or (offset > (l - mot_width)))):
        print >> sys.stderr, "Invalid offset: ", offset
        sys.exit(1)

    if (mot_width > l):
        print >> sys.stderr, "Invalid motif width and l combination. ", \
              "width = ", mot_width, " l = ", l
        sys.exit(1)

    # initialize the random number generator
    random.seed(seed)

    # create sequences in the format 
    #	<spacer 1> <motif 1> <spacer 2> <motif 2 || random motif> <spacer 3>

    # create an array for synthetic sequences
    seq_list = []

    # calculate the length of the sequence excluding the motif:
    seq_len = l - mot_width

    # make the sequences, without the signals/sites planted:
    for i in range(n):
      seq = make_signals.makeSeq(seq_len)
      name = 'seq_' + str(i)
      seq_list.append(sequence.Seq(name, seq))

    # create an array of signals to insert into the sequences
    motif1 = []

    if (revcomp == 1):
      # assign a strand to each sequence
      direction = []
      for i in range(n):
        rev = random.randint(1,2)
        if (rev == 1):
          direction.append('+')
        else:
          direction.append('-')

    # create mutated motif 1 signals
    if (c1 == None):
        for i in range(n):
            signal = make_signals.Signal(make_signals.makeSeq(w1), 0)
            motif1.append(signal)
    else:
        signal_len = len(c1)
        if (chall_prob == "FM"):
            dist = int(round((1-p)*signal_len))
            motif1 = make_signals.makeSignalsFM(c1, n, dist, dist,
                revcomp=revcomp, direction=direction)
        elif (chall_prob == "VM"):
            motif1 = make_signals.makeSignalsVM(c1, n, p, revcomp=revcomp,
                direction=direction)
        elif (chall_prob == "VM2"):
            motif1 = make_signals.makeSignalsVM2(c1, c1b, n, p,
                revcomp=revcomp, direction=direction)

    # insert signals
    for i in range(n):
        # insert motif 1
        curr_seq = make_signals.insertSignal(motif1[i].getSignal(),
            seq_list[i], offset=offset, direction=direction)
        seq_list[i] = curr_seq
   
    # print sequences to std out
    for i in range(n):
        print (">" + seq_list[i].getName())
        print (seq_list[i].getSeq())


main()
