#!/usr/bin/env python2

import sys
import string
import sequence
import makeSignal
import random

def main():
    # set defaults
    seed = 1
    n = 20
    sp1 = sp2 = sp3 = 0
    c1 = None
    c2 = None
    w1 = 0 
    d1 = 0 
    w2 = 0
    d2 = 0 
    revcomp = 0
    direction = None

    # get command line arguments
    usage = """
USAGE: %s [options]

\t[-s <s>]	random seed (default %d)
\t[-n <n>]	number of sequences (default: %d)
\t[-sp1 <sp>1]	size of spacer preceeding motif 1 (default: %d)
\t[-sp2 <sp2>]	size of spacer between motifs 1 and 2 (default: %d)
\t[-sp3 <sp3>	size of spacer following motif 2 (defalt: %d)
\t[-c1 <c1>]	consensus of motif 1
\t[-d1 <d1>]	number of differences from consensus of 
\t              planted motif 1
\t[-w1 <w1>]	width of "random motif 1" if -c1 not given
\t[-c2 <c2>]	consensus of motif 2
\t[-d2 <d2>]	number of differences from consensus of 
\t              planted motif 2
\t[-w2 <w2>]	width of "random motif 2" if -c2 not given
\t[-revcomp]	add motifs to both positive and negative 
\t		strands (default positive strand only)
\t[-h]		print usage message

\tCreates random DNA strings with the format:
\t	<sp> [<motif 1>] <sp> [<motif 2>] <sp>
\twhere
\t	<sp>
\tis a 'spacer' sequence of length sp generated according to the
\tbackground model, (optional) '<motif 1>' and '<motif 2>' are 
\tmutated versions of their respective consensus sequences 
\t'<c1>' and '<c2>' with exactly '<d1>' and '<d2>' mutations, 
\trespectively.

\tIf -c1 or -c2 is not specified, -w1 or -w2 will
\tcause random DNA with length '<w1>' or '<w2>
\tto be inserted where the respective motif instances would go.

\tIf -revcomp is specified, motif instances are either
\ton the positive or negative DNA strand with
\tequal probability.

""" % (sys.argv[0], n, seed, sp1, sp2, sp3)

    # no arguments: print usage
    if len(sys.argv) == 1:
        print >> sys.stderr, usage; sys.exit(1)

    # parse command line
    i=1
    while i < len(sys.argv):
	arg = sys.argv[i]
        if (arg == "-s"):
	    i += 1
	    try: seed = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-revcomp"):
	    revcomp = 1
        elif (arg == "-n"):
	    i += 1
	    try: n = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-sp1"):
            i += 1
            try: sp1 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-sp2"):
            i += 1
            try: sp2 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-sp3"):
            i += 1
            try: sp3 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-c1"):
            i += 1
            try: c1 = sys.argv[i]
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-d1"):
            i += 1
            try: d1 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-c2"):
            i += 1
            try: c2 = sys.argv[i]
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-d2"):
            i += 1
            try: d2 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-w2"):
            i += 1
            try: w2 = int(sys.argv[i])
	    except: print >> sys.stderr, usage; sys.exit(1)
	elif (arg == "-d"):
            try: debug = 1
	    except: print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	i += 1
    
    # check that required arguments given
    if (n == None):
    	print >> sys.stderr, usage; sys.exit(1)

    # check that input is valid
    if (c1 != None and d1 > len(c1)):
      print >> sys.stderr, "c1 must be less than or equal to d1"; sys.exit(1)
    if (c2 != None and d2 > len(c2)):
        print >> sys.stderr, "c2 must be less than or equal to d2"; sys.exit(1)

    # initialize the random number generator
    random.seed(seed)

    # create sequences in the format 
    #	<spacer 1> <motif 1> <spacer 2> <motif 2 || random motif> <spacer 3>

    # create an array for synthetic sequences
    seq_list = []
    # calculate the length of the sequence (excluding motif)
    seq_len = sp1 + sp2 + sp3
    # calculate the offset for motif1 and motif2
    if (c1 != None):
	len1 = len(c1)
    else:
	len1 = 0
    offsets = [sp1, sp1+len1+sp2]

    # make sequences
    for i in range(n):
      seq = makeSignal.makeSeq(seq_len)
      name = 'seq_' + str(i)
      seq_list.append(sequence.Seq(name, seq))

    # create an array of signals to insert into the sequences
    motif1 = []
    motif2 = []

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
            signal = makeSignal.Signal(makeSignal.makeSeq(w1), 0)
            motif1.append(signal)
    else:
    	motif1 = makeSignal.makeSignals(c1, n, d1, d1, revcomp=revcomp, direction=direction)

    # create mutated motif 2 signals
    if (c2 == None):
        for i in range(n):
            signal = makeSignal.Signal(makeSignal.makeSeq(w2), 0)
            motif2.append(signal)
    else:
        motif2 = makeSignal.makeSignals(c2, n, d2, d2, revcomp=revcomp, direction=direction)

    # insert signals
    for i in range(n):
        # insert motif 1
        seq_list[i] = makeSignal.insertSignal(motif1[i].getSignal(), seq_list[i], offset=offsets[0], direction=direction)
        # insert motif 2
        seq_list[i] = makeSignal.insertSignal(motif2[i].getSignal(), seq_list[i], offset=offsets[1], direction=direction)
   
    # print sequences to std out
    for i in range(n):
        print (">" + seq_list[i].getName())
        print (seq_list[i].getSeq())


main()
