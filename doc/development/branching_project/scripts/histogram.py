#!/usr/bin/env python
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 9 MAY 2006

import fileinput, sys, string

class hist_bin:
    """A simple class representing a bin in a histogram."""

    def __init__(self, lower, upper, centre):
        self.lower = lower
        self.upper = upper
        self.centre = centre
        self.count = 0

    def print_bin(self):
        print "--------------------"
        print "LOWER: ", self.lower
        print "UPPER: ", self.upper
        print "CENTRE: ", self.centre
        print "####################"

def main():
    # Defaults:
    lower = None # Specified by user or determined from input data
    upper = None # Specified by user or determined from input data
    nbins = None # Must be specified by user

    # Get the name of the input data file:
    usage = """
USAGE: %s [-lower <lower>] [-upper <upper>]
\tGenerate a gnu plot histogram input data file from a set of floating
\tpoint numbers specified on standard input. The numbers must be specified
\texactly one per line.
\t[-lower <lower>]   The lower bound on the histogram range
\t[-upper <upper>]   The upper bound on the histogram range
\t-bins <nbins>      The number of bins to use in the histogram
""" % (sys.argv[0])

    # parse command line
    tok_idx=1
    while tok_idx < len(sys.argv):
	arg = sys.argv[tok_idx]
        if (arg == "-lower"):
	    tok_idx += 1
	    try: lower = float(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-upper"):
	    tok_idx += 1
	    try: upper = float(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-bins"):
	    tok_idx += 1
	    try: nbins = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-h"):
            print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
        tok_idx += 1

    # Check validity of command line args...

    if (lower > upper):
        print >> sys.stderr, "lower must be <= upper"
        sys.exit(1)

    # n_bins must have been specified:
    if (nbins == None):
        print >> sys.stderr, "nbins must be specified"
        sys.exit(1)

    # Read in the data from stdin:
    data = []
    for line in sys.stdin:
        # line must comprise a single floating point number:
        try:
            curr_data = float(line)
            data.append(curr_data)
        except ValueError, e:
            print "Invalid line in input: ", line
            sys.exit(1)

    # Sort the input data:
    data.sort()

    # Get the upper/lower histogram values from the data, if not specified
    # by user:
    if (lower == None):
        lower = data[0]
    elif (lower > data[0]):
        # User-specified range must encompass data:
        print "lower value excludes data values"
    if (upper == None):
        upper = data[len(data) - 1]
    elif (upper < data[len(data) - 1]):
        # User-specified range must encompass data:
        print "upper value excludes data values"

    # Calculate the range of each bin:
    bin_range = (upper-lower)/float(nbins)
    
    # Generate array of the required number of bins:
    bins = []
    curr_bin_lower = lower
    for bin_idx in range(nbins):
        # TRACE:
        #print "EDGE OF BIN: ", curr_bin_lower
        curr_bin_upper = curr_bin_lower + bin_range
        curr_bin_centre = (curr_bin_lower + curr_bin_upper)/2
        curr_bin = hist_bin(curr_bin_lower, curr_bin_upper, curr_bin_centre)
        bins.append(curr_bin)

        # Set the lower bound for the next bin:
        curr_bin_lower = curr_bin_upper

    # Place the data in the appropriate bins:
    # NOTE: CHOSE A SLOW WAY OF DOING THIS; SHOULDN'T MATTER. TO IMPROVE,
    # COULD USE HASHING TO LOCATE CORRECT BIN.
    for datum in data:
        # locate the correct bin...

        # Consider the first bin:
        bin_idx = 0
        curr_bin = bins[bin_idx]
        # Keep considering the next bin until the datum lies under that
        # bin's upper bound:
        while (datum > (curr_bin.upper + 0.00000000001)):
            # TRACE:
            #print "\ndatum: ", datum
            #print "curr_bin.upper: ", curr_bin.upper
            #print "bin_idx: ", bin_idx
            #print "len(bins): ", len(bins)

            bin_idx += 1
            curr_bin = bins[bin_idx]
            assert (datum >= curr_bin.lower)

        # Increment the value in that bin:
        curr_bin.count = curr_bin.count + 1

    # Print bin centres and counts:
    for bin in bins:
        print >> sys.stdout, bin.centre, bin.count

main()
