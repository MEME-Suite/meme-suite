#!/usr/bin/env python
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 9 MAY 2006

import fileinput, math, os, pickle, random, sys, string
import sequence, seq_utility

def main():
    # set defaults
    seed = 1
    max_stratum = 3
    cols = "all"

    # Get the desired number of strata:
    usage = """
USAGE: %s [<strata> <stra>] [-s <s>]

\t[-strata <stra>]   Number of strata to use when sampling from the JASPAR
\t                   data (default %d)
\t[-s <s>]           Seed to python random-number generator (default %d)
\t[-cols small|large|all] The JASPAR motifs from which the population of
\t                   columns are obtained; Columns will be sampled from
\t                   this population (default all)
\t[-h]               Print usage message

\tGenerates a motif by sampling from the set of columns in the JASPAR core
\tdatabase.

\tThe complete set of JASPAR motif columns, sorted according to IC, must
\tbe present in the same directory as this script, as a file containing a
\tpickled python list, in the appropriate format. This file is produced
\twhen "process_jaspar.py" is executed, and is named either
\t"IC_Cols_PICKLED_allMotifs", "IC_Cols_PICKLED_less8Motifs", or
\t"IC_Cols_PICKLED_greater12Motifs", depending on the value of the cols
\tswitch.

\tThat list of sorted motif columns is divided evenly into <stra> strata.
\tThe user must specify a series of integers as a single line, on
\tstandard input. These integers specify each stratum from which the
\tcorresponding motif column will be chosen. Hence they must lie between 1
\tand <stra>.

\tFor example:
\techo "1 1 2 2 3 3" | gen_jaspar_pwm.py -strata 3
\tyields a pwm with six columns, where the first two columns have low IC,
\tthe second two medium IC, and the final two high IC.

\tThe pwm is output with one column per line, with each column of length
\tfour.
""" % (sys.argv[0], max_stratum, seed)

    # parse command line
    tok_idx=1
    while tok_idx < len(sys.argv):
        arg = sys.argv[tok_idx]
        if (arg == "-s"):
	    tok_idx += 1
	    try: seed = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-strata"):
            tok_idx += 1
	    try: max_stratum = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
            if (not (max_stratum >= 1)):
                print >> sys.stderr, "stra value must be >= 1."
                sys.exit(1)
        elif (arg == "-cols"):
            tok_idx += 1
            cols = sys.argv[tok_idx]
        elif (arg == "-h"):
            print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	tok_idx += 1

    # Set the JASPAR columns file to be sampled from:
    cols_filename = None
    if (cols == "all"):
        cols_filename = 'IC_Cols_PICKLED_allMotifs'
    elif (cols == "small"):
        cols_filename = 'IC_Cols_PICKLED_less8Motifs'
    elif (cols == "large"):
        cols_filename = 'IC_Cols_PICKLED_greater12Motifs'
    else:
        print >> sys.stderr, "Invalid columns file specified: ", cols
        sys.exit(1)

    # Process the requested stratum indeces for the motif columns, from
    # standard input:
    col_strata = []
    input_line = sys.stdin.readline()
    try:
        col_strata = map(lambda x: int(x), input_line.split())
    except ValueError, e:
        print >> sys.stderr, "Invalid stratum value: ", max_stratum
        sys.exit(1)
    for stratum in col_strata:
        if ((stratum <= 0) or (stratum > max_stratum)):
            print >> sys.stderr, "Stratum values must be (<= stra) and " +\
            " (>= 1)"
            sys.exit(1)

    # Initialise python random number sequence:
    random.seed(seed)

    # TRACE:
    #print "INITIALISING RANDOM NUMBERS: ", seed, ". ALSO, max_stratum = ", \
    #      max_stratum

    # First line of stdin was read. There should be no more lines:
    # FIXME: NOT SURE HOW TO CHECK THIS USING PYTHON FILE OBJECT INTERFACE...

    # Retrieve all the JASPAR (IC, column) tuples from the pickled file:
    script_loc = sys.argv[0]
    last_slash = script_loc.rfind("/");
    script_dir = script_loc[:last_slash + 1]
    tuples = pickle.load(open(script_dir + cols_filename))

    # Split the tuples into the requested number of strata, and then
    # sample from each of the col_strata that were specified on stdin...

    # Produce a list of strata to sample columns from, by splitting the tuples
    # appropriately...
    strata = []

    # Each stratum will have floor(n/k) IC/column entries, where n = the
    # total number of IC/column entries, and k = the number of strata (ie.
    # max_stratrum).
    # In addition the first x strata will have a single additional element,
    # where x = n % k:
    min_stratum_size = int(math.floor(len(tuples)/float(max_stratum)))
    n_larger_strata = len(tuples) % max_stratum

    # The index of the column with the lowest IC for the current stratum:
    curr_min_col = 0

    # The index of the column with the highest IC for the current stratum:
    curr_max_col = min_stratum_size - 1
    if (n_larger_strata > 0):
        curr_max_col = curr_max_col + 1
    for stratum_idx in range(max_stratum):
        curr_stratum = tuples[curr_min_col:(curr_max_col + 1)]
        strata.append(curr_stratum)

        # Prepare min and max idxs for next stratum:
        curr_min_col = curr_max_col + 1
        curr_max_col = curr_max_col + min_stratum_size
        if (stratum_idx < (n_larger_strata - 1)):
            curr_max_col = curr_max_col + 1

    # TRACE:
    #for stratum in strata:
    #    print "STRATUM: "
    #    for elem in stratum:
    #        print "   ", elem

    # For each stratum index chosen by the user, randomly choose
    # a column from the available columns in that stratum, and add it
    # to the output matrix:
    output_matrix = []
    for strata_choice in col_strata:
        col = random.choice(strata[strata_choice - 1])
        output_matrix.append(col[1])
        print >> sys.stderr, "IC of column from stratum ", strata_choice, \
              " = ", col[0]

        # FIXME: TEMPORARY:
        # Print mean IC of that stratum:
        stratum_ICs = map(lambda x: x[0], strata[strata_choice - 1])
        sum_ICs = reduce(lambda x, y: x + y, stratum_ICs)
        mean_IC = sum_ICs/float(len(stratum_ICs))
        print >> sys.stderr, "Mean IC of stratum ", strata_choice, " = ", \
              mean_IC


    # Output the resulting matrix, one matrix column per line:
    for col in output_matrix:
        # Each JASPAR column contains four probabilities:
        print >> sys.stdout, col[0], col[1], col[2], col[3]
main()


