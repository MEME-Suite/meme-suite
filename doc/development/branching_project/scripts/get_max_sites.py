#!/usr/bin/env python
# AUTHOR: Tom Whitington
# CREATE DATE: 06 SEPTEMBER 2006

import fileinput, optparse, math, random, string, sys
import bfile_parser, markov_model, pwm, sequence, seq_utility, motif_site

def main():
    # set defaults
    psfm_filename = None
    data_filename = None
    bfile = None
    alph = sequence.dnachar
    width = None
    m_order = 0
    print_pr_err = False
    revcomp = False

    # get command line arguments
    usage = """USAGE: %s <psfm filename> <dataset filename>
\t[-b <bfile>]       Use the background frequencies in this file. Use
\t                   uniform by default
\t[-m_ord <m_order>] The order of the background model. Only used if
\t                   <bfile> was specified. default: 0
\t[-w <width>]       Width of sites in all sequences. CURRENTLY MANDATORY.
\t[-revcomp]         Scan both DNA strands of each sequence for a maximal
\t                   site. Denote negative strand maxima with a "-" in
\t                   front of the number, and count from the 5' end.
\t[-print_pr_err]    Print Pr(Err), Pr(B) and Pr(T) as estimated for this
\t                   dataset. If this switch is used, then the location
\t                   of the true sites must be present in the header line
\t                   of every sequence. Only valid for OOPS datasets.
\t
\tFinds the set of sites in the specified dataset, that maximise some
\tfunction (eg log-odds) that uses the specified psfm as an argument.
\t
\tFIXME: Need to explain input and output file formats.
""" % (sys.argv[0])

    # no arguments: print usage
    if len(sys.argv) == 1:
        print >> sys.stderr, usage; sys.exit(1)

    tok_idx=1
    psfm_filename = sys.argv[tok_idx]
    tok_idx += 1

    # Parse dataset filename from command line:
    if (len(sys.argv) <= tok_idx):
        print >> sys.stderr, "Dataset filename was not supplied."
        sys.exit(1)
    data_filename = sys.argv[tok_idx]
    tok_idx += 1

    # Parse other required options from command line:
    while tok_idx < len(sys.argv):
	arg = sys.argv[tok_idx]
        if (arg == "-b"):
	    tok_idx += 1
            bfile = sys.argv[tok_idx]
        elif (arg == "-w"):
	    tok_idx += 1
            try:
                width = int(sys.argv[tok_idx])
            except TypeError, e:
                print >> sys.stderr, "Invalid width: ", width
        elif (arg == "-m_ord"):
            tok_idx += 1
            try: m_order = int(sys.argv[tok_idx])
            except: print >> sys.stderr, usage; sys.exit(1)
            if (not (m_order >= 0)):
                print >> sys.stderr, "m_order must be >= 0."
                sys.exit(1)
        elif (arg == "-print_pr_err"):
	    print_pr_err = True
        elif (arg == "-revcomp"):
            revcomp = True
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	tok_idx += 1

    # Check that required args have been supplied:
    if (width == None):
        print >> sys.stderr, "Width must be supplied using -w switch."
        sys.exit(1)


    # Read a transposed PWM from specified file, expecting len(alph)
    # entries per row (ie per column of the untransposed matrix).
    matrix = None
    try:
        psfm_file = fileinput.input(psfm_filename)
        matrix = seq_utility.read_prob_matrix(psfm_file, alph)
        psfm_file.close()
    except IOError, e:
        print >> sys.stderr, "IOError while reading PWM file: ", e
        sys.exit(1)
    except SyntaxWarning, e:
        print >> sys.stderr, "Problem with position weight matrix syntax: ", e
        sys.exit(1)
    
    # Generate a PWM as specified by that matrix:
    pw_mat = pwm.PWM(alph, matrix)
        
    # Matrix must be same length as the specified site width:
    if (pw_mat.get_len() != width):
        print >> sys.stderr, "PSFM must be of the specified width."
        sys.exit(1)

    # If a bfile was specified, then parse it. Otherwise, construct
    # a markov model corresponding to uniform letter probabilities...
    m_model = None
    if (bfile != None):
        parser = bfile_parser.Bfile_parser(m_order, alph)
        try:
            bfile_handle = fileinput.input(bfile)
            m_model = parser.parse_bfile(bfile_handle)
            bfile_handle.close()
        except IOError, e:
            print >> sys.stderr, "IOError while reading bfile: ", e
            sys.exit(1)
        except SyntaxWarning, e:
            print >> sys.stderr, "Error in bfile: ", e
            sys.exit(1)
    else:
        m_model = markov_model.make_uniform_model(alph)

    # If Pr(B) etc is to be printed, then total number of such events
    # must be recorded:
    total_B_events = 0
    total_notB_T_events = 0

    # Read the sequence dataset:
    try:
        dataset = sequence.readFastaFile(data_filename)
    except IOError, e:
        print >> sys.stderr, "IOError while reading dataset file: ", e
        sys.exit(1)

    # Scan each sequence for its optimal site...
    for seq in dataset:
        # Find the reverse complement:
        seq_rev = seq_utility.invert_seq(seq.getSeq())
        if (print_pr_err):
            site_location = seq.getInfo().split()[1]
            site_start = site_location.split(",")[0]
            site_width = site_location.split(",")[1]
            true_location = site_start
            # Retrieve true site from + or - strand, as appropriate:
            if (site_start[0] != "-"):
                # True site is on + strand:
                true_loc = int(true_location)
                true_site = seq.getSeq()[true_loc:true_loc+width]
            else:
                # True site is on - strand:
                true_loc = abs(int(true_location))
                true_site = seq_rev[true_loc:true_loc+width]
                
            true_site_score = getSiteScore(true_site, pw_mat, m_model)
            # FIXME: width could also be set from the above info, but currently
            # is not.
        currBestScore = None
        currBestSite = None
        currBestSiteIdx = None
        for site_idx in range(seq.getLen() - width + 1):
            currSite = seq.getSeq()[site_idx:site_idx+width]
            currScore = getSiteScore(currSite, pw_mat, m_model)
            if ((currBestScore == None) or (currScore > currBestScore)):
                currBestScore = currScore
                currBestSite = currSite
                currBestSiteIdx = str(site_idx)
        # Scan reverse complement as well, if requested:
        if (revcomp):
            neg_strand = seq_utility.invert_seq(seq.getSeq())
            for neg_idx in range(seq.getLen() - width + 1):
                currSite = neg_strand[neg_idx:neg_idx+width]
                currScore = getSiteScore(currSite, pw_mat, m_model)
                if (currScore > currBestScore):
                    currBestScore = currScore
                    currBestSite = currSite
                    # minus indicates neg strand:
                    currBestSiteIdx = "-"+str(neg_idx)

        # If Pr(B) etc is requested, then update the number of such events:
        if (print_pr_err):
            if (currBestSiteIdx != true_location):
                if (currBestScore == true_site_score):
                    total_notB_T_events += 1
                else:
                    assert (currBestScore > true_site_score)
                    total_B_events += 1
        
        # Print the best site found for the current sequence:
        print seq.getName(), currBestSiteIdx, width

    # Print estimated Pr(B) etc if requested:
    if (print_pr_err):
        #print "No. B events =", total_B_events
        #print "No. (^B,T) events =", total_notB_T_events

        print "# Pr(B) estimate =", float(total_B_events)/len(dataset)
        print "# Pr(^B,T+) estimate =", float(total_notB_T_events)/len(dataset)
        print "# Pr(Err) estimate =", \
              (float(total_notB_T_events)/2 + total_B_events)/len(dataset)

# Returns log-odds of the specified site under the specified pwm and bg freqs:
def getSiteScore(site, pwm, back):
    # Calculate probability given the pwm:
    pwm_prob = pwm.get_prob(site)

    # Calculate probability under background model:
    back_prob = back.get_seq_prob(site)

    # FIXME: This process is not ideal. Probably should use pseudo-counts.
    # Deal with zero-probability cases specifically:
    assert(back_prob > 0) # Currently program doesn't deal with zero bg probs
    if (pwm_prob == 0):
        return -1e100 # Very large negative number representing -infinity

    # Get odds:
    odds = float(pwm_prob)/back_prob

    # Return log-odds:
    return math.log(odds)

main()
