#!/usr/bin/env python
# AUTHOR: Tom Whitington
# CREATE DATE: 18 APR 2006

import fileinput, math, random, string, sys
import bfile_parser, markov_model, pwm, sequence, seq_utility, motif_site


# Local helper function.
# Returns true if |curr_pos - new_pos| < width for any pos in pos_list:
def site_overlaps(new_pos, pos_list, width):
    for curr_pos in pos_list:
        if (abs(curr_pos - new_pos) < width):
            return True
    return False


def main():
    # set defaults
    seed = 1
    n = 20
    p_sites = 1 # Proportion of sequences containing a signal, where a
                # signal consists of 1 or more sites. Equal to 1 if
                # sequence model is oops.
    max_sites = 1 # Maximum number of sites per "signal-containing" sequence.
                # equal to 1 if sequence model is oops or zoops.
    seqlen = 600
    seq_model = "oops"
    seq_type = "dna"
    alph = sequence.dnachar
    offset = None  # Default is random; indicated by "None".
    revcomp = False
    direction = None
    bfile = None
    m_order = 0
    ic_only = False

    # get command line arguments
    usage = """
USAGE: %s [-n <n>] [-l <l>] [-dna|-protein] [-oops | -zoops <p> ]
                       [-b <bfile>] [-o <off>]

\t[-s <s>]           Seed to python random-number generator (default %d)
\t[-n <n>]           Number of sequences (default: %d)
\t[-dna|-protein]    The sequence alphabet; must match the <bfile> and the
\t                   PWM read
\t[-oops|zoops <p>|tcm <p> <q>]  If oops, then plant one motif instance
\t                   per sequence. If zoops, plant an instance in each of
\t                   the first <n>*<p> sequences, rounded up.
\t                   If tcm, then plant motifs in the first <n>*<p>
\t                   sequences, with between 1 and <q> instances per
\t                   sequence as determined by a uniform random variable.
\t                   The sites in a signal-containing sequence will be
\t                   located with a uniform distribution across the
\t                   entire sequence, although they are not allowed to
\t                   overlap.
\t[-l <seqlen>]      Each sequence is <seqlen> characters long including
\t                   the motif instance, if any. default: %d
\t[-b <bfile>]       Generate sequences using Markov distribution defined
\t                   by this fasta_get_markov formatted file; default:
\t                   uniform
\t[-m_ord <m_order>] The order of the background model. Only used if
\t                   <bfile> was specified. default: 0
\t[-o <offset>]      Plant instances at this position in sequences; This
\t                   is the number of letters preceeding the site. Valid
\t                   only for the oops and zoops sequence models
\t                   default: random positions
\t[-ic_only]         Print the IC of each column in the final alignment of
\t                   planted sites. Also, print the IC of the three
\t                   background sequence columns to either side of the
\t                   planted sites.
\t[-revcomp]         Sites may be located on the + or - strand of the
\t                   sequences.
\t                   Default: Consider + strand only. Currently not
\t                   compatible with the -o option.
\t[-h]               Print usage message

                 
\tReads a PWM from standard input and creates <n> sequences each of length
\t<seqlen> containing motif instances sampled from the distribution
\tdefined by the PWM. The instances are planted in sequences generated
\tfrom the Markov model defined by <bfile>.

\tInstead of specifying the actual PWM, the user must specify its
\ttranspose. ie each column of the PWM is specified as a line on stdin.
\tThe PWM must have the following format:

\t<column_1>
\t<column_2>
\t...
\t<column_w>

\tHere, <column_i> specifies the letter probabilities for the ith column
\tof the PWM. <column_i> must have exactly one entry for each letter of
\tthe alphabet (dna or protein), and the probabilities must be given
\tin alphabetical order of the letters they correspond to.

\tIn summary, the program does the following:
\t1) Reads in a rotated PWM specifying w columns.
\t2) Generates <n> random background sequences.
\t3) Samples from the distribution defined by the PWM to create a motif
\t   instance. Does this <n>*<p> times to produce <n>*<p> separate motif
\t   occurances.
\t4) Plants a single motif occurance in each of the first <n>*<p> random
\t   background sequences.

""" % (sys.argv[0], seed, n, seqlen)

    # no arguments: print usage
    if len(sys.argv) == 1:
        print >> sys.stderr, usage; sys.exit(1)

    # parse command line
    tok_idx=1
    while tok_idx < len(sys.argv):
	arg = sys.argv[tok_idx]
        if (arg == "-s"):
	    tok_idx += 1
	    try: seed = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
        elif (arg == "-n"):
	    tok_idx += 1
	    try: n = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
            # n must be >= 1:
            if (not (n >= 1)):
                print >> sys.stderr, "n must be >= 1."
                sys.exit(1)
        elif (arg == "-l"):
	    tok_idx += 1
	    try: seqlen = int(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1) 
            # l must be >= 1:
            if (not (seqlen >= 1)):
                print >> sys.stderr, "seqlen must be >= 1."
                sys.exit(1)
        elif (arg == "-o"):
	    tok_idx += 1
	    try: offset = int(sys.argv[tok_idx]);
	    except: print >> sys.stderr, usage; sys.exit(1)
            # -o must be >= 0:
            if (not (offset >= 0)):
                print >> sys.stderr, "offset must be >= 0."
                sys.exit(1)
        elif (arg == "-dna"):
	    seq_type = "dna"
        elif (arg == "-protein"):
	    seq_type = "protein"
        elif (arg == "-oops"):
	    seq_model = "oops"
            p_sites = 1 # oops is exactly equivelant to zoops with p = 1
        elif (arg == "-zoops"):
	    tok_idx += 1
            seq_model = "zoops"
	    try: p_sites = float(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
            # p_sites must be in [0,1]:
            if (not ((0 <= p_sites) and (p_sites <= 1))):
                print >> sys.stderr, "p must be in [0,1]"
                sys.exit(1)
        elif (arg == "-tcm"):
	    tok_idx += 1
            seq_model = "tcm"

            # Get <p>:
	    try: p_sites = float(sys.argv[tok_idx])
	    except: print >> sys.stderr, usage; sys.exit(1)
            # p_sites must be in [0,1]:
            if (not ((0 <= p_sites) and (p_sites <= 1))):
                print >> sys.stderr, "p must be in [0,1]"
                sys.exit(1)
	    tok_idx += 1

            # Get <q>:
            try: max_sites = int(sys.argv[tok_idx])
            except: print >> sys.stderr, usage; sys.exit(1)
            # max_sites must be >= 1:
            if (max_sites < 1):
                print >> sys.stderr, "q must be >= 1"
                sys.exit(1)

        elif (arg == "-b"):
	    tok_idx += 1
            bfile = sys.argv[tok_idx]
        elif (arg == "-m_ord"):
            tok_idx += 1
            try: m_order = int(sys.argv[tok_idx])
            except: print >> sys.stderr, usage; sys.exit(1)
            if (not (m_order >= 0)):
                print >> sys.stderr, "m_order must be >= 0."
                sys.exit(1)
        elif (arg == "-ic_only"):
            ic_only = True
        elif (arg == "-revcomp"):
            revcomp = True
        elif (arg == "-h"):
            print >> sys.stderr, usage; sys.exit(1)
	else:
	    print >> sys.stderr, "Unknown command line argument: " + arg
	    sys.exit(1)
	tok_idx += 1


    # Check compatibility of command-line parameters...
    if (revcomp == True):
        if (offset != None):
            print >> sys.stderr, \
            "Currently, offset cannot be specified if revcomp is requested."
            sys.exit(1)
        if (seq_type == "protein"):
            print >> sys.stderr, \
            "Reverse compliment only applies to dna sequences."
            sys.exit(1)

    if ((offset != None) and (seq_model == "tcm")):
        print >> sys.stderr, "offset cannot be specified for tcm model."
        sys.exit(1)

    # Set the alphabet to be used during sequence generation:
    if (seq_type == "dna"):
        alph = sequence.dnachar
    else:
        assert (seq_type == "protein")
        alph = sequence.protchar

    # initialize the random number generator
    random.seed(seed)


    # Create the <n> sequences...

    # Will store the sequences in a list:
    seq_list = []


    # Read a transposed PWM from standard input, expecting len(alph)
    # entries per row (ie per column of the untransposed matrix).
    matrix = None
    try:
        matrix = seq_utility.read_prob_matrix(sys.stdin, alph)
        sys.stdin.close()
    except SyntaxWarning, e:
        print >> sys.stderr, "Problem with position weight matrix syntax: ", e
        sys.exit(1)
    except IOError, e:
        print >> sys.stderr, "IOError when reading PWM: ", e
        sys.exit(1)
    
    # Generate a PWM as specified by that matrix:
    pw_mat = pwm.PWM(alph, matrix)

    # Check compatibility of command-line parameters compared with the matrix:

    # Sequence length must be >= length of motif:
    if (seqlen < pw_mat.get_len()):
        print >> sys.stderr, "seqlen must be greater than length of motif."
        sys.exit(1)
    
    # Offset must be <= (sequence-length - motif length):
    if (offset > (seqlen - pw_mat.get_len())):
        print >> sys.stderr, "offset must be less than (seqlen - motif length)."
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
            print >> sys.stderr, "IOError when reading bfile: ", e
            sys.exit(1)
        except SyntaxWarning, e:
            print >> sys.stderr, "Error in bfile: ", e
            sys.exit(1)

    else:
        m_model = markov_model.make_uniform_model(alph)


    # Make the background sequences (ie sequences sampled according to markov
    # model, with no sites implanted):
    for seq_num in range(n):
        seq = m_model.make_sequence(seqlen)
        name = 'seq_' + str(seq_num)
        seq_list.append(sequence.Seq(name, seq))


    # Now, place sites throughout the dataset. This consists of three steps:
    # 1) Choose where the sites will go, considering the sequence model
    # 2) Generate the sequences for the sites
    # 3) Edit the background sequences, implanting the sites

    # The array of sites to be implanted in the background sequences:
    sites = []


    # 1) Choose the locations for the sites to be planted...

    # Calculate number of signal-containing sequences. Equal to nseqs if
    # oops sequence model is used:
    n_sig_seqs = int(math.ceil(n * p_sites))

    # For each signal-containing sequences, generate a set of site locations:
    for seq_idx in range(n_sig_seqs):
        # Decide how many sites to generate for the current signal-containing
        # sequence. Equal to 1 if sequence model is oops or zoops. Only use
        # random number generation if seqmodel is tcm; that way the output
        # from gen_from_pwm.py should be identical as before, when oops or
        # zoops is the sequence model:
        if (seq_model == "tcm"):
            n_sites = random.randint(1, max_sites)
        else:
            n_sites = 1

        # A list of site positions previously chosen for the current sequence:
        prev_positions = []

        # For each of those sites, choose a position:
        for site_idx in range(n_sites):
            curr_site = motif_site.Site()
            curr_site.set_seq_idx(seq_idx)
            nuc_idx = None
            if (offset == None):
                # Keep randomly trying positions until a non-overlapping
                # position is found:
                pos_found = False
                while (pos_found == False):
                    # FIXME: In theory, an infinite loop might arise if
                    # n_sites is big enough relative to the sequence size.
                    # User input should be filtered to ensure this cannot
                    # happen.
                    nuc_idx = random.randint(0, (seqlen - pw_mat.get_len()))

                    if (not site_overlaps( \
                        nuc_idx, prev_positions, pw_mat.get_len())):
                        # Current position is OK:
                        prev_positions.append(nuc_idx)
                        curr_site.set_nuc_idx(nuc_idx)
                        pos_found = True

                # If revcomp is considered, then specify the negative strand
                # with a probability of 0.5:
                if (revcomp):
                    pos_strand = None
                    if (random.random() < 0.5):
                        curr_site.set_neg_strand()
            else:
                # Offset was specified by user. This should only have been
                # allowed under oops or zoops:
                assert((seq_model != "tcm") and (n_sites == 1))
                nuc_idx = offset
                curr_site.set_nuc_idx(offset)
            sites.append(curr_site)

            # Record the site occurance in the name of the sequence containing
            # it:
            containing_seq = seq_list[seq_idx]
            initial_name = containing_seq.getName()
            if (not curr_site.on_pos_strand()):
                # Calculate distance of site index from the 5' end of the
                # negative strand:
                nuc_idx = seqlen - nuc_idx - pw_mat.get_len()
                strand = "-"
            else:
                strand = ""
            new_name = initial_name + " " + strand + str(nuc_idx) + "," + \
                       str(pw_mat.get_len()) + ""
            containing_seq.setName(new_name)
        
    # TRACE:
    #print "SITES AFTER SETTING POSITIONS: "
    #for site in sites:
    #    print site.get_position()


    # 2) Generate the sequences for the sites:
    for site in sites:
        curr_site_seq = pw_mat.make_site()
        site.set_seq(curr_site_seq)


    # TRACE:
    #print "SITES AFTER ADDING SEQUENCES: "
    #for site in sites:
    #    print site.get_position(), site.get_seq()


    # If the IC is to be printed for each of the columns in and around the
    # planted sites, then prepare a data structure to store the required letter
    # info:
    sites_borders = None
    if (ic_only):
        sites_borders = []

    # 3) Insert the sites into the background sequences at the appropriate
    # locations:
    for site in sites:
        site_pos = site.get_position()
        # The sequence that the current site will be placed into:
        seq_num = site_pos[0]
        seq = seq_list[seq_num]
        # The offset of the current site within its sequence:
        site_offset = site_pos[1]
        # Insert the site at that position within that sequence:
        updated_seq = seq_utility.insert_site(
            site.get_seq(), seq, offset=site_offset)
        seq_list[seq_num] = updated_seq
        if (ic_only):
            # FIXME: Need to cater for cases where the site is planted near the
            # edge:
            site_end = site_offset + site.get_len()
            seq = seq_list[seq_num].getSeq()
            sites_borders.append(seq[(site_offset - 3):(site_end + 3)])
   
    if (ic_only):
        # Estimate residue background frequencies from the dataset, to use when
        # calculating the IC of each column:
        back_freqs = seq_utility.get_lett_freqs(
            map(lambda x:x.getSeq(),seq_list), alph)
        
        # Convert alignment of sites and borders into a count matrix, and then
        # into a frequency matrix. Then, calculate the IC of each column in
        # that frequency matrix:
        count_matrix = seq_utility.get_alignment_counts(sites_borders, \
                                                        sequence.dnachar)
        freq_matrix = seq_utility.convert_to_freq(count_matrix)
        for col in freq_matrix:
            print seq_utility.calc_IC(col, back_freqs=back_freqs)
        
    else:
        # print sequences to std out
        for seq_num in range(n):
            print (">" + seq_list[seq_num].getName())
            print (seq_list[seq_num].getSeq())

main()
