#!/usr/bin/env python
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 9 MAY 2006

import fileinput, pickle, sys, string, sequence, seq_utility

def main():
    # Get the list of matrix files that need to be considered:
    usage = """
USAGE: %s <matrix_file>+
\t<matrix_file>      File specifying a pwm, with (w = motif width) columns
\t                   and L lines, where L = length of alphabet.
""" % (sys.argv[0])

    # no arguments: print usage
    if len(sys.argv) <= 1:
        print >> sys.stderr, usage; sys.exit(1)

    # Get the list of filenames from the command line:
    tok_idx = 1
    file_names = []
    while tok_idx < len(sys.argv):
        curr_file_name = sys.argv[tok_idx]
        file_names.append(curr_file_name)
        tok_idx = tok_idx + 1

    matrices = []
    
    # For each file specified, parse the matrix in the file, using
    # seq_utility.read_prob_matrix_unrotated():
    for file_name in file_names:
        mat = None
        try:
            curr_file = fileinput.input(file_name)
            mat = seq_utility.read_prob_matrix_unrotated(curr_file, \
                  len(sequence.dnachar), int)
            matrices.append((file_name, mat))
        except IOError, e:
            print >> sys.stderr, "IOError when reading matrix file ", \
                  file_name, ":\n", e
        except SyntaxWarning, e:
            print >> sys.stderr, "Problem with position weight matrix " + \
            "syntax in file ", file_name, ":\n", e
        curr_file.nextfile()

    # TRACE: print matrices:
    #for mat in matrices:
    #    # print filename:
    #    print "FILENAME: ", mat[0]
    #    # print matrix:
    #    for col in mat[1]:
    #        print col

    col_tuples = []
    # Process each column in each matrix:
    for mat in matrices:
        # Convert the matrix to a frequency matrix:
        freq_mat = seq_utility.convert_to_freq(mat[1])
        # TRACE:
        #print "COUNT MATRIX: ", mat[1]
        #print "FREQ MATRIX: ", freq_mat, "\n"

        matrix_IC = 0
        # FIXME: Temporary: writing col IC info to files:
        mot_name = (mat[0])[45:]
        #curr_mot_file = open("Motif_ICs/" + mot_name, 'w')
        for col in freq_mat:
            # Calculate the IC of each column in the frequency matrix, and
            # write the column to standard out, in the format
            # <IC> <COLUMN FREQUENCIES>:
            col_IC = seq_utility.calc_IC(col)
            #print >> curr_mot_file, col_IC #, " ", col
            # Keep track of total matrix IC:
            matrix_IC = matrix_IC + col_IC

            # Make a tuple from the col_IC and column, and add to list which
            # will get pickled:
            col_tuple = (col_IC, col)
            col_tuples.append(col_tuple)

    # Sort tuples:
    col_tuples.sort()

    # Pickle the tuples for later use:
    pickle.dump(col_tuples, open('IC_Cols_PICKLED', 'w'))

main()

