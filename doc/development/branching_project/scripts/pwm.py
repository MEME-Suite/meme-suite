#!/usr/local/lib/python

# AUTHOR: Tom Whitington
# CREATED: 05-05-06

import random, sequence, string, sys

class PWM:
    """A class representing a Position Weight Matrix. A PWM represents the
    probabilities of each letter at each position in a motif. Sequences
    can be generated from the PWM."""

    # Generate a new PWM from a list of lists which specify a matrix object.
    # The matrix must be in the following format:
    # Matrix = {col_1, col_2, ..., col_w},
    # Here, col_i is a column storing the probability of each letter j in the
    # ith position of the motif. The letters in the column must be listed
    # in the order of the alphabet.
    def __init__(self, alph, matrix):
        # alph must be protein, rna, or dna alphabet:
        assert ((alph == sequence.dnachar) or (alph == sequence.rnachar)\
               or (alph == sequence.protchar))

        self.alph = alph

        assert (matrix != None)
        # Each column of the matrix must sum to exactly 1, and must have
        # the same number of entries as the specified alphabet:
        for col in matrix:
            # Check that column is as long as alphabet:
            assert (len(col) == len(alph))
            p_sum = 0
            for prob in col:
                p_sum = p_sum + prob
            # Check that column probabilities sum to 1 (to within 12 decimal
            # places):
            # FIXME: I don't want the python [0,1) random number generator to
            # be ABLE to generate numbers > p_sum. To do this properly, I
            # need to know the largest possible number that the [0,1) python
            # random number generator can generate, or at least the largest
            # number that cannot be determined to be larger than any other
            # python number within the [0,1) range. This is machine dependent
            # to some extent, and I do not know how to determine what these
            # "magic" numbers are. Presently, I have set the arbitrary value
            # of 12 decimal places. Hence there is a 1 in 10**12 probability
            # that an "invalid" random number will be generated.
            assert (0.999999999999 < p_sum)
            assert (1.000000000001 > p_sum)

        self.matrix = matrix

    # Randomly generate a site according to the letter probabilities
    # specified in the matrix:
    def make_site(self):
        site = ""

        # Generate each letter in the site:
        for col in self.get_matrix():
            # We want each letter at a given column to be chosen with the
            # probability specified in the relevant column from the weight
            # matrix. To achieve this, consider each letter in the alphabet,
            # and sum their column probabilities until the sum is greater than
            # the random number...

            # Uniform [0,1):
            rand = random.random()

            # Cumulative sum of conditional probabilities for letters considered
            # thus far:
            cum_prob = 0

            # Consider first letter:
            lett_idx = 0
            cum_prob = col[lett_idx]

            # Consider consecutive letters in the matrix column/alphabet
            # while the cumulative probability of letters considered previously
            # is not greater than the random number that was chosen:
            while (not (cum_prob > rand)):
                #print "cum_prob is:", cum_prob
                #print "lett_idx is:", lett_idx
                lett_idx = lett_idx + 1
                cum_prob = cum_prob + col[lett_idx]

            # Now, the probability of letters considered previously is
            # greater than the random number chosen => The most recently
            # considered letter will be the letter at this position of the
            # site:
            letter = (self.get_alph())[lett_idx]

            site = site + letter

        return site
        
    def get_alph(self):
        return self.alph

    def get_matrix(self):
        return self.matrix

    def get_len(self):
        return len(self.matrix)

    # Returns the probability of observing the specified sequence, under this
    # model:
    def get_prob(self, sequence):
        prob = 1
        assert (len(sequence) == self.get_len())
        pwm_idx = 0
        for lett in sequence:
            # Get the probability of the current letter at the current pwm
            # column...

            # Firstly convert the letter into its index from the alphabet:
            lett_idx = self.alph.find(lett)
            assert (lett_idx >= 0)

            # Secondly, retrieve the appropriate probability from the current
            # column and multiply the current probability by that value:
            lett_prob = self.get_matrix()[pwm_idx][lett_idx]
            prob = prob * lett_prob

            pwm_idx += 1
        return prob
            
