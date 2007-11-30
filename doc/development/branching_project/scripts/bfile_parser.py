#!/usr/local/lib/python

# AUTHOR: Tom Whitington
# CREATED: 02-05-06

import markov_model, fileinput, sequence, string, sys

class Bfile_parser:
    """ A class used to parse a file in bfile format.
    The grammar for the bfile format under a markov model of order mod_order is:

    <markov model description> := [<seq_prob> | <comment>] +
    <comment> := #[.]*
    <seq_prob> := <letter_combo> <prob>
    <letter_combo> := [<alph>]{1, mod_order}+
    <prob> := double

    Additional semantic rules for the bfile format are:
    1. There must be exactly one <seq_prob> for each letter_combo in the set:
    (<alpha>{1}, ... <alpha>{mod_order+1})
    2. <prob> must be in [0,1]
    3. If Pr(prefix) is zero and prefix length is >= 1, then Pr(prefix+letter)
       Pr(prefix+letter) must also be zero.
    """

    # Generate a new instance in order to parse specified bfiles of the
    # specified markov model order:
    def __init__(self, mod_order, alph):
        assert (type(mod_order) == int)
        assert (mod_order >= 0)
        # alph must be protein, rna, or dna alphabet:
        assert((alph == sequence.dnachar) or (alph == sequence.rnachar) or \
               (alph == sequence.protchar))

        self.mod_order = mod_order
        self.alph = alph
        return

    # Parse a bfile, using the bfile grammar defined with a markov model of
    # this parser, and with the parser's alphabet as the set of characters
    # (ie states) which the markov model works over.
    #
    # An error occurs if the bfile is not in the specified format.
    #
    # Return: A markov_model object holding the information in the bfile. The
    # model is actually a composite of individual markov models ranging from
    # order 0 to order self.mod_order.
    #
    # Raises a SyntaxWarning if there is an error in the bfile.
    def parse_bfile(self, filehandle):
        # Generate an empty composite markov_model object to store the model
        # specified in the bfile:
        comp_m_model = \
            markov_model.Composite_markov_model(self.alph, self.mod_order)

        # Parse each line in the file:
        for line in filehandle:
            # If comment or if empty, then ignore line:
            if ((line[0] == "#") or (len(line.split()) == 0)):
                doNothing = True
                # Ignore line...
            else:
                # Parse the line as a <seq_prob>, updating comp_m_model:
                self.parse_seq_prob(line, comp_m_model)
        
        # For each markov model in the overall composite, check that the model
        # is fully described. ie check that there is an entry for each
        # required <letter_combo> of that model order. Also check
        # that Pr(prefix+letter) == 0 if Pr(prefix) == 0.
        for m_order in range(comp_m_model.get_order() + 1):
            curr_m_model = comp_m_model.get_markov_model(m_order)
            for letter_combo \
                    in markov_model.expand_combo("", self.alph, m_order + 1):
                # Check that the letter_combo has been set from the input file.
                # If the entry has not been initialised, then there was
                # an error in the bfile:
                if (not curr_m_model.is_set(letter_combo)):
                    raise SyntaxWarning("No entry was found for " + \
                                        "letter combination " + letter_combo)

                # 10-05-06: Semantic check (Rule #3): If the current model
                # order is greater than 0, and the prefix in the current
                # letter combo has probability of zero, then this letter combo
                # must also have a probability of zero:
                # (NOTE: We can assert that curr_prefix was set in the
                # composite markov model, as the previous model was checked
                # in the previous iteration):
                if (curr_m_model.get_order() >= 1):
                    curr_prefix = letter_combo[:(len(letter_combo) - 1)]
                    prob_prefix = comp_m_model.get_seq_prob(curr_prefix)
                    prob_lett_prefix = comp_m_model.get_seq_prob(letter_combo)
                    if ((prob_prefix == 0) and (not (prob_lett_prefix == 0))):
                        raise SyntaxWarning(\
                        "letter combo " + letter_combo + " has non-zero " + \
                        "probability, when prefix " + curr_prefix + \
                        " has a zero probability.")

        # Do any last preparation, before the model is used for sequence
        # analysis or generation:
        comp_m_model.finalise()
        
        return comp_m_model

    # Parse a line representing a (letter_combo, probability) pair. Store
    # the result in the specified composite markov model.
    # Some semantic error checking occurs here; the markov model is checked
    # to ensure that an entry has not already been submitted for the
    # specified letter_combo.
    def parse_seq_prob(self, seq_prob_line, comp_m_model):
        line_elements = seq_prob_line.split()
        # There must be exactly two elements on the line:
        if (len(line_elements) != 2):
            raise SyntaxWarning(\
            "INVALID BFILE LINE:\n"\
            "-------------------\n"\
            + seq_prob_line + \
            "\n-------------------")
        
        # Try to generate a seq_prob item from the first and second line
        # elements:
        letter_combo = self.parse_letter_combo(line_elements[0])
        probability = self.parse_probability(line_elements[1])

        # If there is an existing entry in the markov model with that
        # letter_combo, then report an error:
        if(comp_m_model.is_set(letter_combo)):
            raise SyntaxWarning(\
            "A duplicate entry was found for letter combination " + \
            letter_combo)

        # Set the letter_combo/probability pair in the composite markov model:
        comp_m_model.set_seq_prob(letter_combo, probability)

    # Checks the syntax of the specified letter_combo, and returns a string
    # representing the letter_combo:
    def parse_letter_combo(self, letter_combo):
        assert(len(letter_combo) >= 1)

        # The length must be <= (model order + 1):
        if (len(letter_combo) > (self.mod_order + 1)):
            raise SyntaxWarning(\
            "INVALID LETTER COMBINATION: " + letter_combo)

        # All characters in the string must come from the alphabet:
        for lett in letter_combo:
            lett_found = False
            for valid_lett in self.alph:
                if (lett == valid_lett):
                    # Current letter is valid:
                    lett_found = True
            # Report error if current letter was invalid:
            if (lett_found == False):
                raise SyntaxWarning(\
                "INVALID LETTER COMBINATION: " + letter_combo)
        
        # Letter combination is valid:
        return letter_combo

    # Checks that the input is a valid probability, and returns a double
    # representing it:
    def parse_probability(self, prob_token):
        # The item must convert to a double:
        prob = -1.0
        try: prob = float(prob_token)
        except:
            raise SyntaxWarning(\
            "INVALID PROBABILITY: " + str(prob_token))

        # The item must lie within 0 and 1:
        if ((prob < 0) or (prob > 1)):
            raise SyntaxWarning(\
            "INVALID PROBABILITY: " + str(prob_token))

        # Probability is valid:
        return prob





