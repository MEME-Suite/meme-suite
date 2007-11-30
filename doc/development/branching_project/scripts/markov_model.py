#!/usr/local/lib/python

# AUTHOR: Tom Whitington
# CREATED: 05-05-06

import fileinput, random, sequence, string, sys

# A recursive function. Expands the specified prefix up to the specified
# length, returning all possible letter combinations, given the specified
# alphabet:
def expand_combo(prefix, alph, combo_len):
    assert (len(prefix) <= combo_len)
    assert (combo_len >= 1)
    if (len(prefix) == combo_len):
        return [prefix]
    else:
        expansion = []
        for letter in alph:
            new_prefix = prefix + letter
            expansion = expansion + expand_combo(new_prefix, alph, combo_len)
        return expansion

# A function for constructing a zero-order Composite_markov_model with
# uniform probabilities for all letters in the specified alphabet:
def make_uniform_model(alph):
    # alph must be protein, rna, or dna alphabet:
    assert ((alph == sequence.dnachar) or (alph == sequence.rnachar)\
           or (alph == sequence.protchar))

    mod = Composite_markov_model(alph, 0)
    letter_prob = 1.0/len(alph)
    for letter in alph:
        mod.set_seq_prob(letter, letter_prob)
    mod.finalise()
    return mod

class Composite_markov_model:
    """A representation of a set of markov models, from order 0 to order
    m_order."""

    # Generate a new composite of markov models, with the specified alphabet
    # and maximum order. Returns an empty template into which the markov model
    # information can be placed:
    def __init__(self, alph, mod_order):
        assert (type(mod_order) == int)
        # alph must be protein, rna, or dna alphabet:
        assert((alph == sequence.dnachar) or (alph == sequence.rnachar)\
               or (alph == sequence.protchar))
        self.mod_order = mod_order
        self.alph = alph

        # A list of the markov models comprising this composite:
        self.m_models = []

        # Generate individual empty markov model templates for each order from
        # 0 to mod_order:
        for m_order in range(self.mod_order + 1):
            curr_model = Single_model(self, m_order)
            (self.m_models).append(curr_model)

    # Get the order of the highest markov model in this composite:
    def get_order(self):
        return self.mod_order

    # Get the alphabet over which this markov model composite operates:
    def get_alph(self):
        return self.alph

    # Get the markov model with the specified model order from this composite:
    def get_markov_model(self, mod_order):
        assert ((mod_order >= 0) and (mod_order <= self.mod_order))
        return (self.m_models)[mod_order]

    # Get a list of the markov models of order from 0 up to the order of this
    # composite:
    def get_models(self):
        return self.m_models

    # See whether the specified letter_combo has had its probability set
    # in this composite markov model:
    def is_set(self, letter_combo):
        order = len(letter_combo) - 1
        assert((order >= 0) and (order <= self.mod_order))
        for letter in letter_combo:
            assert (letter in self.get_alph())

        # Get the appropriate markov model:
        m_mod = self.m_models[order]

        # See whether the probability has been set in that markov model:
        return m_mod.is_set(letter_combo)

    # Fill in the probability of the specified letter combination, for
    # this composite markov model:
    def set_seq_prob(self, letter_combo, prob):
        order = len(letter_combo) - 1
        assert((order >= 0) and (order <= self.mod_order))

        # Get the appropriate markov model:
        m_mod = self.m_models[order]

        m_mod.set_seq_prob(letter_combo, prob)

    # Retrieve the joint probability of the specified sequence of letters
    # under this background model:
    def get_seq_prob(self, letter_combo):
        seq_order = len(letter_combo) - 1
        assert(seq_order >= 0)

        # If the length of the sequence - 1 is not greater than the order of
        # the model, then the sequence probability can simply be retrieved:
        if (seq_order <= self.get_order()):
            # Get the appropriate markov model:
            m_mod = self.get_markov_model(seq_order)
            
            # Get the required probability from it:
            assert self.is_set(letter_combo)
            return m_mod.get_seq_prob(letter_combo)

        # Otherwise, the probability is calculated by repeatedly using the
        # marginal probabilities from the highest order model within this
        # markov model:
        else:
            mod_order = self.get_order()
            biggest_mod = self.get_markov_model(mod_order)
            init_prefix = letter_combo[:mod_order+1]
            # Probability of first n letters, where n = order of this model:
            assert self.is_set(init_prefix)
            curr_prob = biggest_mod.get_seq_prob(init_prefix)

            # Keep multiplying by appropriate marginal probability up to
            # sequence length:
            next_substr_end_idx = mod_order+1
            last_substr_end_idx = len(letter_combo) - 1
            for substr_end_idx in range(next_substr_end_idx,
                                        last_substr_end_idx + 1):
                curr_substring = letter_combo[substr_end_idx-mod_order:
                                              substr_end_idx+1]
                assert self.is_set(curr_substring)
                curr_prob *= biggest_mod.get_cond_prob(curr_substring)
            return curr_prob

    # Do any final preparation of this composite markov model (and its
    # components) in order for it to be used for analysing or generating
    # sequences according to the model. Part of this process involves
    # preparing the object so that get_cond_prob can be called.
    # Probabilities for all letter combinations in the model must have been
    # initialised before calling this method.
    def finalise(self):
        # Finalise each individual markov model:
        for model in self.m_models:
            model.finalise()

    # See whether this composite model is ready to be used for
    # analysis/(seq generation). It is ready IFF finalise has been
    # called successfully.
    def is_ready(self):
        for model in self.m_models:
            if (not model.is_ready()):
                return False
        return True

    # Generate a sequence of specified length, based on this composite markov
    # model:
    def make_sequence(self, seqlen):
        assert(seqlen >= 0)
        seq = ""
        for lett_idx in range(seqlen):
            # Choose markov model to use;
            # model order = min(model_order, nuc_idx). ie for letter 0 to
            # <m_order>, use the model of that order to generate the current
            # letter. For the remainders, use the largest markov model
            # (ie the model of order <m_order>) to generate the letter:
            m_order = min(self.get_order(), lett_idx)
            model = self.get_markov_model(m_order)

            # Randomly generate a letter from that model, and add it to seq:
            seq = seq + model.make_letter(seq)

        return seq

    # Prints the object:
    def print_model(self):
        assert(self.is_ready())
        for model in self.get_models():
            print "# Order ", model.get_order()
            model.print_model()
    

class Single_model:
    """A markov model of order m (m element of {0,n}). Part of a greater
    composite of markov models with order ranging from 0 to n."""

    # Generate an empty template markov model of the specified order, using
    # the alphabet specified in the composite to which this model belongs:
    def __init__(self, composite, mod_order):
        # This model consists of a set of (letter combination, probability)
        # pairs. A dictionary is used for storing and retrieving these
        # pairs. The model starts out empty:
        self.seq_probs = {}

        # The model also contains the conditional letter probabilities, which
        # are calculated (once the parent composite has been completed) from
        # the seq_probs in this model and the seq_probs from the previous
        # model:
        self.cond_probs = {}
        
        self.parent = composite
        self.mod_order = mod_order

        # This model is not yet ready to be used:
        self.ready = False

    def get_parent(self):
        return self.parent

    def get_order(self):
        return self.mod_order

    # Fill in the probability of the specified letter combination, for this
    # single markov model:
    def set_seq_prob(self, letter_combo, prob):
        # Check validity of inputs:
        assert (len(letter_combo) == (self.mod_order + 1))
        assert ((0 <= prob) and (prob <= 1))

        # Add the letter_combo/prob as a key/value pair:
        (self.seq_probs)[letter_combo] = prob

    def get_seq_prob(self, letter_combo):
        return self.seq_probs[letter_combo]

    # Get Pr(letter|prefix), with letter and prefix specified by a single
    # string, prefix + letter:
    def get_cond_prob(self, pre_lett):
        assert (self.is_ready())
        return self.cond_probs[pre_lett]

    # Check whether a specified letter_combo has had a probability associated:
    def is_set(self, letter_combo):
        # Check validity of inputs:
        assert (len(letter_combo) == (self.mod_order + 1))

        return (self.seq_probs).has_key(letter_combo)

    # See whether this model is ready to be used for analysis/(seq generation):
    def is_ready(self):
        return self.ready
        
    # Do all final preparation of this Single markov model, before it
    # is used in the context of its parent composite markov model.
    # Prepares the model for use of get_cond_prob. All possible sequence
    # probabilities in the Composite_markov_model must have been initialised
    # before this method is called:
    def finalise(self):
        # Calculate P(letter|prefix) for all letter, prefix combinations
        # possible given the order of this Single markov model...

        # Get all prefix+letter combinations:
        lett_combos = expand_combo("", self.parent.get_alph(), \
                                   self.mod_order + 1)

        # Each letter, prefix combination is represented by a single letter
        # combo (ie prefix+letter):
        for pre_lett in lett_combos:
            curr_key = pre_lett
            # Check that sequence probability has been set before calculating
            # conditional probability:
            assert(self.is_set(curr_key))

            # For model order of zero, the conditional probabilities are
            # the same as the sequence probabilities:
            if (self.mod_order == 0):
                curr_value = self.get_seq_prob(curr_key)
            else:
                # P(letter|prefix) = P(letter && prefix)/P(prefix)

                prefix = pre_lett[:(len(pre_lett) - 1)]
                #letter = pre_lett[len(pre_lett) - 1]
                
                # Get probability of the prefix from previous markov model:
                assert(self.get_parent().is_set(prefix))
                p_prefix = self.get_parent().get_seq_prob(prefix)

                # Get the probability of prefix && letter from this model:
                p_pre_lett = self.get_seq_prob(pre_lett)

                # FIXME: Presently, I consider the bfile to be invalid
                # if a prefix has a probability of zero when a prefix+letter
                # has a non-zero probability. This is NOT specified in the
                # bfile format description, but it seems a valid restriction
                # assuming that that markov model in the bfile has been
                # estimated from real data, and has not just been made up.
                # An alternative is to use pseudo-counts...

                # THEREFORE: Pr(prefix+letter) must equal zero if Pr(prefix)
                # is zero:
                if (p_prefix == 0):
                    assert (p_pre_lett == 0)
                    curr_value = 0
                else:
                    curr_value = p_pre_lett/p_prefix

            self.cond_probs[curr_key] = curr_value

        self.ready = True

    # Randomly generate a letter according to the markov model of this order,
    # by first considering the preceding sequence of letters.
    # ie choose X according to Pr(X|prefix), where prefix is the sequence
    # of self.<m_order> letters that were generated preceeding the current
    # letter being generated:
    # curr_seq: The current sequence of letters which have already been
    # generated, preceeding the current letter:
    def make_letter(self, curr_seq):
        # Uniform [0,1):
        rand = random.random()

        # We want each letter to be chosen with probability indicated by
        # the appropriate conditional probability from this model. To achieve
        # this, consider each letter in the alphabet, and sum their
        # conditional probabilities until the sum is greater than the
        # random number...

        # Cumulative sum of conditional probabilities for letters considered
        # thus far:
        cum_prob = 0

        for letter in self.get_parent().get_alph():
            # Prefix is the last <m_order> letters of the currently-generated
            # sequence:
            prefix_start = len(curr_seq) - self.get_order()
            prefix = curr_seq[prefix_start:]
            cum_prob = cum_prob + self.get_cond_prob(prefix+letter)
            if (rand < cum_prob):
                return letter

        # Conceptually, a letter should have been chosen by now as the
        # sum of the above conditional probabilities (cum_prob) should equal
        # 1. However, floating point inaccuracy may mean that cum_prob
        # is slightly smaller than 1. Return the last letter
        # in the alphabet in these rare cases:
        alph = self.get_parent().get_alph()
        return alph[len(alph) - 1]

    # Prints the object:
    def print_model(self):
        assert(self.is_ready())
        # Print each joint probability:
        print "JOINT PROBABILITIES:"
        for letter_comb in self.seq_probs.keys():
            print "Pr(" + letter_comb + ") -> ", self.get_seq_prob(letter_comb)
        if (self.get_order() >= 1):
            print "CONDITIONAL PROBABILITIES:"
            for letter_comb in self.cond_probs.keys():
                prefix = letter_comb[:(len(letter_comb) - 1)]
                letter = letter_comb[len(letter_comb) - 1]
                print "Pr(" + letter + "|" + prefix + ") -> ", \
                      self.get_cond_prob(letter_comb)
