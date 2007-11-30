# AUTHOR: Tom Whitington
# CREATE DATE: 25 MAY 2006

import seq_utility

class Site:
    """An instance of a motif. Encapsulates the sequence of the site, and the
    position of the site within a list of sequences."""

    def __init__(self):
        # The index of this site's sequence, within the list (starting from 0):
        self.seq_idx = None

        # The position of this site within it's sequence (must lie within 0
        # and (seqlen - sitelen), inclusive):
        self.nuc_idx = None

        # The sequence of characters comprising the site:
        self.seq = None

        # Site is located on the positive strand if true, negative if false:
        # This attribute is only relevant for DNA motifs (perhaps I should
        # extend this class to "DNA_Site"?).
        self.pos_strand = True

    def set_seq_idx(self, idx):
        assert (idx >= 0)
        self.seq_idx = idx

    def set_nuc_idx(self, idx):
        assert (idx >= 0)
        self.nuc_idx = idx

    def set_seq(self, seq):
        # If the site is located on the negative strand, then the sequence
        # must be inverted:
        if (not self.on_pos_strand()):
            seq = seq_utility.invert_seq(seq)
        self.seq = seq

    def set_neg_strand(self):
        assert (self.seq == None) # strand cannot be specified after sequence
        self.pos_strand = False

    # Indicates whether site occurs on positive strand of dna:
    def on_pos_strand(self):
        return self.pos_strand

    def get_position(self):
        return (self.seq_idx, self.nuc_idx)

    def get_seq(self):
        return self.seq

    def get_len(self):
        seq = self.get_seq()
        assert (seq != None)
        return len(seq)
