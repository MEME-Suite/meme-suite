# AUTHOR: Tom Whitington
# CREATE DATE: 25 JAN 2007

import seq_utility

class SequenceRegion:
    """A region of a sequence in a dataset. Objects record which sequence
    the region occurs at, as well and the starting and ending residues"""

    def __init__(self):
        # The name of the sequence in which this region occurs:
        self.seq_name = None

        # The starting position of the region, relative to the start of the
        # sequence:
        self.start_pos = None

        # The final position of the region, relative to the start of the
        # sequence:
        self.end_pos = None

    def set_seq_name(self, name):
        assert(type(name) == str)
        self.seq_name = name

    def set_start_pos(self, pos):
        assert(type(pos) == int)
        self.start_pos = pos

    def set_end_pos(self, pos):
        assert(type(pos) == int)
        self.end_pos = pos

    def get_seq_name(self):
        return self.seq_name

    def get_start_pos(self):
        return self.start_pos

    def get_end_pos(self):
        return self.end_pos

    def get_region_size(self):
        assert (self.end_pos >= self.start_pos)
        return (self.end_pos - self.start_pos + 1)
    
    def merge_region(self, other_region):
        assert (calc_overlap(self, other_region) > 0)

        # Get the lowest starting position of both regions:
        lowest_start = min(self.get_start_pos(), other_region.get_start_pos())

        # Get the highest starting position of both regions:
        highest_end = max(self.get_end_pos(), other_region.get_end_pos())

        # Make a new region defined by these ends:
        merged_region = SequenceRegion()
        merged_region.set_seq_name(self.get_seq_name())
        merged_region.set_start_pos(lowest_start)
        merged_region.set_end_pos(highest_end)
        return merged_region

    def print_me(self):
        print "------------------------------"
        print "SequenceRegion object", self
        print "sequence =", self.get_seq_name()
        print "start pos =", self.get_start_pos()
        print "end pos =", self.get_end_pos()
        print "------------------------------"

    # WRITE FUNCTION TO OVER-RIDE "repr"...

def calc_overlap(region1, region2):
    """Calculate overlap between a given pair of regions in a dataset of
    sequences."""

    # If the regions are located on different sequences, then their overlap
    # is zero:
    if (region1.get_seq_name() != region2.get_seq_name()):
        return 0

    # Otherwise, compute overlap...

    # Define region with lowest end index and highest end index:
    if (region1.get_end_pos() < region2.get_end_pos()):
        low_region = region1
        high_region = region2
    else:
        low_region = region2
        high_region = region1

    if (low_region.get_end_pos() < high_region.get_start_pos()):
        # end of one region precedes the start of the other region => overlap
        # in zero:
        return 0
    else:
        return min(low_region.get_region_size(), \
                   (low_region.get_end_pos() - high_region.get_start_pos() + 1))

