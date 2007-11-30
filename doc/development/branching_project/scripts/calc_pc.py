#!/usr/bin/env python
# AUTHOR: Tom Whitington
# CREATE DATE: 29 MAY 2006

import fileinput, sys
import pdb
from sequence_region import SequenceRegion
from sequence_region import calc_overlap
from optparse import OptionParser

# This script calculate the performance coefficient (PC), given a file
# specifying a set of known sequence regions, and a file specifying a set of
# predicted sequence regions.

def parse_SequenceRegions(lines):
    """Parse a list of lines specifying a set of SequenceRegions"""
    SequenceRegion_set = []
    for line in lines:
        line_toks = line.split()
        if (line_toks[0][0] != "#"):
            if (len(line_toks) != 3):
                raise SyntaxWarning("Invalid SequenceRegion line: " + line)
            curr_seqname = line_toks[0]
            try:
                # Obtain the position of the SequenceRegion:
                curr_SequenceRegion_start = int(line_toks[1])
                # As of 25-01-07, all SequenceRegion coordinates must be
                # positive. They are all relative to the 5' end of the positive
                # strand:
                if (curr_SequenceRegion_start < 0):
                    raise SyntaxWarning("Invalid SequenceRegion line: " + line)
                curr_SequenceRegion_end = curr_SequenceRegion_start + \
                                          int(line_toks[2]) - 1
                # Make a new SequenceRegion object to represent the current
                # region:
                curr_seq_region = SequenceRegion()
                curr_seq_region.set_seq_name(curr_seqname)
                curr_seq_region.set_start_pos(curr_SequenceRegion_start)
                curr_seq_region.set_end_pos(curr_SequenceRegion_end)
                SequenceRegion_set.append(curr_seq_region)
            except ValueError, e:
                raise SyntaxWarning("Invalid SequenceRegion line: " + line)
    return SequenceRegion_set


def merge_overlaps(regions):
    """Find any SequenceRegions that overlap in the given set of SequenceRegions,
    and merge them.
    
THE ALGORITHM:
While there is a SequenceRegion in the unmerged set U:
  Take any of the SequenceRegions in U. Let it be S.
  Consider each of the other SequenceRegions in U:
    If the current SequenceRegion overlaps S, then modify S to encompass the
    current SequenceRegion
  Move the current SequenceRegion (which can not undergo any more merges) into
  the set of MERGED SequenceRegions.
"""

    unmerged = regions
    merged = []

    while (len(unmerged) > 0):
        # The first unmerged SequenceRegion, which we now merge:
        being_merged = unmerged[0]
        # We are merging the first SequenceRegion => Remove it from the unmerged
        # list:
        unmerged = unmerged[1:]
        # Accumulate a list of regions that get merged to "being_merged":
        merged_this_round = []
        for curr_region in unmerged:
            if (calc_overlap(being_merged, curr_region) > 0):
                being_merged = being_merged.merge_region(curr_region)
                # We are merging the SequenceRegion being merged with the current
                # SequenceRegion. => We must remove the current SequenceRegion
                # from the list of unmerged SequenceRegions:
                merged_this_round.append(curr_region)
                # BUG!!: Removing curr_region from unmerged disrupts the
                # current iteration over all the unmerged elements...
        # Remove all regions that were merged to the current region
        # being merged:
        for region in merged_this_round:
            unmerged.remove(region)

        # Move the current SequenceRegion into the list of merged
        # SequenceRegions:
        merged.append(being_merged)
    return merged


def main():
    # get command line arguments
    description = """usage: %prog [options] <known_regions> <predicted_regions>\n
\tCalculates pevzner's "performance coefficient" on two sets of sequence
\tregions, as specified inside the files <known_regions> and
\t<predicted_regions>.

\tThe performance coefficient is defined as:
\tPC = TP/(TP + FN + FP)

\t<known_regions> and <predicted_regions> each specify the name of a file
\tcontaining a set of SequenceRegions. Both files must adhere to the
\tfollowing format:

\t<SequenceRegions> ::=
\t   [<seq_name> <SequenceRegion_start> <SequenceRegion_length>]+

\tThe files can also contain single-line comments starting with "\#".
\tFor example a file might contain:
\t# seqname SequenceRegion_start SequenceRegion_length
\tseq_0 20 15
\tseq_3 23 15
\tseq_8 18 15

\tIf a given file contains sites that overlap, then these sites are merged
\tfor the purposes of calculating TP, FN, and FP.
"""

    parser = OptionParser(usage = description)
    parser.add_option("--print_others", action = "store_true",
                      dest = "print_others", default = False,
                      help = "Print TP, FP, and FN in addition to PC")
    (options, args) = parser.parse_args()

    if (len(args) != 2):
        parser.print_help()
        sys.exit(1)

    known_regions_lines = None
    predicted_regions_lines = None
    try:
        known_regions_lines = fileinput.input(args[0])
        predicted_regions_lines = fileinput.input(args[1])
    except IOError, e:
        print sys.stderr, "Could not open file:\n", e
        sys.exit(1)

    # Get the first set of SequenceRegions, from file1, and the second set from
    # file2:
    known_regions = None
    predicted = None
    try:
        known_regions = parse_SequenceRegions(known_regions_lines)
        predicted_regions = parse_SequenceRegions(predicted_regions_lines)
    except SyntaxWarning, e:
        print >> sys.stderr, "SequenceRegion file is invalid:\n", e
        sys.exit(1)

    # TRACE:
    #print "PREDICTED REGIONS BEFORE MERGES:"
    #for region in predicted_regions:
    #    region.print_me()
    #print "KNOWN REGIONS BEFORE MERGES:"
    #for region in known_regions:
    #    region.print_me()

    # Merge overlapping SequenceRegions in the known set, and do the same for the
    # predicted set:
    known_regions = merge_overlaps(known_regions)
    predicted_regions = merge_overlaps(predicted_regions)

    # TRACE:
    #print "PREDICTED REGIONS AFTER MERGES:"
    #for region in predicted_regions:
    #    region.print_me()
    #print "KNOWN REGIONS AFTER MERGES:"
    #for region in known_regions:
    #    region.print_me()

    # Calculate the number of True Positives...
    total_overlap = 0

    # For each known SequenceRegion, find the overlap against each of the
    # predicted regions, and add it to the count of true positives:
    for known_region in known_regions:
        for predicted_region in predicted_regions:
            curr_overlap = calc_overlap(known_region, predicted_region)
            total_overlap = total_overlap + curr_overlap

    tp = total_overlap

    # Calculate the number of False Positives (= |Pred| - TP)...
    pred_region_sizes = map(SequenceRegion.get_region_size,
                            predicted_regions)
    pred_region_size_sum = reduce(lambda x, y: x + y, pred_region_sizes)
    fp = pred_region_size_sum - tp

    # Calculate the number of False Negatives (= |Known| - TP)...
    known_region_sizes = map(SequenceRegion.get_region_size,
                            known_regions)
    known_region_size_sum = reduce(lambda x, y: x + y, known_region_sizes)
    fn = known_region_size_sum - tp

    # Calculate the performance coefficient:
    pc = float(tp)/(tp + fp + fn)

    # If requested, print TP, FP, and FN as well as PC:
    if (options.print_others):
        print "TP =", tp
        print "FP =", fp
        print "FN =", fn
        print "---------"
        print "PC =", pc
    # Otherwise just print the PC:
    else:
        print pc

main()
    
